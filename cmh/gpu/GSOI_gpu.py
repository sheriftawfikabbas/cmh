#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Torch-accelerated CMH (lookup-table + fast batched GPU GSOI)
# - Electron and reciprocal-ion Cx,Cz lookups built with torch batching
# - GSOI computed in one GPU process, batching over rx (fast on 1 GPU)
# - Saves:
#     folder/lookup_table.pkl        (legacy dict, optional)
#     folder/lookup_tensor.pt        (dense tensors for fast reload)
#     folder/z_<Z>.csv + plot image  (same outputs as before)
#
# pip3 install numpy matplotlib pandas torch

import os
import sys
import pickle
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import torch

import biot_savart

# This file lives in cmh/gpu/; the repo root (three levels up) holds the
# cmh package with the shared kernel.
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from cmh.kernel import evaluate_kernel

# ----------------------------
# User toggles
# ----------------------------
USE_DIVERGENCE_FREE = True
USE_DIVERGENCE_FREE_tag = "divfree" if USE_DIVERGENCE_FREE else "original"

# Which radial kernel b(R) to use in the actual field evaluation. All kernel
# math lives in cmh/kernel.py (evaluate_kernel) -- this is just the name
# passed through to it, so it must be one of its registered kernel_type
# values:
#   "original" (alias "b0") : b_0(R) = a/(R+kappa), the only kernel
#                              implemented.
KERNEL_TYPE = "original"
KERNEL_TYPE_tag = KERNEL_TYPE
SOURCE_COMPLETION_TAG = "eq23"
plt.rcParams.update({"font.size": 30})

# ----------------------------
# Physical / model constants
# ----------------------------
mu0 = 4 * np.pi * 1e-7

power = 1
q = 5.842

C = 1.602176634e-19
bond = 3e-10
I = 1

edge_factor = 1.8

# ----------------------------
# Torch settings (determinism / precision)
# ----------------------------
def setup_torch():
    torch.set_default_dtype(torch.float64)
    # Determinism helps reproducibility; may slow slightly on some GPUs
    try:
        torch.use_deterministic_algorithms(True)
    except Exception:
        pass

    if torch.cuda.is_available():
        torch.backends.cuda.matmul.allow_tf32 = False
        torch.backends.cudnn.allow_tf32 = False


def get_device(prefer_gpu=True):
    if prefer_gpu and torch.cuda.is_available():
        # Use an explicit index because torch.cuda.set_device() requires one.
        return torch.device("cuda:0")
    return torch.device("cpu")


def _configure_threads(num_workers):
    """Divide CPU cores evenly across concurrently-running worker processes.
    Called with num_workers=1 for a lone in-process run so it claims all cores.
    """
    torch.set_num_threads(max(1, os.cpu_count() // max(num_workers, 1)))


def print_resource_plan():
    """Debugging output: what hardware was detected and how the two
    GPU-shardable stages (lookup table build, GSOI) will use it.
    """
    ncpu = os.cpu_count()
    ndev = torch.cuda.device_count()

    print("=" * 60)
    print("RESOURCE PLAN")
    print(f"  torch version:        {torch.__version__}")
    print(f"  CPU logical cores:    {ncpu}")
    print(f"  CUDA available:       {torch.cuda.is_available()}")
    print(f"  GPU count:            {ndev}")
    for i in range(ndev):
        props = torch.cuda.get_device_properties(i)
        total_gb = props.total_memory / (1024 ** 3)
        print(f"    cuda:{i}  {props.name}  ({total_gb:.1f} GiB, cc{props.major}.{props.minor})")

    if ndev <= 1:
        device_str = "cuda:0" if ndev == 1 else "cpu"
        print(f"  Plan: single worker on {device_str}, using all {ncpu} CPU threads")
    else:
        threads_per_worker = max(1, ncpu // ndev)
        print(f"  Plan: {ndev} worker processes (one per GPU), {threads_per_worker} CPU threads each")
    print("=" * 60)


# ----------------------------
# Utilities
# ----------------------------
def make_grid_vals(rmin, rmax, step=2):
    return np.arange(rmin, rmax + 1, step, dtype=np.int32)


def check_zeroth_moment_cancellation(lookup_pack, tol: float = 1e-6, verbose: bool = True) -> float:
    """Check the completed wire source's zeroth moment.

    The reciprocal lookup implements manuscript Eq. (28),
    ``M_ion = -M_electron/q``.  Since ``q=5.842`` this is only partial
    cancellation; the open-wire geometry must still make ``M_electron``
    vanish by cross-sectional symmetry.  The returned ratio is the completed
    Eq. (23) moment relative to the total absolute source strength.
    """
    if len(lookup_pack) != 8:
        raise ValueError("Eq. (23) requires an 8-item electron+ion lookup pack; rebuild the cached lookup")
    _, _, Cx_cpu, Cz_cpu, _, _, Cion_x_cpu, Cion_z_cpu = lookup_pack
    Cx = Cx_cpu.numpy() if hasattr(Cx_cpu, "numpy") else np.asarray(Cx_cpu)
    Cz = Cz_cpu.numpy() if hasattr(Cz_cpu, "numpy") else np.asarray(Cz_cpu)
    Cion_x = Cion_x_cpu.numpy() if hasattr(Cion_x_cpu, "numpy") else np.asarray(Cion_x_cpu)
    Cion_z = Cion_z_cpu.numpy() if hasattr(Cion_z_cpu, "numpy") else np.asarray(Cion_z_cpu)
    m_electron = np.array([Cx.sum(), Cz.sum()])
    m_ion = np.array([Cion_x.sum(), Cion_z.sum()])
    m_total = m_electron + m_ion
    m0_mag = float(np.linalg.norm(m_total))
    typical = float(np.sum(np.hypot(Cx, Cz)) + np.sum(np.hypot(Cion_x, Cion_z)))
    ratio = m0_mag / typical if typical > 0 else 0.0
    reciprocity_error = float(np.linalg.norm(m_ion + m_electron / q)) / max(
        float(np.sum(np.hypot(Cx, Cz))), 1.0e-300,
    )
    if verbose:
        print(
            f"[CHECK] Eq. (28) moment reciprocity residual = {reciprocity_error:.3e}; "
            f"completed |M0|/sum|C| = {ratio:.3e} (tol={tol:.1e})"
        )
    if reciprocity_error > tol:
        raise RuntimeError(
            f"Reciprocal-ion moment residual {reciprocity_error:.3e} exceeds tolerance {tol:.1e}."
        )
    if ratio > tol:
        raise RuntimeError(
            f"Completed zeroth-moment ratio {ratio:.3e} exceeds tolerance {tol:.1e}. "
            f"For q={q}, reciprocity leaves (1-1/q) M_electron, so this wire still "
            "requires cross-sectional symmetry for a convergent bounded-source limit."
        )
    return ratio


def build_lookup_tensor_dict(Cx_t, Cz_t, x_vals, z_vals):
    # Convert dense tensors back to dict keyed by (src_x, src_z)
    # Cx_t, Cz_t are CPU tensors shaped [Nx, Nz]
    lookup = {}
    for i, xv in enumerate(x_vals):
        for kzi, zv in enumerate(z_vals):
            lookup[(int(xv), int(zv))] = (float(Cx_t[i, kzi].item()), float(Cz_t[i, kzi].item()))
    return lookup


# ----------------------------
# Physics kernels (torch)
# ----------------------------
def torch_distance(dx, dy, dz):
    return torch.sqrt(dx * dx + dy * dy + dz * dz)


def torch_B_SOI_XZ_from_displacements(d, dz, dx, q, Ccoul, mu0):
    """
    d  : distance tensor
    dz : (movingElectron_z - ion_z) * bond/2   (signed)
    dx : (ion_x - movingElectron_x) * bond/2   (signed, matches original BZ numerator)
    Returns BX, BZ tensors
    """
    const = (-q * Ccoul * mu0) / (4.0 * np.pi)
    invd3 = 1.0 / (d ** 3)

    BX = const * dz * invd3
    BZ = const * dx * invd3

    # Original scaling
    scale = (bond ** 2) * bond / 1e-10 * 1e9 / 1.602176634
    BX = BX * scale
    BZ = BZ * scale
    return BX, BZ


# ----------------------------
# Torch-accelerated Eq. (23) lookup builder (electron and reciprocal-ion Cx,Cz)
# ----------------------------
def _fill_lookup_worker(
    device_str,
    rangeions_x,
    rangeions_z,
    extent,
    k,
    kappa,
    x_start,
    x_end,
    batch_ions,
    num_workers,
    verbose,
):
    """Builds Cx/Cz for src_x_vals[x_start:x_end] (all src_z) on one device.
    Runs in its own process when spawned via multiprocessing, so it must
    redo setup_torch()/thread config and rebuild the grids itself.
    """
    setup_torch()
    _configure_threads(num_workers)
    device = torch.device(device_str)
    if device.type == "cuda":
        device = torch.device("cuda", device.index if device.index is not None else 0)
        torch.cuda.set_device(device)

    src_x_vals = make_grid_vals(-rangeions_x - 1, rangeions_x + 1, step=2)
    src_z_vals = make_grid_vals(-rangeions_z - 1, rangeions_z + 1, step=2)
    src_x_shard = src_x_vals[x_start:x_end]
    Nz = len(src_z_vals)

    ion_x_vals = make_grid_vals(-rangeions_x, rangeions_x, step=2)
    ion_y_vals = make_grid_vals(-extent, extent, step=2)
    ion_z_vals = make_grid_vals(-rangeions_z, rangeions_z, step=2)

    ix, iy, iz = np.meshgrid(ion_x_vals, ion_y_vals, ion_z_vals, indexing="ij")
    ion_grid = np.stack([ix, iy, iz], axis=-1).astype(np.float64)
    ions_t = torch.from_numpy(ion_grid).to(device=device, dtype=torch.float64)
    Ni = int(np.prod(ix.shape))

    if verbose:
        print(f"[{device_str}] Ions: {Ni:,}   Sources this shard: {len(src_x_shard)*Nz:,}   batch_ions={batch_ions:,}")

    Cx_shard = torch.zeros((len(src_x_shard), Nz), device=device, dtype=torch.float64)
    Cz_shard = torch.zeros((len(src_x_shard), Nz), device=device, dtype=torch.float64)
    Cion_x_partial = torch.zeros(
        (len(ion_x_vals), len(ion_z_vals)), device=device, dtype=torch.float64,
    )
    Cion_z_partial = torch.zeros_like(Cion_x_partial)

    k_t = torch.tensor(float(k), device=device, dtype=torch.float64)
    ion_yz_size = len(ion_y_vals) * len(ion_z_vals)
    ion_x_batch = max(1, batch_ions // ion_yz_size)
    ion_batches = [
        (ions_t[x0:min(x0 + ion_x_batch, len(ion_x_vals))].reshape(-1, 3),
         x0, min(x0 + ion_x_batch, len(ion_x_vals)))
        for x0 in range(0, len(ion_x_vals), ion_x_batch)
    ]

    q_f = float(q)
    Ccoul = float(C)
    mu0_f = float(mu0)

    for i, sx in enumerate(src_x_shard):
        sx_t = torch.tensor(float(sx), device=device, dtype=torch.float64)
        for kzi, sz in enumerate(src_z_vals):
            sz_t = torch.tensor(float(sz), device=device, dtype=torch.float64)

            Bx_sum = torch.zeros((), device=device, dtype=torch.float64)
            Bz_sum = torch.zeros((), device=device, dtype=torch.float64)

            for batch, ion_x_start, ion_x_end in ion_batches:
                ion_x = batch[:, 0]
                ion_y = batch[:, 1]
                ion_z = batch[:, 2]

                # displacements in metres
                dx_m = bond * (sx_t - ion_x) / 2.0
                dy_m = bond * (ion_y) / 2.0
                dz_m = bond * (sz_t - ion_z) / 2.0

                d = torch_distance(dx_m, dy_m, dz_m)

                if float(k) != 0.0:
                    exp_factor = torch.exp(-k_t * d)
                else:
                    exp_factor = 1.0

                # Match original numerators exactly:
                # BX numerator uses (movingElectron_z - ion_z)*bond/2 -> dz_m
                # BZ numerator uses (ion_x - movingElectron_x)*bond/2 -> -dx_m
                BX, BZ = torch_B_SOI_XZ_from_displacements(
                    d=d, dz=dz_m, dx=(-dx_m), q=q_f, Ccoul=Ccoul, mu0=mu0_f
                )

                pair_bx = exp_factor * BX
                pair_bz = exp_factor * BZ
                Bx_sum = Bx_sum + pair_bx.sum()
                Bz_sum = Bz_sum + pair_bz.sum()

                # Equation (28): for each electron-ion pair the reciprocal
                # ion source is -1/q times the electron-side source.  Sum over
                # relative longitudinal offsets into one translationally
                # invariant source vector for each ion cross-section site.
                batch_shape = (ion_x_end - ion_x_start, len(ion_y_vals), len(ion_z_vals))
                Cion_x_partial[ion_x_start:ion_x_end] += (
                    -pair_bx.reshape(batch_shape).sum(dim=1) / q_f
                )
                Cion_z_partial[ion_x_start:ion_x_end] += (
                    -pair_bz.reshape(batch_shape).sum(dim=1) / q_f
                )

            Cx_shard[i, kzi] = Bx_sum
            Cz_shard[i, kzi] = Bz_sum

        if verbose:
            print(f"[{device_str}] done src_x =", sx)

    return (
        x_start,
        x_end,
        Cx_shard.detach().cpu(),
        Cz_shard.detach().cpu(),
        Cion_x_partial.detach().cpu(),
        Cion_z_partial.detach().cpu(),
    )


def fill_lookup_table_torch(
    rangeions_x,
    rangeions_z,
    extent,
    k,
    kappa,
    device,
    batch_ions=200_000,
    verbose=True,
):
    """
    Builds dense Cx[xi, zi], Cz[xi, zi] over moving electron grid:
      src_x in [-rangeions_x-1, rangeions_x+1] step 2
      src_z in [-rangeions_z-1, rangeions_z+1] step 2
    Ions cover:
      ion_x in [-rangeions_x, rangeions_x] step 2
      ion_y in [-extent, extent] step 2
      ion_z in [-rangeions_z, rangeions_z] step 2

    Splits the src_x outer loop across all visible GPUs when more than one
    is available; otherwise runs in-process on `device` (GPU or CPU) exactly
    as before.
    """
    src_x_vals = make_grid_vals(-rangeions_x - 1, rangeions_x + 1, step=2)
    src_z_vals = make_grid_vals(-rangeions_z - 1, rangeions_z + 1, step=2)
    ion_x_vals = make_grid_vals(-rangeions_x, rangeions_x, step=2)
    ion_z_vals = make_grid_vals(-rangeions_z, rangeions_z, step=2)
    Nx = len(src_x_vals)
    Nz = len(src_z_vals)

    ndev = torch.cuda.device_count()

    if ndev <= 1:
        if verbose:
            print("Filling lookup table (torch) on", device)
        _, _, Cx_cpu, Cz_cpu, Cion_x_cpu, Cion_z_cpu = _fill_lookup_worker(
            str(device), rangeions_x, rangeions_z, extent, k, kappa,
            0, Nx, batch_ions, 1, verbose,
        )
    else:
        ndev = min(ndev, Nx)
        chunks = [c for c in np.array_split(np.arange(Nx), ndev) if len(c) > 0]
        if verbose:
            print(f"Filling lookup table (torch) across {len(chunks)} GPUs")

        Cx_cpu = torch.zeros((Nx, Nz), dtype=torch.float64)
        Cz_cpu = torch.zeros((Nx, Nz), dtype=torch.float64)
        Cion_x_cpu = torch.zeros((len(ion_x_vals), len(ion_z_vals)), dtype=torch.float64)
        Cion_z_cpu = torch.zeros_like(Cion_x_cpu)

        tasks = [
            (f"cuda:{gpu_id}", rangeions_x, rangeions_z, extent, k, kappa,
             int(chunk[0]), int(chunk[-1]) + 1, batch_ions, len(chunks), verbose)
            for gpu_id, chunk in enumerate(chunks)
        ]

        ctx = torch.multiprocessing.get_context("spawn")
        with ctx.Pool(len(chunks)) as pool:
            results = pool.starmap(_fill_lookup_worker, tasks)

        for x_start, x_end, cx_shard, cz_shard, cion_x_partial, cion_z_partial in results:
            Cx_cpu[x_start:x_end] = cx_shard
            Cz_cpu[x_start:x_end] = cz_shard
            Cion_x_cpu += cion_x_partial
            Cion_z_cpu += cion_z_partial

    # Legacy dict (optional)
    lookup_table = build_lookup_tensor_dict(Cx_cpu, Cz_cpu, src_x_vals, src_z_vals)

    lookup_pack = (
        src_x_vals, src_z_vals, Cx_cpu, Cz_cpu,
        ion_x_vals, ion_z_vals, Cion_x_cpu, Cion_z_cpu,
    )
    return lookup_table, lookup_pack


# ----------------------------
# Batched GSOI, sharded across all visible GPUs (or CPU if none)
# ----------------------------
def _gsoi_worker(
    device_str,
    rx_subset,
    rangeions_x, rangeions_y, rangeions_z,
    movingElectron_Z,
    lookup_pack,  # electron and reciprocal-ion positions/C tensors (8 items)
    kappa,
    rx_batch,
    y_batch,
    src_batch,
    num_workers,
    verbose,
):
    """
    Computes BX/BZ for rx_subset (a contiguous slice of x_half) on one device.
      - batches rx
      - chunks y (crucial when rangeions_y is large)
      - optional chunking over sources
    """
    setup_torch()
    _configure_threads(num_workers)
    device = torch.device(device_str)
    if device.type == "cuda":
        device = torch.device("cuda", device.index if device.index is not None else 0)
        torch.cuda.set_device(device)

    if len(lookup_pack) != 8:
        raise ValueError("Eq. (23) requires an electron+reciprocal-ion lookup pack")
    (
        src_x_vals, src_z_vals, Cx_cpu, Cz_cpu,
        ion_x_vals, ion_z_vals, Cion_x_cpu, Cion_z_cpu,
    ) = lookup_pack

    # Move lookup to device once
    Cx = Cx_cpu.to(device=device, dtype=torch.float64)
    Cz = Cz_cpu.to(device=device, dtype=torch.float64)
    Cion_x = Cion_x_cpu.to(device=device, dtype=torch.float64)
    Cion_z = Cion_z_cpu.to(device=device, dtype=torch.float64)

    src_x_t = torch.tensor(src_x_vals, device=device, dtype=torch.float64)
    src_z_t = torch.tensor(src_z_vals, device=device, dtype=torch.float64)

    SX, SZ = torch.meshgrid(src_x_t, src_z_t, indexing="ij")  # [Nx,Nz]
    ion_x_t = torch.tensor(ion_x_vals, device=device, dtype=torch.float64)
    ion_z_t = torch.tensor(ion_z_vals, device=device, dtype=torch.float64)
    IX, IZ = torch.meshgrid(ion_x_t, ion_z_t, indexing="ij")

    # Equation (23): concatenate the electron and reciprocal-ion point sets,
    # then apply exactly the same CMH kernel to every source.
    SXf = torch.cat((SX.reshape(-1), IX.reshape(-1)))
    SZf = torch.cat((SZ.reshape(-1), IZ.reshape(-1)))
    Cxf = torch.cat((Cx.reshape(-1), Cion_x.reshape(-1)))
    Czf = torch.cat((Cz.reshape(-1), Cion_z.reshape(-1)))
    Ns = SXf.numel()

    # y positions on CPU -> chunked onto device
    y_vals = np.arange(-rangeions_y, rangeions_y + 1, 2, dtype=np.float64)
    Ny = len(y_vals)

    bond_f = float(bond)
    kappa_f = float(kappa)
    kappa_a = kappa_f * bond_f
    kappa_b = kappa_f * bond_f
    field_z = float(movingElectron_Z)

    denom = ((rangeions_x + 2) * bond_f * (rangeions_z + 2) * bond_f)

    if src_batch is None or src_batch >= Ns:
        src_splits = [(0, Ns)]
    else:
        src_splits = [(i, min(i + src_batch, Ns)) for i in range(0, Ns, src_batch)]

    BX_out, BZ_out, xPlot = [], [], []

    # Batch rx
    for start in range(0, len(rx_subset), rx_batch):
        rx_np = rx_subset[start : start + rx_batch]
        rx_t = torch.tensor(rx_np, device=device, dtype=torch.float64)  # [Br]
        Br = rx_t.numel()

        # Accumulators for this rx batch (on device)
        Bx_acc = torch.zeros((Br,), device=device, dtype=torch.float64)
        Bz_acc = torch.zeros((Br,), device=device, dtype=torch.float64)

        # Chunk y to avoid [Br,Ny,Ns]
        for y0 in range(0, Ny, y_batch):
            y_chunk = torch.tensor(y_vals[y0 : y0 + y_batch], device=device, dtype=torch.float64)  # [By]
            By = y_chunk.numel()

            # Broadcast helpers
            rx3 = rx_t[:, None, None]          # [Br,1,1]
            y3  = y_chunk[None, :, None]       # [1,By,1]

            # Optional source chunking
            for s0, s1 in src_splits:
                sx = SXf[s0:s1][None, None, :]  # [1,1,Bs]
                sz = SZf[s0:s1][None, None, :]
                cx = Cxf[s0:s1][None, None, :]
                cz = Czf[s0:s1][None, None, :]

                # Displacements in metres
                dx = bond_f * (rx3 - sx) / 2.0
                dy = bond_f * (y3 - 0.0) / 2.0
                dz = bond_f * (field_z - sz) / 2.0

                s = torch.sqrt(dx * dx + dy * dy + dz * dz)  # [Br,By,Bs]

                # Exact s==0 handling (matches your scalar branch)
                is0 = (s == 0.0)

                b_kernel_val, bp_kernel_val = evaluate_kernel(
                    s, kappa_a, kappa_b, kernel_type=KERNEL_TYPE
                )
                b = torch.where(
                    is0,
                    torch.tensor(kappa_a / (kappa_b + 1e-30), device=device, dtype=torch.float64),
                    b_kernel_val,
                )
                bp = torch.where(
                    is0,
                    torch.tensor(0.0, device=device, dtype=torch.float64),
                    bp_kernel_val,
                )
                alpha = torch.where(
                    is0,
                    torch.tensor(0.0, device=device, dtype=torch.float64),
                    0.5 * bp * s,
                )

                rhat_x = torch.where(is0, 0.0, dx / s)
                rhat_z = torch.where(is0, 0.0, dz / s)

                Cdot = cx * rhat_x + cz * rhat_z
                corr_x = alpha * (cx - Cdot * rhat_x)
                corr_z = alpha * (cz - Cdot * rhat_z)

                Bx = cx * b + corr_x
                Bz = cz * b + corr_z

                # Sum over sources then over y chunk:
                # [Br,By,Bs] -> [Br,By] -> [Br]
                Bx_acc += Bx.sum(dim=2).sum(dim=1)
                Bz_acc += Bz.sum(dim=2).sum(dim=1)

        # Normalize and store CPU results
        Bx_rx = (Bx_acc / denom).detach().cpu().numpy()
        Bz_rx = (Bz_acc / denom).detach().cpu().numpy()

        BX_out.extend(Bx_rx.tolist())
        BZ_out.extend(Bz_rx.tolist())
        xPlot.extend(rx_np.tolist())

        if verbose:
            print(f"[{device_str}] GSOI rx batch {start}:{start+len(rx_np)} done. Last rx={rx_np[-1]}")

    return BX_out, BZ_out, xPlot


def GSOI_gpu_batched(
    folder,
    rangeions_x, rangeions_y, rangeions_z,
    movingElectron_Z,
    lookup_pack,  # electron and reciprocal-ion positions/C tensors (8 items)
    kappa,
    totalpoints=200,
    rx_batch=8,          # keep small when Ny is huge
    y_batch=128,         # main knob for memory
    src_batch=None,      # e.g. 1024 if you still want lower peak memory; None = all sources at once
    verbose=True,
):
    """
    Memory-safe GSOI, sharded across all visible GPUs (falls back to CPU,
    using all cores, when none are visible):
      - batches rx
      - chunks y (crucial when rangeions_y is large)
      - optional chunking over sources
    """
    # x grid
    size = rangeions_x * 10
    if rangeions_x == 0:
        size = 10
    x_full = np.linspace(-size, size, totalpoints).astype(np.float64)
    x_half = np.array_split(x_full, 2)[0]
    # x_full is symmetric about 0, so array_split's first half is always the
    # non-positive half regardless of totalpoints parity; filter defensively.
    x_half = x_half[x_half <= 0]

    ndev = torch.cuda.device_count()

    if ndev <= 1:
        device_str = "cuda:0" if ndev == 1 else "cpu"
        if verbose:
            print("Running GSOI on", device_str)
        BX_out, BZ_out, xPlot = _gsoi_worker(
            device_str, x_half, rangeions_x, rangeions_y, rangeions_z,
            movingElectron_Z, lookup_pack, kappa, rx_batch, y_batch, src_batch,
            1, verbose,
        )
    else:
        ndev = min(ndev, len(x_half))
        chunks = [c for c in np.array_split(x_half, ndev) if len(c) > 0]
        if verbose:
            print(f"Running GSOI across {len(chunks)} GPUs")

        tasks = [
            (f"cuda:{gpu_id}", chunk, rangeions_x, rangeions_y, rangeions_z,
             movingElectron_Z, lookup_pack, kappa, rx_batch, y_batch, src_batch,
             len(chunks), verbose)
            for gpu_id, chunk in enumerate(chunks)
        ]

        ctx = torch.multiprocessing.get_context("spawn")
        with ctx.Pool(len(chunks)) as pool:
            results = pool.starmap(_gsoi_worker, tasks)

        BX_out, BZ_out, xPlot = [], [], []
        for bx, bz, xp in results:
            BX_out.extend(bx)
            BZ_out.extend(bz)
            xPlot.extend(xp)

    BGSOI_df = pd.DataFrame({"x": np.array(xPlot), "BX": np.array(BX_out), "BZ": np.array(BZ_out)})
    csv_f = folder + "/z_" + str(movingElectron_Z)
    BGSOI_df.to_csv(csv_f + ".csv", index=False)
    return BGSOI_df


# ----------------------------
# Plotting (kept very close to original)
# ----------------------------
def plot_results(folder, BGSOI_df, rangeions_x, rangeions_z, movingElectron_Z, totalpoints=200):
    bs = biot_savart.biot_savart()

    size = rangeions_x * 10
    if rangeions_x == 0:
        size = 10

    plt.figure(figsize=(10, 10))

    x = np.linspace(-size, size, totalpoints)
    xPlot = x

    yPlot1 = BGSOI_df.BX.tolist()
    yPlot2 = BGSOI_df.BZ.tolist()

    temp = BGSOI_df.BX.tolist()
    temp.reverse()
    yPlot1 = yPlot1 + temp

    temp = (BGSOI_df.BZ * -1).tolist()
    temp.reverse()
    yPlot2 = yPlot2 + temp

    yPlot1 = np.array(yPlot1)
    yPlot2 = np.array(yPlot2)

    yPlot_BS_X = []
    yPlot_BS_Z = []
    for i in xPlot:
        temp = bs.B(
            i * bond / 2,
            movingElectron_Z * bond / 2 + (rangeions_z + 2) * bond / 2,
            -(rangeions_x + 1) * bond / 2,
            (rangeions_x + 1) * bond / 2,
            (rangeions_z + 2) * bond,
        )
        yPlot_BS_X += [temp[0]]
        yPlot_BS_Z += [temp[1]]

    yPlot_BS_X = np.array(yPlot_BS_X)
    yPlot_BS_Z = np.array(yPlot_BS_Z)

    (l1,) = plt.plot(xPlot * bond / 2 * 1e6, yPlot1, c="b", linewidth=2, label="$B^{CMH}_x$")
    (l2,) = plt.plot(xPlot * bond / 2 * 1e6, yPlot2, c="r", linewidth=2, label="$B^{CMH}_z$")
    (l3,) = plt.plot(xPlot * bond / 2 * 1e6, yPlot_BS_X, c="g", label="$B^{BS}_x$")
    (l4,) = plt.plot(xPlot * bond / 2 * 1e6, yPlot_BS_Z, c="k", label="$B^{BS}_z$")

    plt.ylabel("$B$")
    plt.xlabel(r"Nanoribbon width ($\mu$m)")
    plt.legend(handles=[l1, l2, l3, l4])

    csv_f = folder + "/z_" + str(movingElectron_Z)
    plt.savefig(csv_f, bbox_inches="tight", transparent=False)
    plt.close()


# ----------------------------
# Main
# ----------------------------
if __name__ == "__main__":
    setup_torch()
    print_resource_plan()

    rangeions_x = int(sys.argv[1])
    rangeions_y = int(sys.argv[2])
    rangeions_z = int(sys.argv[3])
    extent = int(sys.argv[4])
    Z = int(sys.argv[5])
    k = float(sys.argv[6])
    kappa = float(sys.argv[7])

    folder = (
        "x_" + str(rangeions_x)
        + "_y_" + str(rangeions_y)
        + "_z_" + str(rangeions_z)
        + "_extent_" + str(extent)
        + "_ca" + str(kappa).replace(".", "-")
        + "_cb" + str(kappa).replace(".", "-")
        + "_k" + str(k).replace(".", "-")
        + "_" + USE_DIVERGENCE_FREE_tag
        + "_" + KERNEL_TYPE_tag
        + "_" + SOURCE_COMPLETION_TAG
    )
    os.makedirs(folder, exist_ok=True)

    # Prefer building lookup on GPU if available (it can be faster),
    # but you can force CPU if GPU memory is tight:
    device_lookup = get_device(prefer_gpu=True)
    print("Lookup device:", device_lookup)

    lt_pkl = folder + "/lookup_table.pkl"
    lt_pt = folder + "/lookup_tensor.pt"
    progress_path = folder + "/overall_progress"

    with open(progress_path, "w") as f:
        f.write("starting lookup table\n")
        f.flush()

        rebuild_lookup = not os.path.exists(lt_pt)
        if not rebuild_lookup:
            pack = torch.load(lt_pt, map_location="cpu", weights_only=False)
            required = {
                "src_x_vals", "src_z_vals", "Cx_cpu", "Cz_cpu",
                "ion_x_vals", "ion_z_vals", "Cion_x_cpu", "Cion_z_cpu",
            }
            rebuild_lookup = not required.issubset(pack)
            if rebuild_lookup:
                print("Cached lookup predates Eq. (23); rebuilding electron and ion sources")

        if rebuild_lookup:
            lookup_table, lookup_pack = fill_lookup_table_torch(
                rangeions_x=rangeions_x,
                rangeions_z=rangeions_z,
                extent=extent,
                k=k,
                kappa=kappa,
                device=device_lookup,
                batch_ions=200_000,  # tune if OOM
                verbose=True,
            )

            # Save legacy dict (optional)
            with open(lt_pkl, "wb") as a_file:
                pickle.dump(lookup_table, a_file)

            # Save dense tensors for fast reload
            torch.save(
                {
                    "src_x_vals": lookup_pack[0],
                    "src_z_vals": lookup_pack[1],
                    "Cx_cpu": lookup_pack[2],
                    "Cz_cpu": lookup_pack[3],
                    "ion_x_vals": lookup_pack[4],
                    "ion_z_vals": lookup_pack[5],
                    "Cion_x_cpu": lookup_pack[6],
                    "Cion_z_cpu": lookup_pack[7],
                },
                lt_pt,
            )
        else:
            lookup_pack = (
                pack["src_x_vals"], pack["src_z_vals"], pack["Cx_cpu"], pack["Cz_cpu"],
                pack["ion_x_vals"], pack["ion_z_vals"], pack["Cion_x_cpu"], pack["Cion_z_cpu"],
            )

        # Verify both Eq. (28) reciprocity and the cross-sectional symmetry
        # still required at q != 1. Runs for newly built and cached lookups.
        check_zeroth_moment_cancellation(lookup_pack)

        f.write("finished lookup table\n")
        f.write("starting GSOI\n")
        f.flush()

        # Uses all visible GPUs when more than one is present; falls back to
        # all CPU cores when none are.
        BGSOI_df = GSOI_gpu_batched(
            folder=folder,
            rangeions_x=rangeions_x,
            rangeions_y=rangeions_y,
            rangeions_z=rangeions_z,
            movingElectron_Z=Z,
            lookup_pack=lookup_pack,
            kappa=kappa,
            totalpoints=200,
            rx_batch=64,        # increase if you have VRAM, decrease if OOM
            src_batch=4096,     # bound [rx_batch, y_batch, src_batch] tensor size to avoid OOM at large rangeions
            verbose=True,
        )

        # Plot (same output name as original)
        plot_results(folder, BGSOI_df, rangeions_x, rangeions_z, Z, totalpoints=200)

        f.write("finished GSOI\n")
        f.flush()
