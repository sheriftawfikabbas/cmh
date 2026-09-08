#!/usr/bin/env python3
"""
cmh_octopus_v10.py

Compute B_CMH from Octopus TDDFT outputs in XSF.

Supports BOTH layouts:

(1) Older layout
    - current-*.xsf  : vector current density j(r) with 3 DATAGRID_3D blocks
    - density-*.xsf  : electron density n(r)
    - v0-*.xsf       : local ionic potential v0(r)

(2) Octopus v10 layout
    - density.xsf
    - v0.xsf
    - current-x.xsf
    - current-y.xsf
    - current-z.xsf

Includes BOTH CMH screenings:
  (1) Exponential electron–ion correlation screening w_exp(r):
      - nearest: exp(-k_exp * d_min(r))
      - sum:     sum_j exp(-k_exp * |r - R_j|)
  (2) Radial envelope in the CMH kernel: b(s)=kappa/(s+kappa)

Output:
  NPZ with r_m and B_CMH_step_<id> (vector field flattened to (N,3))

Performance:
  Direct sum is O(N^2). Use --max_sources for subsampling on large grids.


Usage:
  python3 cmh_octopus.py --kappa_m=5.637e-13 --step_dir octopus_10p1_samples/02_benzene_C6H6/td/output_iter/td.0000020/
"""

import argparse
import concurrent.futures as cf
import glob
import logging
import os
import re
from dataclasses import dataclass
from typing import List, Optional, Tuple

import numpy as np

# ----------------------------
# Physical constants
# ----------------------------
C_LIGHT = 299_792_458.0
E_CHARGE = 1.602176634e-19
MU0_OVER_4PI = 1e-7
E_HARTREE = 4.3597447222071e-18    # J  (Hartree energy)
HBAR = 1.0545718176461565e-34      # J·s (reduced Planck constant)


# ----------------------------
# CPU detection
# ----------------------------
def detect_available_cpus() -> int:
    """
    Detect the number of CPUs available to this process.
    Respects CPU affinity/cgroup limits when possible.
    """
    try:
        return max(1, len(os.sched_getaffinity(0)))
    except Exception:
        n = os.cpu_count()
        return max(1, n if n is not None else 1)


# ----------------------------
# Logging
# ----------------------------
def setup_file_logger(log_path: str) -> logging.Logger:
    logger = logging.getLogger("cmh_octopus")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    logger.propagate = False

    handler = logging.FileHandler(log_path, mode="w", encoding="utf-8")
    handler.setFormatter(logging.Formatter("%(asctime)s %(message)s"))
    logger.addHandler(handler)
    return logger


def log_msg(logger: Optional[logging.Logger], msg: str) -> None:
    print(msg)
    if logger is not None:
        logger.info(msg)


def maybe_log_progress(
    logger: Optional[logging.Logger],
    obs_idx: int,
    n_obs_chunks: int,
    points: int,
    progress_every: int,
    progress_console: bool,
) -> None:
    if logger is None:
        return
    if progress_every <= 0:
        progress_every = 1
    if (obs_idx % progress_every != 0) and (obs_idx != n_obs_chunks):
        return
    msg = f"[PROGRESS] B integration obs chunk {obs_idx}/{n_obs_chunks} completed ({points} points)"
    if progress_console:
        log_msg(logger, msg)
    else:
        logger.info(msg)


# ----------------------------
# XSF structures + parsing
# ----------------------------
@dataclass
class XSFGrid3D:
    name: str
    dims: Tuple[int, int, int]      # (nx, ny, nz)
    origin: np.ndarray              # (3,)
    lattice: np.ndarray             # (3,3): a,b,c vectors
    data: np.ndarray                # (nx, ny, nz)


@dataclass
class StepInputs:
    step_id: str
    current_path: Optional[str]
    current_components: Optional[Tuple[str, str, str]]
    density_path: str
    v0_path: str


def read_xsf_datagrids_3d(path: str, reshape_order: str = "F") -> List[XSFGrid3D]:
    """
    Minimal XSF DATAGRID_3D reader supporting multiple blocks.
    reshape_order: "F" usually matches common writers; try "C" if axes look wrong.
    """
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        lines = f.readlines()

    grids: List[XSFGrid3D] = []
    i = 0
    nlines = len(lines)

    def _parse_vec(line: str) -> np.ndarray:
        return np.array([float(x) for x in line.split()], dtype=float)

    while i < nlines:
        s = lines[i].strip()
        s_up = s.upper()
        is_plain = s_up.startswith("DATAGRID_3D")
        is_begin = s_up.startswith("BEGIN_DATAGRID_3D")
        if is_plain or is_begin:
            if is_plain:
                parts = s.split()
                name = parts[1] if len(parts) > 1 else f"grid_{len(grids)}"
            else:
                suffix = s[len("BEGIN_DATAGRID_3D"):].lstrip("_").strip()
                name = suffix if suffix else f"grid_{len(grids)}"

            i += 1
            nx, ny, nz = (int(x) for x in lines[i].split())
            dims = (nx, ny, nz)

            i += 1
            origin = _parse_vec(lines[i])

            i += 1
            a = _parse_vec(lines[i])
            i += 1
            b = _parse_vec(lines[i])
            i += 1
            c = _parse_vec(lines[i])
            lattice = np.vstack([a, b, c])

            nvals = nx * ny * nz
            vals: List[float] = []

            i += 1
            while i < nlines and len(vals) < nvals:
                ss = lines[i].strip()
                if ss.upper().startswith("END_DATAGRID_3D"):
                    break
                if ss:
                    vals.extend(float(x) for x in ss.split())
                i += 1

            if len(vals) < nvals:
                raise ValueError(f"XSF parse error: expected {nvals} values, got {len(vals)} in {path}")

            arr = np.array(vals[:nvals], dtype=float)
            data = arr.reshape((nx, ny, nz), order=reshape_order)
            grids.append(XSFGrid3D(name=name, dims=dims, origin=origin, lattice=lattice, data=data))

        i += 1

    if not grids:
        raise ValueError(f"No DATAGRID_3D blocks found in {path}")
    return grids



def grids_compatible(g1: XSFGrid3D, g2: XSFGrid3D, tol=1e-9) -> bool:
    return (
        g1.dims == g2.dims
        and np.allclose(g1.origin, g2.origin, atol=tol, rtol=0)
        and np.allclose(g1.lattice, g2.lattice, atol=tol, rtol=0)
    )



def xsf_grid_points(g: XSFGrid3D, reshape_order: str = "C") -> Tuple[np.ndarray, np.ndarray]:
    """
    r: (N,3) positions in XSF units
    dV: (N,) constant volume weights in XSF^3 units
    reshape_order must match the order used to flatten field data so that
    r[k] and field[k] refer to the same grid point.
    """
    nx, ny, nz = g.dims
    a, b, c = g.lattice

    da = a / max(nx - 1, 1)
    db = b / max(ny - 1, 1)
    dc = c / max(nz - 1, 1)

    ix = np.arange(nx)[:, None, None]
    iy = np.arange(ny)[None, :, None]
    iz = np.arange(nz)[None, None, :]

    R = g.origin[None, None, None, :] + ix[..., None] * da + iy[..., None] * db + iz[..., None] * dc
    r = R.reshape(-1, 3, order=reshape_order)

    dV0 = abs(np.linalg.det(np.vstack([da, db, dc])))
    dV = np.full((r.shape[0],), dV0, dtype=float)
    return r, dV



def load_scalar_xsf(path: str, reshape_order: str) -> XSFGrid3D:
    grids = read_xsf_datagrids_3d(path, reshape_order=reshape_order)
    if len(grids) != 1:
        print(f"[WARN] {os.path.basename(path)} has {len(grids)} grids; using first: {grids[0].name}")
    return grids[0]



def load_vector3_xsf(path: str, reshape_order: str) -> Tuple[XSFGrid3D, np.ndarray]:
    grids = read_xsf_datagrids_3d(path, reshape_order=reshape_order)
    if len(grids) < 3:
        raise ValueError(f"Expected >=3 DATAGRID_3D blocks in {path}; got {len(grids)}")
    g0, g1, g2 = grids[0], grids[1], grids[2]
    if not (grids_compatible(g0, g1) and grids_compatible(g0, g2)):
        raise ValueError(f"Vector components in {path} are not grid-compatible.")
    v = np.vstack([
        g0.data.reshape(-1, order=reshape_order),
        g1.data.reshape(-1, order=reshape_order),
        g2.data.reshape(-1, order=reshape_order),
    ]).T
    return g0, v



def load_vector3_from_component_xsfs(
    path_x: str,
    path_y: str,
    path_z: str,
    reshape_order: str,
) -> Tuple[XSFGrid3D, np.ndarray]:
    gx = load_scalar_xsf(path_x, reshape_order=reshape_order)
    gy = load_scalar_xsf(path_y, reshape_order=reshape_order)
    gz = load_scalar_xsf(path_z, reshape_order=reshape_order)

    if not (grids_compatible(gx, gy) and grids_compatible(gx, gz)):
        raise ValueError(
            "Grid mismatch across current-x/current-y/current-z files:\n"
            f"  {path_x}\n  {path_y}\n  {path_z}"
        )

    j = np.vstack([
        gx.data.reshape(-1, order=reshape_order),
        gy.data.reshape(-1, order=reshape_order),
        gz.data.reshape(-1, order=reshape_order),
    ]).T
    return gx, j



def read_xsf_ions(path: str) -> np.ndarray:
    """
    Parse ionic positions from XSF header (PRIMCOORD or ATOMS).
    Returns (Nion,3) in XSF units.
    """
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        lines = [ln.strip() for ln in f.readlines()]

    for i, ln in enumerate(lines):
        if ln.upper().startswith("PRIMCOORD"):
            nat = int(lines[i + 1].split()[0])
            R = []
            for k in range(nat):
                parts = lines[i + 2 + k].split()
                x, y, z = map(float, parts[1:4])
                R.append([x, y, z])
            return np.array(R, dtype=float)

    for i, ln in enumerate(lines):
        if ln.upper().startswith("ATOMS"):
            R = []
            j = i + 1
            while j < len(lines):
                parts = lines[j].split()
                if len(parts) < 4:
                    break
                try:
                    x, y, z = map(float, parts[1:4])
                except Exception:
                    break
                R.append([x, y, z])
                j += 1
            if R:
                return np.array(R, dtype=float)

    raise ValueError(f"Could not find ion positions (PRIMCOORD/ATOMS) in {path}")



def extract_step_id(path: str) -> str:
    m = re.search(r"-(\d+)\.xsf$", os.path.basename(path))
    if m:
        return m.group(1)
    parent = os.path.basename(os.path.dirname(path))
    m_parent = re.match(r"td\.(\d+)$", parent)
    if m_parent:
        return m_parent.group(1)
    return os.path.basename(path)


# ----------------------------
# Step discovery
# ----------------------------
def build_steps_from_globs(current_glob: str, density_glob: str, v0_glob: str) -> List[StepInputs]:
    cur_files = sorted(glob.glob(current_glob))
    den_files = sorted(glob.glob(density_glob))
    v0_files = sorted(glob.glob(v0_glob))

    if not cur_files:
        raise SystemExit(f"No current files found for glob: {current_glob}")
    if not den_files:
        raise SystemExit(f"No density files found for glob: {density_glob}")
    if not v0_files:
        raise SystemExit(f"No v0 files found for glob: {v0_glob}")

    den_map = {extract_step_id(p): p for p in den_files}
    v0_map = {extract_step_id(p): p for p in v0_files}
    steps: List[StepInputs] = []

    for cur_path in cur_files:
        sid = extract_step_id(cur_path)
        if sid not in den_map:
            print(f"[WARN] Missing density for step {sid}")
            continue
        if sid not in v0_map:
            print(f"[WARN] Missing v0 for step {sid}")
            continue
        steps.append(
            StepInputs(
                step_id=sid,
                current_path=cur_path,
                current_components=None,
                density_path=den_map[sid],
                v0_path=v0_map[sid],
            )
        )
    return steps



def build_single_step_from_paths(
    density_path: str,
    v0_path: str,
    current_x_path: str,
    current_y_path: str,
    current_z_path: str,
    step_id: str = "0000000",
) -> List[StepInputs]:
    required = {
        "density_path": density_path,
        "v0_path": v0_path,
        "current_x_path": current_x_path,
        "current_y_path": current_y_path,
        "current_z_path": current_z_path,
    }
    for label, path in required.items():
        if not path or not os.path.isfile(path):
            raise SystemExit(f"Missing or invalid {label}: {path}")

    return [
        StepInputs(
            step_id=step_id,
            current_path=None,
            current_components=(current_x_path, current_y_path, current_z_path),
            density_path=density_path,
            v0_path=v0_path,
        )
    ]



def build_single_step_from_dir(step_dir: str, step_id: Optional[str] = None) -> List[StepInputs]:
    if not os.path.isdir(step_dir):
        raise SystemExit(f"--step_dir is not a directory: {step_dir}")

    density_path = os.path.join(step_dir, "density.xsf")
    v0_path = os.path.join(step_dir, "v0.xsf")
    current_x = os.path.join(step_dir, "current-x.xsf")
    current_y = os.path.join(step_dir, "current-y.xsf")
    current_z = os.path.join(step_dir, "current-z.xsf")
    current_single = os.path.join(step_dir, "current.xsf")

    if not os.path.isfile(density_path):
        raise SystemExit(f"Missing density.xsf in {step_dir}")
    if not os.path.isfile(v0_path):
        raise SystemExit(f"Missing v0.xsf in {step_dir}")

    sid = step_id
    if sid is None:
        base = os.path.basename(os.path.normpath(step_dir))
        m = re.match(r"td\.(\d+)$", base)
        sid = m.group(1) if m else base

    if os.path.isfile(current_single):
        return [
            StepInputs(
                step_id=sid,
                current_path=current_single,
                current_components=None,
                density_path=density_path,
                v0_path=v0_path,
            )
        ]

    if all(os.path.isfile(p) for p in (current_x, current_y, current_z)):
        return [
            StepInputs(
                step_id=sid,
                current_path=None,
                current_components=(current_x, current_y, current_z),
                density_path=density_path,
                v0_path=v0_path,
            )
        ]

    raise SystemExit(
        f"Missing current field in {step_dir}; expected current.xsf or current-x.xsf/current-y.xsf/current-z.xsf"
    )



def build_steps_from_output_iter(output_iter_dir: str) -> List[StepInputs]:
    if not os.path.isdir(output_iter_dir):
        raise SystemExit(f"--output_iter_dir is not a directory: {output_iter_dir}")

    base = os.path.basename(os.path.normpath(output_iter_dir))
    if re.match(r"td\.\d+$", base):
        step_dirs = [output_iter_dir]
    else:
        step_dirs = sorted(
            d for d in glob.glob(os.path.join(output_iter_dir, "td.*")) if os.path.isdir(d)
        )
    if not step_dirs:
        raise SystemExit(
            f"No td.* step directories found under: {output_iter_dir}. "
            "You may also pass a single td.XXXXXXX directory directly."
        )

    steps: List[StepInputs] = []
    for step_dir in step_dirs:
        sid_match = re.match(r"td\.(\d+)$", os.path.basename(step_dir))
        sid = sid_match.group(1) if sid_match else os.path.basename(step_dir)

        density_path = os.path.join(step_dir, "density.xsf")
        v0_path = os.path.join(step_dir, "v0.xsf")
        current_single = os.path.join(step_dir, "current.xsf")
        current_components = (
            os.path.join(step_dir, "current-x.xsf"),
            os.path.join(step_dir, "current-y.xsf"),
            os.path.join(step_dir, "current-z.xsf"),
        )

        if not os.path.isfile(density_path):
            print(f"[WARN] Missing density.xsf in {step_dir}; skipping")
            continue
        if not os.path.isfile(v0_path):
            print(f"[WARN] Missing v0.xsf in {step_dir}; skipping")
            continue

        if os.path.isfile(current_single):
            steps.append(
                StepInputs(
                    step_id=sid,
                    current_path=current_single,
                    current_components=None,
                    density_path=density_path,
                    v0_path=v0_path,
                )
            )
            continue

        if all(os.path.isfile(p) for p in current_components):
            steps.append(
                StepInputs(
                    step_id=sid,
                    current_path=None,
                    current_components=current_components,
                    density_path=density_path,
                    v0_path=v0_path,
                )
            )
            continue

        print(f"[WARN] Missing current field in {step_dir}; expected current.xsf or current-x/y/z.xsf; skipping")

    return steps


# ----------------------------
# v0 -> E_ion via finite-difference gradient
# ----------------------------
def grad_scalar_realspace(grid: XSFGrid3D, V_flat: np.ndarray, reshape_order: str) -> np.ndarray:
    """
    Compute grad(V) in real-space from scalar V on the XSF grid.
    Returns gradV_flat (N,3) in V / (XSF_length_unit).
    """
    nx, ny, nz = grid.dims
    a, b, c = grid.lattice
    da = a / max(nx - 1, 1)
    db = b / max(ny - 1, 1)
    dc = c / max(nz - 1, 1)

    V3 = V_flat.reshape((nx, ny, nz), order=reshape_order)
    dV_di, dV_dj, dV_dk = np.gradient(V3, edge_order=1)

    M = np.vstack([da, db, dc]).T
    G = np.linalg.inv(M).T

    gradV = (
        dV_di[..., None] * G[0]
        + dV_dj[..., None] * G[1]
        + dV_dk[..., None] * G[2]
    )
    return gradV.reshape(-1, 3, order=reshape_order)


# ----------------------------
# Exponential screening weights
# ----------------------------
def exp_screen_nearest(r_m: np.ndarray, R_ions_m: np.ndarray, k_exp: float, chunk: int) -> np.ndarray:
    r_m = np.asarray(r_m, float)
    R_ions_m = np.asarray(R_ions_m, float)
    N = r_m.shape[0]
    w = np.empty((N,), dtype=float)

    for i0 in range(0, N, chunk):
        i1 = min(N, i0 + chunk)
        rr = r_m[i0:i1]
        d2 = np.sum((rr[:, None, :] - R_ions_m[None, :, :]) ** 2, axis=-1)
        dmin = np.sqrt(np.min(d2, axis=1))
        w[i0:i1] = np.exp(-k_exp * dmin)

    return w



def exp_screen_sum(r_m: np.ndarray, R_ions_m: np.ndarray, k_exp: float, chunk: int) -> np.ndarray:
    r_m = np.asarray(r_m, float)
    R_ions_m = np.asarray(R_ions_m, float)
    N = r_m.shape[0]
    w = np.zeros((N,), dtype=float)

    for i0 in range(0, N, chunk):
        i1 = min(N, i0 + chunk)
        rr = r_m[i0:i1]
        d = np.linalg.norm(rr[:, None, :] - R_ions_m[None, :, :], axis=-1)
        w[i0:i1] = np.sum(np.exp(-k_exp * d), axis=1)

    return w


# ----------------------------
# CMH kernel + integration
# ----------------------------
def b_env(s, kappa):
    return kappa / (s + kappa)


def b_env_prime(s, kappa):
    return -kappa / (s + kappa) ** 2



def kernel_B_star(s_vec: np.ndarray, C_vec: np.ndarray, kappa: float, eps=1e-30) -> np.ndarray:
    s = np.linalg.norm(s_vec, axis=-1)
    s_safe = np.maximum(s, eps)
    s_hat = s_vec / s_safe[..., None]

    b = b_env(s_safe, kappa)
    bp = b_env_prime(s_safe, kappa)

    C_dot = np.sum(C_vec * s_hat, axis=-1)
    proj = C_dot[..., None] * s_hat
    term2 = (bp * s_safe / 2.0)[..., None] * (C_vec - proj)
    return C_vec * b[..., None] + term2



def kernel_B_star_xp(s_vec, C_vec, kappa: float, xp, eps=1e-30):
    s = xp.linalg.norm(s_vec, axis=-1)
    s_safe = xp.maximum(s, eps)
    s_hat = s_vec / s_safe[..., None]

    b = kappa / (s_safe + kappa)
    bp = -kappa / (s_safe + kappa) ** 2

    C_dot = xp.sum(C_vec * s_hat, axis=-1)
    proj = C_dot[..., None] * s_hat
    term2 = (bp * s_safe / 2.0)[..., None] * (C_vec - proj)
    return C_vec * b[..., None] + term2



def compute_Cw(j_vec, n, Eion_vec, w_exp, lu, c=C_LIGHT, eps=1e-30) -> np.ndarray:
    """
    Compute Cw = (j_SI × Eion_SI) / c² * w_exp  [T/m³]

    j_vec  : Octopus particle current in atomic units [1/(ħ·Eₕ·a₀²)]
    n      : electron density in atomic units [a₀⁻³]  — cancels, kept for API compat
    Eion_vec: −∇v₀ in units of [Hartree/a₀] / lu, i.e. [Hartree/m] (caller divides by lu)
    lu     : XSF length unit in metres (= a₀ in metres for Octopus Bohr files)

    Conversion chain:
      j_SI  [m⁻²·s⁻¹] = j_au  * E_HARTREE / (HBAR * lu²)
      E_SI  [V/m]      = Eion_m [H/m] * E_HARTREE / E_CHARGE
    Because Cw = n·v×E/c² and v = j/n, density cancels:
      Cw = j_SI × E_SI / c²
    """
    j_SI = j_vec * (E_HARTREE / (HBAR * lu ** 2))
    Eion_SI = Eion_vec * (E_HARTREE / E_CHARGE)
    Cw = np.cross(j_SI, Eion_SI) / (c ** 2)
    if w_exp is not None:
        Cw = Cw * w_exp.reshape(-1, 1)
    return Cw



def _compute_B_obs_block_numpy(obs_r, i0, i1, src_r, Cw, w, kappa, src_chunk, self_tol) -> np.ndarray:
    roi = obs_r[i0:i1]
    Bi = np.zeros((i1 - i0, 3), dtype=float)
    N = src_r.shape[0]

    for j0 in range(0, N, src_chunk):
        j1 = min(N, j0 + src_chunk)
        rj = src_r[j0:j1]
        Cj = Cw[j0:j1]
        wj = w[j0:j1]

        s_vec = roi[:, None, :] - rj[None, :, :]
        s_norm = np.linalg.norm(s_vec, axis=-1)

        wj_eff = wj.copy()
        drop = np.any(s_norm < self_tol, axis=0)
        if np.any(drop):
            wj_eff[drop] = 0.0

        Bstar = kernel_B_star(s_vec, Cj[None, :, :], kappa=kappa)
        Bi += np.sum(Bstar * wj_eff[None, :, None], axis=1)
    return Bi



def compute_B_CMH_cpu(
    obs_r, src_r, Cw, w, kappa, chunk=4096, obs_chunk=1024, self_tol=1e-15,
    workers: int = 1, progress_logger: Optional[logging.Logger] = None,
    progress_every: int = 1, progress_console: bool = False
) -> np.ndarray:
    obs_r = np.asarray(obs_r, float)
    src_r = np.asarray(src_r, float)
    Cw = np.asarray(Cw, float)
    w = np.asarray(w, float).reshape(-1)

    M = obs_r.shape[0]
    B = np.zeros((M, 3), dtype=float)

    obs_ranges = []
    for i0 in range(0, M, obs_chunk):
        i1 = min(M, i0 + obs_chunk)
        obs_ranges.append((i0, i1))

    n_obs_chunks = len(obs_ranges)
    if workers <= 1 or n_obs_chunks <= 1:
        for obs_idx, (i0, i1) in enumerate(obs_ranges, start=1):
            B[i0:i1] = _compute_B_obs_block_numpy(obs_r, i0, i1, src_r, Cw, w, kappa, chunk, self_tol)
            maybe_log_progress(progress_logger, obs_idx, n_obs_chunks, i1 - i0, progress_every, progress_console)
    else:
        with cf.ThreadPoolExecutor(max_workers=workers) as ex:
            futures = {}
            for obs_idx, (i0, i1) in enumerate(obs_ranges, start=1):
                fut = ex.submit(_compute_B_obs_block_numpy, obs_r, i0, i1, src_r, Cw, w, kappa, chunk, self_tol)
                futures[fut] = (obs_idx, i0, i1)

            for fut in cf.as_completed(futures):
                obs_idx, i0, i1 = futures[fut]
                B[i0:i1] = fut.result()
                maybe_log_progress(progress_logger, obs_idx, n_obs_chunks, i1 - i0, progress_every, progress_console)

    return B



def compute_B_CMH_gpu(
    obs_r, src_r, Cw, w, kappa, chunk=4096, obs_chunk=1024, self_tol=1e-15,
    progress_logger: Optional[logging.Logger] = None, gpu_dtype: str = "float32",
    progress_every: int = 1, progress_console: bool = False
) -> np.ndarray:
    try:
        import cupy as cp
    except Exception as exc:
        raise SystemExit("GPU mode requested but cupy is not available. Install cupy for your CUDA version.") from exc

    dtype = cp.float32 if gpu_dtype == "float32" else cp.float64
    obs_r = np.asarray(obs_r, float)
    src_r = np.asarray(src_r, float)
    Cw = np.asarray(Cw, float)
    w = np.asarray(w, float).reshape(-1)

    M = obs_r.shape[0]
    N = src_r.shape[0]
    B = np.zeros((M, 3), dtype=float)

    src_r_gpu = cp.asarray(src_r, dtype=dtype)
    Cw_gpu = cp.asarray(Cw, dtype=dtype)
    w_gpu = cp.asarray(w, dtype=dtype)

    n_obs_chunks = (M + obs_chunk - 1) // obs_chunk
    for obs_idx, i0 in enumerate(range(0, M, obs_chunk), start=1):
        i1 = min(M, i0 + obs_chunk)
        roi_gpu = cp.asarray(obs_r[i0:i1], dtype=dtype)
        Bi_gpu = cp.zeros((i1 - i0, 3), dtype=dtype)

        for j0 in range(0, N, chunk):
            j1 = min(N, j0 + chunk)
            rj = src_r_gpu[j0:j1]
            Cj = Cw_gpu[j0:j1]
            wj = w_gpu[j0:j1]

            s_vec = roi_gpu[:, None, :] - rj[None, :, :]
            s_norm = cp.linalg.norm(s_vec, axis=-1)

            drop = cp.any(s_norm < self_tol, axis=0)
            wj_eff = cp.where(drop, cp.array(0.0, dtype=dtype), wj)

            Bstar = kernel_B_star_xp(s_vec, Cj[None, :, :], kappa=kappa, xp=cp)
            Bi_gpu += cp.sum(Bstar * wj_eff[None, :, None], axis=1)

        B[i0:i1] = cp.asnumpy(Bi_gpu)
        maybe_log_progress(progress_logger, obs_idx, n_obs_chunks, i1 - i0, progress_every, progress_console)
    return B



def compute_B_CMH(
    obs_r, src_r, Cw, w, kappa, chunk=4096, obs_chunk=1024, self_tol=1e-15,
    workers: int = 1, compute_device: str = "cpu",
    progress_logger: Optional[logging.Logger] = None, gpu_dtype: str = "float32",
    progress_every: int = 1, progress_console: bool = False
) -> np.ndarray:
    if compute_device == "gpu":
        return compute_B_CMH_gpu(
            obs_r, src_r, Cw, w, kappa, chunk=chunk, obs_chunk=obs_chunk,
            self_tol=self_tol, progress_logger=progress_logger, gpu_dtype=gpu_dtype,
            progress_every=progress_every, progress_console=progress_console
        )
    return compute_B_CMH_cpu(
        obs_r, src_r, Cw, w, kappa, chunk=chunk, obs_chunk=obs_chunk,
        self_tol=self_tol, workers=workers, progress_logger=progress_logger,
        progress_every=progress_every, progress_console=progress_console
    )



def _compute_B_bs_obs_block_numpy(obs_r, i0, i1, src_r, j_src, dV_src, mu0_over_4pi, src_chunk, self_tol) -> np.ndarray:
    roi = obs_r[i0:i1]
    Bi = np.zeros((i1 - i0, 3), dtype=float)
    N = src_r.shape[0]

    for j0 in range(0, N, src_chunk):
        j1 = min(N, j0 + src_chunk)
        rj = src_r[j0:j1]
        jj = j_src[j0:j1]
        wj = dV_src[j0:j1]

        s_vec = roi[:, None, :] - rj[None, :, :]
        s_norm = np.linalg.norm(s_vec, axis=-1)
        s_safe = np.maximum(s_norm, self_tol)

        coeff = mu0_over_4pi * wj[None, :] / (s_safe ** 3)
        coeff = np.where(s_norm < self_tol, 0.0, coeff)
        cross_term = np.cross(jj[None, :, :], s_vec)
        Bi += np.sum(cross_term * coeff[..., None], axis=1)
    return Bi



def compute_B_BS_cpu(
    obs_r, src_r, j_src, dV_src, chunk=4096, obs_chunk=1024, self_tol=1e-15,
    mu0_over_4pi: float = MU0_OVER_4PI, workers: int = 1,
    progress_logger: Optional[logging.Logger] = None,
    progress_every: int = 1, progress_console: bool = False
) -> np.ndarray:
    obs_r = np.asarray(obs_r, float)
    src_r = np.asarray(src_r, float)
    j_src = np.asarray(j_src, float)
    dV_src = np.asarray(dV_src, float).reshape(-1)

    M = obs_r.shape[0]
    B = np.zeros((M, 3), dtype=float)

    obs_ranges = []
    for i0 in range(0, M, obs_chunk):
        i1 = min(M, i0 + obs_chunk)
        obs_ranges.append((i0, i1))

    n_obs_chunks = len(obs_ranges)
    if workers <= 1 or n_obs_chunks <= 1:
        for obs_idx, (i0, i1) in enumerate(obs_ranges, start=1):
            B[i0:i1] = _compute_B_bs_obs_block_numpy(
                obs_r, i0, i1, src_r, j_src, dV_src, mu0_over_4pi, chunk, self_tol
            )
            maybe_log_progress(progress_logger, obs_idx, n_obs_chunks, i1 - i0, progress_every, progress_console)
    else:
        with cf.ThreadPoolExecutor(max_workers=workers) as ex:
            futures = {}
            for obs_idx, (i0, i1) in enumerate(obs_ranges, start=1):
                fut = ex.submit(
                    _compute_B_bs_obs_block_numpy,
                    obs_r, i0, i1, src_r, j_src, dV_src, mu0_over_4pi, chunk, self_tol
                )
                futures[fut] = (obs_idx, i0, i1)

            for fut in cf.as_completed(futures):
                obs_idx, i0, i1 = futures[fut]
                B[i0:i1] = fut.result()
                maybe_log_progress(progress_logger, obs_idx, n_obs_chunks, i1 - i0, progress_every, progress_console)
    return B



def compute_B_BS_gpu(
    obs_r, src_r, j_src, dV_src, chunk=4096, obs_chunk=1024, self_tol=1e-15,
    mu0_over_4pi: float = MU0_OVER_4PI,
    progress_logger: Optional[logging.Logger] = None, gpu_dtype: str = "float32",
    progress_every: int = 1, progress_console: bool = False
) -> np.ndarray:
    try:
        import cupy as cp
    except Exception as exc:
        raise SystemExit("GPU mode requested but cupy is not available. Install cupy for your CUDA version.") from exc

    dtype = cp.float32 if gpu_dtype == "float32" else cp.float64
    obs_r = np.asarray(obs_r, float)
    src_r = np.asarray(src_r, float)
    j_src = np.asarray(j_src, float)
    dV_src = np.asarray(dV_src, float).reshape(-1)

    M = obs_r.shape[0]
    N = src_r.shape[0]
    B = np.zeros((M, 3), dtype=float)

    src_r_gpu = cp.asarray(src_r, dtype=dtype)
    j_src_gpu = cp.asarray(j_src, dtype=dtype)
    dV_gpu = cp.asarray(dV_src, dtype=dtype)

    n_obs_chunks = (M + obs_chunk - 1) // obs_chunk
    for obs_idx, i0 in enumerate(range(0, M, obs_chunk), start=1):
        i1 = min(M, i0 + obs_chunk)
        roi_gpu = cp.asarray(obs_r[i0:i1], dtype=dtype)
        Bi_gpu = cp.zeros((i1 - i0, 3), dtype=dtype)

        for j0 in range(0, N, chunk):
            j1 = min(N, j0 + chunk)
            rj = src_r_gpu[j0:j1]
            jj = j_src_gpu[j0:j1]
            wj = dV_gpu[j0:j1]

            s_vec = roi_gpu[:, None, :] - rj[None, :, :]
            s_norm = cp.linalg.norm(s_vec, axis=-1)
            s_safe = cp.maximum(s_norm, self_tol)

            coeff = mu0_over_4pi * wj[None, :] / (s_safe ** 3)
            coeff = cp.where(s_norm < self_tol, cp.array(0.0, dtype=dtype), coeff)
            cross_term = cp.cross(jj[None, :, :], s_vec)
            Bi_gpu += cp.sum(cross_term * coeff[..., None], axis=1)

        B[i0:i1] = cp.asnumpy(Bi_gpu)
        maybe_log_progress(progress_logger, obs_idx, n_obs_chunks, i1 - i0, progress_every, progress_console)
    return B



def compute_B_BS(
    obs_r, src_r, j_src, dV_src, chunk=4096, obs_chunk=1024, self_tol=1e-15,
    mu0_over_4pi: float = MU0_OVER_4PI, workers: int = 1, compute_device: str = "cpu",
    progress_logger: Optional[logging.Logger] = None, gpu_dtype: str = "float32",
    progress_every: int = 1, progress_console: bool = False
) -> np.ndarray:
    if compute_device == "gpu":
        return compute_B_BS_gpu(
            obs_r, src_r, j_src, dV_src, chunk=chunk, obs_chunk=obs_chunk, self_tol=self_tol,
            mu0_over_4pi=mu0_over_4pi, progress_logger=progress_logger, gpu_dtype=gpu_dtype,
            progress_every=progress_every, progress_console=progress_console
        )
    return compute_B_BS_cpu(
        obs_r, src_r, j_src, dV_src, chunk=chunk, obs_chunk=obs_chunk, self_tol=self_tol,
        mu0_over_4pi=mu0_over_4pi, workers=workers, progress_logger=progress_logger,
        progress_every=progress_every, progress_console=progress_console
    )


# ----------------------------
# Main
# ----------------------------
def main():
    ap = argparse.ArgumentParser(description="Compute B_CMH from Octopus XSF using v0 (local ionic potential).")

    # Legacy / generic inputs
    ap.add_argument("--current_glob", default=None, help="Glob for current-*.xsf")
    ap.add_argument("--density_glob", default=None, help="Glob for density-*.xsf")
    ap.add_argument("--v0_glob", default=None, help="Glob for v0-*.xsf (local ionic potential)")
    ap.add_argument("--output_iter_dir", default=None,
                    help="Path to Octopus td/output_iter directory, or a single td.XXXXXXX step directory.")

    # Octopus v10 single-step inputs
    ap.add_argument("--step_dir", default=None,
                    help="Single Octopus v10 step directory containing density.xsf, v0.xsf, current-x.xsf, current-y.xsf, current-z.xsf")
    ap.add_argument("--density_path", default=None, help="Path to Octopus v10 density.xsf")
    ap.add_argument("--v0_path", default=None, help="Path to Octopus v10 v0.xsf")
    ap.add_argument("--current_x_path", default=None, help="Path to Octopus v10 current-x.xsf")
    ap.add_argument("--current_y_path", default=None, help="Path to Octopus v10 current-y.xsf")
    ap.add_argument("--current_z_path", default=None, help="Path to Octopus v10 current-z.xsf")
    ap.add_argument("--step_id", default="0000000", help="Step label used in output keys for single-step path mode")

    ap.add_argument("--kappa_m", required=True, type=float, help="kappa (m) in b(s)=kappa/(s+kappa)")
    ap.add_argument("--k_exp", type=float, default=1e9, help="k_exp (1/m) in exp(-k_exp r). Default 1e9.")
    ap.add_argument("--exp_mode", choices=["nearest", "sum"], default="nearest",
                    help="Exponential screening: nearest exp(-k*dmin) or sum sum_j exp(-k|r-Rj|).")
    ap.add_argument("--r_core_bohr", type=float, default=0.0,
                    help="Exclude source grid points within this radius (Bohr) of any nucleus. "
                         "Removes the all-electron 1/r singularity in v0 that otherwise dominates "
                         "the CMH integrand. Typical range: 1.0-2.0 Bohr.")

    ap.add_argument("--length_unit_to_m", type=float, default=1e-10,
                    help="Convert XSF length unit to meters (default 1e-10 for Angstrom).")
    ap.add_argument("--reshape_order", choices=["F", "C"], default="F",
                    help="XSF reshape order. If axes look wrong, switch F<->C.")

    ap.add_argument("--max_sources", type=int, default=0,
                    help="If >0, randomly subsample this many source points for integration.")
    ap.add_argument("--chunk", type=int, default=4096, help="Source chunk size for integration.")
    ap.add_argument("--obs_chunk", type=int, default=1024,
                    help="Observation chunk size for integration (reduce if memory is limited).")
    ap.add_argument("--workers", type=int, default=0,
                    help="CPU worker threads for integration. Use 0 to use all available CPUs (default).")
    ap.add_argument("--compute_device", choices=["auto", "cpu", "gpu"], default="cpu",
                    help="Compute backend for B integration.")
    ap.add_argument("--gpu_dtype", choices=["float32", "float64"], default="float32",
                    help="GPU math dtype (float32 is faster/lower memory).")
    ap.add_argument("--progress_every", type=int, default=10,
                    help="Write chunk progress every N obs chunks (default 10).")
    ap.add_argument("--progress_console", action="store_true",
                    help="Also print chunk progress to console (can slow runs).")
    ap.add_argument("--ion_chunk", type=int, default=8192, help="Chunk size for ion screening computations.")
    ap.add_argument("--out_npz", default="B_CMH_from_v0.npz", help="Output NPZ path.")
    ap.add_argument("--compute_biot_savart", action="store_true",
                    help="Also compute magnetic field from Biot-Savart law using current density.")
    ap.add_argument("--out_npz_biot", default="B_BS_from_j.npz",
                    help="Output NPZ path for Biot-Savart field (used with --compute_biot_savart).")
    ap.add_argument("--log_file", default="cmh_octopus_progress.log", help="Path to progress log file.")
    args = ap.parse_args()

    logger = setup_file_logger(args.log_file)
    log_msg(logger, f"[INFO] Logging progress to {args.log_file}")

    compute_device = args.compute_device
    if compute_device == "auto":
        try:
            import cupy  # noqa: F401
            compute_device = "gpu"
        except Exception:
            compute_device = "cpu"
    cpu_workers = detect_available_cpus() if args.workers <= 0 else max(1, args.workers)

    if compute_device == "cpu":
        log_msg(logger, f"[INFO] Compute backend: CPU with workers={cpu_workers}")
    else:
        log_msg(logger, f"[INFO] Compute backend: GPU (cupy), dtype={args.gpu_dtype}")

    # Input selection priority
    if args.step_dir:
        steps = build_single_step_from_dir(args.step_dir, step_id=args.step_id)
    elif all([args.density_path, args.v0_path, args.current_x_path, args.current_y_path, args.current_z_path]):
        steps = build_single_step_from_paths(
            density_path=args.density_path,
            v0_path=args.v0_path,
            current_x_path=args.current_x_path,
            current_y_path=args.current_y_path,
            current_z_path=args.current_z_path,
            step_id=args.step_id,
        )
    elif args.output_iter_dir:
        steps = build_steps_from_output_iter(args.output_iter_dir)
        if not steps:
            raise SystemExit("No usable steps found in output_iter directory.")
    else:
        if not (args.current_glob and args.density_glob and args.v0_glob):
            raise SystemExit(
                "Provide one of the following:\n"
                "  (a) --step_dir\n"
                "  (b) --density_path --v0_path --current_x_path --current_y_path --current_z_path\n"
                "  (c) --output_iter_dir\n"
                "  (d) --current_glob --density_glob --v0_glob"
            )
        steps = build_steps_from_globs(args.current_glob, args.density_glob, args.v0_glob)
        if not steps:
            raise SystemExit("No matched current/density/v0 triplets found from provided globs.")

    out = {}
    out_biot = {}
    r_m_ref = None

    for step in steps:
        sid = step.step_id
        den_path = step.density_path
        v0_path = step.v0_path

        log_msg(logger, f"\n[INFO] Step {sid}")
        if step.current_path:
            log_msg(logger, f"       current: {step.current_path}")
        else:
            cx, cy, cz = step.current_components
            log_msg(logger, f"       current: {cx}, {cy}, {cz}")
        log_msg(logger, f"       density: {den_path}")
        log_msg(logger, f"       v0:      {v0_path}")

        # Load fields
        if step.current_path:
            gJ, j = load_vector3_xsf(step.current_path, reshape_order=args.reshape_order)
        else:
            cx, cy, cz = step.current_components
            gJ, j = load_vector3_from_component_xsfs(cx, cy, cz, reshape_order=args.reshape_order)

        gN = load_scalar_xsf(den_path, reshape_order=args.reshape_order)
        gV = load_scalar_xsf(v0_path, reshape_order=args.reshape_order)

        if not grids_compatible(gJ, gN):
            raise ValueError("Grid mismatch: current vs density")
        if not grids_compatible(gJ, gV):
            raise ValueError("Grid mismatch: current vs v0")

        # Grid coordinates + volume
        r_xsf, dV_xsf3 = xsf_grid_points(gJ, reshape_order=args.reshape_order)

        # Flatten n and v0 using SAME reshape order as parsing
        n = gN.data.reshape(-1, order=args.reshape_order)
        v0 = gV.data.reshape(-1, order=args.reshape_order)

        # Compute E_ion = -grad(v0)
        gradv0 = grad_scalar_realspace(gV, v0, reshape_order=args.reshape_order)
        Eion = -gradv0

        # Ion positions for exponential screening
        R_ions_xsf = read_xsf_ions(den_path)

        # Convert to meters
        lu = args.length_unit_to_m
        r_m = r_xsf * lu
        dV_m3 = dV_xsf3 * (lu ** 3)
        R_ions_m = R_ions_xsf * lu
        # Eion is in Hartree/Bohr (atomic units); dividing by lu gives Hartree/m.
        # compute_Cw multiplies by E_HARTREE/E_CHARGE to reach V/m.
        Eion_m = Eion / lu

        # Exponential weight on full grid
        if args.exp_mode == "nearest":
            w_exp_full = exp_screen_nearest(r_m, R_ions_m, k_exp=args.k_exp, chunk=args.ion_chunk)
        else:
            w_exp_full = exp_screen_sum(r_m, R_ions_m, k_exp=args.k_exp, chunk=max(1024, args.ion_chunk // 2))

        # Core exclusion: zero-weight any source point closer than r_core to a nucleus.
        # The all-electron 1/r singularity in v0 makes |E_ion| spike near each nucleus;
        # those few hundred points can dominate the integral and produce stripe artefacts.
        # The same points are excluded from the Biot-Savart current integral below, so
        # the two field functionals are always evaluated on the same filtered source.
        core_mask_full = np.zeros(r_m.shape[0], dtype=bool)
        if args.r_core_bohr > 0.0:
            r_core_m = args.r_core_bohr * lu
            # Reuse the chunk loop pattern from exp_screen_nearest to avoid large (N,Nion) array
            dmin_full = np.empty(r_m.shape[0], dtype=float)
            for i0 in range(0, r_m.shape[0], args.ion_chunk):
                i1 = min(r_m.shape[0], i0 + args.ion_chunk)
                d2 = np.sum((r_m[i0:i1, None, :] - R_ions_m[None, :, :]) ** 2, axis=-1)
                dmin_full[i0:i1] = np.sqrt(d2.min(axis=1))
            core_mask_full = dmin_full < r_core_m
            n_core = core_mask_full.sum()
            w_exp_full[core_mask_full] = 0.0
            log_msg(logger, f"[INFO] Core exclusion r={args.r_core_bohr} Bohr: "
                            f"zeroed {n_core} / {r_m.shape[0]} source points "
                            f"({100*n_core/r_m.shape[0]:.2f}%) from both CMH and Biot-Savart sources")

        # Optional subsampling of sources
        if args.max_sources and 0 < args.max_sources < r_m.shape[0]:
            idx = np.random.choice(r_m.shape[0], size=args.max_sources, replace=False)
            r_src = r_m[idx]
            dV_src = dV_m3[idx]
            j_src = j[idx]
            n_src = n[idx]
            Eion_src = Eion_m[idx]
            w_exp = w_exp_full[idx]
            core_mask_src = core_mask_full[idx]
            log_msg(logger, f"[INFO] Subsample sources: {args.max_sources} / {r_m.shape[0]}")
        else:
            r_src, dV_src, j_src, n_src, Eion_src, w_exp = r_m, dV_m3, j, n, Eion_m, w_exp_full
            core_mask_src = core_mask_full

        Cw = compute_Cw(j_src, n_src, Eion_src, w_exp=w_exp, lu=lu)
        if args.max_sources == 0:
            log_msg(logger, "[WARN] Full-source integration is O(N^2) and may be very slow on dense grids.")
            log_msg(logger, "       Consider --max_sources for faster exploratory runs.")

        log_msg(logger, f"[INFO] Starting B integration: N_obs={r_m.shape[0]}, N_src={r_src.shape[0]}")
        B = compute_B_CMH(
            r_m, r_src, Cw, dV_src, kappa=args.kappa_m,
            chunk=args.chunk, obs_chunk=args.obs_chunk,
            workers=cpu_workers, compute_device=compute_device,
            progress_logger=logger, gpu_dtype=args.gpu_dtype,
            progress_every=args.progress_every, progress_console=args.progress_console
        )
        log_msg(logger, f"[INFO] Finished B integration for step {sid}")

        B_biot = None
        if args.compute_biot_savart:
            # j_src is in Octopus atomic units (particle current density).
            # Biot-Savart requires the SI charge current density J [A/m²]:
            #   J = e × j_particle_SI = e × j_au × Eₕ / (ħ × lu²)
            j_src_SI = j_src * (E_CHARGE * E_HARTREE / (HBAR * lu ** 2))
            if core_mask_src.any():
                j_src_SI = j_src_SI.copy()
                j_src_SI[core_mask_src] = 0.0
            log_msg(logger, f"[INFO] Starting Biot-Savart integration: N_obs={r_m.shape[0]}, N_src={r_src.shape[0]}")
            B_biot = compute_B_BS(
                r_m, r_src, j_src_SI, dV_src,
                chunk=args.chunk, obs_chunk=args.obs_chunk,
                workers=cpu_workers, compute_device=compute_device,
                progress_logger=logger, gpu_dtype=args.gpu_dtype,
                progress_every=args.progress_every, progress_console=args.progress_console
            )
            log_msg(logger, f"[INFO] Finished Biot-Savart integration for step {sid}")

        if r_m_ref is None:
            r_m_ref = r_m
            out["r_m"] = r_m_ref
            out["kappa_m"] = np.array([args.kappa_m], dtype=float)
            out["k_exp"] = np.array([args.k_exp], dtype=float)
            out["exp_mode"] = np.array([0 if args.exp_mode == "nearest" else 1], dtype=int)
            out["length_unit_to_m"] = np.array([args.length_unit_to_m], dtype=float)
            if args.compute_biot_savart:
                out_biot["r_m"] = r_m_ref
                out_biot["mu0_over_4pi"] = np.array([MU0_OVER_4PI], dtype=float)
                out_biot["length_unit_to_m"] = np.array([args.length_unit_to_m], dtype=float)

        out[f"B_CMH_step_{sid}"] = B
        log_msg(logger, f"[OK] B_CMH step {sid} computed, shape={B.shape}")
        np.savez(args.out_npz, **out)
        log_msg(logger, f"[OK] Checkpoint wrote {args.out_npz} after step {sid}")

        if args.compute_biot_savart:
            out_biot[f"B_BS_step_{sid}"] = B_biot
            log_msg(logger, f"[OK] B_BS step {sid} computed, shape={B_biot.shape}")
            np.savez(args.out_npz_biot, **out_biot)
            log_msg(logger, f"[OK] Checkpoint wrote {args.out_npz_biot} after step {sid}")

    if not out:
        raise SystemExit("No steps processed (no matched current/density/v0 triplets).")

    log_msg(logger, f"\n[OK] Wrote {args.out_npz}")
    log_msg(logger, "Keys:")
    for k in out.keys():
        log_msg(logger, f" - {k}")
    if args.compute_biot_savart:
        log_msg(logger, f"\n[OK] Wrote {args.out_npz_biot}")
        log_msg(logger, "Biot-Savart keys:")
        for k in out_biot.keys():
            log_msg(logger, f" - {k}")


if __name__ == "__main__":
    main()
