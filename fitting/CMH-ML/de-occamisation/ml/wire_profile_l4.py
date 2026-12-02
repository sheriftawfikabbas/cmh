"""Kernel-aware Cu-lattice-wire profile channel for the particle CMH L4 kernel.

The receiver potentials are the production local-rule particle sums.  The
outer field uses the same full CMH line integral as the molecular point
kernel, including finite-distance corrections, rather than replacing every
kernel by its k1/s tail.  The allowed Cu comparator and its existing z-unit
reference are unchanged.  GNR data and fields are neither loaded nor used.

Run with --prepare to cache the k2/interpolation/geometry operator.  The
unit-tail fields saved alongside it provide an independent check against the
original WireProfile matrices.
"""

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import torch

DEOCCAM_ROOT = Path(__file__).resolve().parents[1]
DIVERGENCE_FREE = DEOCCAM_ROOT.parent / "cmh2_v1_divergence-free"
for root in (DEOCCAM_ROOT, DIVERGENCE_FREE):
    sys.path.insert(0, str(root))

import wire_lattice as wire
from fit_correlation_kappa import WireProfile
from cmh_ml_learn import WireChannel
from kernel_forward import CHUNK, KernelForward, MoleculeTables
from kernel_net import DEVICE, F64

CMHML = DEOCCAM_ROOT / "results" / "cmh_ml_v1"
OPERATOR = CMHML / "wire_l4_profile_operator_R200_nk1024_k193.npz"
K2_GRID_PM = np.exp(np.linspace(np.log(0.2), np.log(200.0), 24))
RHO_GRID = np.geomspace(1e-11, 1e-6, 385)
S_MAX = 1e-3


def radial_coefficient(b_fn, s):
    b = b_fn(s)
    d1 = torch.autograd.grad(b.sum(), s, create_graph=True)[0]
    d2 = torch.autograd.grad(d1.sum(), s, create_graph=True)[0]
    return -2.0 * d1 - 0.5 * s * d2


def _interpolation_indices(r2, rho_grid):
    log_rho = 0.5 * np.log(r2)
    log_grid = np.log(rho_grid)
    lower = np.clip(np.searchsorted(log_grid, log_rho) - 1,
                    0, len(rho_grid) - 2)
    fraction = np.clip((log_rho - log_grid[lower])
                       / (log_grid[lower + 1] - log_grid[lower]), 0.0, 1.0)
    return lower, fraction


def build_operator(path=OPERATOR, radius=200, nk=1024, points=200,
                   k2_nodes=193, k2_points_pm=None, table=None):
    started = time.time()
    if k2_points_pm is None:
        k2_grid_pm = np.exp(np.linspace(np.log(0.2), np.log(200.0), k2_nodes))
    else:
        k2_grid_pm = np.atleast_1d(np.asarray(k2_points_pm, dtype=float))
    if table is None:
        table = wire.prepare_tables(radius, nk, include_sampled=False)
    profile = WireProfile(table, points=points)
    potentials = []
    unit_tail = []
    positions = None
    for k2_pm in k2_grid_pm:
        prep = wire.evaluate_tables(table, k2_pm * 1e-12)
        if positions is None:
            positions = prep["positions_m"][:, [0, 2]]
        py = prep["potentials_T_m"][:, 1]
        potentials.append(py)
        unit_tail.append(np.stack([profile.mx @ py, profile.mz @ py], 1))
        print(f"potentials k2={k2_pm:.4f} pm", flush=True)
    potentials = np.asarray(potentials)
    unit_tail = np.asarray(unit_tail)
    operator = np.empty((len(k2_grid_pm), 2, points, len(RHO_GRID)))
    k_offsets = np.arange(len(k2_grid_pm))[:, None] * len(RHO_GRID)
    for obs, x in enumerate(profile.x):
        dx = x - positions[:, 0]
        dz = -positions[:, 1]
        r2 = dx * dx + dz * dz
        lower, fraction = _interpolation_indices(r2, RHO_GRID)
        geometry = np.stack([dz / (wire.B * r2), -dx / (wire.B * r2)])
        for comp in range(2):
            weighted = potentials * geometry[comp][None, :]
            lo_index = (k_offsets + lower[None, :]).ravel()
            hi_index = (k_offsets + lower[None, :] + 1).ravel()
            lo = np.bincount(lo_index, weights=(weighted * (1.0 - fraction)).ravel(),
                             minlength=len(k2_grid_pm) * len(RHO_GRID))
            hi = np.bincount(hi_index, weights=(weighted * fraction).ravel(),
                             minlength=len(k2_grid_pm) * len(RHO_GRID))
            operator[:, comp, obs] = (lo + hi).reshape(len(k2_grid_pm), len(RHO_GRID))
        if obs % 20 == 0:
            print(f"operator observation {obs + 1}/{points}", flush=True)
    reference = WireChannel(CMHML / "wire_k1k2_grid.json").cost_ref
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(path, k2_pm=k2_grid_pm, rho_m=RHO_GRID,
                        operator=operator, reference=profile.bs,
                        unit_tail_fields=unit_tail,
                        observation_x_m=profile.x, cost_ref=reference,
                        radius=radius, nk=nk, s_max_m=S_MAX)
    print(f"wrote {path}; elapsed {time.time() - started:.1f} s", flush=True)


class CuWireProfile:
    def __init__(self, path=OPERATOR, n_quad=192, s_max=S_MAX):
        with np.load(path) as saved:
            arrays = {name: saved[name].copy() for name in saved.files}

        def tensor(name):
            return torch.as_tensor(arrays[name], dtype=F64, device=DEVICE)

        self.k2_pm = tensor("k2_pm")
        self.log_k2 = torch.log(self.k2_pm)
        self.rho = tensor("rho_m")
        self.operator = tensor("operator")
        self.reference = tensor("reference")
        self.unit_tail_fields = tensor("unit_tail_fields")
        self.observation_x = tensor("observation_x_m")
        self.cost_ref = float(arrays["cost_ref"])
        self.norm2 = (self.reference * self.reference).sum()
        self.n_quad = n_quad
        self.s_max = s_max
        nodes, weights = np.polynomial.legendre.leggauss(n_quad)
        nodes = (nodes + 1.0) / 2.0
        weights = weights / 2.0
        u_max = np.arccosh(s_max / arrays["rho_m"])
        self.u = torch.as_tensor(u_max[:, None] * nodes[None, :],
                                 dtype=F64, device=DEVICE)
        self.du = torch.as_tensor(u_max[:, None] * weights[None, :],
                                  dtype=F64, device=DEVICE)

    def line_response(self, kernel):
        s = (self.rho[:, None] * torch.cosh(self.u)).detach()
        s.requires_grad_(True)
        coefficient = radial_coefficient(kernel.b, s)
        integrated = 2.0 * (coefficient * self.du).sum(1)
        return integrated * self.rho ** 2

    def _interpolated_operator(self, log_k2):
        if len(self.log_k2) == 1:
            if not bool(torch.isclose(log_k2, self.log_k2[0], rtol=1e-10,
                                      atol=1e-12)):
                raise ValueError("single-k2 Cu operator evaluated at a different scale")
            return self.operator[0]
        lower = torch.clamp(torch.searchsorted(self.log_k2, log_k2) - 1,
                            0, len(self.log_k2) - 2)
        start = torch.clamp(lower - 1, 0, len(self.log_k2) - 4)
        nodes = self.log_k2[start:start + 4]
        weights = []
        for j in range(4):
            weight = torch.ones((), dtype=F64, device=DEVICE)
            for m in range(4):
                if m != j:
                    weight = weight * ((log_k2 - nodes[m])
                                       / (nodes[j] - nodes[m]))
            weights.append(weight)
        return sum(weights[j] * self.operator[start + j] for j in range(4))

    def field(self, kernel):
        operator = self._interpolated_operator(kernel.log_k2)
        response = self.line_response(kernel)
        return torch.einsum("cor,r->oc", operator, response)

    def cost(self, kernel):
        difference = self.field(kernel) - self.reference
        return (difference * difference).sum() / self.norm2

    def z2(self, kernel):
        return (self.cost(kernel) - self.cost_ref) / self.cost_ref


class ExteriorMoleculeTables(MoleculeTables):
    """Molecular tables using the canonical exterior-curl coefficient."""

    def _coeff_values(self, kernel, s):
        s = s.requires_grad_(True)
        return radial_coefficient(kernel.b, s).detach()

    def coeff_path_grad(self, kernel, wdot_det, w_probe):
        for lo in range(0, self.R.shape[1], CHUNK):
            hi = min(lo + CHUNK, self.R.shape[1])
            s = self.R[:, lo:hi].requires_grad_(True)
            coeff = radial_coefficient(kernel.b, s)
            sigma_chunk = -1e6 / 3.0 * (coeff * wdot_det[:, lo:hi]).sum(-1)
            (sigma_chunk * w_probe).sum().backward()


class ProfileKernelForward(KernelForward):
    """Canonical exterior-curl NMR plus a two-sided full-kernel Cu channel."""

    table_type = ExteriorMoleculeTables
    forward_contract = "exterior-curl NMR; two-sided absolute Cu wire_z2"

    def __init__(self, kernel=None, operator_path=OPERATOR):
        super().__init__(kernel)
        self.cu_wire = CuWireProfile(operator_path)

    def wire_z2(self):
        return self.cu_wire.z2(self.kernel)

    def wire_penalty(self):
        return self.wire_z2().abs()


def validate(path=OPERATOR):
    from kernel_smooth import KernelSmooth
    from train_kernel_smooth import ANCHORS

    profile = CuWireProfile(path)
    wire = CuWireProfile(path, n_quad=384)

    class TailKernel:
        def __init__(self, k1, k2_pm):
            self.k1 = k1
            self.log_k2 = torch.tensor(np.log(k2_pm), dtype=F64, device=DEVICE)

        def b(self, s):
            return self.k1 / s

    k2_pm = float(profile.k2_pm[7].detach())
    tail = TailKernel(1e-12, k2_pm)
    actual = profile.field(tail)
    expected = torch.as_tensor(profile.unit_tail_fields[7] * 1e-12,
                               dtype=F64, device=DEVICE)
    tail_error = float((torch.max(torch.abs(actual - expected))
                        / torch.max(torch.abs(expected))).detach())
    print(f"unit-tail max relative error {tail_error:.6g}")

    kernel = KernelSmooth(anchor=ANCHORS["joint"])
    with torch.no_grad():
        kernel.coeff.copy_(torch.linspace(-0.2, 0.3, kernel.n_basis,
                                         dtype=F64, device=DEVICE))
    coarse = profile.cost(kernel)
    fine = wire.cost(kernel)
    quadrature_error = float((abs(coarse - fine) / fine).detach())
    print(f"profile quadrature cost difference {quadrature_error:.6g}")
    objective = profile.z2(kernel)
    gradients = torch.autograd.grad(objective, kernel.coeff,
                                    create_graph=True)[0]
    step = 1e-5
    finite = []
    for index in range(kernel.n_basis):
        original = float(kernel.coeff[index].detach())
        with torch.no_grad():
            kernel.coeff[index] = original + step
        plus = float(profile.z2(kernel).detach())
        with torch.no_grad():
            kernel.coeff[index] = original - step
        minus = float(profile.z2(kernel).detach())
        with torch.no_grad():
            kernel.coeff[index] = original
        finite.append((plus - minus) / (2 * step))
    finite = torch.as_tensor(finite, dtype=F64, device=DEVICE)
    relative = torch.max(torch.abs(gradients - finite)
                         / torch.clamp(torch.abs(finite), min=1e-12))
    print(f"coefficient FD max relative error {float(relative):.6g}")
    if tail_error > 1e-7:
        raise AssertionError(f"unit-tail operator mismatch: {tail_error}")
    if quadrature_error > 2e-5:
        raise AssertionError(f"line quadrature mismatch: {quadrature_error}")
    if relative > 2e-4:
        raise AssertionError(f"wire-profile gradient mismatch: {relative}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--prepare", action="store_true")
    parser.add_argument("--validate", action="store_true")
    parser.add_argument("--operator", type=Path, default=OPERATOR)
    parser.add_argument("--radius", type=int, default=200)
    parser.add_argument("--nk", type=int, default=1024)
    parser.add_argument("--points", type=int, default=200)
    parser.add_argument("--k2-nodes", type=int, default=193)
    args = parser.parse_args()
    if args.k2_nodes < 4:
        parser.error("--k2-nodes must be at least 4 for cubic interpolation")
    if args.prepare:
        build_operator(path=args.operator, radius=args.radius,
                       nk=args.nk, points=args.points,
                       k2_nodes=args.k2_nodes)
    if args.validate:
        validate(path=args.operator)
    if not args.prepare and not args.validate:
        parser.error("choose --prepare and/or --validate")


if __name__ == "__main__":
    main()
