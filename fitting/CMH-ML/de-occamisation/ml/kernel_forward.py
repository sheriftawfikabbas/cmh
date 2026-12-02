"""Multiplier-aware differentiable CMH-ML forward — level 2 (KernelNet).

Re-implements the NMR channel of screened_atom_nmr / nmr_k1k2_lam_slice in
torch (GPU) so the observable flows through the KernelNet kernel
b(s) = b0(s; k1, k2, lam) * multiplier(s) of analysis/ml/kernel_net.py:

    sigma_p = -1e6/3 * sum_j (1 + b(r_pj)) * (-b'(r_pj)) * (w_j . dir_pj)

with w_j the screening-interpolated E2/axial-current weights (log-partner
lerp at target c/k2, c = 3 frozen at the production value) and dir the
probe geometry.

Gradient architecture (single-graph autograd is impossible: the nested
create_graph=True derivative graph over 5-12 M receiver points exceeds
32 GB VRAM). The two parameter paths of sigma factorise exactly —
coeff(r; kernel params) and w(k2) — so each is handled with compact graphs:
  1. value pass : sigma per probe + coeff as values (per-chunk graphs
     freed immediately by autograd.grad);
  2. mixed loss : NMR z-scores on fresh sigma leaves, chi/wire on
     live anchor params; total.backward() yields those params' grads AND
     the upstream probe weights w_p = dL/d sigma_p;
  3a. coeff path: chunked nested autograd with wdot DETACHED —
     (sigma_chunk . w).backward() accumulates kernel-param grads, every
     chunk graph freed at once;
  3b. weight path: exact VJP dL/dw = -1e6/3 sum_p w_p coeff dir, then
     weighted.backward(G) pushes it through the small screening-lerp
     graph into log_k2.
Gradients w.r.t. all kernel parameters (log_k1, log_k2, lam, MLP) are the
exact gradients of the same loss — no surrogate anywhere.

Validation gate: at multiplier == 1 (zero-init head) the port reproduces
the saved k1k2_lam*_fast_p1_l3_s0k38.json slices; see
validate_kernel_forward.py.

The chi/wire channels see only the kernel's far tail (exactly the
anchor b0 tail ~ k1/s, multiplier hard-clamped to 1 outside
s in [0.5 pm, 10 nm]) and the screening root c/k2, so they are evaluated on
the anchor parameters through torch_forward.TorchForward — chi via the
exact identity dChi(k1,k2) = (k1/k2) * dChi_diag(k2). The interior MLP
deformation cannot move them: the thermodynamic moment fixes tail amplitude
k1 and the receiver screening c/k2 only. Level-2 therefore tests whether an
interior kernel deformation can close the NMR channels while macro + chi
stay pinned.
"""
import sys
from pathlib import Path

import numpy as np
import torch

HOME = Path(__file__).resolve().parents[1]
GIMIC = Path(__file__).resolve().parents[2] / "cmh2_v1_divergence-free" / "gimic_kappa"
sys.path.insert(0, str(HOME))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from cmh_ml_learn import EXP_CHI, SIG_SYS, TARGETS  # noqa: E402
from kernel_net import F64, KernelNet  # noqa: E402
from torch_forward import DEVICE, TorchForward  # noqa: E402

NMR_TABLES = GIMIC / "results" / "nmr_reference_v1"
C_FROZEN = 3.0
# receivers per chunk; bounds the transient nested-autograd high-water mark
CHUNK = 100_000


class MoleculeTables:
    """One molecule's screened E2/axial tables on DEVICE + probe geometry.

    Keeps ~0.6-1.3 GB of float64 tables resident per molecule; radius and
    direction matrices are probe x receiver (benzene 12 x 449 990,
    tms 17 x 684 201).
    """

    def __init__(self, npz_path):
        with np.load(npz_path) as saved:
            arrays = {n: saved[n].copy() for n in saved.files}

        def t(a):
            return torch.as_tensor(a, dtype=F64, device=DEVICE)

        self.partner = t(arrays["partner"])
        self.axial = t(arrays["axial_potential"])
        self.phi = t(arrays["signed_potential"])
        self.scr = t(arrays["screening_bohr"])
        self.counts = t(arrays["counts"])
        self.current = t(arrays["axial_current"])
        points = t(arrays["points_m"])
        nuclei = t(arrays["nuclei_m"])
        delta = nuclei[:, None, :] - points[None, :, :]
        self.R = delta.norm(dim=-1)
        self.direction = torch.where(
            self.R[..., None] > 0, delta / self.R.clamp(min=1e-300)[..., None],
            torch.zeros_like(delta))
        charges = arrays["charges"]
        self.mask_H = torch.as_tensor(charges == 1, device=DEVICE)
        self.mask_C = torch.as_tensor(charges == 6, device=DEVICE)

    def screening_weights(self, target):
        """weighted_j = 1e-7*(counts*a + current*phi), log-partner lerp.

        Torch port of screened_atom_nmr.interpolate_screening +
        interpolate_potentials at soft_bohr = 0 (the k1k2-slice convention).
        target = c / k2_m (scalar tensor).
        """
        partner, scr = self.partner, self.scr
        n = partner.shape[1]
        upper = (partner > target).sum(dim=0).clamp(max=partner.shape[0] - 1)
        lower = (upper - 1).clamp(min=0)
        ids = torch.arange(n, device=DEVICE)
        tiny = torch.finfo(F64).tiny
        log_lo = torch.log(partner[lower, ids].clamp(min=tiny))
        log_hi = torch.log(partner[upper, ids].clamp(min=tiny))
        active = partner[0] > target
        # divide by a zero-safe denominator: torch.where evaluates both
        # branches and would backprop 0/0 = NaN from masked positions
        den = log_lo - log_hi
        ratio = (log_lo - torch.log(target)) / torch.where(
            den != 0, den, torch.ones_like(den))
        f = torch.where(active & (den > 0), ratio.clamp(0.0, 1.0),
                        torch.zeros_like(ratio))
        lower = torch.where(active, lower, torch.zeros_like(lower))
        upper = torch.where(active, upper, torch.zeros_like(upper))
        f = torch.where(active, f, torch.zeros_like(f))
        a = (1 - f)[:, None] * self.axial[lower, ids] + f[:, None] * self.axial[upper, ids]
        phi = (1 - f) * self.phi[lower, ids] + f * self.phi[upper, ids]
        return 1e-7 * (self.counts[:, None] * a + self.current * phi[:, None])

    def _coeff_values(self, kernel, s):
        """(1+b)(-b') values at s; the transient graph is freed by grad()."""
        s = s.requires_grad_(True)
        b = kernel.b(s)
        (bp,) = torch.autograd.grad(b.sum(), s)  # frees the b-graph
        return (1.0 + b.detach()) * (-bp.detach())

    def sigma_coeff_values(self, kernel, wdot_det):
        """sigma per probe and coeff, both detached (chunked, graph-free)."""
        sigma = torch.zeros(self.R.shape[0], dtype=F64, device=DEVICE)
        coeff = torch.empty_like(self.R)
        for lo in range(0, self.R.shape[1], CHUNK):
            hi = min(lo + CHUNK, self.R.shape[1])
            c = self._coeff_values(kernel, self.R[:, lo:hi])
            coeff[:, lo:hi] = c
            sigma = sigma + (c * wdot_det[:, lo:hi]).sum(-1)
        return -1e6 / 3.0 * sigma, coeff

    def coeff_path_grad(self, kernel, wdot_det, w_probe):
        """d(kernel params) += d sum_p w_p sigma_p, wdot held as values."""
        for lo in range(0, self.R.shape[1], CHUNK):
            hi = min(lo + CHUNK, self.R.shape[1])
            s = self.R[:, lo:hi].requires_grad_(True)
            b = kernel.b(s)
            (bp,) = torch.autograd.grad(b.sum(), s, create_graph=True)
            coeff = (1.0 + b) * (-bp)
            sigma_chunk = -1e6 / 3.0 * (coeff * wdot_det[:, lo:hi]).sum(-1)
            (sigma_chunk * w_probe).sum().backward()  # frees the chunk graph

    def weight_path_upstream(self, coeff_val, w_probe):
        """Exact VJP of the probe-weighted sigma w.r.t. weighted (N, 3)."""
        wc = w_probe[:, None] * coeff_val
        return -1e6 / 3.0 * (wc[..., None] * self.direction).sum(0)


class KernelForward:
    """Joint z-scores and gradients with the KernelNet kernel.

    Channels (replacement theory only, c = 3 frozen):
      NMR   : exact chunked port above (multiplier-active);
      chi   : (k1/k2)*dChi_diag(k2), multiplier-immune by construction;
      wire  : anchor (k1, k2) tables — tail amplitude + c/k2 screening root.
    The Weibel plasma is not a channel (unfitted order-of-magnitude check).
    """

    table_type = MoleculeTables

    def __init__(self, kernel=None):
        self.kernel = kernel if kernel is not None else KernelNet()
        self.benzene = self.table_type(
            NMR_TABLES / "benzene_pcm_screened_table_p1_l3_s0k38.npz")
        self.tms = self.table_type(
            NMR_TABLES / "tms_pcm_screened_table_p1_l3_s0k38.npz")
        self.tfwd = TorchForward()

    @staticmethod
    def _means_of(sigma, mol):
        return sigma[mol.mask_H].mean(), sigma[mol.mask_C].mean()

    def _molecule_eval(self, mol):
        """(live weighted, sigma, aux) for one molecule.

        Builds its own k2_m -> target chain: the two molecules' lerps are
        backwardsed separately (phase 3b), so shared chain nodes would be
        freed by the first call and break the second.
        """
        k2_m = torch.exp(self.kernel.log_k2) * 1e-12
        target = C_FROZEN / k2_m
        weighted = mol.screening_weights(target)
        wdot = (weighted.detach()[None] * mol.direction).sum(-1)
        sigma, coeff = mol.sigma_coeff_values(self.kernel, wdot)
        aux = (mol, weighted, wdot, coeff)
        return weighted, sigma, aux

    def nmr_shifts(self):
        """Detached (dH, dC) values — validation and reporting path."""
        k2_m = (torch.exp(self.kernel.log_k2) * 1e-12).detach()
        target = C_FROZEN / k2_m
        means = {}
        for mol, name in ((self.benzene, "b"), (self.tms, "t")):
            wdot = (mol.screening_weights(target).detach()[None]
                    * mol.direction).sum(-1)
            sigma, _ = mol.sigma_coeff_values(self.kernel, wdot)
            means[name + "H"], means[name + "C"] = self._means_of(sigma, mol)
        dH = (means["tH"] - means["bH"]) / (1.0 - means["tH"] * 1e-6)
        dC = (means["tC"] - means["bC"]) / (1.0 - means["tC"] * 1e-6)
        return dH, dC

    def wire_z2(self):
        k = self.kernel
        return self.tfwd.wire_z2(k.log_k2, k.log_k1)

    def wire_penalty(self):
        return self.wire_z2().clamp(min=0.0)

    def loss_terms(self, channels, sig=None):
        """(total, z, holdout, aux). Call total.backward(), then
        self.accumulate_nmr_grads(aux), then the optimiser step."""
        sig = SIG_SYS if sig is None else sig
        k = self.kernel
        aux, leaves, weighted = {}, {}, {}
        for mol, name in ((self.benzene, "b"), (self.tms, "t")):
            weighted[name], sigma, aux[name] = self._molecule_eval(mol)
            leaves[name] = sigma.requires_grad_(True)
        bH, bC = self._means_of(leaves["b"], self.benzene)
        tH, tC = self._means_of(leaves["t"], self.tms)
        dH = (tH - bH) / (1.0 - tH * 1e-6)
        dC = (tC - bC) / (1.0 - tC * 1e-6)
        z = {"d1H": (dH - TARGETS["1H"]) / sig["1H"],
             "d13C": (dC - TARGETS["13C"]) / sig["13C"]}
        cb = self.tfwd.chi_pred("benzene", k.log_k2, k.log_k1)
        z["dChi_benzene"] = (cb - EXP_CHI["benzene"][0]) / EXP_CHI["benzene"][1]
        wire_penalty = self.wire_penalty()
        z["wire"] = torch.sqrt(wire_penalty)
        cf = self.tfwd.chi_pred("c6f6", k.log_k2, k.log_k1)
        hold = (cf - EXP_CHI["c6f6"][0]) / EXP_CHI["c6f6"][1]
        total = 0.0
        for ch in channels:
            total = total + (wire_penalty if ch == "wire" else
                             (z[ch] if ch in z else hold) ** 2)
        return total, z, hold, (leaves, weighted, aux)

    def accumulate_nmr_grads(self, packed):
        """Phase 3: exact kernel gradients of the NMR loss. Call AFTER
        total.backward() and BEFORE opt.step()."""
        leaves, weighted, aux = packed
        for name, (mol, wlive, wdot, coeff_val) in aux.items():
            w_probe = leaves[name].grad
            if w_probe is None:
                continue
            mol.coeff_path_grad(self.kernel, wdot, w_probe)
            upstream = mol.weight_path_upstream(coeff_val, w_probe)
            if wlive.requires_grad:
                wlive.backward(gradient=upstream)  # frees the lerp graph
