"""Torch-native CMH-ML forward: exact multilinear interpolation of the saved
response tables, differentiable w.r.t. (lam, k2, k1).

Channels (replacement theory only, no Biot-Savart anywhere):
  NMR:     trilinear interp of log d_iso over (lam, log k2, log k1) stacks
           built by cmh_ml_learn.load_nmr_slices (identical numbers to the
           v1/v2 learner forwards).
  chi:     log-log linear interp of dChi_diag(k2); chi = (k1/k2)*dChi_diag.
  wire:    log-log linear interp of (aa, ab, bb) over log k2; cost quadratic
           in k1 (metres!); z_wire^2 = cost/cost_ref - 1.
  plasma:  not a channel (unfitted order-of-magnitude check, eq:W).

All interpolants return exact gradients (trilinear is C1 a.e.) — this is the
surrogate-free differentiable forward for CMH-ML gradient training. The ML
theory content lives in KernelNet (kernel_net.py), not in an emulator.
"""
import json
import sys
from pathlib import Path

import numpy as np
import torch

HOME = Path(__file__).resolve().parents[1]
GIMIC = Path(__file__).resolve().parents[2] / "cmh2_v1_divergence-free" / "gimic_kappa"
NMR = GIMIC / "results" / "nmr_reference_v1"
CHI = GIMIC / "results" / "neutral_v1"
CMHML = HOME / "results" / "cmh_ml_v1"
# optional override (all-electron study): alternate wire_k1k2_grid.json; default unchanged
import os as _os
WIRE_GRID = Path(_os.environ["CMH_WIRE_GRID"]) if _os.environ.get("CMH_WIRE_GRID") else CMHML / "wire_k1k2_grid.json"
sys.path.insert(0, str(HOME))
from cmh_ml_learn import (EXP_CHI,  # noqa: E402
                          SIG_SYS, TARGETS, load_chi_diag, load_nmr_slices)

DEVICE = "cuda" if torch.cuda.is_available() else "cpu"


def _t(a, dtype=torch.float64):
    return torch.as_tensor(np.asarray(a), dtype=dtype, device=DEVICE)


def grid_interp3(stack, axis0, axis1, axis2, q0, q1, q2):
    """Trilinear interpolation of stack[i,j,k] at fractional query points.

    axis*: 1-D ascending tensors; q*: scalar/1-element tensors (any dtype).
    Extrapolation clamps to the nearest slab (same convention as the
    RegularGridInterpolator fills used in the v1 learner's fit domain).
    """
    def idx_frac(axis, q):
        j = torch.clamp(torch.searchsorted(axis, q) - 1, 0, len(axis) - 2)
        f = (q - axis[j]) / (axis[j + 1] - axis[j])
        return j, torch.clamp(f, 0.0, 1.0)

    i0, fi = idx_frac(axis0, q0)
    j0, fj = idx_frac(axis1, q1)
    k0, fk = idx_frac(axis2, q2)
    c = stack
    corners = [c[i0 + a, j0 + b, k0 + d]
               for a in (0, 1) for b in (0, 1) for d in (0, 1)]
    w = [(1 - fi) if a == 0 else fi for a in (0, 1)]
    v = [(1 - fj) if b == 0 else fj for b in (0, 1)]
    u = [(1 - fk) if d == 0 else fk for d in (0, 1)]
    out = 0
    n = 0
    for a in (0, 1):
        for b in (0, 1):
            for d in (0, 1):
                out = out + w[a] * v[b] * u[d] * corners[n]
                n += 1
    return out


def interp1d_loglog(xs, ys, q):
    """Linear interp of ys (usually log of a positive quantity) over xs."""
    j = torch.clamp(torch.searchsorted(xs, q) - 1, 0, len(xs) - 2)
    f = torch.clamp((q - xs[j]) / (xs[j + 1] - xs[j]), 0.0, 1.0)
    return (1 - f) * ys[j] + f * ys[j + 1]


class TorchForward:
    def __init__(self):
        slices = load_nmr_slices()
        lams = sorted(slices)
        k2_ref = lams[0]
        k2c = slices[k2_ref][0]
        k1c = np.exp(np.linspace(np.log(0.2), np.log(400.0), 41))
        stackH, stackC = [], []
        from scipy.interpolate import RegularGridInterpolator
        for lam in lams:
            k2g, k1g, dH, dC = slices[lam]
            fill = dict(bounds_error=False, fill_value=None)
            fH = RegularGridInterpolator((k2g, k1g), np.log(np.maximum(dH, 1e-30)), **fill)
            fC = RegularGridInterpolator((k2g, k1g), np.log(np.maximum(dC, 1e-30)), **fill)
            pts = np.array([(a, b) for a in k2c for b in k1c])
            stackH.append(fH(pts).reshape(len(k2c), len(k1c)))
            stackC.append(fC(pts).reshape(len(k2c), len(k1c)))
        self.lams = _t(lams)
        self.log_k2 = _t(np.log(k2c))
        self.log_k1 = _t(np.log(k1c))
        self.sH = _t(np.array(stackH))
        self.sC = _t(np.array(stackC))
        chi = load_chi_diag()
        self.chi = {m: (_t(np.log(ks)), _t(np.log(-vs))) for m, (ks, vs) in chi.items()}
        w = json.loads(WIRE_GRID.read_text())
        rows = w["rows"]
        self.w_lk2 = _t(np.log([r["k2_pm"] for r in rows]))
        self.w_aa = _t(np.log([r["aa"] for r in rows]))
        self.w_ab = _t(np.log([r["ab"] for r in rows]))
        self.w_bb = _t(np.log([r["bb"] for r in rows]))
        from cmh_ml_learn import WireChannel
        wc = WireChannel(WIRE_GRID)
        self.w_cost_ref = wc.cost_ref
        if _os.environ.get("CMH_WIRE_COST_REF"):  # optional override (all-electron sensitivity run)
            self.w_cost_ref = float(_os.environ["CMH_WIRE_COST_REF"])

    def nmr(self, lam, log_k2, log_k1):
        dH = torch.exp(grid_interp3(self.sH, self.lams, self.log_k2, self.log_k1,
                                    lam, log_k2, log_k1))
        dC = torch.exp(grid_interp3(self.sC, self.lams, self.log_k2, self.log_k1,
                                    lam, log_k2, log_k1))
        return dH, dC

    def chi_pred(self, mol, log_k2, log_k1):
        xs, ys = self.chi[mol]
        dxi = -torch.exp(interp1d_loglog(xs, ys, log_k2))
        return torch.exp(log_k1 - log_k2) * dxi

    def wire_z2(self, log_k2, log_k1):
        aa = torch.exp(interp1d_loglog(self.w_lk2, self.w_aa, log_k2))
        ab = torch.exp(interp1d_loglog(self.w_lk2, self.w_ab, log_k2))
        bb = torch.exp(interp1d_loglog(self.w_lk2, self.w_bb, log_k2))
        k1_m = torch.exp(log_k1) * 1e-12
        cost = (k1_m ** 2 * aa - 2.0 * k1_m * ab + bb) / bb
        return (cost - self.w_cost_ref) / self.w_cost_ref

    def z_all(self, lam, log_k2, log_k1, sig_nmr=None):
        sig = SIG_SYS if sig_nmr is None else sig_nmr
        dH, dC = self.nmr(lam, log_k2, log_k1)
        z = {}
        z["d1H"] = (dH - TARGETS["1H"]) / sig_nmr["1H"]
        z["d13C"] = (dC - TARGETS["13C"]) / sig_nmr["13C"]
        cb = self.chi_pred("benzene", log_k2, log_k1)
        cf = self.chi_pred("c6f6", log_k2, log_k1)
        z["dChi_benzene"] = (cb - EXP_CHI["benzene"][0]) / EXP_CHI["benzene"][1]
        z["wire"] = torch.sqrt(torch.clamp(self.wire_z2(log_k2, log_k1), min=0.0))
        return z, (cf - EXP_CHI["c6f6"][0]) / EXP_CHI["c6f6"][1]


import glob
import re


class TorchForwardC(TorchForward):
    """Level-2a forward: receiver-threshold constant c unfrozen.

    NMR: per-c-family 3-D trilinear stacks (planes from k1k2_lam*_c*_fast +
    the c=3 family of TorchForward) then linear interpolation across c
    (families: c in {2,3,4,5,6}). chi: bilinear over (log k2, c) from
    chi_k2c_grid_*.json. Wire: exact rescale — the channel sees only the
    screening root c/k2, i.e. cost( k1, k2, c ) = cost_c3( k1, 3*k2/c ).
    """

    def __init__(self):
        super().__init__()
        # c=3 family from the parent's plane assembly (its self.lams/sH/sC)
        self.families = {3.0: (self.lams, self.sH, self.sC)}
        by_c = {}



        for path in sorted(
                glob.glob(str(NMR / "k1k2_lam*_c*_fast_p1_l3_s0k38.json"))):
            m = re.search(r"k1k2_lam([\d.]+)_c([\d.]+)_fast", path)
            if not m:
                continue
            lam, c = float(m.group(1)), float(m.group(2))
            by_c.setdefault(c, {})[lam] = json.loads(Path(path).read_text())
        from scipy.interpolate import RegularGridInterpolator
        for c, planes in by_c.items():
            lams = sorted(planes)
            stackH, stackC = [], []
            for lam in lams:
                d = planes[lam]
                key = f"{lam:g}"
                if key not in d["grids"]:
                    key = str(lam)
                per = d["grids"][key]
                k2g = np.array(d["k2_grid_pm"]); k1g = np.array(d["k1_grid_pm"])
                dH = np.array([r["delta_ppm"] for r in per["1H"]])
                dC = np.array([r["delta_ppm"] for r in per["13C"]])
                fill = dict(bounds_error=False, fill_value=None)
                k2c = np.exp(self.log_k2.cpu().numpy())
                k1c = np.exp(self.log_k1.cpu().numpy())
                fH = RegularGridInterpolator((k2g, k1g),
                                             np.log(np.maximum(dH, 1e-30)), **fill)
                fC = RegularGridInterpolator((k2g, k1g),
                                             np.log(np.maximum(dC, 1e-30)), **fill)
                pts = np.array([(a, b) for a in k2c for b in k1c])
                stackH.append(fH(pts).reshape(len(k2c), len(k1c)))
                stackC.append(fC(pts).reshape(len(k2c), len(k1c)))
            self.families[c] = (_t(lams), _t(np.array(stackH)),
                                _t(np.array(stackC)))
        self.cs = _t(sorted(self.families))
        self.chi_c = {}
        for mol in ("benzene", "c6f6"):
            g = json.loads((CMHML / "ml" / f"chi_k2c_grid_{mol}.json").read_text())
            rows = g["rows"]
            cs_g = sorted({r["c"] for r in rows})
            k2_g = sorted({r["k2_pm"] for r in rows})
            table = np.zeros((len(k2_g), len(cs_g)))
            for r in rows:
                i, j = k2_g.index(r["k2_pm"]), cs_g.index(r["c"])
                table[i, j] = np.log(-r["dxi_effective_JT2"])
            self.chi_c[mol] = (_t(np.log(k2_g)), _t(cs_g), _t(table))

    def nmr_c(self, lam, log_c, log_k2, log_k1):
        outs = []
        jc = torch.clamp(torch.searchsorted(self.cs, log_c.exp()) - 1,
                         0, len(self.cs) - 2)
        fc = torch.clamp((log_c.exp() - self.cs[jc])
                         / (self.cs[jc + 1] - self.cs[jc]), 0.0, 1.0)
        for idx in range(len(self.cs)):
            c_val = float(self.cs[idx])
            lams_f, sH, sC = self.families[c_val]
            lam_q = torch.clamp(lam, float(lams_f[0]), float(lams_f[-1]))
            dH = torch.exp(grid_interp3(sH, lams_f, self.log_k2, self.log_k1,
                                        lam_q, log_k2, log_k1))
            dC = torch.exp(grid_interp3(sC, lams_f, self.log_k2, self.log_k1,
                                        lam_q, log_k2, log_k1))
            w = torch.where(torch.tensor(idx, device=log_c.device) == jc, 1 - fc,
                            torch.where(torch.tensor(idx, device=log_c.device) == jc + 1,
                                        fc, torch.zeros_like(fc)))
            outs.append((w * dH, w * dC))
        dH = sum(o[0] for o in outs)
        dC = sum(o[1] for o in outs)
        return dH, dC

    def chi_pred_c(self, mol, log_c, log_k2, log_k1):
        xs, cax, table = self.chi_c[mol]
        j = torch.clamp(torch.searchsorted(cax, log_c.exp()) - 1, 0, len(cax) - 2)
        fc = torch.clamp((log_c.exp() - cax[j]) / (cax[j + 1] - cax[j]), 0.0, 1.0)
        logd = []
        for n in (0, 1):
            logd.append(interp1d_loglog(xs, table[:, j + n], log_k2))
        dxi = -torch.exp((1 - fc) * logd[0] + fc * logd[1])
        return torch.exp(log_k1 - log_k2) * dxi

    def wire_z2_c(self, c_val, log_k2, log_k1):
        # exact rescale: screening root c/k2 == 3/(3*k2/c)
        return self.wire_z2(log_k2 + torch.log(3.0 / c_val), log_k1)

    def z_all_c(self, lam, log_k2, log_k1, log_c, sig_nmr):
        dH, dC = self.nmr_c(lam, log_c, log_k2, log_k1)
        z = {}
        z["d1H"] = (dH - TARGETS["1H"]) / sig_nmr["1H"]
        z["d13C"] = (dC - TARGETS["13C"]) / sig_nmr["13C"]
        cb = self.chi_pred_c("benzene", log_c, log_k2, log_k1)
        cf = self.chi_pred_c("c6f6", log_c, log_k2, log_k1)
        z["dChi_benzene"] = (cb - EXP_CHI["benzene"][0]) / EXP_CHI["benzene"][1]
        c_val = torch.exp(log_c)
        z["wire"] = torch.sqrt(torch.clamp(self.wire_z2_c(c_val, log_k2, log_k1),
                                           min=0.0))
        return z, (cf - EXP_CHI["c6f6"][0]) / EXP_CHI["c6f6"][1]

