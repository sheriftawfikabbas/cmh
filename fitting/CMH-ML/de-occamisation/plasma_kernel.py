"""Weibel-plasma field evaluated with the actual kernel of L0--L4.

Homogeneous transverse mode of wave number q = k* in a neutral medium with N = 2 n_e
source particles per volume:  B_CMH / B_BS = N * K_T(q) * [1 - arctan(t)/t],  t = q/k,
where K_T(q) is the transverse Fourier transform of the full tensor kernel
K(s) = b(s) I + (s b'(s)/2)(I - s^ s^) and k solves the k rule, k^2 = 4 pi N kappa_k / 3
(kappa_k = the single kappa of L0, or kappa_2 of L1--L3).
K_T is integrated numerically from the saved kernel; beyond S1 (past the 10 nm edge of
the L2/L3 multiplier) the L1 form is expanded analytically.
"""
import importlib
import json
import sys
from pathlib import Path

import numpy as np
import torch
from scipy.special import sici, spherical_jn
from scipy.integrate import quad

HOME = Path(__file__).resolve().parent
sys.path.insert(0, str(HOME / "ml"))
sys.path.insert(0, str(HOME.parent.parent / "CMH" / "cmh_v2_divergence-free" / "dynamics"))
from kernel_net import DEVICE, F64, KernelNet  # noqa: E402

ML = HOME / "results" / "cmh_ml_v1" / "ml"
REDUCED = HOME / "results" / "cmh_ml_v1" / "reduced_l2"
L4_RESULTS = HOME / "results" / "cmh_ml_v1" / "distilled_l4"
L4_PROFILE_RESULTS = HOME / "results" / "cmh_ml_v1" / "profile_l4"
L4_CURL_RESULTS = HOME / "results" / "cmh_ml_v1" / "profile_curl_l4"
RUNS = {"L2": "targets_joint", "L1": "targets_joint_L1"}
KAPPA_WIRE_PM = 1.436
S1 = 1.0e-7                                   # m; tail expanded analytically beyond this


_trap = getattr(np, 'trapezoid', None) or np.trapz


def load_net(key):
    d = json.loads((ML / f"kernel_net_{RUNS[key]}.json").read_text())["best"]["diag"]
    kn = KernelNet(anchor=(np.log(d["k1_pm"]), np.log(d["k2_pm"]), d["lam"]), width=48, depth=2)
    sd = torch.load(ML / f"kernel_net_{RUNS[key]}.pt", map_location=DEVICE)
    kn.load_state_dict({k: v.to(dtype=F64, device=DEVICE) for k, v in sd.items()})
    return kn, d["k1_pm"], d["k2_pm"], d["lam"]


def load_l3():
    """Load the selected six-basis, target-only L3 fit."""
    from kernel_basis import KernelBasis
    tag = "kernel_basis6_targets_joint_seed3"
    d = json.loads((REDUCED / f"{tag}.json").read_text())["best"]["diag"]
    kn = KernelBasis(anchor=(np.log(d["k1_pm"]), np.log(d["k2_pm"]), d["lam"]), n_basis=6)
    sd = torch.load(REDUCED / f"{tag}.pt", map_location=DEVICE)
    kn.load_state_dict({k: v.to(dtype=F64, device=DEVICE) for k, v in sd.items()})
    return kn, d["k1_pm"], d["k2_pm"], d["lam"]


def load_l4():
    """Load the selected radial L4, preferring its canonical-curl fit."""
    if (L4_CURL_RESULTS / "l4_selected.json").exists():
        results = L4_CURL_RESULTS
    elif (L4_PROFILE_RESULTS / "l4_selected.json").exists():
        results = L4_PROFILE_RESULTS
    else:
        results = L4_RESULTS
    selection = json.loads((results / "l4_selected.json").read_text())
    if selection["status"] != "selected without GNR in objective or numerical selection":
        raise RuntimeError("redesigned L4 selection record is not locked")
    sd = torch.load(results / "l4_selected.pt", map_location=DEVICE,
                    weights_only=True)
    if "kernel_reconstruction" in selection:
        recipe = selection["kernel_reconstruction"]
        module = importlib.import_module(recipe["module"])
        cls = getattr(module, recipe["class_name"])
        kn = cls(**recipe["constructor_kwargs"])
        kn.load_state_dict({k: v.to(dtype=F64, device=DEVICE)
                            for k, v in sd.items()})
        return (kn, float(kn.log_k1.detach().exp()),
                float(kn.log_k2.detach().exp()), float(kn.lam.detach()))
    from kernel_smooth import KernelSmooth
    tag = selection["selected"]["tag"]
    d = json.loads((results / f"{tag}.json").read_text())["best"]["diag"]
    kn = KernelSmooth(anchor=(np.log(d["k1_pm"]), np.log(d["k2_pm"]), d["lam"]),
                      n_basis=int(selection.get("n_basis", 6)))
    kn.load_state_dict({k: v.to(dtype=F64, device=DEVICE) for k, v in sd.items()})
    return kn, d["k1_pm"], d["k2_pm"], d["lam"]


def b_and_slope(b_fn, s):
    """b(s) and s b'(s) on a numpy grid s (m), via autograd."""
    st = torch.tensor(s, dtype=F64, device=DEVICE, requires_grad=True)
    bv = b_fn(st)
    db = torch.autograd.grad(bv.sum(), st)[0]
    return bv.detach().cpu().numpy(), (st * db).detach().cpu().numpy()


def transverse_FT(b_fn, k1_m, k2_m, lam, q):
    """K_T(q) = Oseen(k1) + numerical correction. Returns (K_T, K_T*q^2/(4 pi k1))."""
    osn = 4 * np.pi * k1_m / q**2
    n = 60000
    lns = np.linspace(np.log(1e-15), np.log(S1), n)
    s = np.exp(lns)
    b, sb1 = b_and_slope(b_fn, s)
    f, g = b + sb1 / 2, -sb1 / 2
    f0, g0 = k1_m / (2 * s), k1_m / (2 * s)                   # Oseen reference
    x = q * s
    j0, j2 = spherical_jn(0, x), spherical_jn(2, x)
    integrand = s**2 * ((f - f0) * j0 + (g - g0) * (j0 + j2) / 3) * s   # ds = s dln s
    inner = 4 * np.pi * _trap(integrand, lns)
    # beyond S1 the correction is (c/s^2) s^s^ with c = k1 k2 (lam - 2)
    c = k1_m * k2_m * (lam - 2.0)
    x1 = q * S1
    jt = quad(lambda y: 3 * spherical_jn(1, y) / y, x1, 2000, limit=2000)[0]
    outer = 4 * np.pi * c / (3 * q) * jt
    kt = osn + inner + outer
    return kt, kt * q**2 / (4 * np.pi * k1_m)


def ratio(kt, kappa_k_m, n_total, q):
    k = np.sqrt(4 * np.pi * kappa_k_m * n_total / 3)
    t = q / k
    return n_total * kt * (1 - np.arctan(t) / t), k, t


def cases():
    from zhang_weibel_predictive import branch_prediction
    dens = {"PIC": 1.0e24, "exp": 1.8e24}
    br = {}
    for tag, ne in dens.items():
        r = branch_prediction("By", ne, 150.0, 80.0, 1400, 1e-4, 0.999)
        br[tag] = (ne, r["b_sat_trapping_t"], r["k_star_m1"])
    return br


def run():
    br = cases()
    out = {}
    kinds = {}
    kn2, a1, a2, al = load_net("L2")
    kinds["L2"] = (lambda s, kn=kn2: kn.b(s), a1, a2, al, a2)
    kn1, b1, b2, bl = load_net("L1")
    kinds["L1"] = (lambda s, kn=kn1: kn.b(s), b1, b2, bl, b2)
    kn3, c1, c2, cl = load_l3()
    kinds["L3"] = (lambda s, kn=kn3: kn.b(s), c1, c2, cl, c2)
    kn4, d1, d2, dl = load_l4()
    kinds["L4"] = (lambda s, kn=kn4: kn.b(s), d1, d2, dl, d2)
    kw = KAPPA_WIRE_PM
    kinds["CMH-ML"] = (lambda s: kw * 1e-12 / (s + kw * 1e-12), kw, kw, 1.0, kw)
    for name, (bf, k1, k2, lam, kk) in kinds.items():
        for tag, (ne, bbs, kstar) in br.items():
            kt, kt_rel = transverse_FT(bf, k1 * 1e-12, k2 * 1e-12, lam, kstar)
            r, k, t = ratio(kt, kk * 1e-12, 2 * ne, kstar)
            w_formula = 3 * (t - np.arctan(t)) / t**3
            out[f"{name}_{tag}"] = dict(B_T=float(r * bbs), ratio=float(r), B_BS=float(bbs),
                                        K_rel=float(kt_rel), k1_over_k=float(k1 / kk),
                                        t=float(t), W=float(w_formula), range_um=float(1e6 / k))
            print(f"{name:7s} {tag:3s}  B={r*bbs:.4f} T  ratio={r:.5f}  K_T/Oseen={kt_rel:.8f}  "
                  f"k1/kk={k1/kk:.4f}  W={w_formula:.5f}  1/k={1e6/k:.3f} um")
    (HOME / "results" / "cmh_ml_v1" / "plasma_kernel.json").write_text(json.dumps(out, indent=1))
    return out


if __name__ == "__main__":
    run()
