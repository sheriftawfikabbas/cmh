"""CMH-ML v1 (molecular channel only): learn (k1, k2, lam) from 4 observables.

Replacement theory, c=3, no Biot-Savart anywhere. Forward identical to
cmh_ml_learn.py loaders (shared module); loss = chi^2 over
{benzene d1H, d13C, benzene dChi, c6f6 dChi} only — the macro channels are
handled by the companion v2 learner (cmh_ml_learn.py + wire_k1k2_grid.py).
Outputs: results/cmh_ml_v1/learn_v1_results.json.
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from cmh_ml_learn import (EXP_CHI, TARGETS, SIG_SYS, SIG_TIGHT,   # noqa: E402
                          Forward, load_chi_diag, load_nmr_slices)

HOME = Path(__file__).resolve().parent
GIMIC = Path(__file__).resolve().parents[1] / "cmh2_v1_divergence-free" / "gimic_kappa"
OUT = HOME / "results" / "cmh_ml_v1"


def zscape_mol(fwd, params, sig_nmr):
    """z-tuple (d1H, d13C, dChi_benzene, dChi_c6f6) or None outside domain."""
    k1, k2, lam = params
    if not (fwd.lams[0] <= lam <= fwd.lams[-1]
            and fwd.k1_lo <= k1 <= fwd.k1_hi
            and fwd.k2_lo <= k2 <= fwd.k2_hi):
        return None
    dH, dC = fwd.nmr(k1, k2, lam)
    cb, cf = fwd.chi_pred("benzene", k1, k2), fwd.chi_pred("c6f6", k1, k2)
    if cb is None or cf is None:
        return None
    return ((dH - TARGETS["1H"]) / sig_nmr["1H"],
            (dC - TARGETS["13C"]) / sig_nmr["13C"],
            (cb - EXP_CHI["benzene"][0]) / EXP_CHI["benzene"][1],
            (cf - EXP_CHI["c6f6"][0]) / EXP_CHI["c6f6"][1])


def fit(fwd, sig_nmr, n_starts=400, seed=7):
    rng = np.random.default_rng(seed)

    def loss(x):
        lam = x[2]
        k1, k2 = np.exp(x[0]), np.exp(x[1])
        z = zscape_mol(fwd, (k1, k2, lam), sig_nmr)
        if z is None:
            return 1e12
        return float(np.sum(np.square(z)))

    starts = [[rng.uniform(np.log(0.3), np.log(350)),
               rng.uniform(np.log(1.0), np.log(120)),
               rng.uniform(fwd.lams[0] + 0.01, fwd.lams[-1] - 0.01)]
              for _ in range(n_starts)]
    for lam, k2, k1 in ((0.5, 7.422, 19.64), (1.0, 14.5, 36.45), (1.5, 21.0, 45.9),
                        (1.7, 23.1, 47.5), (1.9, 25.2, 48.8), (2.0, 25.92, 48.67),
                        (2.5, 30.0, 48.6), (4.0, 36.26, 41.6)):
        starts.append([np.log(k1), np.log(k2), lam])
    best = []
    for s in starts:
        r = minimize(loss, s, method="Nelder-Mead",
                     options=dict(maxiter=400, xatol=1e-6, fatol=1e-9))
        best.append((r.fun, r.x))
    best.sort(key=lambda t: t[0])
    return best


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    fwd = Forward(load_nmr_slices(), load_chi_diag())
    print("lambda slices loaded:", fwd.lams.tolist())

    # self-check at known joints
    for lam, k2, k1 in ((0.5, 7.422, 19.64), (1.7, 23.1, 47.55),
                        (2.0, 25.921, 48.665), (2.5, 29.9, 48.6)):
        dH, dC = fwd.nmr(k1, k2, lam)
        print(f"  check lam={lam:4.2f} k2={k2:7.2f} k1={k1:7.2f}:"
              f" dH={dH:7.3f} dC={dC:8.3f}")

    report = dict(convention="c=3, replacement only, molecular channel (no macro)",
                  chi_identity="chi(k1,k2)=(k1/k2)*dChi_diag(k2)",
                  nmr_slices=fwd.lams.tolist(),
                  targets=dict(d1H=TARGETS["1H"], d13C=TARGETS["13C"],
                               dChi={k: v for k, v in EXP_CHI.items()}),
                  fits={}, fixed_lambda_profile_systematic=[])
    for tag, sig in (("systematic", SIG_SYS), ("experimental_tight", SIG_TIGHT)):
        best = fit(fwd, sig)
        rows = []
        for fun, x in best[:5]:
            lam = x[2]; k1, k2 = np.exp(x[0]), np.exp(x[1])
            zH, zC, zB, zF = zscape_mol(fwd, (k1, k2, lam), sig)
            rows.append(dict(chi2=float(fun), lam=float(lam), k1_pm=float(k1),
                             k2_pm=float(k2), R=float(k1 / k2),
                             z=dict(d1H=zH, d13C=zC, dChi_benzene=zB,
                                    dChi_c6f6=zF)))
        report["fits"][tag] = dict(sig_nmr=sig, top=rows)
        b = rows[0]
        print(f"FIT[{tag}]: chi2={b['chi2']:.3f} lam={b['lam']:.3f}"
              f" k1={b['k1_pm']:.2f} k2={b['k2_pm']:.2f} R={b['R']:.3f}")
        print(f"   z: H {b['z']['d1H']:+.2f} C {b['z']['d13C']:+.2f}"
              f" chiB {b['z']['dChi_benzene']:+.2f} chiF {b['z']['dChi_c6f6']:+.2f}")

    for lam in np.linspace(fwd.lams[0] + 0.02, fwd.lams[-1] - 0.02, 61):
        def loss2(x):
            z = zscape_mol(fwd, (np.exp(x[0]), np.exp(x[1]), lam), SIG_SYS)
            return 1e12 if z is None else float(np.sum(np.square(z)))
        cand = []
        for s in ([np.log(15), np.log(5)], [np.log(30), np.log(12)],
                  [np.log(48), np.log(26)], [np.log(60), np.log(35)],
                  [np.log(250), np.log(90)], [np.log(12), np.log(2)]):
            r = minimize(loss2, s, method="Nelder-Mead",
                         options=dict(maxiter=300, xatol=1e-6, fatol=1e-9))
            cand.append((r.fun, r.x))
        f0, x0 = min(cand, key=lambda t: t[0])
        z = zscape_mol(fwd, (np.exp(x0[0]), np.exp(x0[1]), lam), SIG_SYS)
        report["fixed_lambda_profile_systematic"].append(
            dict(lam=float(lam), chi2=float(f0),
                 k1_pm=float(np.exp(x0[0])), k2_pm=float(np.exp(x0[1])),
                 z=dict(d1H=z[0], d13C=z[1], dChi_benzene=z[2],
                        dChi_c6f6=z[3])))

    out = OUT / "learn_v1_results.json"
    out.write_text(json.dumps(report, indent=1))
    print("wrote", out)


if __name__ == "__main__":
    main()
