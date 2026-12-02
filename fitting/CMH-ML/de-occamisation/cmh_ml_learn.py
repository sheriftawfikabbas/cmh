"""CMH-ML v1: learn the kernel parameters (k1, k2, lam) against all observables.

Measurement benchmark set (user, 2026-10-23; plasma dropped from the fit
2026-11-01): Cu wire, benzene (NMR + magnetizability). c6f6 dChi is a HOLDOUT — predicted, never
fitted. Physics-informed forward (replacement theory, c=3, no Biot-Savart
anywhere):
  NMR:   d_iso(k1,k2,lam)  — interpolated from saved p1_l3_s0k38 lambda slices
         (k1k2_shape_scan + k1k2_lam*_fast), c=3, threshold c/k2.
  chi:   dChi_mol(k1,k2) = (k1/k2) * dChi_diag,mol(k2) — exact identity
         (screening rides k2, moment carries k1); diagonal from spatial_scan
         + chi_k2_extension rows.
  wire:  cost(k1,k2) = (k1^2 aa - 2 k1 ab + bb)/bb — exact in k1, from
         wire_k1k2_grid.json (amplitude k1, screening root 3/k2; lam does
         not enter the wire channel at these scales). Comparator is the
         infinite-wire/Oseen benchmark, same construction as the published
         kappa fit.
  plasma: not a channel of this fit. Equation eq:W gives the post-fit
         homogeneous response B_CMH/B_BS in the dilute-plasma regime selected
         from Zhang's experiment, with the Biot-Savart response as reference.
Loss L = sum of z^2 over the four benchmark channels; the wire z^2 unit is
the relative cost excess over the wire-channel optimum (a modelling
convention — its stiffness is swept via wire_weight to show the Pareto
front). Optimiser: multistart Nelder-Mead over (log k1, log k2, lam).
Outputs: results/cmh_ml_v1/learn_results.json + readable summary.
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import minimize

sys.path.insert(0, str(Path(__file__).resolve().parent))
HOME = Path(__file__).resolve().parent
GIMIC = Path(__file__).resolve().parents[1] / "cmh2_v1_divergence-free" / "gimic_kappa"
NMR = GIMIC / "results" / "nmr_reference_v1"
CHI = GIMIC / "results" / "neutral_v1"
OUT = HOME / "results" / "cmh_ml_v1"

TARGETS = {"1H": 7.36, "13C": 128.37}
EXP_CHI = {"benzene": (-1.036e-27, 4e-29), "c6f6": (-6.273374097e-28, 2.288400614e-29)}
SIG_SYS = {"1H": 0.30, "13C": 5.0}          # declared systematic model brackets
SIG_TIGHT = {"1H": 0.05, "13C": 0.5}        # experimental-tight sensitivity

# Representative B_y mode in the dilute-plasma regime: n_e = 1e24 m^-3,
# T_z/T_x = 150/80 eV. Only its wave number and density enter the response.
PLASMA_K_STAR_M1, PLASMA_N_M3 = 92395.16, 2e24


def plasma_response(kappa_pm):
    """Return the homogeneous dilute-plasma response B_CMH/B_BS (eqn eq:W)."""
    t = PLASMA_K_STAR_M1 * np.sqrt(3.0 / (4 * np.pi * np.asarray(kappa_pm) * 1e-12
                                          * PLASMA_N_M3))
    return 3 * (t - np.arctan(t)) / t ** 3

WIRE_GRID = OUT / "wire_k1k2_grid.json"

SLICES_STATIC = {
    0.5: NMR / "k1k2_shape_scan_p1_l3_s0k38.json",
    0.75: NMR / "k1k2_shape_scan_p1_l3_s0k38.json",
    1.0: NMR / "k1k2_shape_scan_p1_l3_s0k38.json",
    1.5: NMR / "k1k2_shape_scan_p1_l3_s0k38.json",
    2.0: NMR / "k1k2_shape_scan_p1_l3_s0k38.json",
    4.0: NMR / "k1k2_shape_scan_p1_l3_s0k38.json",
}
SLICES_FAST = {0.0: NMR / "k1k2_lam0_fast_p1_l3_s0k38.json",
               1.0: NMR / "k1k2_lam1_fast_p1_l3_s0k38.json"}
SLICES_FAST.update({float(lam): NMR / f"k1k2_lam{lam}_fast_p1_l3_s0k38.json"
                    for lam in ("1.7", "1.8", "1.9", "2.1", "2.25", "2.5")})


def fmt_lam(lam):
    return f"{lam:g}"


def load_nmr_slices():
    """Return dict lam -> (k2_pm[81], k1_pm[n1], logdH[81,n1], logdC[81,n1])."""
    slices = {}
    # static grid from the serial scan
    d = json.loads(SLICES_STATIC[0.5].read_text())
    k2g = np.array(d["k2_grid_pm"]); k1g = np.array(d["k1_grid_pm"])
    for lam_s, per in d["grids"].items():
        lam = float(lam_s)
        dH = np.array([r["delta_ppm"] for r in per["1H"]])
        dC = np.array([r["delta_ppm"] for r in per["13C"]])
        slices[lam] = (k2g, k1g, dH, dC)
    # fast slices (denser around the crossing; override/augment)
    for lam_s, path in SLICES_FAST.items():
        lam = float(lam_s)
        if not path.exists():
            continue
        d = json.loads(path.read_text())
        k2g = np.array(d["k2_grid_pm"]); k1g = np.array(d["k1_grid_pm"])
        key = fmt_lam(lam)
        if key not in d["grids"]:
            key = str(lam)
        per = d["grids"][key]
        dH = np.array([r["delta_ppm"] for r in per["1H"]])
        dC = np.array([r["delta_ppm"] for r in per["13C"]])
        slices[lam] = (k2g, k1g, dH, dC)
    return slices


def load_chi_diag():
    """Return dict molecule -> interp log k2 -> dxi (linear in log k2)."""
    ss = json.loads((CHI / "spatial_scan.json").read_text())
    grid = {}
    for tag, ext_name in (("benzene", "spatial_scan_k2ext_benzene.json"),
                          ("c6f6", "spatial_scan_k2ext_c6f6.json")):
        rows = [(r["kappa_m"] * 1e12, r["dxi_effective_JT2"])
                for r in ss["molecules"][tag]["scan"]]
        ext = json.loads((CHI / ext_name).read_text())
        known = {k: v for k, v in rows}
        for r in ext["rows"]:
            known[r["k2_pm"]] = r["dxi_effective_JT2"]
        ks = np.array(sorted(known)); vs = np.array([known[k] for k in ks])
        grid[tag] = (ks, vs)
    return grid


class Forward:
    def __init__(self, slices, chi_grid):
        lams = sorted(slices)
        # common axes across slices: k2 = first slice's k2 axis (81 pilot rows
        # shared by construction), k1 = the 41-point geometric scan grid.
        k2_ref = sorted(slices)[0]
        k2c = slices[k2_ref][0]
        k1c = np.exp(np.linspace(np.log(0.2), np.log(400.0), 41))
        stackH, stackC = [], []
        for lam in lams:
            k2g, k1g, dH, dC = slices[lam]
            fill = dict(bounds_error=False, fill_value=None)
            fH = RegularGridInterpolator((k2g, k1g), np.log(np.maximum(dH, 1e-30)),
                                         **fill)
            fC = RegularGridInterpolator((k2g, k1g), np.log(np.maximum(dC, 1e-30)),
                                         **fill)
            pts = np.array([(k2, k1) for k2 in k2c for k1 in k1c])
            stackH.append(fH(pts).reshape(len(k2c), len(k1c)))
            stackC.append(fC(pts).reshape(len(k2c), len(k1c)))
        self.lams = np.array(lams)
        fill3 = dict(bounds_error=False, fill_value=np.log(1e-30))
        self.fH = RegularGridInterpolator((self.lams, k2c, k1c), np.array(stackH),
                                          **fill3)
        self.fC = RegularGridInterpolator((self.lams, k2c, k1c), np.array(stackC),
                                          **fill3)
        self.k2_lo, self.k2_hi = k2c[0], k2c[-1]
        self.k1_lo, self.k1_hi = k1c[0], k1c[-1]
        self.chi = {}
        for tag, (ks, vs) in chi_grid.items():
            self.chi[tag] = (np.log(ks), np.log(-vs))  # vs negative; log|.|

    def nmr(self, k1_pm, k2_pm, lam):
        pt = np.array([[lam, k2_pm, k1_pm]])
        return float(np.exp(self.fH(pt)[0])), float(np.exp(self.fC(pt)[0]))

    def chi_pred(self, mol, k1_pm, k2_pm):
        xs, logs = self.chi[mol]
        if k2_pm < np.exp(xs[0]) or k2_pm > np.exp(xs[-1]):
            return None
        dxi = -float(np.exp(np.interp(np.log(k2_pm), xs, logs)))
        return (k1_pm / k2_pm) * dxi


class WireChannel:
    """Wire benchmark from wire_k1k2_grid.json: cost(k1,k2) quadratic in k1."""

    def __init__(self, path):
        d = json.loads(path.read_text())
        rows = d["rows"]
        self.k2_pm = np.array([r["k2_pm"] for r in rows])
        self.aa = np.array([r["aa"] for r in rows])   # k1 in METRES below
        self.ab = np.array([r["ab"] for r in rows])
        self.bb = np.array([r["bb"] for r in rows])
        # global optimum over the grid -> reference cost (z unit)
        fine = np.exp(np.linspace(np.log(self.k2_pm[0]), np.log(self.k2_pm[-1]),
                                  2001))
        aa, ab, bb = (np.exp(np.interp(np.log(fine), np.log(self.k2_pm),
                                       np.log(v)))
                      for v in (self.aa, self.ab, self.bb))
        cmin = 1.0 - ab ** 2 / (aa * bb)
        i = int(np.argmin(cmin))
        self.cost_ref = float(cmin[i])
        self.k1_star_wire = float(ab[i] / aa[i]) * 1e12
        self.k2_star_wire = float(fine[i])
        self.fine = fine, cmin

    def coeffs(self, k2_pm):
        lk2 = np.log(self.k2_pm)
        v = np.log(k2_pm)
        return (float(np.exp(np.interp(v, lk2, np.log(self.aa)))),
                float(np.exp(np.interp(v, lk2, np.log(self.ab)))),
                float(np.exp(np.interp(v, lk2, np.log(self.bb)))))

    def cost(self, k1_pm, k2_pm):
        aa, ab, bb = self.coeffs(k2_pm)
        k1_m = k1_pm * 1e-12
        return (k1_m ** 2 * aa - 2.0 * k1_m * ab + bb) / bb

    def k1_star(self, k2_pm):
        aa, ab, _ = self.coeffs(k2_pm)
        return ab / aa * 1e12  # metres -> pm


    def z2(self, k1_pm, k2_pm):
        return (self.cost(k1_pm, k2_pm) - self.cost_ref) / self.cost_ref


def zscape(fwd, params, sig_nmr, wire=None):
    k1, k2, lam = params
    if not (fwd.lams[0] <= lam <= fwd.lams[-1]
            and fwd.k1_lo <= k1 <= fwd.k1_hi
            and fwd.k2_lo <= k2 <= fwd.k2_hi):
        return None
    dH, dC = fwd.nmr(k1, k2, lam)
    cb, cf = fwd.chi_pred("benzene", k1, k2), fwd.chi_pred("c6f6", k1, k2)
    if cb is None or cf is None:
        return None
    z = {"d1H": (dH - TARGETS["1H"]) / sig_nmr["1H"],
         "d13C": (dC - TARGETS["13C"]) / sig_nmr["13C"],
         "dChi_benzene": (cb - EXP_CHI["benzene"][0]) / EXP_CHI["benzene"][1]}
    if wire is not None:
        wz2 = wire.z2(k1, k2)
        z["wire"] = float(np.sqrt(max(wz2, 0.0)))
    hold = {"dChi_c6f6": (cf - EXP_CHI["c6f6"][0]) / EXP_CHI["c6f6"][1]}
    return z, hold



def fit(fwd, sig_nmr, wire=None, wire_weight=1.0, channels=None,
        n_starts=400, seed=7):
    rng = np.random.default_rng(seed)
    if channels is None:
        channels = ("d1H", "d13C", "dChi_benzene", "wire")

    def loss(x):
        lam = x[2]
        k1, k2 = np.exp(x[0]), np.exp(x[1])
        out = zscape(fwd, (k1, k2, lam), sig_nmr, wire)
        if out is None:
            return 1e12
        z, _ = out
        tot = 0.0
        for ch in channels:
            if ch == "wire":
                if "wire" not in z:
                    continue
                tot += wire_weight * z["wire"] ** 2
            else:
                tot += z[ch] ** 2
        return float(tot)

    starts = []
    for _ in range(n_starts):
        starts.append([rng.uniform(np.log(0.3), np.log(350)),
                       rng.uniform(np.log(1.0), np.log(120)),
                       rng.uniform(fwd.lams[0] + 0.01, fwd.lams[-1] - 0.01)])
    # seed at the known joint line points as well
    for lam, k2, k1 in ((0.5, 7.422, 19.64), (1.0, 14.5, 36.45), (1.5, 21.0, 45.9),
                        (2.0, 25.92, 48.67), (2.5, 30.0, 50.0), (4.0, 36.26, 41.6)):
        starts.append([np.log(k1), np.log(k2), lam])
    best = []
    for s in starts:
        r = minimize(loss, s, method="Nelder-Mead",
                     options=dict(maxiter=400, xatol=1e-6, fatol=1e-9))
        best.append((r.fun, r.x))
    best.sort(key=lambda t: t[0])
    return best


def row_of(fwd, sig_nmr, wire, fun, x):
    lam = x[2]; k1, k2 = np.exp(x[0]), np.exp(x[1])
    z, hold = zscape(fwd, (k1, k2, lam), sig_nmr, wire)
    return dict(loss=float(fun), lam=float(lam), k1_pm=float(k1),
                k2_pm=float(k2), R=float(k1 / k2), z=z,
                holdout_c6f6_z=hold["dChi_c6f6"])



def main():
    OUT.mkdir(parents=True, exist_ok=True)
    slices = load_nmr_slices()
    missing = {k for k, p in SLICES_FAST.items() if not p.exists()}
    chi_grid = load_chi_diag()
    fwd = Forward(slices, chi_grid)
    print("lambda slices loaded:", sorted(slices))
    if missing:
        print("WARNING missing slices:", sorted(missing))
    print(f"NMR interpolant: lam in [{fwd.lams[0]},{fwd.lams[-1]}],"
          f" k2 in [{fwd.k2_lo},{fwd.k2_hi}] pm, k1 in [{fwd.k1_lo},{fwd.k1_hi}] pm")

    # self-check: known joint rows
    print("\nSELF-CHECK: NMR predictions at scan joint points")
    for lam, k2, k1 in ((0.5, 7.422, 19.64), (1.0, 14.5, 36.45),
                        (1.5, 21.0, 45.9), (2.0, 25.921, 48.665)):
        dH, dC = fwd.nmr(k1, k2, lam)
        print(f"  lam={lam:4.2f} k2={k2:7.3f} k1={k1:7.3f}: dH={dH:7.3f}"
              f" (t 7.36) dC={dC:8.3f} (t 128.37)")

    wire = None
    if WIRE_GRID.exists():
        wire = WireChannel(WIRE_GRID)
        print(f"\nwire channel: rel_rms floor {np.sqrt(wire.cost_ref):.4g}"
              f" at k1*={wire.k1_star_wire:.3f} pm, k2*={wire.k2_star_wire:.3f} pm")
    else:
        print("\nWARNING: wire grid missing — wire channel excluded:", WIRE_GRID)

    report = dict(slices=sorted(slices), missing=sorted(missing),
                  conventions=dict(c=3.0, theory="replacement only, no Biot-Savart",
                                   chi_identity="chi(k1,k2)=(k1/k2)*dChi_diag(k2)",
                                   nmr_slices="p1_l3_s0k38 family",
                                   wire="cost quadratic in k1; z_wire^2 = cost/cost_ref - 1",
                                   plasma="not fitted; homogeneous B_CMH/B_BS diagnostic only"),
                  benchmarks=dict(d1H=TARGETS["1H"], d13C=TARGETS["13C"],
                                  dChi_benzene=EXP_CHI["benzene"],
                                  wire="relative-cost-excess unit"),
                  checks=dict(plasma_response_reference=1.0),
                  holdout=dict(dChi_c6f6=EXP_CHI["c6f6"]),
                  fits={})
    if wire is not None:
        report["wire_channel"] = dict(cost_ref=wire.cost_ref,
                                      k1_star_wire_pm=wire.k1_star_wire,
                                      k2_star_wire_pm=wire.k2_star_wire)

    # --- corners: benzene-only and macro-only ---------------------------------
    corners = {}
    bench = ("d1H", "d13C", "dChi_benzene")
    best = fit(fwd, SIG_SYS, channels=bench)
    corners["benzene_only"] = row_of(fwd, SIG_SYS, wire, best[0][0], best[0][1])
    if wire is not None:
        # macro corner = wire-channel optimum (closed form in k1 per k2)
        k1m, k2m = wire.k1_star_wire, wire.k2_star_wire
        corners["macro_only"] = dict(
            loss=0.0, lam=None, k1_pm=float(k1m), k2_pm=float(k2m),
            R=float(k1m / k2m), z=dict(wire=0.0), holdout_c6f6_z=None)
    report["corners"] = corners
    for tag, row in corners.items():
        lam_s = f"{row['lam']:.3f}" if row["lam"] is not None else "  --"
        hold_s = (f"{row['holdout_c6f6_z']:+.2f}"
                  if row["holdout_c6f6_z"] is not None else "n/a")
        print(f"\nCORNER[{tag}]: loss={row['loss']:.3g} lam={lam_s}"
              f" k1={row['k1_pm']:.3f} k2={row['k2_pm']:.3f}"
              f" | z={ {k: round(v, 2) for k, v in row['z'].items()} }"
              f" | holdout c6f6 z={hold_s}")

    # --- joint fits + Pareto sweep over the wire weight -----------------------
    for tag, sig in (("systematic", SIG_SYS), ("experimental_tight", SIG_TIGHT)):
        entry = {}
        weights = (1.0, 1e-1, 1e-2, 1e-3, 1e-4) if wire is not None else (0.0,)
        for w in weights:
            best = fit(fwd, sig, wire=wire, wire_weight=w)
            rows = [row_of(fwd, sig, wire, fun, x) for fun, x in best[:5]]
            entry[f"wire_weight_{w:g}"] = rows
            b = rows[0]
            print(f"\nJOINT[{tag}, wire_w={w:g}]: L={b['loss']:.4g}"
                  f" lam={b['lam']:.3f} k1={b['k1_pm']:.3f} k2={b['k2_pm']:.3f}"
                  f" R={b['R']:.3f}")
            print(f"   z: " + ", ".join(f"{k} {v:+.2f}" for k, v in b['z'].items())
                  + f" | holdout c6f6 z={b['holdout_c6f6_z']:+.2f}")
        report["fits"][tag] = entry

    # --- fixed-lambda landscape at wire_weight = 1 ----------------------------
    prof = []
    for lam in np.linspace(fwd.lams[0] + 0.02, fwd.lams[-1] - 0.02, 61):
        def loss2(x):
            out = zscape(fwd, (np.exp(x[0]), np.exp(x[1]), lam), SIG_SYS, wire)
            if out is None:
                return 1e12
            z, _ = out
            tot = sum(z[c] ** 2 for c in ("d1H", "d13C", "dChi_benzene"))
            if "wire" in z:
                tot += z["wire"] ** 2
            return float(tot)
        cand = []
        for s in ([np.log(15), np.log(5)], [np.log(30), np.log(12)],
                  [np.log(48), np.log(26)], [np.log(60), np.log(35)],
                  [np.log(250), np.log(90)], [np.log(12), np.log(2)],
                  [np.log(1.5), np.log(1.5)]):
            r = minimize(loss2, s, method="Nelder-Mead",
                         options=dict(maxiter=300, xatol=1e-6, fatol=1e-9))
            cand.append((r.fun, r.x))
        f0, x0 = min(cand, key=lambda t: t[0])
        k1p, k2p = np.exp(x0[0]), np.exp(x0[1])
        z, hold = zscape(fwd, (k1p, k2p, lam), SIG_SYS, wire)
        prof.append(dict(lam=float(lam), loss=float(f0), k1_pm=float(k1p),
                         k2_pm=float(k2p), z=z,
                         holdout_c6f6_z=hold["dChi_c6f6"]))
    report["fixed_lambda_profile_joint"] = prof
    print("\nfixed-lambda profile (joint benchmarks, wire_w=1):")
    for row in prof[::5]:
        z = row["z"]
        print(f"  lam={row['lam']:5.2f} L={row['loss']:9.3g}"
              f" k1={row['k1_pm']:8.3f} k2={row['k2_pm']:8.3f}"
              f" | zH={z['d1H']:+.2f}"
              + (f" zW={z['wire']:+.2f}" if "wire" in z else ""))

    out = OUT / "learn_results.json"
    out.write_text(json.dumps(report, indent=1))
    print("\nwrote", out)


if __name__ == "__main__":
    main()
