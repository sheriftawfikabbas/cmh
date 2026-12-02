"""Level-5 figure: CMH B vs Biot–Savart B (30 nm Cu wire), dilute-plasma response,
and NMR / magnetizability benchmark comparisons at the L5 joint corner.

Sources: fit.json divergence-free kappa fit (stored 200-pt wire profiles,
kappa_prod), functional_l5_exact/results corner values, cmh_ml_learn
targets. No new lattice computation — stored arrays only.
"""

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import paperstyle

HOME = Path(__file__).resolve().parents[0]          # CMH-ML/
RES = HOME / "results" / "cmh_ml_v1"
FIT = (HOME.parent / "cmh2_v1_divergence-free" / "validation" / "kappa_refit"
       / "fit.json")
PLOTS = RES / "plots"

paperstyle.apply()

# ---------------- load stored profiles / targets --------------------------
fit = json.loads(FIT.read_text())
prof = fit["convergence"][-1]["minimum_profile"]     # R=200, halfwidth 30 nm
x_nm = np.array(prof["observation_x_nm"])
cmh = np.array(prof["CMH2_field_T"])                  # (N, 2) vector comps
bs = np.array(prof["BS_field_T"])
kmag = np.linalg.norm(cmh, axis=1)
bmag = np.linalg.norm(bs, axis=1)
kappa_pm = prof["kappa_m"] * 1e12
half_nm = fit["convergence"][-1]["halfwidth_nm"]

KPROD = 1.4357027503708346
from cmh_ml_learn import plasma_response               # noqa: E402  eqn eq:W
j55 = json.loads((RES / "ml" / "functional_l5_exact_joint_55.json")
                 .read_text())
mac5 = json.loads((RES / "ml" / "functional_l5_exact_macro_63.json")
                  .read_text())
mac4 = json.loads((RES / "ml" / "functional_l4_fast_macro_53.json")
                  .read_text())
di = json.loads((RES / "ml" / "functional_exact_molecular_eval_l4.json")
                .read_text())

fig, (axB, axC, axD) = plt.subplots(1, 3, figsize=(paperstyle.FULL_WIDTH_IN, 2.7))

# --- B: homogeneous dilute-plasma response --------------------------------
kap = np.logspace(np.log10(0.2), np.log10(20.0), 200)
axB.plot(kap, plasma_response(kap), color="#1b9e77", lw=2.0,
         label="k rule, eqn (W)")
axB.set_xscale("log")
axB.axhline(1.0, color="k", lw=0.9, ls="--", label="Biot--Savart")
axB.set_ylim(0.98, 1.02)
marks = [("fit", KPROD, "o", (6, -14)),
         ("L4 macro", mac4["k2_pm"], "s", (-44, 8)),
         ("L5 macro", mac5["k2_pm"], "D", (-52, 8)),
         ("L5 joint", j55["k2_pm"], "^", (-46, 8))]
for lab, kk, mk, off in marks:
    rr = plasma_response(kk)
    axB.plot(kk, rr, mk, ms=7, mfc="w", mec="k")
    axB.annotate(f"{lab} ({rr:.3f})", (kk, rr),
                 textcoords="offset points", xytext=off, fontsize=6.3)
axB.set_xlabel("κ (pm), k-rule scale")
axB.set_ylabel("$B_{CMH}/B_{BS}$")
axB.set_title("(a) dilute-plasma response")
axB.legend(loc="upper left")

# --- C: NMR compare at the L5 joint corner --------------------------------
lab = ["δ¹H", "δ¹³C"]
meas = [7.36, 128.37]
pred = [7.359995, 128.36985]
ssys = [0.30, 5.0]
x = np.arange(2)
axC.bar(x - 0.17, meas, 0.34, color="k", label="measured")
axC.bar(x + 0.17, pred, 0.34, color="#1b9e77", label="L5 joint")
axC.errorbar(x, meas, yerr=ssys, fmt="none", ecolor="maroon", capsize=5,
             elinewidth=1.4, label="bracket")
for i, (m, p) in enumerate(zip(meas, pred)):
    axC.annotate(f"{p:.2f}", (i + 0.17, p + ssys[i] * 1.1), ha="center",
                 fontsize=6.5, va="bottom")
axC.set_xticks(x, lab)
axC.set_title("(b) benzene shifts (ppm)")
axC.set_ylim(0, 185)
axC.legend(loc="upper left")

# --- D: magnetizability compare (incl. c6f6 holdout) ----------------------
molec = ["benzene", "C₆F₆ (hold-out)"]
mchi = [-1.036, -0.62734]
mchi_sig = [0.04, 0.022884]
pchi = [mchi[0] + j55["z"]["dChi_benzene"] * mchi_sig[0],
        mchi[1] + j55["holdout_c6f6_z"] * mchi_sig[1]]
x = np.arange(2)
axD.bar(x - 0.17, mchi, 0.34, color="k", label="measured")
axD.bar(x + 0.17, pchi, 0.34, color="#c51b7d", label="L5 joint")
axD.errorbar(x - 0.17, mchi, yerr=mchi_sig, fmt="none", ecolor="k",
             capsize=5, elinewidth=1.4)
for i, (m, p, z) in enumerate(zip(mchi, pchi,
                                  (j55["z"]["dChi_benzene"],
                                   j55["holdout_c6f6_z"]))):
    axD.annotate(f"{z:+.1f}σ", (i + 0.17, p - 0.03),
                 ha="center", fontsize=6.5, va="top")
axD.set_xticks(x, molec)
axD.set_ylim(-1.2, 0)
axD.set_title("(c) Δχ (10$^{-27}$ J T$^{-2}$)")
axD.legend(loc="lower right")

fig.tight_layout(pad=0.5, w_pad=0.8)
PLOTS.mkdir(parents=True, exist_ok=True)
for ext in ("png", "pdf"):
    fig.savefig(PLOTS / f"level5_benchmarks.{ext}", bbox_inches="tight")
print("wrote", PLOTS / "level5_benchmarks.png", "and .pdf")
