"""L1 -> L2 figures for the wire + NMR targets-mode fits (2026-10-26).

Reads results/cmh_ml_v1/ml/kernel_net_targets_*.json/.pt. Fitted: delta 1H,
delta 13C, 30 nm wire. Post-fit: dilute-plasma response, benzene and
C6F6 Delta chi.
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import torch

import paperstyle

HOME = Path(__file__).resolve().parent
sys.path.insert(0, str(HOME / "ml"))
from kernel_net import DEVICE, F64, KernelNet       # noqa: E402
from cmh_ml_learn import plasma_response            # noqa: E402  closed-form curve vs kappa
PK = json.loads((HOME / "results" / "cmh_ml_v1" / "plasma_kernel.json").read_text())   # kernel evaluation (plasma_kernel.py)

ML = HOME / "results" / "cmh_ml_v1" / "ml"
IMAGES = HOME.parent / "papers" / "paper_1_NewKernel" / "images"
GREEN, GREY, PURPLE, ORANGE = "#1b9e77", "#888888", "#7570b3", "#d95f02"

RUNS = {"L2": "targets_joint", "L1": "targets_joint_L1"}
R = {k: json.loads((ML / f"kernel_net_{v}.json").read_text()) for k, v in RUNS.items()}
for _d in R.values():                      # report the best-loss record of each run
    _d["z_final"] = _d["best"]["z"]
    _d["holdout_c6f6_z"] = _d["best"]["holdout"]
    _d["k1_pm"], _d["k2_pm"], _d["lam"] = (_d["best"]["diag"][k] for k in ("k1_pm", "k2_pm", "lam"))


def net(key):
    d = R[key]
    kn = KernelNet(anchor=(np.log(d["k1_pm"]), np.log(d["k2_pm"]), d["lam"]),
                   width=48, depth=2)
    sd = torch.load(ML / f"kernel_net_{RUNS[key]}.pt", map_location=DEVICE)
    kn.load_state_dict({k: v.to(dtype=F64, device=DEVICE) for k, v in sd.items()})
    return kn


def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(IMAGES / f"{name}.{ext}", bbox_inches="tight", dpi=300)
    plt.close(fig)
    print("wrote", name)


paperstyle.apply()
s_pm = np.logspace(np.log10(0.5), np.log10(1e4), 500)
s_t = torch.tensor(s_pm * 1e-12, dtype=F64, device=DEVICE)

# ---------------------------------------------------------------- levels
# Physical quantities, not residuals: each panel shows the measured value (black,
# with the stated bracket or uncertainty) next to what L1 and L2 give.
WIRE_FLOOR_PCT = 100 * np.sqrt(3.614668930151943e-05)   # smallest rms error of the L1 form on the (k1, k2) grid
SSYS = {"d1H": 0.30, "d13C": 5.0}


def physical(key):
    d = R[key]
    z = d["z_final"]
    return {"d1H": 7.36 + z["d1H"] * SSYS["d1H"],
            "d13C": 128.37 + z["d13C"] * SSYS["d13C"],
            "wire": 100 * np.sqrt(3.614668930151943e-05 * (1 + z["wire"] ** 2)),
            "plasma": PK[f"{key}_PIC"]["ratio"],
            "chi_b": -1.036 + z["dChi_benzene"] * 0.04,
            "chi_f": -0.62734 + d["holdout_c6f6_z"] * 0.022884}


P = {k: physical(k) for k in ("L1", "L2")}
panels = [  # key, title, ylabel, measured, +- band, band meaning, ylim, fmt
    ("d1H", "(a) benzene δ¹H, fitted", "ppm", 7.36, 0.30, "declared bracket", (0, 9.5), "{:.2f}"),
    ("d13C", "(b) benzene δ¹³C, fitted", "ppm", 128.37, 5.0, "declared bracket", (0, 160), "{:.1f}"),
    ("wire", "(c) 30 nm wire, fitted", "rms difference from Biot–Savart (%)", None, None, None, (0, 1.0), "{:.2f}"),   # reference is the Biot–Savart profile, not a measurement
    ("plasma", "(d) dilute-plasma response", "$B_{CMH}/B_{BS}$", 1.0, 0.0, "BS reference", (0.95, 1.05), "{:.3f}"),
    ("chi_b", "(e) benzene Δχ, predicted", "Δχ (10$^{-27}$ J T$^{-2}$)", -1.036, 0.04, "experimental uncertainty", (-1.25, 0), "{:.2f}"),
    ("chi_f", "(f) C₆F₆ Δχ, predicted", "Δχ (10$^{-27}$ J T$^{-2}$)", -0.62734, 0.022884, "experimental uncertainty", (-0.75, 0), "{:.2f}"),
]
fig, axes = plt.subplots(2, 3, figsize=(paperstyle.FULL_WIDTH_IN, 4.2), layout="constrained")
for ax, (key, title, ylab, meas, band, bandname, ylim, fmt) in zip(axes.flat, panels):
    xs, vals, cols, labs = [], [], [], []
    if meas is not None:
        xs.append(0); vals.append(meas); cols.append("k"); labs.append("BS" if key == "plasma" else "measured")
    for i, (m, col) in enumerate((("L1", GREY), ("L2", GREEN))):
        xs.append(len(xs)); vals.append(P[m][key]); cols.append(col); labs.append(m)
    ax.bar(xs, vals, 0.62, color=cols, edgecolor="k", lw=0.4)
    if meas is not None and band:
        ax.errorbar([0], [meas], yerr=band, fmt="none", ecolor="maroon", capsize=4, elinewidth=1.3)
    for i, (x, v) in enumerate(zip(xs, vals)):
        pad = band if (meas is not None and band and i == 0) else 0.0      # clear the error bar
        y = v + pad if v >= 0 else v - pad
        ax.annotate(fmt.format(v), (x, y), ha="center", fontsize=6.6,
                    va="bottom" if v >= 0 else "top",
                    xytext=(0, 3 if v >= 0 else -3), textcoords="offset points")
    if key == "wire":
        ax.axhline(WIRE_FLOOR_PCT, color="k", ls="--", lw=0.8)
    ax.set_xticks(xs, labs)
    ax.set_ylim(*ylim)
    ax.set_ylabel(ylab)
    ax.set_title(title, loc="left", fontsize=7.6)
    ax.grid(False)
save(fig, "fig_cmhml_levels")

# ------------------------------------------------------------- benchmarks
fig, (axB, axC, axD) = plt.subplots(1, 3, figsize=(paperstyle.FULL_WIDTH_IN, 2.7))
kap = np.logspace(np.log10(0.2), np.log10(20.0), 200)
axB.plot(kap, plasma_response(kap), color=GREEN, lw=2.0,
         label="single-$\\kappa$ rule, eqn (W)")
axB.axhline(1.0, color="k", lw=0.9, ls="--", label="Biot--Savart")
axB.set_xscale("log")
axB.set_ylim(0.98, 1.035)
for key, lab, mk, off in (("L2", "L2", "^", (-12, -22)),):
    kk = R[key]["k2_pm"]
    rr = PK[f"{key}_PIC"]["ratio"]
    axB.plot(kk, rr, mk, ms=7, mfc="w", mec="k")
    axB.annotate(f"{lab}\n{rr:.3f}", (kk, rr),
                 textcoords="offset points", xytext=off, fontsize=6.3)
axB.set_xlabel("κ (pm)")
axB.set_ylabel("$B_{CMH}/B_{BS}$")
axB.set_title("(a) dilute-plasma response")
axB.legend(loc="upper left", fontsize=6.3)

meas, ssys = [7.36, 128.37], [0.30, 5.0]
pred = [meas[0] + R["L2"]["z_final"]["d1H"] * ssys[0],
        meas[1] + R["L2"]["z_final"]["d13C"] * ssys[1]]
x2 = np.arange(2)
axC.bar(x2 - 0.17, meas, 0.34, color="k", label="measured")
axC.bar(x2 + 0.17, pred, 0.34, color=GREEN, label="L2")
axC.errorbar(x2 - 0.17, meas, yerr=ssys, fmt="none", ecolor="maroon", capsize=5, elinewidth=1.4)
axC.set_xticks(x2, ["δ¹H", "δ¹³C"])
axC.set_ylim(0, 185)
axC.set_title("(b) benzene shifts (ppm), fitted")
axC.legend(loc="upper left")

molec = ["benzene", "C₆F₆"]
mchi, msig = [-1.036, -0.62734], [0.04, 0.022884]
zz = [R["L2"]["z_final"]["dChi_benzene"], R["L2"]["holdout_c6f6_z"]]
pchi = [m + z * s for m, z, s in zip(mchi, zz, msig)]
axD.bar(x2 - 0.17, mchi, 0.34, color="k", label="measured")
axD.bar(x2 + 0.17, pchi, 0.34, color="#c51b7d", label="L2")
axD.errorbar(x2 - 0.17, mchi, yerr=msig, fmt="none", ecolor="w", capsize=4, elinewidth=1.0)
for i, z in enumerate(zz):
    axD.annotate(f"{z:+.1f}σ", (i + 0.17, pchi[i] - 0.03), ha="center", fontsize=6.5, va="top")
axD.set_xticks(x2, molec)
axD.set_ylim(-1.2, 0)
axD.set_title("(c) Δχ (10$^{-27}$ J T$^{-2}$), predicted")
axD.legend(loc="lower right")
fig.tight_layout(pad=0.5, w_pad=0.8)
save(fig, "fig_cmhml_benchmarks")

# ------------------------------------------------------------------ field
d2 = R["L2"]
kn = net("L2")
k1p, k2p, lam = d2["k1_pm"], d2["k2_pm"], d2["lam"]
with torch.no_grad():
    b_l2 = kn.b(s_t).cpu().numpy()
fb = kn.field_kernel(s_t).detach().cpu().numpy()
b0 = k1p * (s_pm + lam * k2p) / (s_pm + k2p) ** 2
db0 = k1p * ((s_pm + k2p) - 2 * (s_pm + lam * k2p)) / (s_pm + k2p) ** 3
l1 = R["L1"]
b_l1 = l1["k1_pm"] * (s_pm + l1["lam"] * l1["k2_pm"]) / (s_pm + l1["k2_pm"]) ** 2

fig, (axA, axW) = plt.subplots(1, 2, figsize=(paperstyle.FULL_WIDTH_IN, 2.7))
axA.loglog(s_pm, s_pm * b_l2 / k1p, color=GREEN, lw=1.8, label="s b/κ₁  (L2)")
axA.loglog(s_pm, s_pm ** 2 * fb * 1e-24 / (k1p * 1e-12), color=PURPLE, lw=1.8, label="s²(−b′)/κ₁  (L2)")
axA.loglog(s_pm, s_pm * b0 / k1p, "k--", lw=1.1, label="s b₀/κ₁  (L1 form, L2 constants)")
axA.loglog(s_pm, s_pm ** 2 * (-db0) / k1p, "k:", lw=1.1, label="s²(−b₀′)/κ₁")
axA.axhline(1.0, color="grey", lw=0.7)
axA.set(xlabel="s (pm)", ylabel="dimensionless", ylim=(3e-2, 6))
axA.set_title("(a) tensor field kernel")
axA.legend(loc="lower right", fontsize=6.3)

t = np.logspace(-2, 3, 500)
W = 3.0 * (t - np.arctan(t)) / t ** 3
axW.loglog(t, W, color=GREEN, lw=2.0, label="W(t) = 3(t − atan t)/t³")
axW.loglog(t[t < 0.3], np.ones_like(t[t < 0.3]), "k--", lw=1.0, label="1  (qℓ ≪ 1)")
axW.loglog(t[t > 3], 3.0 / t[t > 3] ** 2, "k:", lw=1.0, label="3/t²  (qℓ ≫ 1)")
axW.set(xlabel="t = qℓ", ylabel="W = B_CMH/B_BS")
axW.set_title("(b) homogeneous transfer")
axW.text(3e-2, 0.12, f"L2: ℓ = κ₂/3 = {k2p/3:.2f} pm", fontsize=6.8, color="#c51b7d")
axW.legend(loc="lower left")
fig.tight_layout(pad=0.5, w_pad=0.8)
save(fig, "fig_cmhml_field")

# ------------------------------------------------------------------- ESI
figS, (axa, axb, axc) = plt.subplots(1, 3, figsize=(paperstyle.FULL_WIDTH_IN, 2.6))
for key, lab, col in (("L2", "L2", GREEN),):
    k = net(key)
    with torch.no_grad():
        bb = k.b(s_t).cpu().numpy()
    d = R[key]
    b_a = d["k1_pm"] * (s_pm + d["lam"] * d["k2_pm"]) / (s_pm + d["k2_pm"]) ** 2
    axa.loglog(s_pm, b_a, "--", color=col, lw=1.1)
    axa.loglog(s_pm, bb, color=col, lw=1.8, label=lab)
axa.loglog(s_pm, b_l1, color=GREY, lw=1.4, label="L1")
axa.plot([], [], "k--", lw=1.1, label="L1 form, L2 constants")
axa.set(xlabel="s (pm)", ylabel="b(s)", xlim=(0.5, 1e4))
axa.set_title("(a) kernel b(s)")
axa.legend(loc="lower left", fontsize=6.3)

steps = np.arange(len(R["L2"]["history"]))
for key, lab, col in (("L2", "L2", GREEN), ("L1", "L1", GREY)):
    h = R[key]["history"]
    st = [e["step"] for e in h]
    ls = [e["loss"] for e in h]
    axb.semilogy(st, ls, color=col, lw=1.5, label=lab)
axb.set(xlabel="step", ylabel="loss  Σ z² (fitted channels)")
axb.set_title("(b) training histories")
axb.legend(fontsize=6.3)

for key, lab, col in (("L2", "L2", GREEN),):
    k = R[key]["k2_pm"] / 3.0
    r = np.logspace(-1, 2.2, 400)
    axc.loglog(r, np.exp(-k * r) / r, color=col, lw=1.8, label=f"{lab}, k = {k:.2f} pm⁻¹")
axc.set(xlabel="r (pm)", ylabel="w(r) = e⁻ᵏʳ/r (pm⁻¹)", ylim=(1e-4, 20), xlim=(0.1, 100))
axc.set_title("(c) c = 3 partner-screening weight")
axc.legend(loc="upper right", fontsize=6.3)
figS.tight_layout(pad=0.5, w_pad=0.8)
save(figS, "fig_S_cmhml_details")

figT, (axe, axf) = plt.subplots(1, 2, figsize=(paperstyle.FULL_WIDTH_IN, 2.6))
kr = np.logspace(-2, 2, 400)
axe.loglog(kr, 1.0 - np.exp(-kr) * (1.0 + kr), color=GREEN, lw=2.0)
axe.axvline(1.0, color="k", lw=0.8, ls=":")
axe.set(xlabel="kr = r/ℓ", ylabel="F(r) = 1 − e⁻ᵏʳ(1 + kr)")
axe.set_title("(a) enclosed screening fraction")
axf.axis("off")
axf.text(0.0, 0.95, "fitted constants (pm)", fontsize=8, fontweight="bold", va="top")
rows = ["model   κ₁      κ₂     λ     κ₂/3 (pm)"]
for key, lab in (("L1", "L1"), ("L2", "L2")):
    d = R[key]
    rows.append(f"{lab:5s} {d['k1_pm']:6.2f} {d['k2_pm']:6.2f} {d['lam']:5.2f} {d['k2_pm']/3:6.2f}")
axf.text(0.0, 0.80, "\n".join(rows), fontsize=7, family="monospace", va="top")
figT.tight_layout(pad=0.5, w_pad=0.8)
save(figT, "fig_S_cmhml_screening")
