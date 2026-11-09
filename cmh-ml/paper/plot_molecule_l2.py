"""Molecular setup and key L2 results (benzene).

(a,b) the benzene model of Section Computational details, drawn from its geometry;
(c,f) the L2 kernel and its learned multiplier, from the saved fit;
(d,e) fitted and predicted channels of the k rule, L1 and L2 against measurement.
Values for the k-rule stage are those of plot_stage_scorecard.py; L1 and L2
values are those of Table tab:levels.
"""
import _setup  # noqa: F401  (puts model/ on the path)
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import torch
from matplotlib.patches import Circle, FancyArrowPatch, Ellipse

import paperstyle

from figcommon import R, net, save, DEVICE, F64, GREEN, GREY, PURPLE, ORANGE  # noqa: E402

paperstyle.apply()
KAPPA_WIRE = 1.436

# ------------------------------------------------------------------ geometry
RC, RH, ZL = 1.40, 2.49, 0.64                       # angstrom
ang = np.deg2rad(60 * np.arange(6))
C_xy = RC * np.c_[np.cos(ang), np.sin(ang)]
H_xy = RH * np.c_[np.cos(ang), np.sin(ang)]
mid_cc = RC * np.cos(np.pi / 6) * np.c_[np.cos(ang + np.pi / 6), np.sin(ang + np.pi / 6)]
mid_ch = 0.5 * (RC + RH) * np.c_[np.cos(ang), np.sin(ang)]

fig = plt.figure(figsize=(paperstyle.FULL_WIDTH_IN, 4.9), layout="constrained")
gs = fig.add_gridspec(2, 6, width_ratios=[1.0, 1.0, 1.0, 1.0, 1.15, 1.15])
axA = fig.add_subplot(gs[0, 0:2])
axB = fig.add_subplot(gs[0, 2:4])
axC = fig.add_subplot(gs[0, 4:6])
axD = fig.add_subplot(gs[1, 0:3])
axE = fig.add_subplot(gs[1, 3:6])

# (a) top view
axA.add_patch(Circle((0, 0), RC, fill=False, ec=ORANGE, lw=2.0, zorder=2))
for a in (20, 140, 260):
    t = np.deg2rad(a)
    p0 = RC * np.array([np.cos(t), np.sin(t)])
    d = np.array([-np.sin(t), np.cos(t)])
    axA.add_patch(FancyArrowPatch(p0 - 0.05 * d, p0 + 0.12 * d, arrowstyle="-|>",
                                  mutation_scale=9, color=ORANGE, zorder=3, lw=0))
axA.scatter(*C_xy.T, s=46, c="k", zorder=4, label="C$^{4+}$ core")
axA.scatter(*H_xy.T, s=24, c="#c51b7d", zorder=4, label="H$^{+}$")
axA.scatter(*np.r_[mid_cc, mid_ch].T, s=17, c=PURPLE, marker="s", zorder=4,
            label="bond pair, $-2e$")
for (x, y), (xh, yh) in zip(C_xy, H_xy):
    axA.plot([x, xh], [y, yh], color="0.7", lw=0.6, zorder=1)
axA.plot(*np.r_[C_xy, C_xy[:1]].T, color="0.7", lw=0.6, zorder=1)
axA.text(0, 0, "$\\pi$ current\n$-126.5$ nA", ha="center", va="center", fontsize=6.6, color=ORANGE)
axA.annotate("", (RH, -3.05), (0.0, -3.05), arrowprops=dict(arrowstyle="<->", lw=0.6))
axA.text(RH / 2, -3.45, "2.49 Å", ha="center", va="top", fontsize=6.4)
axA.set_aspect("equal")
axA.set_xlim(-3.2, 3.2); axA.set_ylim(-4.0, 3.2)
axA.set_xticks([]); axA.set_yticks([]); axA.grid(False)
axA.set_title("(a) benzene model, top view")
axA.legend(loc="upper center", fontsize=5.8, ncol=3, bbox_to_anchor=(0.5, -0.02),
           handletextpad=0.1, columnspacing=0.6, borderaxespad=0)
axA.plot([-2.75], [2.7], "o", ms=7, mfc="w", mec="k", mew=0.7)
axA.plot([-2.75], [2.7], ".", ms=2, c="k")
axA.text(-2.45, 2.7, "$B_0$, 10 T, out of page", fontsize=6.0, va="center")

# (b) side view: ring vs two lobes, stacked
for y0, lab, zs in ((1.55, "thin ring", (0.0,)), (-1.55, "two lobes", (-ZL, ZL))):
    for z in zs:
        axB.plot([-RC, RC], [y0 + z, y0 + z], color=ORANGE, lw=3.0, solid_capstyle="round")
    axB.scatter([-RC, RC], [y0, y0], s=30, c="k", zorder=4)
    axB.scatter([-RH, RH], [y0, y0], s=15, c="#c51b7d", zorder=4)
    axB.text(-3.2, y0 + max(zs) + 0.45, lab, fontsize=6.8, va="center")
    if len(zs) == 2:
        axB.annotate("", (0.0, y0 + ZL), (0.0, y0 - ZL), arrowprops=dict(arrowstyle="<->", lw=0.6))
        axB.text(0.3, y0 + ZL + 0.28, r"$\pm0.64$ Å", fontsize=6.0, va="bottom", ha="left")
axB.annotate("", (3.9, 0.35), (3.9, -0.35), arrowprops=dict(arrowstyle="-|>", lw=1.0))
axB.text(3.9, -0.55, "$B_0$", fontsize=6.8, ha="center", va="top")
axB.set_xlim(-3.4, 4.4); axB.set_ylim(-3.0, 2.8)
axB.set_aspect("equal"); axB.set_xticks([]); axB.set_yticks([]); axB.grid(False)
axB.set_title("(b) side view of the current")

# (c) kernel
s_pm = np.logspace(np.log10(0.5), 4, 500)
s_t = torch.tensor(s_pm * 1e-12, dtype=F64, device=DEVICE)
kn = net("L2")
with torch.no_grad():
    b_l2 = kn.b(s_t).cpu().numpy()
scale = 1e12 if b_l2.max() < 1e-3 else 1.0
b_l2 = b_l2 * scale
l1 = R["L1"]
b_l1 = l1["k1_pm"] * (s_pm + l1["lam"] * l1["k2_pm"]) / (s_pm + l1["k2_pm"]) ** 2
b_cmh = KAPPA_WIRE / (s_pm + KAPPA_WIRE)
axC.loglog(s_pm, s_pm * b_cmh, color="k", lw=1.2, ls=":", label="CMH-ML, wire $\\kappa$")
axC.loglog(s_pm, s_pm * b_l1, color=GREY, lw=1.5, label="L1")
axC.loglog(s_pm, s_pm * b_l2, color=GREEN, lw=1.9, label="L2")
axC.set(xlabel="separation $s$ (pm)", ylabel="$s\\,b(s)$ (pm)", xlim=(0.5, 1e4), ylim=(0.3, 20))
axC.set_title("(c) kernel $b(s)$")
axC.legend(loc="lower right", fontsize=6.2)
axC.grid(False)

# (d) fitted channels: distance from target in tolerances
stages = [("CMH-ML", "0.5", 0.80, 45.2), ("L1", GREY, 3.50, 136.5), ("L2", GREEN, 7.36, 128.4)]
meas = (7.36, 128.37); br = (0.30, 5.0)
xs = np.arange(2)
for i, (lab, col, h, c) in enumerate(stages):
    col = "0.75" if lab == "CMH-ML" else col
    dev = [(h - meas[0]) / br[0], (c - meas[1]) / br[1]]
    axD.bar(xs + (i - 1) * 0.26, dev, 0.24, color=col, ec="k", lw=0.4, label=lab)
    for x, v in zip(xs + (i - 1) * 0.26, dev):
        txt = f"{v:+.1f}".replace("-", "−") if abs(v) > 0.05 else "0"
        axD.annotate(txt, (x, v), ha="center", va="top" if v < -0.05 else "bottom",
                     xytext=(0, -2 if v < -0.05 else 2), textcoords="offset points", fontsize=6.0)
axD.axhspan(-1, 1, color="k", alpha=0.12, lw=0)
axD.axhline(0, color="k", lw=0.6)
axD.set_xticks(xs, ["$\\delta^1$H", "$\\delta^{13}$C"])
axD.set_ylim(-28, 8)
axD.set_ylabel("(model − measured) / tolerance")
axD.set_title("(d) fitted: benzene shifts")
axD.legend(loc="lower right", fontsize=6.2, ncol=1)
axD.grid(False)
axD.text(0.5, 4.6, "grey band: within one tolerance", fontsize=5.8, ha="center", va="bottom")

# (e) predicted channels: value / measured
chan = [("plasma\nB", 0.33 / 0.35), ("benzene\n$\\Delta\\chi$", -0.37 / -1.036),
        ("C$_6$F$_6$\n$\\Delta\\chi$", -0.50 / -0.627)]
band = [0.10, 0.04 / 1.036, 0.0229 / 0.627]
xs = np.arange(3)
axE.bar(xs, [v for _, v in chan], 0.55, color=GREEN, ec="k", lw=0.4)
axE.bar(xs, [1] * 3, 0.55, fc="none", ec="k", lw=0.6, ls="--")
axE.errorbar(xs, [1] * 3, yerr=band, fmt="none", ecolor="maroon", capsize=3, elinewidth=1.1)
for x, (_, v) in zip(xs, chan):
    axE.annotate(f"{v:.2f}", (x, v / 2), ha="center", va="center",
                 textcoords="offset points", fontsize=6.6, color="w", fontweight="bold")
axE.set_xticks(xs, [c for c, _ in chan])
axE.set_ylim(0, 1.3)
axE.set_ylabel("L2 / measured")
axE.set_title("(e) predicted, not fitted")
axE.grid(False)

save(fig, "fig_cmhml_molecule")
