"""Benzene B_z heatmaps (plane through the ring axis): Biot-Savart, CMH-ML, L1, L2.

Data from run_field_maps.py (valence partners, vacuum, point-limit curl with each kernel).
"""
import _setup  # noqa: F401  (puts model/ on the path)
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import SymLogNorm
from matplotlib.patches import Circle

import paperstyle

HOME = Path(__file__).resolve().parent
from paths import IMAGES, RESULTS
GREEN, GREY, ORANGE = "#1b9e77", "#888888", "#d95f02"
d = np.load(RESULTS / "benzene_field_maps.npz")
x = d["x"] * 1e10                                           # angstrom
n = len(x); c = n // 2
B0 = abs(d["bs"][c, c, 2])                                  # |B_BS| at the ring centre
paperstyle.apply()

fig = plt.figure(figsize=(paperstyle.FULL_WIDTH_IN, 4.8), layout="constrained")
outer = fig.add_gridspec(2, 1, height_ratios=[1.0, 0.9])
gs = outer[0].subgridspec(1, 5, width_ratios=[1, 1, 1, 1, 0.06])
gb = outer[1].subgridspec(1, 2)
names = [("bs", "(a) Biot–Savart"), ("CMH-ML", "(b) CMH-ML"), ("L1", "(c) L1"), ("L2", "(d) L2")]
norm = SymLogNorm(linthresh=0.05, vmin=-6, vmax=6, base=10)
for j, (k, title) in enumerate(names):
    ax = fig.add_subplot(gs[0, j], sharey=(fig.axes[0] if j else None))
    f = d[k][..., 2] / B0
    im = ax.pcolormesh(x, x, f.T, cmap="RdBu_r", norm=norm, shading="auto", rasterized=True)
    ax.set_aspect("equal")
    ax.set_title(title)
    ax.set_xlabel("$x$ (Å)")
    if j == 0:
        ax.set_ylabel("$z$ (Å)")
    else:
        ax.tick_params(labelleft=False)
    for xs in (-1.40, 1.40):
        ax.plot(xs, 0, "o", ms=3.2, mfc="k", mec="w", mew=0.4)
    for xs in (-2.49, 2.49):
        ax.plot(xs, 0, "o", ms=2.2, mfc="#c51b7d", mec="w", mew=0.3)
    ax.grid(False)
cb = fig.colorbar(im, cax=fig.add_subplot(gs[0, 4]))
cb.set_ticks([-1, -0.1, 0, 0.1, 1])
cb.set_ticklabels(["−1", "−0.1", "0", "0.1", "1"])
cb.ax.minorticks_off()
cb.set_label(r"$B_z/|B_{\mathrm{BS}}(0)|$")

axE = fig.add_subplot(gb[0, 0])
axF = fig.add_subplot(gb[0, 1])
sty = {"bs": ("k", "-", "Biot–Savart"), "CMH-ML": ("0.55", ":", "CMH-ML"), "L1": (GREY, "-", "L1"), "L2": (GREEN, "-", "L2")}
pos = x[c:]
for k, (col, ls, lab) in sty.items():
    ax_prof = np.abs(d[k][c, c:, 2]) / B0
    axE.plot(pos, ax_prof, color=col, ls=ls, lw=1.6 if k == "L2" else 1.2, label=lab)
    if k != "bs":
        r = d[k][c, c:, 2] / d["bs"][c, c:, 2]
        axF.plot(pos, r, color=col, ls=ls, lw=1.6 if k == "L2" else 1.2, label=lab)
axE.set_xlabel("height $z$ above the ring centre (Å)"); axE.set_ylabel(r"$|B_z|/|B_{\mathrm{BS}}(0)|$ on the axis")
axE.set_title("(e) field on the ring axis"); axE.legend(loc="upper right"); axE.set_yscale("log"); axE.set_ylim(2e-3, 2)
axE.grid(False)
axF.axhline(1, color="k", lw=0.6)
axF.set_xlabel("height $z$ above the ring centre (Å)"); axF.set_ylabel("model / Biot–Savart")
axF.set_title("(f) ratio to Biot–Savart on the axis"); axF.set_yscale("log"); axF.set_ylim(0.02, 3); axF.grid(False)
for ext in ("png", "pdf"):
    fig.savefig(IMAGES / f"fig_cmhml_heatmap.{ext}", bbox_inches="tight", dpi=300)
print("wrote fig_cmhml_heatmap")
