"""Field profiles across infinite armchair graphene nanoribbons of increasing width carrying 1 uA (gpu_gnr_width).

One row per width; columns: B_x and B_z at 1 A above the ribbon, and B_x and B_z at a height of one half-width.
x runs from the centre to five half-widths; the shaded band is the ribbon.
"""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import paperstyle

HOME = Path(__file__).resolve().parent
RESDIRS = [HOME / "gpu_gnr_width" / "results", HOME / "gpu_gnr_width" / "results_wide"]
ROWS = {int(f.stem.split("_")[-1]): f.parent for d in RESDIRS for f in d.glob("gnr_width_*.json")}


def res(n, ext):
    return ROWS[n] / f"gnr_width_{n}.{ext}"
IMAGES = HOME.parent / "papers" / "paper_1_NewKernel" / "images"
NAMES = ["BS", "CMH-ML", "L1", "L2", "L2'"]
LABEL = {"BS": "Biot–Savart", "CMH-ML": "L0", "L1": "L1", "L2": "L2", "L2'": "L2$'$"}
STY = {"BS": ("#292929", "-", 1.8), "CMH-ML": ("0.55", ":", 1.3), "L1": ("#888888", "-", 1.1),
       "L2": ("#1b9e77", "-", 1.5), "L2'": ("#d95f02", "--", 1.4)}
COLS = [("z1A", 0, "x", "1 Å"), ("z1A", 2, "z", "1 Å"), ("zhalf", 0, "x", "one half-width"),
        ("zhalf", 2, "z", "one half-width")]
paperstyle.apply()

rows = sorted(ROWS)
fig, axes = plt.subplots(len(rows), 4, figsize=(paperstyle.FULL_WIDTH_IN, 1.55 * len(rows) + 0.5),
                         sharex=True, layout="constrained")
for r, n in enumerate(rows):
    info = json.loads(res(n, "json").read_text())
    d = np.load(res(n, "npz"))
    t = d["t"]
    for c, (key, comp, cname, hlab) in enumerate(COLS):
        ax = axes[r, c]
        ax.axvspan(0, 1, color="0.93", lw=0)
        ax.axhline(0, color="k", lw=0.5)
        for m in NAMES:
            col, ls, lw = STY[m]
            ax.plot(t, d[f"{m}_{key}"][:, comp] * 1e6, color=col, ls=ls, lw=lw, label=LABEL[m])
        ax.set_xlim(0, 5)
        ax.grid(False)
        ax.tick_params(labelsize=6.5)
        if r == 0:
            ax.set_title(f"$B_{cname}$, {hlab} above", fontsize=8)
        if c == 0:
            ax.set_ylabel(f"{info['width_nm']:.1f} nm\n$B$ (µT)", fontsize=7.5)
        if r == len(rows) - 1:
            ax.set_xlabel("$x$ / half-width", fontsize=7.5)
handles, labels = axes[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, loc="outside upper center", ncol=5, fontsize=7, handlelength=2.2, frameon=False)
for ext in ("png", "pdf"):
    fig.savefig(IMAGES / f"fig_gnr_width_profiles.{ext}", bbox_inches="tight", dpi=300)
print("wrote fig_gnr_width_profiles for rows", rows)
