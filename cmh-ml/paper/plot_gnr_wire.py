"""Field of the infinite 7-AGNR carrying a current: B_x and B_z across the ribbon, as for the Cu wire."""
import _setup  # noqa: F401  (puts model/ on the path)
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import paperstyle

HOME = Path(__file__).resolve().parent
from paths import RESULTS as RES, IMAGES
d = np.load(RES / "gnr_wire.npz")
NAMES = ["BS", "CMH-ML", "L1", "L2", "L2'"]
LABEL = {"BS": "Biot–Savart", "CMH-ML": "CMH-ML", "L1": "L1", "L2": "L2", "L2'": "L2$'$"}
STY = {"BS": ("#292929", "-", 1.8), "CMH-ML": ("0.55", ":", 1.3), "L1": ("#888888", "-", 1.1),
       "L2": ("#1b9e77", "-", 1.5), "L2'": ("#d95f02", "--", 1.4)}
paperstyle.apply()

t = d["t"]
fig, axes = plt.subplots(2, 2, figsize=(paperstyle.FULL_WIDTH_IN, 4.4), sharex=True, layout="constrained")
for col, (key, h) in enumerate((("z1A", 1), ("z3A", 3))):
    for row, (comp, cname) in enumerate(((0, "x"), (2, "z"))):
        ax = axes[row, col]
        ax.axvspan(0, 1, color="0.93", lw=0)
        ax.axhline(0, color="k", lw=0.5)
        for n in NAMES:
            colr, ls, lw = STY[n]
            ax.plot(t, d[f"{n}_{key}"][:, comp] * 1e3, color=colr, ls=ls, lw=lw, label=LABEL[n])
        ax.set_ylabel(fr"$B_{cname}$ (mT)")
        ax.set_title(f"({'abcd'[2 * row + col]}) $B_{cname}$, {h} Å above the ribbon")
        ax.set_xlim(0, 5)
        ax.grid(False)
        if row == 1:
            ax.set_xlabel("$x$ / ribbon half-width")
        if row == 0 and col == 0:
            ax.legend(loc="upper right", fontsize=6.2, handlelength=1.8)
for ext in ("png", "pdf"):
    fig.savefig(IMAGES / f"fig_gnr_wire.{ext}", bbox_inches="tight", dpi=300)
print("wrote fig_gnr_wire")
