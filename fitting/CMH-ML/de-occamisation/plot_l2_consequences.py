"""Where the fitted kernels depart from Biot--Savart: benzene field on the ring axis and in the ring plane.

Data from l2_vs_bs_consequences.py.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import paperstyle

HOME = Path(__file__).resolve().parent
RES = HOME / "results" / "cmh_ml_v1"
IMAGES = HOME.parent / "papers" / "paper_1_NewKernel" / "images"
b = np.load(RES / "l2_vs_bs_consequences.npz")
NAMES = ["CMH-ML", "L1", "L2", "L2'"]
LABEL = {"CMH-ML": "L0", "L1": "L1", "L2": "L2", "L2'": "L2$'$"}
STY = {"CMH-ML": ("0.55", ":"), "L1": ("#888888", "-"), "L2": ("#1b9e77", "-"), "L2'": ("#d95f02", "--")}
paperstyle.apply()

fig, (axg, axh) = plt.subplots(1, 2, figsize=(3.4, 2.3), layout="constrained")
z = b["z"] * 1e10
x = b["x"] * 1e10
mz = z > 0.05
mx = x > 3.0
for n in NAMES:
    col, ls = STY[n]
    lw = 1.5 if n in ("L2", "L2'") else 1.1
    axg.plot(z[mz], b[f"{n}_axis"][mz] / b["BS_axis"][mz], color=col, ls=ls, lw=lw, label=LABEL[n])
    axh.plot(x[mx], b[f"{n}_inplane"][mx] / b["BS_inplane"][mx], color=col, ls=ls, lw=lw, label=LABEL[n])
for a, t, xl in ((axg, "(a) ring axis", "height $z$ (Å)"),
                 (axh, "(b) ring plane, along C–H", "distance from centre (Å)")):
    a.axhline(1, color="k", lw=0.6)
    a.axhline(0, color="k", lw=0.4, ls=":")
    a.axvline(100, color="0.6", lw=0.6, ls="--")
    a.set_xscale("log")
    a.set_yscale("symlog", linthresh=0.1, linscale=0.6)
    a.set_xlabel(xl)
    a.set_title(t)
    a.grid(False)
axg.set_ylabel("model / Biot–Savart")
axg.set_xlim(0.1, 1000)
axg.set_ylim(-3, 3)
axh.set_xlim(3, 1000)
axh.set_ylim(-10, 10)
axg.legend(loc="lower left", fontsize=5.8, handlelength=1.6)
for ext in ("png", "pdf"):
    fig.savefig(IMAGES / f"fig_cmhml_consequences.{ext}", bbox_inches="tight", dpi=300)
print("wrote fig_cmhml_consequences")
