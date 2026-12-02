"""Field of the infinite 7-AGNR carrying a current: B_x and B_z across the ribbon, as for the Cu wire."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import paperstyle

HOME = Path(__file__).resolve().parent
RES = HOME / "results" / "cmh_ml_v1"
IMAGES = HOME.parent / "papers" / "paper_1_NewKernel" / "images"
d = np.load(RES / "gnr_wire.npz")
NAMES = ["BS", "L2"]
LABEL = {"BS": "Biot–Savart", "CMH-ML": "L0", "L1": "L1", "L2": "L2", "L2'": "L2$'$", "L3": "L3", "L4": "L4"}
STY = {"BS": ("#292929", "-", 1.8), "CMH-ML": ("0.55", ":", 1.3), "L1": ("#888888", "-", 1.1),
       "L2": ("#1b9e77", "-", 1.5), "L2'": ("#d95f02", "--", 1.4),
       "L3": ("#7570b3", "-", 1.4), "L4": ("#e7298a", "-", 1.6)}
paperstyle.apply()

t = d["t"]
HALF = float(d["half"])
L_CELL, D_CH = 3 * 1.42e-10, 1.09e-10


def ribbon_atoms(n_per=8):
    """C and H positions (units of the half-width; x across, y along) and bond segments, n_per periods."""
    c, bonds = d["c"], d["bonds"]
    nb = [[] for _ in c]
    for i, j, m in bonds:
        nb[i].append(c[j] + [0, m * L_CELL, 0]); nb[j].append(c[i] - [0, m * L_CELL, 0])
    hs, own = [], []
    for i, n in enumerate(nb):
        if len(n) == 2:
            out = 2 * c[i] - n[0] - n[1]
            hs.append(c[i] + D_CH * out / np.linalg.norm(out)); own.append(i)
    hs = np.array(hs)
    C, H, seg = [], [], []
    for p in range(-n_per // 2, n_per // 2 + 1):
        sh = np.array([0, p * L_CELL, 0])
        C.append(c + sh); H.append(hs + sh)
        for i, j, m in bonds:
            seg.append([c[i][:2] + sh[:2], c[j][:2] + sh[:2] + [0, m * L_CELL]])
        for h, i in zip(hs, own):
            seg.append([c[i][:2] + sh[:2], h[:2] + sh[:2]])
    return (np.concatenate(C)[:, :2] / HALF, np.concatenate(H)[:, :2] / HALF, np.array(seg) / HALF)


RC, RH, RSEG = ribbon_atoms(n_per=14)


def draw_ribbon(ax):
    """Top view of the ribbon in the grey band: x in data units, same scale along the ribbon."""
    from matplotlib.collections import LineCollection
    from matplotlib.transforms import Affine2D, blended_transform_factory
    bb = ax.get_window_extent()
    sy = (bb.width / 5) / bb.height                 # one half-width along y, in axes fraction
    T = Affine2D().scale(1, sy).translate(0, 0.5) + blended_transform_factory(ax.transData, ax.transAxes)
    ax.add_collection(LineCollection(RSEG, colors="0.75", lw=0.7, transform=T, zorder=1.5))
    # to scale: C-C 1.42 A, C-H 1.09 A; ball radii C 0.30 A, H 0.22 A (in units of the half-width)
    from matplotlib.collections import PatchCollection
    from matplotlib.patches import Circle
    rC, rH = 0.30e-10 / HALF, 0.22e-10 / HALF
    ax.add_collection(PatchCollection([Circle(p, rC) for p in RC], fc="0.62", ec="0.45", lw=0.3,
                                      transform=T, zorder=1.6))
    ax.add_collection(PatchCollection([Circle(p, rH) for p in RH], fc="white", ec="0.45", lw=0.4,
                                      transform=T, zorder=1.6))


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
fig.canvas.draw()                                   # fix the layout, then draw the ribbons to scale
for ax in axes.flat:
    draw_ribbon(ax)
for ext in ("png", "pdf"):
    fig.savefig(IMAGES / f"fig_gnr_wire.{ext}", bbox_inches="tight", dpi=300)
print("wrote fig_gnr_wire")
