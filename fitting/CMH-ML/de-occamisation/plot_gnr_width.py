"""Width dependence of the field of an infinite armchair graphene nanoribbon carrying 1 uA (gpu_gnr_width results).

(a) far-field B_x at 100 nm and 1 um relative to Biot--Savart, against width;
(b) B_x above the centre at 1 A and 3 A, against width;
(c, d) B_x and B_z across the widest ribbon at a height of one half-width.
Run after copying gpu_gnr_width/results back from the GPU server.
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
STY = {"BS": ("#292929", "-", 1.8, "o"), "CMH-ML": ("0.55", ":", 1.3, "s"), "L1": ("#888888", "-", 1.1, "^"),
       "L2": ("#1b9e77", "-", 1.5, "D"), "L2'": ("#d95f02", "--", 1.4, "v")}
paperstyle.apply()

info = {n: json.loads(res(n, "json").read_text()) for n in ROWS}
rows = sorted(info)
w = np.array([info[n]["width_nm"] for n in rows])
print("widths (nm):", np.round(w, 2))
for n in rows:
    k = info[n]["kernels"]
    print(f"{n:4d} rows {info[n]['width_nm']:6.2f} nm, {len(info[n]['channels'])} channel(s):",
          "  ".join(f"{m} {k[m]['far_ratio']['100nm']:.3f}/{k[m]['far_ratio']['1000nm']:.3f}" for m in NAMES if m in k),
          "| image check", info[n].get("image_check", {}).get("max_rel_change_k"))

fig, axes = plt.subplots(2, 2, figsize=(paperstyle.FULL_WIDTH_IN, 4.6), layout="constrained")
ax = axes[0, 0]
for m in NAMES[1:]:
    c, ls, lw, mk = STY[m]
    for far, fill in (("100nm", c), ("1000nm", "none")):
        ax.plot(w, [info[n]["kernels"][m]["far_ratio"][far] for n in rows], color=c, ls=ls, lw=lw, marker=mk,
                ms=4, mfc=fill, label=LABEL[m] if far == "100nm" else None)
ax.axhline(1, color="k", lw=0.5)
ax.set_xscale("log")
ax.set_xlabel("ribbon width (nm)")
ax.set_ylabel(r"far $B_x$ / Biot–Savart")
ax.set_title("(a) far field (filled 100 nm, open 1 µm)")
ax.legend(fontsize=6.2, handlelength=1.8)
ax = axes[0, 1]
for m in NAMES:
    c, ls, lw, mk = STY[m]
    for key, fill in (("z1A", c), ("z3A", "none")):
        ax.plot(w, [info[n]["kernels"][m][key]["Bx_centre_uT"] / 1e3 for n in rows], color=c, ls=ls, lw=lw,
                marker=mk, ms=4, mfc=fill, label=LABEL[m] if key == "z1A" else None)
ax.axhline(0, color="k", lw=0.5)
ax.set_xscale("log")
ax.set_xlabel("ribbon width (nm)")
ax.set_ylabel(r"$B_x$ above the centre (mT)")
ax.set_title("(b) centre field (filled 1 Å, open 3 Å)")
wide = rows[-1]
d = np.load(res(wide, "npz"))
t = d["t"]
for col, (comp, cname) in enumerate(((0, "x"), (2, "z"))):
    ax = axes[1, col]
    ax.axvspan(0, 1, color="0.93", lw=0)
    ax.axhline(0, color="k", lw=0.5)
    for m in NAMES:
        c, ls, lw, _ = STY[m]
        ax.plot(t, d[f"{m}_zhalf"][:, comp] * 1e6, color=c, ls=ls, lw=lw, label=LABEL[m])
    ax.set_xlim(0, 5)
    ax.set_xlabel("$x$ / ribbon half-width")
    ax.set_ylabel(fr"$B_{cname}$ (µT)")
    ax.set_title(f"({'cd'[col]}) $B_{cname}$, {info[wide]['width_nm']:.1f} nm ribbon, one half-width above")
for ext in ("png", "pdf"):
    fig.savefig(IMAGES / f"fig_gnr_width.{ext}", bbox_inches="tight", dpi=300)
print("wrote fig_gnr_width")
