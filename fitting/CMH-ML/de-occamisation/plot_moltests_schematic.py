"""Predictions of L2 for a single benzene molecule, against Biot-Savart.

(a) field at the ring centre and (b) effective moment, each for the thin ring
and the two lobes."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import paperstyle

HOME = Path(__file__).resolve().parent
OUT = HOME.parent / "papers" / "paper_1_NewKernel" / "images"
d = json.loads((HOME / "results" / "cmh_ml_v1" / "molecular_tests_levels.json").read_text())["L2"]

L2C = "#1b9e77"
MODELS = [("ring", "thin ring"), ("twolobe", "two lobes")]

paperstyle.apply()
fig = plt.figure(figsize=(3.4, 1.9))
gs = fig.add_gridspec(1, 2, wspace=0.12, left=0.2, right=0.975, bottom=0.24, top=0.87)


def lollipop(ax, key, title, xlab):
    for i, (model, lab) in enumerate(MODELS):
        y = len(MODELS) - 1 - i
        v = d[model]["isolated"][key]
        ax.plot([1, v], [y, y], color=L2C, lw=1.4, solid_capstyle="butt")
        ax.plot(v, y, "o", ms=6, color=L2C, mec="k", mew=0.4, zorder=3)
        ax.text(v / 1.12, y, f"{v:.2f}", fontsize=paperstyle.NOTE, va="center", ha="right")
    ax.axvline(1, color="k", lw=1.4)
    ax.text(1.06, 1.45, "BS", ha="left", va="center", fontsize=paperstyle.NOTE)
    ax.set_xscale("log"); ax.set_xlim(0.1, 2)
    ax.set_xticks([0.1, 0.3, 1]); ax.set_xticklabels(["0.1", "0.3", "1"])
    ax.minorticks_off()
    ax.set_yticks(range(len(MODELS)))
    ax.set_yticklabels([lab for _, lab in MODELS[::-1]])
    ax.set_ylim(-0.6, len(MODELS) - 0.2)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel(xlab); ax.set_title(title)


lollipop(fig.add_subplot(gs[0, 0]), "centre_over_BS", "(a) centre field", "L2 / BS")
axb = fig.add_subplot(gs[0, 1])
lollipop(axb, "moment_over_physical", "(b) effective moment", r"$m_{\rm eff}/m_{\rm BS}$")
axb.set_yticklabels([])

for ext in ("pdf", "png"):
    fig.savefig(OUT / f"fig_cmhml_moltests.{ext}", dpi=300)
print("wrote", OUT / "fig_cmhml_moltests.pdf")
