"""Plot the saved CMH-ML fit diagnostics and cross-evaluate both wire grids."""

import argparse
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

project = Path(__file__).resolve().parent
shared = project.parent / "CMH-ML" / "de-occamisation"
sys.path.insert(0, str(shared))
from cmh_ml_learn import SIG_SYS, TARGETS, WireChannel

study = project / "results"
history = shared / "results" / "cmh_ml_v1"
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--out", type=Path, default=study / "plots")
out = parser.parse_args().out
run_dirs = (history / "ml", study / "ml_base", study / "ml_ae", study / "ml_aefix")
names = ("Preprint", "Base", "AE", "AE fixed ref.")
runs = [json.loads((run / "kernel_net_joint_joint.json").read_text())["best"] for run in run_dirs]
grids = (
    WireChannel(history / "wire_k1k2_grid.json"),
    WireChannel(study / "wire_k1k2_grid_cu_ae.json"),
)
wire_rms = np.array([
    [100 * np.sqrt(grid.cost(run["diag"]["k1_pm"], run["diag"]["k2_pm"])) for run in runs]
    for grid in grids
])

plt.rcParams.update({
    "font.size": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.titleweight": "bold",
    "axes.labelcolor": "#334155",
    "xtick.color": "#334155",
    "ytick.color": "#334155",
    "pdf.fonttype": 42,
})
blue, orange, green = "#245d91", "#bd551f", "#218477"
y = np.arange(len(names))
fig, axes = plt.subplots(2, 2, figsize=(11.0, 6.7), sharey=True)
fig.subplots_adjust(left=.145, right=.965, top=.86, bottom=.135, wspace=.28, hspace=.68)
fig.suptitle("CMH-ML benchmark comparison", x=.145, y=.965, ha="left", fontsize=19, weight="bold")

for ax in axes.flat:
    ax.set_yticks(y, names)
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(len(names) - .49, -.51)
    ax.set_axisbelow(True)
    ax.grid(axis="y", alpha=.22)

for ax, nucleus, scale, unit in (
    (axes[0, 0], "1H", 1e6, r"$10^{-6}$ ppm"),
    (axes[0, 1], "13C", 1e3, r"$10^{-3}$ ppm"),
):
    residuals = [run["z"][f"d{nucleus}"] * SIG_SYS[nucleus] * scale for run in runs]
    ax.axvline(0, color=".65", linewidth=1)
    ax.scatter(residuals, y, color=green, s=45, zorder=3)
    ax.set_title(rf"Benzene $^{{{nucleus[:-1]}}}\mathrm{{{nucleus[-1]}}}$ shift", loc="left", pad=8)
    ax.set_xlabel(f"Residual from {TARGETS[nucleus]:g} ppm ({unit})")
    ax.margins(x=.14)

axes[0, 0].set_xticks([-15, -10, -5, 0, 5])

ax = axes[1, 0]
ax.axvspan(-1, 1, color="#e7eef6")
ax.axvline(0, color=".65", linewidth=1)
ax.scatter([run["z"]["dChi_benzene"] for run in runs], y - .12, color=blue,
           s=45, label="Benzene (fitted)", zorder=3)
ax.scatter([run["holdout"] for run in runs], y + .12, color=orange,
           s=46, marker="D", label=r"$\mathrm{C_6F_6}$ (holdout)", zorder=3)
ax.set_title("Magnetic susceptibility", loc="left", pad=8)
ax.set_xlabel(r"Signed residual ($\sigma$)")
ax.set_xlim(-9, 22)
ax.legend(loc="lower right", fontsize=8, frameon=False, handletextpad=.2)

ax = axes[1, 1]
ax.scatter(wire_rms[0], y - .12, color=blue, s=45, label=r"$Z_\mathrm{eff}$ Cu grid", zorder=3)
ax.scatter(wire_rms[1], y + .12, color=orange, s=46, marker="D",
           label="All-electron Cu grid", zorder=3)
ax.set_title("Copper wire calibration", loc="left", pad=8)
ax.set_xscale("log")
ax.set_xlim(.42, 90)
ax.set_xticks([.5, 1, 2, 5, 10, 20, 50], ["0.5", "1", "2", "5", "10", "20", "50"])
ax.set_xlabel("Relative RMS against Oseen (%)")
ax.legend(loc="lower left", fontsize=8, frameon=False, handletextpad=.2)
fig.text(.145, .040, "NMR residuals are far below the fit uncertainties. Each wire grid is evaluated at all four parameter pairs.",
         color="#475569", fontsize=9)

out.mkdir(parents=True, exist_ok=True)
stem = out / "benchmark_comparison_preprint_vs_refits"
fig.savefig(stem.with_suffix(".png"), dpi=190)
fig.savefig(stem.with_suffix(".pdf"))
print("Wire RMS (%)  |  Zeff Cu  |  All-electron Cu")
for name, zeff, ae in zip(names, *wire_rms):
    print(f"{name:13} | {zeff:8.4f} | {ae:15.4f}")
print(f"Wrote {stem}.png and {stem}.pdf")
