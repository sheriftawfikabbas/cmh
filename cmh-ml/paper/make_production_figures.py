"""Wire calibration figure, drawn at print width from the stored refit profiles."""
import _setup  # noqa: F401  (puts model/ on the path)
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import paperstyle

from paths import IMAGES, RESULTS
DATA = RESULTS / "wire_profiles.json"
saved = json.loads(DATA.read_text())
data = saved["results"]
kappa_pm = saved["kappa_m"] * 1e12
paperstyle.apply()
fig, ax = plt.subplots(figsize=(3.4, 2.5))
row = next(r for r in data if abs(r["halfwidth_nm"] - 30) < 1)
bs = np.asarray(row["BS_field_T"])
scale = np.max(np.abs(bs[:, 1]))
x = np.asarray(row["observation_x_nm"]) / row["halfwidth_nm"]
for key, label, colour, ls in [("BS_field_T", "Biot–Savart", "#292929", "-"),
                               ("CMH2_field_T", f"CMH-ML, κ = {kappa_pm:.2f} pm", "#1b9e77", "-")]:
    ax.plot(x, np.asarray(row[key])[:, 1] / scale, label=label, color=colour, ls=ls)
ax.set(xlim=(-3, 0), xlabel="x / wire half-width", ylabel="$B_z$ / peak $|B_z^{\\mathrm{BS}}|$")
ax.set_title("30 nm wire profile")
ax.legend(loc="upper left")
fig.tight_layout(pad=0.5)
fig.savefig(IMAGES / "fig_production_wires.png", dpi=300)
fig.savefig(IMAGES / "fig_production_wires.pdf")
