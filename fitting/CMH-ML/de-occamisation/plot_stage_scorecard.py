"""Scorecard of the four CMH-ML iterations L0--L3.

Rows are stages, columns are channels. Each cell gives the stage's value, how
far it is from the measured value or diagnostic reference. The dilute-plasma
column reports the homogeneous response relative to Biot--Savart. Dashed cells
were fitted at that stage; the
other cells were not fitted.

The k-rule NMR values are interpolated from the kappa scan (cmh_ml_learn.Forward);
the L1--L3 values are the exact ones of Table tab:levels."""

import os

import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

import paperstyle

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "papers", "paper_1_NewKernel", "images", "fig_cmhml_stages")

import json
PK = json.load(open(os.path.join(HERE, "results", "cmh_ml_v1", "plasma_kernel.json")))
MEAS = {"H": 7.36, "C": 128.37, "wire": 0.60, "plasma": 1.0}
BRACKET = {"H": 0.30, "C": 5.0}
COLS = [("H", "$\\delta^1$H\n(ppm)"), ("C", "$\\delta^{13}$C\n(ppm)"), ("wire", "30 nm wire\n(RMS %)"),
        ("plasma", "response\n$B_{\\rm CMH}/B_{\\rm BS}$")]
STAGES = [
    ("L0 ($k$ rule)", "fitted: wire", {"wire"},
     {"H": 0.80, "C": 45.2, "wire": 0.62, "plasma": PK["CMH-ML_PIC"]["ratio"]}),
    ("L1", "fitted: wire, NMR", {"H", "C", "wire"},
     {"H": 3.50, "C": 136.5, "wire": 0.70, "plasma": PK["L1_PIC"]["ratio"]}),
    ("L2", "fitted: wire, NMR", {"H", "C", "wire"},
     {"H": 7.36, "C": 128.4, "wire": 0.60, "plasma": PK["L2_PIC"]["ratio"]}),
    ("L3", "fitted: wire, NMR", {"H", "C", "wire"},
     {"H": 7.360, "C": 128.369, "wire": 0.6209, "plasma": PK["L3_PIC"]["ratio"]}),
]

STATUS = {  # symbol, label, fill tint, symbol ink
    "good": ("✓", "consistent", "#e2f3e2", "#0a7f0a"),
    "part": ("~", "partial", "#fdefcf", "#9a6a00"),
    "off": ("✗", "off", "#f7dddd", "#b02a2a"),
}


def verdict(ch, v):
    """Return (status, deviation text) for value v in channel ch."""
    m = MEAS[ch]
    if ch in BRACKET:
        n = abs(v - m) / BRACKET[ch]
        return ("good" if n <= 1 else "part" if n <= 2 else "off"), f"{n:.1f}× tol."
    if ch == "wire":
        return ("good" if v <= 0.75 else "off"), f"floor +{v - m:.2f}"
    if ch == "plasma":
        d = abs(v - 1.0)
        delta = 100 * (v - 1)
        if abs(delta) < 0.05:
            delta = 0.0
        return ("good" if d <= 0.03 else "part" if d <= 0.10 else "off"), f"{delta:+.1f}% vs BS"
    raise ValueError(f"unknown channel: {ch}")


def fmt(ch, v):
    if ch == "plasma":
        return f"{v:.3f}"
    return f"{v:.2f}" if ch in ("H", "wire") else f"{v:.1f}"


def main():
    paperstyle.apply()
    nrow, ncol = len(STAGES) + 1, len(COLS)
    lab_w, cw, rh, gap = 1.4, 1.0, 0.62, 0.05
    fig, ax = plt.subplots(figsize=(paperstyle.FULL_WIDTH_IN, 3.15))
    ax.set_xlim(0, lab_w + ncol * cw)
    ax.set_ylim(-0.95, nrow * rh + 0.45)
    ax.invert_yaxis()
    ax.axis("off")

    # channel headers, grouped
    for j, (_, name) in enumerate(COLS):
        ax.text(lab_w + (j + 0.5) * cw, -0.06, name, ha="center", va="bottom", fontsize=paperstyle.TICK,
                linespacing=1.1)
    for j0, j1, name in [(0, 2, "NMR shifts"), (2, 3, "Cu wire"), (3, 4, "dilute plasma")]:
        x0, x1 = lab_w + j0 * cw + gap, lab_w + j1 * cw - gap
        ax.plot([x0, x1], [-0.62, -0.62], color="#555555", lw=0.6)
        ax.text((x0 + x1) / 2, -0.66, name, ha="center", va="bottom", fontsize=paperstyle.NOTE,
                color="#444444")

    for i, (stage, fitnote, fitted, vals) in enumerate(STAGES):
        y = i * rh
        ax.text(0.04, y + rh * 0.40, stage, ha="left", va="center", fontsize=paperstyle.LABEL, weight="bold")
        ax.text(0.04, y + rh * 0.72, fitnote, ha="left", va="center", fontsize=paperstyle.NOTE, color="#555555")
        for j, (ch, _) in enumerate(COLS):
            st, dev = verdict(ch, vals[ch])
            sym, label, tint, ink = STATUS[st]
            x = lab_w + j * cw
            fit = ch in fitted
            ax.add_patch(Rectangle((x + gap, y + gap), cw - 2 * gap, rh - 2 * gap, facecolor=tint,
                                   edgecolor="#333333" if fit else "none", lw=0.8,
                                   ls=(0, (3, 2)) if fit else "-"))
            ax.text(x + 0.12, y + rh * 0.36, sym, ha="center", va="center", fontsize=10, color=ink,
                    weight="bold")
            ax.text(x + 0.24, y + rh * 0.36, fmt(ch, vals[ch]), ha="left", va="center",
                    fontsize=paperstyle.LABEL)
            ax.text(x + 0.24, y + rh * 0.70, dev, ha="left", va="center",
                    fontsize=5.4, color="#444444")

    y = len(STAGES) * rh
    ax.plot([gap, lab_w + ncol * cw - gap], [y + 0.02, y + 0.02], color="#333333", lw=0.7)
    ax.text(0.04, y + rh * 0.45, "Target /\nreference", ha="left", va="center",
            fontsize=paperstyle.LABEL, weight="bold", linespacing=0.9)
    meas_txt = {"H": "7.36 ± 0.30", "C": "128.4 ± 5.0", "wire": "floor 0.60%",
                "plasma": "$B_{\\rm CMH}/B_{\\rm BS}=1$"}
    for j, (ch, _) in enumerate(COLS):
        ax.text(lab_w + (j + 0.5) * cw, y + rh * 0.45, meas_txt[ch], ha="center", va="center",
                fontsize=paperstyle.TICK)

    # legend: verdicts (symbol + label + tint) and fitted vs predicted
    ly, lx = y + rh + 0.08, 0.04
    for st in ("good", "part", "off"):
        sym, label, tint, ink = STATUS[st]
        ax.add_patch(Rectangle((lx, ly - 0.11), 0.22, 0.22, facecolor=tint, edgecolor="none"))
        ax.text(lx + 0.11, ly, sym, ha="center", va="center", fontsize=8, color=ink, weight="bold")
        ax.text(lx + 0.28, ly, label, ha="left", va="center", fontsize=paperstyle.NOTE)
        lx += 0.95
    ax.add_patch(Rectangle((lx, ly - 0.11), 0.22, 0.22, facecolor="white", edgecolor="#333333", lw=0.8,
                           ls=(0, (3, 2))))
    ax.text(lx + 0.28, ly, "fitted at this stage (other cells not fitted)", ha="left", va="center", fontsize=paperstyle.NOTE)

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(f"{OUT}.{ext}", dpi=300, bbox_inches="tight")
    print("wrote", OUT + ".{png,pdf}")


if __name__ == "__main__":
    main()
