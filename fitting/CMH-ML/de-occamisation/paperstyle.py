"""Shared matplotlib style for the figures printed in the manuscript.

Figures are drawn at the printed width (RSC two-column page, 17.5 cm text
width) so that the point sizes below are the sizes on the page."""

import matplotlib.pyplot as plt

FULL_WIDTH_IN = 7.1
TICK, LABEL, TITLE, LEGEND, NOTE = 7.0, 8.0, 8.0, 6.8, 6.8


def apply():
    plt.rcParams.update({
        "font.size": LABEL, "axes.labelsize": LABEL, "axes.titlesize": TITLE,
        "xtick.labelsize": TICK, "ytick.labelsize": TICK,
        "legend.fontsize": LEGEND, "legend.frameon": False,
        "axes.titlelocation": "left", "axes.titlepad": 4,
        "axes.linewidth": 0.7, "xtick.major.width": 0.6,
        "ytick.major.width": 0.6, "xtick.major.size": 3,
        "ytick.major.size": 3, "lines.linewidth": 1.4,
        "axes.grid": True, "grid.alpha": 0.3, "grid.linewidth": 0.5,
        "figure.dpi": 130, "pdf.fonttype": 42,
    })
