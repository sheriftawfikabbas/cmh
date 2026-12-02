"""Locations of the shipped data and of the figure output folder."""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
KERNELS = DATA / "kernels"          # kernel_net_<run>.{json,pt}: L1, L2, L2' weights
RESULTS = DATA / "results"          # stored outputs of the paper's compute scripts
GNR_WIDTH = DATA / "gnr_width"      # ribbon-width scan (one json + npz per width)
IMAGES = ROOT / "images"            # figures written by paper/
for _d in (RESULTS, GNR_WIDTH, IMAGES):
    _d.mkdir(parents=True, exist_ok=True)
