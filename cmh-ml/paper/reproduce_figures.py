"""Redraw every figure of the paper into images/ from the stored results in data/.

    python paper/reproduce_figures.py            # figures only (about a minute)
    python paper/reproduce_figures.py --compute  # first recompute the stored results (CPU: hours for the ribbon)

The ribbon-width scan (ESI) is recomputed separately, preferably on a GPU:
    python model/gnr_width.py --rows 7 19 43 82 124 163 250 325 --device cuda
"""
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
COMPUTE = ["plasma_kernel_run.py", "run_field_maps.py", "l2_vs_bs_consequences.py", "gnr_wire.py",
           "molecular_tests_levels.py"]
FIGURES = {
    "make_production_figures.py": "fig_production_wires (Cu wire)",
    "plot_molecule_l2.py": "fig_cmhml_molecule (benzene model, L2)",
    "plot_stage_scorecard.py": "fig_cmhml_stages (all stages, all channels)",
    "plot_field_maps.py": "fig_cmhml_heatmap (benzene field maps)",
    "plot_l2_consequences.py": "fig_cmhml_consequences (L2 vs Biot-Savart)",
    "plot_gnr_wire.py": "fig_gnr_wire (7-AGNR)",
    "plot_gnr_width_L2_vs_BS.py": "ESI fig_gnr_width_L2_vs_BS (ribbon width)",
    "plot_plasma_heatmap.py": "ESI fig_cmhml_plasma_heatmap (Weibel plasma)",
}

if __name__ == "__main__":
    if "--compute" in sys.argv:
        for s in COMPUTE:
            print(f"\n=== {s}", flush=True)
            subprocess.run([sys.executable, str(HERE / s)], check=True, cwd=HERE)
    for s, what in FIGURES.items():
        print(f"=== {what}", flush=True)
        subprocess.run([sys.executable, str(HERE / s)], check=True, cwd=HERE)
    print("\nfigures written to", HERE.parent / "images")
