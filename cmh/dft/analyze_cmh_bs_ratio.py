#!/usr/bin/env python3
"""Compare CMH and Biot-Savart fields computed from the same TDDFT current
density, for every molecule with completed cmh_octopus.py output.

Both B_CMH_step_* and B_BS_step_* in the paired .npz files are evaluated on
the identical observation grid from the identical Octopus current-density
snapshot: B_CMH already carries the physical 1/c^2 coupling internally
(compute_Cw in cmh_octopus.py divides by c**2 in SI units before the kernel
is applied), and B_BS uses the standard mu0/(4pi) Biot-Savart prefactor. No
extra normalisation of either field is needed or applied here.

This is a cross-check of CMH's characteristic suppression relative to
Biot-Savart against real, independently-computed electron current densities
(real-space DFT, not the Hueckel tight-binding ring model used elsewhere in
this repository) -- not a validation of the specific NICS/NV-magnetometry
predictions, since these TDDFT runs are transient laser-pulse excitations
(6.9, 5.5, ... eV pump pulses), not the steady persistent ring current under
a static external field that the Hueckel model represents.

Usage:
    python3 analyze_cmh_bs_ratio.py
    python3 analyze_cmh_bs_ratio.py --out results_v4/cmh_bs_ratio.csv
"""
from __future__ import annotations

import argparse
import csv
import glob
from pathlib import Path

import numpy as np

MOLECULES = {
    "benzene": "02_benzene_C6H6",
    "naphthalene": "03_naphthalene_C10H8",
    "anthracene": "07_anthracene_C14H10",
    "fullerene_C60": "09_fullerene_C60",
    "annulene10": "10_annulene_C10H10",
    "annulene18": "11_annulene_C18H18",
}


def load_pair(folder: str) -> tuple[np.ndarray, np.ndarray] | None:
    base = Path("octopus_10p1_samples") / folder / "td" / "cmh_npz"
    cmh_files = sorted(f for f in glob.glob(str(base / "B_CMH_*.npz")) if not f.endswith("_biot.npz"))
    biot_files = sorted(glob.glob(str(base / "B_CMH_*_biot.npz")))
    if not cmh_files or not biot_files:
        return None
    cmh = np.load(cmh_files[0])
    bs = np.load(biot_files[0])
    key_c = next(k for k in cmh.keys() if k.startswith("B_CMH_step"))
    key_b = next(k for k in bs.keys() if k.startswith("B_BS_step"))
    return cmh[key_c], bs[key_b]


def analyze(B_cmh: np.ndarray, B_bs: np.ndarray) -> dict[str, float]:
    mag_cmh = np.linalg.norm(B_cmh, axis=1)
    mag_bs = np.linalg.norm(B_bs, axis=1)
    ratio_max = float(mag_cmh.max() / mag_bs.max())
    mask = mag_bs > 0.01 * mag_bs.max()
    ratio_mean = float(np.mean(mag_cmh[mask] / mag_bs[mask]))
    return {
        "n_points": len(mag_bs),
        "max_B_CMH_T": float(mag_cmh.max()),
        "max_B_BS_T": float(mag_bs.max()),
        "ratio_max_over_max": ratio_max,
        "ratio_mean_near_bs_peak": ratio_mean,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=Path("results_v4/cmh_bs_ratio.csv"))
    args = ap.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)

    rows = []
    for name, folder in MOLECULES.items():
        pair = load_pair(folder)
        if pair is None:
            print(f"[SKIP] {name}: no completed cmh_octopus.py output")
            continue
        B_cmh, B_bs = pair
        stats = analyze(B_cmh, B_bs)
        row = {"molecule": name, **stats}
        rows.append(row)
        print(f"[{name:14s}] n={stats['n_points']:>8d}  "
              f"max|B_CMH|={stats['max_B_CMH_T']:.3e} T  max|B_BS|={stats['max_B_BS_T']:.3e} T  "
              f"ratio(max/max)={stats['ratio_max_over_max']:.3e}  "
              f"ratio(mean,BS>1%max)={stats['ratio_mean_near_bs_peak']:.3e}")

    with args.out.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\n[OK] Wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
