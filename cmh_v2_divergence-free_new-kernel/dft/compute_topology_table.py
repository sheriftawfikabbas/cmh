#!/usr/bin/env python3
"""Compute paper_8_quantum's Table tab:topology metrics from CMH/BS NPZ output.

No script for this table exists in the repo; the 4 metrics were reverse-engineered
from cmh_quantum.tex's column definitions and the NPZ grid structure itself
(the molecule sits at the centre of the cubic [0, L] simulation box -- confirmed
by the existing benzene figure's slice plane, x=9.84A, exactly equalling half the
benzene box extent).

    max|B|            : max field magnitude over the full grid (mT)
    |B|_c / max|B|    : field magnitude at the molecular centre, relative to peak
    B_x%              : RMS axial (x) share, 100 * rms(Bx) / rms(|B|)
    r_pk (Angstrom)   : distance from the molecular centre to the peak location
"""
import argparse
import numpy as np


def load_field(npz_path, field_prefix):
    d = np.load(npz_path)
    key = next(k for k in d.files if k.startswith(field_prefix))
    return d["r_m"], d[key]


def topology_row(npz_path, field_prefix):
    r_m, B = load_field(npz_path, field_prefix)
    centre = (r_m.min(axis=0) + r_m.max(axis=0)) / 2.0

    norms = np.linalg.norm(B, axis=1)
    peak_idx = np.argmax(norms)
    max_abs_B = norms[peak_idx]

    centre_idx = np.argmin(np.linalg.norm(r_m - centre, axis=1))
    centre_abs_B = norms[centre_idx]

    r_pk_m = np.linalg.norm(r_m[peak_idx] - centre)
    r_pk_A = r_pk_m * 1e10

    bx_pct = 100.0 * np.sqrt(np.mean(B[:, 0] ** 2)) / np.sqrt(np.mean(norms ** 2))

    return {
        "max_abs_B_mT": max_abs_B * 1e3,
        "centre_over_max": centre_abs_B / max_abs_B,
        "Bx_pct": bx_pct,
        "r_pk_A": r_pk_A,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cmh_npz", required=True)
    ap.add_argument("--bs_npz", required=True)
    ap.add_argument("--label", default="")
    args = ap.parse_args()

    for label, path, prefix in [("BS", args.bs_npz, "B_BS_step"), ("CMH", args.cmh_npz, "B_CMH_step")]:
        row = topology_row(path, prefix)
        print(
            f"{args.label:20s} {label:4s} "
            f"max|B|={row['max_abs_B_mT']:10.4g} mT  "
            f"|B|_c/max|B|={row['centre_over_max']:10.4g}  "
            f"Bx%={row['Bx_pct']:6.2f}  "
            f"r_pk={row['r_pk_A']:6.3f} A"
        )


if __name__ == "__main__":
    main()
