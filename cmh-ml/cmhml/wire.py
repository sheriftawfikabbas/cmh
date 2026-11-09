"""Infinite Cu wire (square lattice of ions and conduction electrons): field across the surface.

CMH-ML:  B = kappa M p(kappa).   L1, L2, L2':  B = k1 M p(kappa_k = k2), since their far tail is k1/s.
R is the half-width in lattice columns (0.15 nm each); the paper uses R = 200 (30 nm).
"""
import json
from functools import lru_cache

import numpy as np

import wire_lattice as wl
from fit_correlation_kappa import WireProfile
from paths import RESULTS


@lru_cache(maxsize=4)
def _profile(R, NK, points):
    return WireProfile(wl.prepare_tables(R, NK, include_sampled=False), points=points)


def wire_profile(kernel, R=30, NK=256, points=200):
    """x (nm; x < 0 is outside the wire, 0 is the centre) with Bz and Bx (T), CMH and Biot-Savart."""
    prof = _profile(R, NK, points)
    B = prof.field(kernel.kappa_k) * (kernel.k1 / kernel.kappa_k)
    m = prof.metrics(B)
    return dict(kernel=kernel.name, R=R, halfwidth_nm=R * wl.H * 1e9, x_nm=prof.x * 1e9,
                Bz_CMH_T=B[:, 1], Bz_BS_T=prof.bs[:, 1], Bx_CMH_T=B[:, 0], Bx_BS_T=prof.bs[:, 0],
                amplitude_vs_BS=m["amplitude"], correlation_with_BS=m["correlation"])


def paper_wire_profile():
    """The stored 30 nm CMH-ML profile of the paper (R = 200, NK = 512)."""
    saved = json.loads((RESULTS / "wire_profiles.json").read_text())
    row = next(r for r in saved["results"] if abs(r["halfwidth_nm"] - 30) < 1)
    return dict(kernel="CMH-ML", halfwidth_nm=row["halfwidth_nm"], x_nm=np.asarray(row["observation_x_nm"]),
                Bz_CMH_T=np.asarray(row["CMH2_field_T"])[:, 1], Bz_BS_T=np.asarray(row["BS_field_T"])[:, 1])
