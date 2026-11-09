"""Benzene ring current (six-site Hueckel ring in an applied field B0 along z): induced field.

Sources are the ring carriers plus the valence partners (C cores, H, bond charges); the CMH field is
the curl of their correlation potentials, B = sum_i w_i c(s) p_i x s^. The Biot-Savart reference is
the same current on a circular loop of radius 1.40 A.
"""
from functools import lru_cache

import numpy as np

import cmh2_molecular as cm
import model2_benzene as mb
from cmh_field_kernel import point_field

R_RING_A = mb.R_RING * 1e10


@lru_cache(maxsize=16)
def _sources(kappa_k, B0):
    I = mb.huckel_current(B0)
    m = mb.build("valence", I)
    return I, mb.run_cmh2(m, None, kappa=kappa_k)["src"]


def benzene_field(kernel, points_A, B0=10.0):
    """points_A: (N, 3) observation points in angstrom (ring in the xy plane, centred at 0)."""
    obs = np.atleast_2d(np.asarray(points_A, float)) * 1e-10
    I, (pos, pot, w) = _sources(kernel.kappa_k, B0)
    return dict(kernel=kernel.name, B0_T=B0, ring_current_A=I,
                B_CMH_T=point_field(obs, pos, pot, w, kernel.c), B_BS_T=cm.bs_loop(obs, I, mb.R_RING))


def benzene_axis(kernel, z_A=None, B0=10.0):
    """Induced B_z along the ring axis, also as shielding sigma = -B_z/B0 in ppm."""
    z = np.geomspace(0.05, 20, 80) if z_A is None else np.asarray(z_A, float)
    r = benzene_field(kernel, np.stack([0 * z, 0 * z, z], 1), B0)
    return dict(r, z_A=z, Bz_CMH_T=r["B_CMH_T"][:, 2], Bz_BS_T=r["B_BS_T"][:, 2],
                sigma_CMH_ppm=-1e6 * r["B_CMH_T"][:, 2] / B0, sigma_BS_ppm=-1e6 * r["B_BS_T"][:, 2] / B0)


def benzene_map(kernel, half_A=6.0, n=61, plane="xz", B0=10.0):
    """B on a square grid in the xz plane (through the axis) or the xy plane (ring plane)."""
    a = np.linspace(-half_A, half_A, n)
    U, V = np.meshgrid(a, a, indexing="ij")
    pts = np.stack([U, 0 * U, V], -1) if plane == "xz" else np.stack([U, V, 0 * U], -1)
    r = benzene_field(kernel, pts.reshape(-1, 3), B0)
    return dict(r, axis_A=a, plane=plane, B_CMH_T=r["B_CMH_T"].reshape(n, n, 3),
                B_BS_T=r["B_BS_T"].reshape(n, n, 3))
