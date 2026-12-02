"""Assess the proposed correlation-potential assembly of CMH2.

The assessed point assembly has been adopted as production CMH2.
The box-potential helper retains the assessment pair-weight conventions.
It implements the normalized point-distribution limit h_i = delta(r-r_i)
of the proposal, using charges, relative velocities and receiver ranges.
No continuous current density enters the calculation.

With softened distance d = sqrt(r**2 + a**2), F_k(d) = E_2(k*d)/d.
Its spatial curl recovers the existing softened microscopic source.
For point distributions P(r) = sum_i w_i p_i delta(r-r_i), integration
by parts gives B = sum_i w_i curl[K(r-r_i) p_i]. For the existing CMH2
kernel this is kappa*(s+2*kappa)/(s+kappa)**3 * (p_i x s_hat).

At a coincident observation/source point, use the symmetric point-limit
value zero for this contribution. Finite orbital distributions are a
separate, unspecified part of the proposal and may change near fields.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from scipy.special import expn

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "molecules"))
import cmh2_molecular as cm


def radial_potential(distance, screening):
    """F_k(d), including k=0, without subtraction of nearly equal terms."""
    distance = np.asarray(distance, dtype=float)
    screening = np.asarray(screening, dtype=float)
    return expn(2, screening * distance) / distance


def particle_potentials(box, screening, soft, fa=5.0 / 6.0,
                        fa_all=False, pair_budget=2_000_000):
    """p_i = P_i(r_i), with the box_scaling particle/weight conventions.

    The Fermi--Amaldi factor applies within each molecule by default.
    Charges already include carrier quadrature weights; source weights
    enter the subsequent field sum, exactly as in the original code.
    """
    pos, vel, charge = (np.asarray(box[x], float) for x in ("pos", "vel", "q"))
    carrier, molecule = (np.asarray(box[x]) for x in ("car", "mol"))
    screening = np.asarray(screening, float)
    count = len(pos)
    rows = max(1, int(pair_budget // max(count, 1)))
    result = np.zeros_like(pos)
    for start in range(0, count, rows):
        stop = min(start + rows, count)
        delta = pos[start:stop, None, :] - pos[None, :, :]
        distance = np.sqrt(np.sum(delta * delta, axis=-1) + soft * soft)
        del delta
        own = (np.arange(stop - start), np.arange(start, stop))
        distance[own] = 1.0
        coefficient = radial_potential(distance, screening[start:stop, None])
        cc = carrier[start:stop, None] & carrier[None, :]
        if not fa_all:
            cc &= molecule[start:stop, None] == molecule[None, :]
        coefficient *= np.where(cc, fa, 1.0) * charge[None, :]
        coefficient[own] = 0.0
        result[start:stop] = (
            coefficient @ vel
            - vel[start:stop] * coefficient.sum(axis=1)[:, None]
        )
    return cm.PREF_C * cm.QE * result


def field(points, positions, potentials, weights, kappa, pair_budget=2_000_000):
    """Production point field, shared with the molecular and wire paths."""
    return cm.assembly.point_field(points, positions, potentials, weights, kappa, pair_budget)


def moments(positions, potentials, weights, kappa):
    """Closure and moment diagnostics; zero net curl-source is structural.

    integral(P) must vanish to eliminate the 1/r**2 field. An antisymmetric
    first P moment is additionally needed for a pure magnetic-dipole field.
    The reported magnetic moment refers to the leading kappa/s kernel.
    """
    positions = np.asarray(positions, float)
    weighted = np.asarray(potentials, float) * np.asarray(weights, float)[:, None]
    total = weighted.sum(axis=0)
    tensor = positions.T @ weighted
    symmetric = 0.5 * (tensor + tensor.T)
    scale = float(np.linalg.norm(weighted, axis=1).sum())
    tensor_scale = float(np.linalg.norm(tensor))
    return {
        "integral_P_T_m": total.tolist(),
        "relative_P_closure": float(np.linalg.norm(total) / scale) if scale else 0.0,
        "first_P_moment_T_m2": tensor.tolist(),
        "relative_symmetric_first_P_moment": (
            float(np.linalg.norm(symmetric) / tensor_scale) if tensor_scale else 0.0
        ),
        "effective_magnetic_moment_A_m2": (
            2 * np.pi * kappa / cm.MU0 * np.cross(positions, weighted).sum(axis=0)
        ).tolist(),
    }
