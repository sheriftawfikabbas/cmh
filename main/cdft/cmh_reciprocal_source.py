#!/usr/bin/env python3
"""CMH-intrinsic completion via the reciprocal ion source.

The raw Lorentzian CMH kernel has a 1/r far-field term proportional to the
weighted zeroth electron-source moment ``M``. For bounded molecular sources
this term gives infinite field energy. This module implements the fix
documented in ``papers/paper_7_CDFT/energy_divergence.tex`` (Sec. III-IV):
CMH's own source rule ``C = v x E`` is applied symmetrically to *both*
particles in every electron-ion pair, not just to the electron. Each ion
``j`` thereby acquires a "reciprocal source" ``C_j^ion`` from the electrons'
own Coulomb fields. Coulomb reciprocity between the electron field at the
ion and the ion field at the electron then forces the extended source's
total zeroth moment ``M_total = M + M_ion`` to vanish exactly for monovalent
ions (``ion_z == 1``, the default), with no field imported from outside CMH
and no assumed current loop. The completed field is simply CMH's unmodified
kernel applied to this extended point set (electrons + reciprocal ion
points) -- there is no dipole term and no residual split.

For Z != 1 the cancellation is partial: ``M_total = (1 - 1/Z) * M``.

The extended-source sum is the full CMH field, not a far-field multipole
approximation.  It is therefore used at molecular distances as well as in the
far field.  The far-field analysis only explains why the extra source removes
the divergent tail.
"""
from __future__ import annotations

from typing import Optional

import numpy as np

import cmh.kernel as kernel_module
from cmh_molecular_observables import (
    E_CHARGE,
    MolecularConfig,
    ionic_field_from_site,
    paired_cmh_source,
)


def reciprocal_ion_source(
    ion_positions: np.ndarray,
    electron_positions: np.ndarray,
    electron_velocities: np.ndarray,
    electron_weights: np.ndarray,
    config: MolecularConfig,
) -> np.ndarray:
    """Reciprocal ion-side CMH source, eq. (10) of the manuscript.

        C_j^ion = sum_i w_i * g(j,i),  g(j,i) = -v_i x E_i(R_j) * exp(-k s_ij)

    ``E_i`` is electron ``i``'s own Coulomb field (charge -e), evaluated at
    the ion position, using the identical softened/screened functional form
    as the ion field (``ionic_field_from_site`` with ``charge_z=-1.0``) --
    required for the reciprocity relation ``g(j,i) = (q_i/q_j) g(i,j)`` to
    hold exactly. The electron weight sits inside this sum (mirroring how
    ``C_i``'s ion-sum carries no weight, while the electron-sum forming the
    zeroth moment ``M`` does): this is the unique convention under which
    ``M_ion = -(1/Z) * M`` holds to machine precision under arbitrary
    electron-sample subdivision.
    """
    c_ion = np.zeros_like(ion_positions, dtype=float)
    k = config.cmh_screening_inv_m
    for idx in range(electron_positions.shape[0]):
        r_e = electron_positions[idx]
        v_i = electron_velocities[idx]
        w_i = electron_weights[idx]
        e_i = ionic_field_from_site(ion_positions, r_e, config, charge_z=-1.0)
        distance = np.linalg.norm(ion_positions - r_e[None, :], axis=1)
        g_ji = -np.cross(v_i[None, :], e_i) * np.exp(-k * distance)[:, None]
        c_ion += w_i * g_ji
    return c_ion


def zeroth_moment(c_src: np.ndarray, weights: np.ndarray) -> np.ndarray:
    """Weighted zeroth source moment, ``sum_alpha w_alpha * C_alpha``."""
    return np.sum(weights[:, None] * c_src, axis=0)


def intrinsic_multipole(positions: np.ndarray, c_src: np.ndarray, weights: np.ndarray) -> np.ndarray:
    """``N = sum_alpha w_alpha (r_alpha x C_alpha)``; ``m_CMH = N / 2``.

    Origin-independent whenever the corresponding zeroth moment
    (``zeroth_moment(c_src, weights)``) vanishes.
    """
    return np.sum(weights[:, None] * np.cross(positions, c_src), axis=0)


def cmh_source_vectors_extended(
    src: dict[str, np.ndarray], ion_positions: np.ndarray, config: MolecularConfig,
) -> tuple[np.ndarray, np.ndarray]:
    """Build the electron and reciprocal-ion source vectors for Eq. (23)."""
    src_pos = src["positions"]
    weights = src["electron_weights"]
    currents = src["currents"]
    tangents = src["tangents"]
    dl_lengths = np.linalg.norm(src["dl_vecs"], axis=1)
    velocity_scalar = -currents * dl_lengths / (E_CHARGE * np.maximum(weights, 1e-300))
    velocity = velocity_scalar[:, None] * tangents

    c_electron = paired_cmh_source(src_pos, velocity, ion_positions, config)
    c_ion = reciprocal_ion_source(ion_positions, src_pos, velocity, weights, config)
    return c_electron, c_ion


def _source_geometry_extended(
    src: dict[str, np.ndarray], ion_positions: np.ndarray, config: MolecularConfig,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return positions, vectors, and quadrature weights for both source sets."""
    c_electron, c_ion = cmh_source_vectors_extended(src, ion_positions, config)
    return (
        src["positions"], c_electron, src["electron_weights"],
        ion_positions, c_ion, np.ones(ion_positions.shape[0]),
    )


def _kernel_a_field(
    obs_points: np.ndarray, positions: np.ndarray, c_src: np.ndarray,
    weights: np.ndarray, config: MolecularConfig,
) -> np.ndarray:
    """Apply CMH's unmodified vector-potential kernel to a point source set.

    The returned value does not include ``config.cmh_coupling_eta`` because the
    SCF Hamiltonian applies that common factor when forming the Peierls phase.
    """
    r_vec = obs_points[:, None, :] - positions[None, :, :]
    s = np.linalg.norm(r_vec, axis=2)
    b, _ = kernel_module.evaluate_kernel(
        s, config.kappa_m, config.kappa_m, kernel_type=config.kernel_type,
    )
    cross_c_s = np.cross(c_src[None, :, :], r_vec)
    return 0.5 * np.sum(cross_c_s * b[:, :, None] * weights[None, :, None], axis=1)


def _kernel_b_field(
    obs_points: np.ndarray, positions: np.ndarray, c_src: np.ndarray,
    weights: np.ndarray, config: MolecularConfig,
) -> np.ndarray:
    """Apply CMH's unmodified kernel to a weighted point source set."""
    r_vec = obs_points[:, None, :] - positions[None, :, :]
    s = np.linalg.norm(r_vec, axis=2)
    shat = np.zeros_like(r_vec)
    np.divide(r_vec, s[:, :, None], out=shat, where=s[:, :, None] > 0.0)
    b, bp = kernel_module.evaluate_kernel(
        s, config.kappa_m, config.kappa_m, kernel_type=config.kernel_type,
    )
    c_broadcast = c_src[None, :, :]
    c_dot_s = np.sum(c_broadcast * shat, axis=2)
    c_perp = c_broadcast - c_dot_s[:, :, None] * shat
    kernel = c_broadcast * b[:, :, None] + 0.5 * (bp * s)[:, :, None] * c_perp
    return np.sum(kernel * weights[None, :, None], axis=1)


def cmh_vector_potential_extended_unscaled(
    obs_points: np.ndarray, src: dict[str, np.ndarray],
    ion_positions: np.ndarray, config: MolecularConfig,
) -> np.ndarray:
    """Unscaled vector potential of the complete electron+ion source.

    This is Eq. (2) evaluated over the same extended source set used by
    Eq. (23).  ``config.cmh_coupling_eta`` is deliberately omitted so existing
    Hamiltonian builders can apply it exactly once.
    """
    electron_pos, c_electron, electron_weights, ion_pos, c_ion, ion_weights = (
        _source_geometry_extended(src, ion_positions, config)
    )
    return (
        _kernel_a_field(obs_points, electron_pos, c_electron, electron_weights, config)
        + _kernel_a_field(obs_points, ion_pos, c_ion, ion_weights, config)
    )


def cmh_field_extended(
    obs_points: np.ndarray, src: dict[str, np.ndarray],
    ion_positions: np.ndarray, config: MolecularConfig,
    centroid: Optional[np.ndarray] = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Completed CMH field, eq. (20)/(23) of the manuscript.

        B_cmh^ext = eta * [sum_i K_CMH(r - r_i, C_i) + sum_j K_CMH(r - R_j, C_j^ion)]

    the unmodified CMH kernel applied to the extended source (electrons plus
    their reciprocal ion sources) -- no dipole term, no residual split, no
    field imported from outside CMH.

    ``centroid`` is accepted but unused: unlike the old dipole+residual
    construction, this field has no dipole anchor point.

    Returns (B_total_T, B_electron_part_T, B_ion_part_T).
    """
    del centroid
    src_pos, c_electron, weights, ion_positions, c_ion, ion_weights = (
        _source_geometry_extended(src, ion_positions, config)
    )

    b_electron = config.cmh_coupling_eta * _kernel_b_field(obs_points, src_pos, c_electron, weights, config)
    b_ion = config.cmh_coupling_eta * _kernel_b_field(obs_points, ion_positions, c_ion, ion_weights, config)
    return b_electron + b_ion, b_electron, b_ion


def cmh_physical_b_field(
    obs_points: np.ndarray, src: dict[str, np.ndarray],
    ion_positions: np.ndarray, config: MolecularConfig,
    centroid: np.ndarray | None = None,
) -> np.ndarray:
    """Physical CMH field from the complete Eq. (23) source sum.

    `centroid` is accepted for call-site compatibility but unused (see
    `cmh_field_extended`).
    """
    b_total, _, _ = cmh_field_extended(obs_points, src, ion_positions, config, centroid)
    return b_total
