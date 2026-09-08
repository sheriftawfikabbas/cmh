#!/usr/bin/env python3
"""CMH molecular observable calculator for simple pi-current systems.

The module implements a compact molecular-ring model intended to accompany the
self-consistent CMH current-density field theory manuscript.  It computes the
five field observables emphasized in the paper:

1. near-field magnetic suppression, ||B_CMH|| / ||B_BS||;
2. physical-amplitude and best-fit shape residuals relative to Biot--Savart;
3. molecular-size (width) scaling;
4. carrier-density/screening scaling; and
5. self-consistent current redistribution in a Hückel ring with CMH feedback.

The molecular system is a regular N-site pi ring by default (benzene for N=6),
with optional onsite asymmetry for heteroatom-like tests.  The Biot-Savart field
is computed from discretized bond currents.  The CMH field is computed from the
same bond-resolved current state using the canonical electron source
(Tawfik & Russo 2026, PCCP):
    C_i = sum_{j in ions} v_i x E_j(r_i) * exp(-k |r_i - R_j|)
and its reciprocal-ion partner, with the unmodified kernel applied to both
source sets as in Eq. (23) of energy_divergence.tex.
There is no 1/c^2 factor; the absolute normalisation is absorbed into
cmh_coupling_eta.  Ion velocities are neglected (slow-ion limit).  A simple Hückel self-consistency loop updates Peierls phases from
the tangential component of A_CMH on each bond and recomputes bond currents.

This is a transparent reference implementation, not a production electronic-
structure program.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import sys
from dataclasses import asdict, dataclass, replace
from pathlib import Path
from typing import Iterable, Optional

import numpy as np

# Repo root is three levels up from this file
# (cmh_v2_divergence-free_new-kernel/cdft/cmh_molecular_observables.py); add it
# to sys.path so the shared kernel in cmh/kernel.py can be imported below.
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from cmh.kernel import evaluate_kernel

EPS0 = 8.8541878128e-12
MU0_OVER_4PI = 1.0e-7
E_CHARGE = 1.602176634e-19
HBAR = 1.0545718176461565e-34
C_LIGHT = 299_792_458.0
ANGSTROM = 1.0e-10
EV = E_CHARGE


@dataclass(frozen=True)
class MolecularConfig:
    n_sites: int = 6
    pi_electrons: int = 6
    ring_radius_a: float = 1.397
    hopping_ev: float = 2.70
    total_flux_phase: float = 1.0e-3  # total Peierls phase around the ring, radians
    # eta rescaled from the old c^2-normalised convention: eta_new = eta_old / c^2
    cmh_coupling_eta: float = 1.0 / (C_LIGHT * C_LIGHT)
    ion_z: float = 1.0
    hetero_site: int = -1
    hetero_onsite_ev: float = 0.0
    ion_softening_a: float = 0.35
    ion_screening_a: float = 5.0
    # Re-fit against the exact Biot-Savart field of the reference Cu
    # nanoribbon (rangeions 100x10000x100, extent 30) using the divergence-free
    # Eq. (23) field (the anisotropic curl-correction term shifts the fit
    # relative to the pre-divergence-free 2022 value, 0.0067): MAE(kappa) vs
    # kappa is linear over kappa in [0.004,0.008] (residuals ~1e-5), root at
    # kappa=0.0058159, rounded here to 4 sig figs.
    kappa_a: float = 0.005816
    # Radial kernel b(R), see cmh/kernel.py: "original" is the only
    # implemented kernel, b(R) = kappa/(R+kappa). The reciprocal-ion-source
    # construction in cmh_reciprocal_source.py removes the bounded-source
    # zeroth moment without changing this kernel.
    kernel_type: str = "original"
    # Per-pair CMH screening wavenumber k (Angstrom^-1); default 1 Ang^-1
    cmh_screening_inv_a: float = 1.0
    observation_height_a: float = 3.0
    obs_extent_a: float = 6.0
    n_obs: int = 81
    bond_alternation: float = 0.0   # Kekulé distortion: hopping alternates as t*(1 ± bond_alternation)
    bond_subdivisions: int = 14
    scf_max_iter: int = 100
    scf_mix: float = 0.25
    scf_tol: float = 1.0e-6
    density_scale: float = 1.0
    density_screening_power: float = 0.5
    out_dir: str = "molecular_observables"

    @property
    def radius_m(self) -> float:
        return self.ring_radius_a * ANGSTROM

    @property
    def ion_softening_m(self) -> float:
        return self.ion_softening_a * ANGSTROM

    @property
    def ion_screening_m(self) -> float:
        scale = max(self.density_scale, 1.0e-12) ** self.density_screening_power
        return self.ion_screening_a * ANGSTROM / scale

    @property
    def kappa_m(self) -> float:
        scale = max(self.density_scale, 1.0e-12) ** self.density_screening_power
        return self.kappa_a * ANGSTROM / scale

    @property
    def cmh_screening_inv_m(self) -> float:
        scale = max(self.density_scale, 1.0e-12) ** self.density_screening_power
        return self.cmh_screening_inv_a / ANGSTROM * scale

    @property
    def observation_height_m(self) -> float:
        return self.observation_height_a * ANGSTROM

    @property
    def obs_extent_m(self) -> float:
        return self.obs_extent_a * ANGSTROM


@dataclass
class MoleculeGeometry:
    """Site positions and explicit bond list for an arbitrary π-system."""
    site_positions_m: np.ndarray    # (n_sites, 3)
    bonds: list                     # list of (i, j) int pairs
    bond_midpoints_m: np.ndarray    # (n_bonds, 3)
    bond_tangents: np.ndarray       # (n_bonds, 3)
    bond_lengths_m: np.ndarray      # (n_bonds,)
    n_sites: int
    n_bonds: int
    pi_electrons: int


def _geometry_from_sites_and_bonds(
    positions_a: np.ndarray,
    bonds: list,
    pi_electrons: int,
) -> "MoleculeGeometry":
    positions_m = positions_a * ANGSTROM
    n_bonds = len(bonds)
    mids = np.zeros((n_bonds, 3))
    tangents = np.zeros((n_bonds, 3))
    lengths = np.zeros(n_bonds)
    for b, (i, j) in enumerate(bonds):
        vec = positions_m[j] - positions_m[i]
        lengths[b] = float(np.linalg.norm(vec))
        tangents[b] = vec / lengths[b]
        mids[b] = 0.5 * (positions_m[i] + positions_m[j])
    return MoleculeGeometry(
        site_positions_m=positions_m,
        bonds=list(bonds),
        bond_midpoints_m=mids,
        bond_tangents=tangents,
        bond_lengths_m=lengths,
        n_sites=len(positions_m),
        n_bonds=n_bonds,
        pi_electrons=pi_electrons,
    )


def make_ring_geometry(n: int, radius_a: float, pi_electrons: int) -> "MoleculeGeometry":
    """Regular N-site ring (the original benzene-like ring)."""
    angles = 2.0 * math.pi * np.arange(n) / n
    pos = np.column_stack([radius_a * np.cos(angles), radius_a * np.sin(angles), np.zeros(n)])
    bonds = [(i, (i + 1) % n) for i in range(n)]
    return _geometry_from_sites_and_bonds(pos, bonds, pi_electrons)


def make_benzene() -> "MoleculeGeometry":
    """Regular hexagon with C-C = 1.397 Å, 6 π electrons."""
    a = 1.397
    n = 6
    angles = 2.0 * math.pi * np.arange(n) / n
    pos = np.column_stack([a * np.cos(angles), a * np.sin(angles), np.zeros(n)])
    bonds = [(i, (i + 1) % n) for i in range(n)]
    return _geometry_from_sites_and_bonds(pos, bonds, pi_electrons=6)


def make_cyclobutadiene() -> "MoleculeGeometry":
    """Rectangle with alternating double (1.34 Å) / single (1.54 Å) bonds, 4 π electrons."""
    a_d, a_s = 1.34, 1.54
    pos = np.array([
        [-a_d / 2, -a_s / 2, 0.0],
        [+a_d / 2, -a_s / 2, 0.0],
        [+a_d / 2, +a_s / 2, 0.0],
        [-a_d / 2, +a_s / 2, 0.0],
    ])
    bonds = [(0, 1), (1, 2), (2, 3), (3, 0)]
    return _geometry_from_sites_and_bonds(pos, bonds, pi_electrons=4)


def make_annulene18() -> "MoleculeGeometry":
    """Regular 18-gon with C-C = 1.40 Å, 18 π electrons."""
    n, a = 18, 1.40
    R = a / (2.0 * math.sin(math.pi / n))
    angles = 2.0 * math.pi * np.arange(n) / n
    pos = np.column_stack([R * np.cos(angles), R * np.sin(angles), np.zeros(n)])
    bonds = [(i, (i + 1) % n) for i in range(n)]
    return _geometry_from_sites_and_bonds(pos, bonds, pi_electrons=18)


def make_naphthalene() -> "MoleculeGeometry":
    """Two fused hexagons, all C-C = 1.397 Å, 10 π electrons.

    Sites: 0, 1 = bridgehead; 2-5 = left ring; 6-9 = right ring.
    """
    a = 1.397
    s3 = math.sqrt(3.0)
    pos = np.array([
        [0.0,          +a / 2,  0.0],   # 0 bridgehead top
        [0.0,          -a / 2,  0.0],   # 1 bridgehead bottom
        [-a * s3 / 2,  +a,      0.0],   # 2 left top
        [-a * s3,      +a / 2,  0.0],   # 3 left upper
        [-a * s3,      -a / 2,  0.0],   # 4 left lower
        [-a * s3 / 2,  -a,      0.0],   # 5 left bottom
        [+a * s3 / 2,  +a,      0.0],   # 6 right top
        [+a * s3,      +a / 2,  0.0],   # 7 right upper
        [+a * s3,      -a / 2,  0.0],   # 8 right lower
        [+a * s3 / 2,  -a,      0.0],   # 9 right bottom
    ])
    bonds = [
        (0, 1),                          # bridgehead bond (shared)
        (0, 2), (2, 3), (3, 4), (4, 5), (5, 1),  # left ring
        (0, 6), (6, 7), (7, 8), (8, 9), (9, 1),  # right ring
    ]
    return _geometry_from_sites_and_bonds(pos, bonds, pi_electrons=10)


def make_azulene() -> "MoleculeGeometry":
    """5-ring fused with 7-ring, uniform C-C = 1.397 Å, 10 π electrons.

    Sites: 0, 1 = shared bond; 2-4 = 5-ring; 5-9 = 7-ring.
    """
    a = 1.397
    # 5-ring geometry (regular pentagon, sites on left)
    apothem5 = a / (2.0 * math.tan(math.pi / 5))
    R5 = a / (2.0 * math.sin(math.pi / 5))
    cx5 = -apothem5
    # shared bond sites
    p0 = np.array([0.0, +a / 2, 0.0])
    p1 = np.array([0.0, -a / 2, 0.0])
    # 5-ring interior sites at 108°, 180°, 252° from pentagon center
    p2 = np.array([cx5 + R5 * math.cos(math.radians(108)), R5 * math.sin(math.radians(108)), 0.0])
    p3 = np.array([cx5 + R5 * math.cos(math.radians(180)), 0.0, 0.0])
    p4 = np.array([cx5 + R5 * math.cos(math.radians(252)), R5 * math.sin(math.radians(252)), 0.0])
    # 7-ring geometry (regular heptagon, sites on right)
    apothem7 = a / (2.0 * math.tan(math.pi / 7))
    R7 = a / (2.0 * math.sin(math.pi / 7))
    cx7 = apothem7
    # site 0 is at angle 180° - 180°/7 from heptagon center; going clockwise 51.43° each step
    theta0 = math.radians(180.0 - 180.0 / 7)  # 154.286°
    step7 = -2.0 * math.pi / 7
    h_pts = []
    for k in range(1, 6):  # H2..H6 (5 sites)
        angle = theta0 + k * step7
        h_pts.append(np.array([cx7 + R7 * math.cos(angle), R7 * math.sin(angle), 0.0]))
    pos = np.array([p0, p1, p2, p3, p4, *h_pts])
    bonds = [
        (0, 1),                          # shared bond
        (0, 2), (2, 3), (3, 4), (4, 1),  # 5-ring
        (0, 5), (5, 6), (6, 7), (7, 8), (8, 9), (9, 1),  # 7-ring
    ]
    return _geometry_from_sites_and_bonds(pos, bonds, pi_electrons=10)


def make_corannulene() -> "MoleculeGeometry":
    """Idealized planar C20H10 corannulene graph with 20 pi sites.

    Five regular hexagons are constructed outward from a central pentagon.
    The angular deficit that produces the real molecular bowl leaves two
    estimates for each shared bridge atom in a planar construction; their
    midpoint is used here.  The resulting graph has the correct 20 vertices,
    25 C--C edges, and bond lengths within about ten percent of 1.41 Angstrom.
    It is a planar graph model, not a relaxed corannulene geometry.
    """
    a = 1.41
    r_inner = a / (2.0 * math.sin(math.pi / 5.0))
    angles = 2.0 * math.pi * np.arange(5) / 5.0
    inner = np.column_stack([
        r_inner * np.cos(angles),
        r_inner * np.sin(angles),
        np.zeros(5),
    ])

    rotation = np.array([
        [math.cos(-math.pi / 3.0), -math.sin(-math.pi / 3.0)],
        [math.sin(-math.pi / 3.0), math.cos(-math.pi / 3.0)],
    ])
    outer_paths: list[np.ndarray] = []
    for i in range(5):
        p0 = inner[i, :2]
        p1 = inner[(i + 1) % 5, :2]
        edge = p1 - p0
        path = [p0, p1]
        for _ in range(4):
            edge = rotation @ edge
            path.append(path[-1] + edge)
        outer_paths.append(np.asarray(path))

    bridges = []
    for i in range(5):
        from_ring_i = outer_paths[i][5]
        from_previous_ring = outer_paths[(i - 1) % 5][2]
        bridges.append(0.5 * (from_ring_i + from_previous_ring))
    bridges = np.column_stack([np.asarray(bridges), np.zeros(5)])

    rim = []
    for path in outer_paths:
        rim.extend([
            [path[3, 0], path[3, 1], 0.0],
            [path[4, 0], path[4, 1], 0.0],
        ])
    positions = np.vstack([inner, bridges, np.asarray(rim)])

    bonds: list[tuple[int, int]] = []
    for i in range(5):
        next_i = (i + 1) % 5
        bridge_i = 5 + i
        bridge_next = 5 + next_i
        rim_a = 10 + 2 * i
        rim_b = rim_a + 1
        bonds.extend([
            (i, next_i),
            (i, bridge_i),
            (bridge_next, rim_a),
            (rim_a, rim_b),
            (rim_b, bridge_i),
        ])
    return _geometry_from_sites_and_bonds(positions, bonds, pi_electrons=20)


def make_mobius_annulene(n: int, ring_radius_a: float = 2.0, tube_radius_a: float = 0.4) -> "MoleculeGeometry":
    """Möbius [n]annulene: n sites tracing the single boundary edge of a half-twisted band.

    Parametrization: site k sits on a ring of nominal radius R, displaced from
    the centreline by tube_radius_a in a direction that rotates by pi (half a
    twist) for every pass around the main-ring angle phi.  Because
    cos(phi/2)/sin(phi/2) have period 4*pi, not 2*pi, a single traversal
    phi: 0 -> 2*pi does NOT return to the starting point at fixed tube radius:
    it lands diametrically across the tube (cos((2pi)/2) = -1 vs. cos(0) = 1).
    The physically closed loop -- the single boundary curve of the twisted
    band -- only closes after phi runs over 0 -> 4*pi, i.e. two passes around
    the main-ring axis while the tube-offset direction completes one full
    rotation.  n sites are placed evenly over that closed curve:

        phi_k = 4*pi*k/n
        x_k = (R + r cos(phi_k/2)) cos(phi_k)
        y_k = (R + r cos(phi_k/2)) sin(phi_k)
        z_k =  r sin(phi_k/2)

    (An earlier version placed n sites over a single 0 -> 2*pi pass, which
    left a spurious ~2r discontinuity at the wraparound bond; ring_radius_a
    here is halved relative to that version so that bond lengths stay in a
    physically sensible range despite the doubled angular span.)

    For tube_radius_a = 0 this reduces to a flat ring.
    n = 16 (12 pi-e) or n = 18 (18 pi-e) are the canonical Möbius annulenes.
    """
    R = ring_radius_a * ANGSTROM
    r = tube_radius_a * ANGSTROM
    phis = 4.0 * math.pi * np.arange(n) / n
    x = (R + r * np.cos(phis / 2.0)) * np.cos(phis)
    y = (R + r * np.cos(phis / 2.0)) * np.sin(phis)
    z = r * np.sin(phis / 2.0)
    pos_m = np.column_stack([x, y, z])
    bonds = [(i, (i + 1) % n) for i in range(n)]
    # Build geometry manually (positions already in metres)
    n_bonds = len(bonds)
    mids = np.zeros((n_bonds, 3))
    tangents = np.zeros((n_bonds, 3))
    lengths = np.zeros(n_bonds)
    for b, (i, j) in enumerate(bonds):
        vec = pos_m[j] - pos_m[i]
        lengths[b] = float(np.linalg.norm(vec))
        tangents[b] = vec / lengths[b]
        mids[b] = 0.5 * (pos_m[i] + pos_m[j])
    # pi electrons: Möbius [16] has 12 (antiaromatic → 4n), [18] has 18 (aromatic → 4n+2)
    pi_e = {16: 16, 18: 18}.get(n, n)
    return MoleculeGeometry(
        site_positions_m=pos_m,
        bonds=bonds,
        bond_midpoints_m=mids,
        bond_tangents=tangents,
        bond_lengths_m=lengths,
        n_sites=n,
        n_bonds=n_bonds,
        pi_electrons=pi_e,
    )


MOLECULE_REGISTRY: dict[str, "MoleculeGeometry"] = {}


def _register_molecules() -> None:
    MOLECULE_REGISTRY["benzene"] = make_benzene()
    MOLECULE_REGISTRY["cyclobutadiene"] = make_cyclobutadiene()
    MOLECULE_REGISTRY["naphthalene"] = make_naphthalene()
    MOLECULE_REGISTRY["azulene"] = make_azulene()
    MOLECULE_REGISTRY["annulene18"] = make_annulene18()
    MOLECULE_REGISTRY["corannulene"] = make_corannulene()
    MOLECULE_REGISTRY["mobius16"] = make_mobius_annulene(16, ring_radius_a=1.8, tube_radius_a=0.4)
    MOLECULE_REGISTRY["mobius18"] = make_mobius_annulene(18, ring_radius_a=2.0, tube_radius_a=0.4)


_register_molecules()

PRODUCTION_MOLECULE_NAMES = (
    "benzene",
    "naphthalene",
    "azulene",
    "annulene18",
    "corannulene",
)


@dataclass
class RingState:
    site_positions_m: np.ndarray       # (n, 3)
    onsite_j: np.ndarray               # (n,)
    bond_midpoints_m: np.ndarray       # (n, 3)
    bond_tangents: np.ndarray          # (n, 3)
    bond_lengths_m: np.ndarray         # (n,)
    site_populations: np.ndarray       # electrons per site
    bond_currents_a: np.ndarray        # electric current on oriented bond i -> i+1
    bond_ay_t_m: np.ndarray            # tangential A_CMH at each bond, T m
    density_matrix: np.ndarray         # Hückel density matrix
    eigenvalues_j: np.ndarray          # orbital energies
    converged: bool
    iterations: int
    history: list[dict[str, float]]


def ring_positions(config: MolecularConfig) -> np.ndarray:
    n = config.n_sites
    angles = 2.0 * math.pi * np.arange(n) / n
    return np.column_stack([
        config.radius_m * np.cos(angles),
        config.radius_m * np.sin(angles),
        np.zeros(n),
    ])


def bond_geometry(site_positions: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    n = site_positions.shape[0]
    mids = np.zeros_like(site_positions)
    tangents = np.zeros_like(site_positions)
    lengths = np.zeros(n)
    for i in range(n):
        j = (i + 1) % n
        vec = site_positions[j] - site_positions[i]
        lengths[i] = float(np.linalg.norm(vec))
        tangents[i] = vec / lengths[i]
        mids[i] = 0.5 * (site_positions[i] + site_positions[j])
    return mids, tangents, lengths


def onsite_energies(config: MolecularConfig, n_sites: Optional[int] = None) -> np.ndarray:
    n = n_sites if n_sites is not None else config.n_sites
    onsite = np.zeros(n, dtype=float)
    if 0 <= config.hetero_site < n:
        onsite[config.hetero_site] = config.hetero_onsite_ev * EV
    return onsite


def huckel_hamiltonian(
    config: MolecularConfig,
    bond_ay_t_m: np.ndarray,
    onsite_j: np.ndarray,
    geometry: Optional["MoleculeGeometry"] = None,
    b_ext_t: float = 0.0,
) -> np.ndarray:
    """Build the Hückel Hamiltonian with CMH and optional external-field Peierls phases.

    If *geometry* is supplied its bond list is used; otherwise the config's regular ring
    (n_sites, ring_radius_a) is used for backward compatibility.

    b_ext_t: external uniform B field in Tesla (perpendicular to the molecular plane, ẑ).
    The Peierls phase for bond j→k from A_ext = ½ B_ext × r in the symmetric gauge is
        θ_ext = (e / 2ℏ) B_ext (x_j y_k − x_k y_j).
    """
    hop = config.hopping_ev * EV
    if geometry is None:
        n = config.n_sites
        positions = ring_positions(config)
        _, _, lengths = bond_geometry(positions)
        bonds = [(i, (i + 1) % n) for i in range(n)]
    else:
        n = geometry.n_sites
        positions = geometry.site_positions_m
        lengths = geometry.bond_lengths_m
        bonds = geometry.bonds

    h = np.diag(onsite_j.astype(complex))
    for b_idx, (i, j) in enumerate(bonds):
        sign = 1.0 if (b_idx % 2 == 0) else -1.0
        hop_b = hop * (1.0 + sign * config.bond_alternation)
        # Uniform-flux Peierls phase: total_flux_phase distributed equally over all bonds.
        theta_flux = config.total_flux_phase / len(bonds)
        # External B-field Peierls phase via symmetric gauge.
        xi, yi = positions[i, 0], positions[i, 1]
        xj, yj = positions[j, 0], positions[j, 1]
        theta_bext = (E_CHARGE / (2.0 * HBAR)) * b_ext_t * (xi * yj - xj * yi)
        # CMH feedback phase.
        theta_cmh = (E_CHARGE / HBAR) * config.cmh_coupling_eta * bond_ay_t_m[b_idx] * lengths[b_idx]
        theta = theta_flux + theta_bext + theta_cmh
        hij = -hop_b * np.exp(1j * theta)
        h[i, j] += hij
        h[j, i] += np.conjugate(hij)
    return h


def density_matrix_from_h(h: np.ndarray, n_electrons: int) -> tuple[np.ndarray, np.ndarray]:
    vals, vecs = np.linalg.eigh(h)
    order = np.argsort(vals)
    vals = vals[order]
    vecs = vecs[:, order]
    occ = np.zeros_like(vals, dtype=float)
    remaining = float(n_electrons)
    for k in range(len(vals)):
        fill = min(2.0, remaining)
        if fill <= 0.0:
            break
        occ[k] = fill
        remaining -= fill
    # One-particle density matrix including spin occupation.
    rho = (vecs * occ[None, :]) @ np.conjugate(vecs).T
    return rho, vals


def bond_currents_from_density(
    h: np.ndarray,
    rho: np.ndarray,
    bonds: Optional[list] = None,
) -> np.ndarray:
    """Return electric current on each oriented bond in amperes.

    bonds: list of (i, j) pairs.  If None, defaults to the ring [(0,1),(1,2),...,(n-1,0)].
    """
    n = h.shape[0]
    if bonds is None:
        bonds = [(i, (i + 1) % n) for i in range(n)]
    currents = np.zeros(len(bonds))
    for b_idx, (i, j) in enumerate(bonds):
        currents[b_idx] = (E_CHARGE / HBAR) * 2.0 * np.imag(h[i, j] * rho[j, i])
    return currents


def ionic_field_from_sites(points: np.ndarray, ion_positions: np.ndarray, config: MolecularConfig) -> np.ndarray:
    """Return the sum of the softened, screened electric fields of all ions."""
    e_total = np.zeros_like(points, dtype=float)
    for r_ion in ion_positions:
        e_total += ionic_field_from_site(points, r_ion, config)
    return e_total


def ionic_field_from_site(
    points: np.ndarray, ion_position: np.ndarray, config: MolecularConfig,
    charge_z: Optional[float] = None,
) -> np.ndarray:
    """Return the softened, screened electric field of one stationary point
    charge ``charge_z * E_CHARGE`` (default: ``config.ion_z``, i.e. an ion).

    Passing ``charge_z=-1.0`` gives an electron's own field with the
    identical functional form/softening/screening as the ion field -- this
    is what Coulomb reciprocity between electron and ion CMH sources
    requires (see cmh_reciprocal_source.py).
    """
    z = config.ion_z if charge_z is None else charge_z
    pref = z * E_CHARGE / (4.0 * math.pi * EPS0)
    r_vec = points - np.asarray(ion_position, dtype=float)[None, :]
    r = np.linalg.norm(r_vec, axis=1)
    r_soft = np.sqrt(r * r + config.ion_softening_m * config.ion_softening_m)
    envelope = np.exp(-r / config.ion_screening_m) * (1.0 + r / config.ion_screening_m)
    return pref * envelope[:, None] * r_vec / (r_soft[:, None] ** 3)


def paired_cmh_source(
    source_positions: np.ndarray,
    carrier_velocities: np.ndarray,
    ion_positions: np.ndarray,
    config: MolecularConfig,
) -> np.ndarray:
    """Evaluate the stationary-ion CMH source with ion-paired screening.

    This implements

        C(r) = sum_j v(r) x E_j(r) exp(-k |r - R_j|)

    without introducing cross terms between the electric field of ion ``j``
    and the screening factor of another ion.
    """
    c_source = np.zeros_like(source_positions, dtype=float)
    k = config.cmh_screening_inv_m
    for r_ion in ion_positions:
        displacement = source_positions - r_ion[None, :]
        distance = np.linalg.norm(displacement, axis=1)
        e_ion = ionic_field_from_site(source_positions, r_ion, config)
        c_source += np.cross(carrier_velocities, e_ion) * np.exp(-k * distance)[:, None]
    return c_source


def source_samples_from_state(
    config: MolecularConfig,
    state: RingState,
    geometry: Optional["MoleculeGeometry"] = None,
) -> dict[str, np.ndarray]:
    positions = []
    tangents = []
    dl_vecs = []
    currents = []
    electron_weights = []
    sub = config.bond_subdivisions
    if geometry is None:
        n = state.site_positions_m.shape[0]
        bonds = [(i, (i + 1) % n) for i in range(n)]
    else:
        bonds = geometry.bonds
    for b_idx, (i, j) in enumerate(bonds):
        ri = state.site_positions_m[i]
        rj = state.site_positions_m[j]
        tangent = state.bond_tangents[b_idx]
        dl = state.bond_lengths_m[b_idx] / sub
        bond_e = max(0.5 * (state.site_populations[i] + state.site_populations[j]), 1.0e-14)
        for m in range(sub):
            u = (m + 0.5) / sub
            positions.append((1.0 - u) * ri + u * rj)
            tangents.append(tangent)
            dl_vecs.append(tangent * dl)
            currents.append(state.bond_currents_a[b_idx])
            electron_weights.append(bond_e / sub)
    return {
        "positions": np.asarray(positions),
        "tangents": np.asarray(tangents),
        "dl_vecs": np.asarray(dl_vecs),
        "currents": np.asarray(currents),
        "electron_weights": np.asarray(electron_weights),
    }


def cmh_a_and_b_at_points(obs_points: np.ndarray, src: dict[str, np.ndarray], ion_positions: np.ndarray, config: MolecularConfig) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Legacy electron-only CMH source evaluation.

    Production molecular observables use the completed electron+reciprocal-ion
    sum in ``cmh_reciprocal_source``.  This routine remains available for
    diagnostics and comparisons with the pre-completion model.
    """
    src_pos = src["positions"]
    weights = src["electron_weights"]
    currents = src["currents"]
    tangents = src["tangents"]
    # Carrier velocity is opposite to electric current for electron carriers.
    # A source sample with electron weight w on length dl has line density w/dl,
    # so v = -I/(e lambda) = -I dl/(e w).
    dl_lengths = np.linalg.norm(src["dl_vecs"], axis=1)
    velocity_scalar = -currents * dl_lengths / (E_CHARGE * np.maximum(weights, 1.0e-300))
    velocity = velocity_scalar[:, None] * tangents

    # Pair each ion's field with its own exponential factor, as required by
    # C(r) = sum_j v(r) x E_j(r) exp(-k |r - R_j|).
    c_src = paired_cmh_source(src_pos, velocity, ion_positions, config)

    r_vec = obs_points[:, None, :] - src_pos[None, :, :]
    s = np.linalg.norm(r_vec, axis=2)
    shat = np.zeros_like(r_vec)
    np.divide(r_vec, s[:, :, None], out=shat, where=s[:, :, None] > 0.0)
    b, bp = evaluate_kernel(
        s, config.kappa_m, config.kappa_m,
        kernel_type=config.kernel_type,
    )

    cross_c_s = np.cross(c_src[None, :, :], r_vec)
    avec = 0.5 * np.sum(cross_c_s * b[:, :, None] * weights[None, :, None], axis=1)

    c_broadcast = c_src[None, :, :]
    c_dot_s = np.sum(c_broadcast * shat, axis=2)
    c_perp = c_broadcast - c_dot_s[:, :, None] * shat
    kernel = c_broadcast * b[:, :, None] + 0.5 * (bp * s)[:, :, None] * c_perp
    bfield = np.sum(kernel * weights[None, :, None], axis=1)
    return avec, bfield, c_src


def biot_savart_at_points(obs_points: np.ndarray, src: dict[str, np.ndarray]) -> np.ndarray:
    src_pos = src["positions"]
    dl_vecs = src["dl_vecs"]
    currents = src["currents"]
    r_vec = obs_points[:, None, :] - src_pos[None, :, :]
    s = np.linalg.norm(r_vec, axis=2)
    keep = s > 1.0e-14
    s_safe = np.where(keep, s, 1.0)
    line = currents[:, None] * dl_vecs
    cross = np.cross(line[None, :, :], r_vec)
    coeff = MU0_OVER_4PI / (s_safe ** 3)
    return np.sum(cross * coeff[:, :, None] * keep[:, :, None], axis=1)


def observation_grid(config: MolecularConfig) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    if config.n_obs < 5 or config.n_obs % 2 == 0:
        raise ValueError("n_obs must be an odd integer >= 5")
    x = np.linspace(-config.obs_extent_m, config.obs_extent_m, config.n_obs)
    y = np.linspace(-config.obs_extent_m, config.obs_extent_m, config.n_obs)
    xg, yg = np.meshgrid(x, y, indexing="ij")
    zg = np.full_like(xg, config.observation_height_m)
    points = np.stack([xg.ravel(), yg.ravel(), zg.ravel()], axis=1)
    return points, x, y


def field_metrics(b_bs: np.ndarray, b_cmh: np.ndarray, alpha: Optional[float] = None) -> dict[str, float]:
    """Compare physical fields and, separately, their best-fit spatial shapes.

    ``b_cmh`` must already include the physical coupling.  ``alpha`` is kept
    for compatibility with older callers; the explicit physical and shape
    residuals below do not depend on it.
    """
    bs_norm = float(np.linalg.norm(b_bs))
    cmh_norm = float(np.linalg.norm(b_cmh))
    dot = float(np.sum(b_bs * b_cmh))
    alpha_fit = dot / float(np.sum(b_cmh * b_cmh) + 1.0e-300)
    alpha_used = alpha_fit if alpha is None else float(alpha)
    selected_residual = b_bs - alpha_used * b_cmh
    physical_residual = b_bs - b_cmh
    shape_residual = b_bs - alpha_fit * b_cmh
    mag_bs = np.linalg.norm(b_bs, axis=1)
    mag_cmh = np.linalg.norm(b_cmh, axis=1)
    floor = max(float(np.max(mag_bs)) * 1.0e-12, 1.0e-300)
    raw_ratio = mag_cmh / np.maximum(mag_bs, floor)
    return {
        "bs_l2_t": bs_norm,
        "cmh_l2_t": cmh_norm,
        "field_amplitude_ratio_l2": cmh_norm / max(bs_norm, 1.0e-300),
        "physical_residual_l2": float(np.linalg.norm(physical_residual) / max(bs_norm, 1.0e-300)),
        "shape_residual_l2": float(np.linalg.norm(shape_residual) / max(bs_norm, 1.0e-300)),
        "alpha_best_fit_bs_per_cmh": alpha_fit,
        "alpha_used_bs_per_cmh": alpha_used,
        "residual_l2_with_alpha_used": float(np.linalg.norm(selected_residual) / max(bs_norm, 1.0e-300)),
        # Backward-compatible aliases.  All current production callers pass
        # physical B_CMH and alpha=1, so these equal the explicit metrics.
        "near_field_suppression_l2_raw": cmh_norm / max(bs_norm, 1.0e-300),
        "near_field_suppression_l2_eta": cmh_norm / max(bs_norm, 1.0e-300),
        "spatial_residual_l2": float(np.linalg.norm(physical_residual) / max(bs_norm, 1.0e-300)),
        "cosine_alignment": float(dot / max(bs_norm * cmh_norm, 1.0e-300)),
        "median_pointwise_raw_ratio": float(np.median(raw_ratio)),
        "p95_pointwise_raw_ratio": float(np.percentile(raw_ratio, 95.0)),
        "max_abs_bs_t": float(np.max(mag_bs)),
        "max_abs_cmh_t": float(np.max(mag_cmh)),
    }


def run_ring_scf(
    config: MolecularConfig,
    geometry: Optional["MoleculeGeometry"] = None,
    b_ext_t: float = 0.0,
) -> RingState:
    """Run the SCF loop.

    If *geometry* is supplied it is used; otherwise the config's regular ring is used
    (backward compatible).  b_ext_t adds an external uniform B field (Tesla, ẑ direction).
    """
    if geometry is None:
        positions = ring_positions(config)
        mids, tangents, lengths = bond_geometry(positions)
        bonds = [(i, (i + 1) % config.n_sites) for i in range(config.n_sites)]
        n_sites = config.n_sites
        pi_e = config.pi_electrons
    else:
        positions = geometry.site_positions_m
        mids = geometry.bond_midpoints_m
        tangents = geometry.bond_tangents
        lengths = geometry.bond_lengths_m
        bonds = geometry.bonds
        n_sites = geometry.n_sites
        pi_e = geometry.pi_electrons

    onsite = onsite_energies(config, n_sites)
    n_bonds = len(bonds)
    ay = np.zeros(n_bonds)
    history: list[dict[str, float]] = []
    rho = np.zeros((n_sites, n_sites), dtype=complex)
    vals = np.zeros(n_sites)
    currents = np.zeros(n_bonds)
    pops = np.full(n_sites, pi_e / n_sites)
    converged = False
    from cmh_reciprocal_source import cmh_vector_potential_extended_unscaled

    for it in range(1, config.scf_max_iter + 1):
        h = huckel_hamiltonian(config, ay, onsite, geometry=geometry, b_ext_t=b_ext_t)
        rho, vals = density_matrix_from_h(h, pi_e)
        pops = np.real(np.diag(rho))
        currents = bond_currents_from_density(h, rho, bonds=bonds)
        temp_state = RingState(positions, onsite, mids, tangents, lengths, pops, currents, ay, rho, vals, False, it, history)
        src = source_samples_from_state(config, temp_state, geometry=geometry)
        avec_mid = cmh_vector_potential_extended_unscaled(mids, src, positions, config)
        ay_out = np.sum(avec_mid * tangents, axis=1)
        ay_new = (1.0 - config.scf_mix) * ay + config.scf_mix * ay_out
        delta = float(np.linalg.norm(ay_new - ay) / max(np.linalg.norm(ay_new), 1.0e-300))
        history.append({
            "iteration": float(it),
            "delta_ay": delta,
            "max_abs_ay_t_m": float(np.max(np.abs(ay_new))),
            "mean_current_a": float(np.mean(currents)),
            "rms_current_a": float(np.sqrt(np.mean(currents * currents))),
            "site_population_std": float(np.std(pops)),
            "band_energy_ev": float(np.sum(vals[: int(math.ceil(pi_e / 2))]) / EV),
        })
        ay = ay_new
        if delta < config.scf_tol:
            converged = True
            break

    h = huckel_hamiltonian(config, ay, onsite, geometry=geometry, b_ext_t=b_ext_t)
    rho, vals = density_matrix_from_h(h, pi_e)
    pops = np.real(np.diag(rho))
    currents = bond_currents_from_density(h, rho, bonds=bonds)
    return RingState(positions, onsite, mids, tangents, lengths, pops, currents, ay, rho, vals, converged, len(history), history)


def run_fields(
    config: MolecularConfig,
    state: RingState,
    geometry: Optional["MoleculeGeometry"] = None,
) -> dict[str, object]:
    from cmh_reciprocal_source import cmh_physical_b_field, cmh_source_vectors_extended

    obs, x_axis, y_axis = observation_grid(config)
    src = source_samples_from_state(config, state, geometry=geometry)
    b_bs = biot_savart_at_points(obs, src)
    b_cmh_physical = cmh_physical_b_field(obs, src, state.site_positions_m, config)
    c_src, c_ion = cmh_source_vectors_extended(src, state.site_positions_m, config)
    metrics = field_metrics(b_bs, b_cmh_physical, alpha=1.0)
    return {
        "obs_points_m": obs,
        "x_axis_m": x_axis,
        "y_axis_m": y_axis,
        "B_BS_T": b_bs,
        "B_CMH_T": b_cmh_physical,
        "metrics": metrics,
        "source_positions_m": src["positions"],
        "source_currents_a": src["currents"],
        "source_electron_weights": src["electron_weights"],
        "source_C_T": c_src,
        "ion_source_positions_m": state.site_positions_m,
        "ion_source_C_T": c_ion,
    }


def sweep_radius(config: MolecularConfig, radii_a: Iterable[float]) -> list[dict[str, float]]:
    rows = []
    for radius in radii_a:
        cfg = replace(config, ring_radius_a=float(radius))
        state = run_ring_scf(cfg)
        fields = run_fields(cfg, state)
        row = {"ring_radius_a": float(radius), "converged": float(state.converged), "iterations": float(state.iterations)}
        row.update(fields["metrics"])
        rows.append(row)
    return rows


def sweep_density(config: MolecularConfig, scales: Iterable[float]) -> list[dict[str, float]]:
    rows = []
    for scale in scales:
        cfg = replace(config, density_scale=float(scale))
        state = run_ring_scf(cfg)
        fields = run_fields(cfg, state)
        row = {
            "density_scale": float(scale),
            "kappa_a_effective": cfg.kappa_m / ANGSTROM,
            "ion_screening_a_effective": cfg.ion_screening_m / ANGSTROM,
            "converged": float(state.converged),
            "iterations": float(state.iterations),
        }
        row.update(fields["metrics"])
        rows.append(row)
    return rows


def redistribution_rows(config: MolecularConfig, state0: RingState, state1: RingState) -> list[dict[str, float]]:
    rows = []
    n = config.n_sites
    for i in range(n):
        rows.append({
            "site": float(i),
            "site_population_initial": float(state0.site_populations[i]),
            "site_population_scf": float(state1.site_populations[i]),
            "delta_site_population": float(state1.site_populations[i] - state0.site_populations[i]),
            "bond_current_initial_a": float(state0.bond_currents_a[i]),
            "bond_current_scf_a": float(state1.bond_currents_a[i]),
            "delta_bond_current_a": float(state1.bond_currents_a[i] - state0.bond_currents_a[i]),
            "bond_ay_scf_t_m": float(state1.bond_ay_t_m[i]),
        })
    return rows


# ---------------------------------------------------------------------------
# Calculation 1: scan-height sweep of Delta_phys and S_B
# ---------------------------------------------------------------------------

def sweep_scan_height(config: MolecularConfig, heights_a: Iterable[float]) -> list[dict[str, float]]:
    """Sweep observation height; run one SCF per height (density/current fixed by geometry).

    The observation grid extent is scaled with height so that the ring footprint
    always covers a fixed angular half-width of ~60 degrees from the ring axis.
    This prevents the L2 residual from being dominated by near-zero-field grid
    corners at large heights.
    """
    rows = []
    state = run_ring_scf(config)
    for h_a in heights_a:
        # Keep obs_extent at least 2R but scale it with height so the ring
        # subtends a ~60-degree half-angle on the observation plane.
        extent_a = max(2.0 * config.ring_radius_a, float(h_a) * math.tan(math.radians(60.0)))
        cfg = replace(config, observation_height_a=float(h_a), obs_extent_a=extent_a)
        fields = run_fields(cfg, state)
        row = {
            "observation_height_a": float(h_a),
            "obs_extent_a": extent_a,
            "observation_height_over_radius": float(h_a) / config.ring_radius_a,
        }
        row.update(fields["metrics"])
        rows.append(row)
    return rows


# ---------------------------------------------------------------------------
# Calculation 2: eta scan to verify linear ΔI/I scaling
# ---------------------------------------------------------------------------

def sweep_eta(config: MolecularConfig, eta_factors: Iterable[float]) -> list[dict[str, float]]:
    """Sweep CMH coupling by multiplying eta_0 by each factor in eta_factors.

    Returns bond-current redistribution and field metrics for each coupling.
    The eta=0 reference state is computed once.
    """
    eta0 = config.cmh_coupling_eta
    state0 = run_ring_scf(replace(config, cmh_coupling_eta=0.0, scf_max_iter=1))
    i0 = state0.bond_currents_a  # reference currents

    rows = []
    for fac in eta_factors:
        eta = eta0 * float(fac)
        cfg = replace(config, cmh_coupling_eta=eta)
        state = run_ring_scf(cfg)
        fields = run_fields(cfg, state)
        di = state.bond_currents_a - i0
        frac = float(np.linalg.norm(di) / max(float(np.linalg.norm(i0)), 1.0e-300))
        row = {
            "eta_factor": float(fac),
            "eta_value": eta,
            "mean_fractional_di": frac,
            "max_abs_di_a": float(np.max(np.abs(di))),
            "converged": float(state.converged),
            "iterations": float(state.iterations),
        }
        row.update(fields["metrics"])
        rows.append(row)
    return rows


# ---------------------------------------------------------------------------
# Calculation 3: far-field on-axis B_z comparison with analytic BS
# ---------------------------------------------------------------------------

def _analytic_bs_axis_bz(radius_m: float, current_a: float, heights_m: np.ndarray) -> np.ndarray:
    """On-axis Biot-Savart field for a circular loop: B_z = mu0 I R^2 / (2 (R^2+d^2)^{3/2})."""
    r2 = radius_m ** 2
    return MU0_OVER_4PI * 2.0 * math.pi * current_a * r2 / (r2 + heights_m ** 2) ** 1.5


def axis_bz_sweep(config: MolecularConfig, heights_a: Iterable[float]) -> list[dict[str, float]]:
    """Compare B_CMH z-component at ring axis with analytic BS for a range of heights."""
    state = run_ring_scf(config)
    # Use signed mean current so the analytic formula matches the numerical BS sign.
    mean_current = float(np.mean(state.bond_currents_a))
    heights_a_arr = np.asarray(list(heights_a), dtype=float)
    heights_m = heights_a_arr * ANGSTROM
    axis_pts = np.column_stack([
        np.zeros(len(heights_m)),
        np.zeros(len(heights_m)),
        heights_m,
    ])
    from cmh_reciprocal_source import cmh_physical_b_field
    src = source_samples_from_state(config, state)
    b_bs_ax = biot_savart_at_points(axis_pts, src)
    b_cmh_ax = cmh_physical_b_field(axis_pts, src, state.site_positions_m, config)
    bz_bs = b_bs_ax[:, 2]
    bz_cmh = b_cmh_ax[:, 2]
    bz_analytic = _analytic_bs_axis_bz(config.radius_m, mean_current, heights_m)

    rows = []
    for idx, (h_a, h_r) in enumerate(zip(heights_a_arr, heights_m / config.radius_m)):
        denom_analytic = bz_analytic[idx] if abs(bz_analytic[idx]) > 1.0e-300 else 1.0e-300
        denom_bs_num = bz_bs[idx] if abs(bz_bs[idx]) > 1.0e-300 else 1.0e-300
        rows.append({
            "height_a": float(h_a),
            "height_over_radius": float(h_r),
            "bz_bs_numerical_t": float(bz_bs[idx]),
            "bz_bs_analytic_t": float(bz_analytic[idx]),
            "bz_cmh_scaled_t": float(bz_cmh[idx]),
            "ratio_bs_numerical_over_analytic": float(bz_bs[idx] / denom_analytic),
            "ratio_cmh_over_analytic": float(bz_cmh[idx] / denom_analytic),
            # Direct comparison of the completed CMH and numerical BS fields.
            "ratio_cmh_over_bs_numerical": float(bz_cmh[idx] / denom_bs_num),
        })
    return rows


# ---------------------------------------------------------------------------
# Calculation 4: asymmetric ring (heteroatom perturbation) current redistribution
# ---------------------------------------------------------------------------

def asymmetric_redistribution(config: MolecularConfig, delta_eps_ev_values: Iterable[float]) -> list[dict[str, float]]:
    """Apply a heteroatom onsite shift and verify population-weight cancellation.

    For a simple ring, the bond current is conserved (same on all bonds) by
    Kirchhoff's law.  At fixed bond current, the source-sample weight cancels
    the inverse population in the carrier velocity.  Site-population changes
    therefore cannot by themselves create a per-bond CMH source asymmetry in
    this line-current discretization.

    For each delta_epsilon (eV), runs the asymmetric ring with CMH on and off and
    reports:
      - per-bond A_CMH,t_i (the tangential CMH vector potential at each bond)
      - per-bond site populations (which encode the asymmetry)
      - physical field residual and cosine alignment for both cases
    """
    rows = []
    cfg_sym = replace(config, hetero_site=-1, hetero_onsite_ev=0.0, bond_alternation=0.0)
    state_sym = run_ring_scf(cfg_sym)
    fields_sym = run_fields(cfg_sym, state_sym)

    for dE in delta_eps_ev_values:
        cfg_asym = replace(config, hetero_site=0, hetero_onsite_ev=float(dE))
        state_asym = run_ring_scf(cfg_asym)
        fields_asym = run_fields(cfg_asym, state_asym)

        for bond_idx in range(config.n_sites):
            i_sym = float(state_sym.bond_currents_a[bond_idx])
            i_asym = float(state_asym.bond_currents_a[bond_idx])
            ay_sym = float(state_sym.bond_ay_t_m[bond_idx])
            ay_asym = float(state_asym.bond_ay_t_m[bond_idx])
            pop_sym = float(state_sym.site_populations[bond_idx])
            pop_asym = float(state_asym.site_populations[bond_idx])
            rows.append({
                "delta_eps_ev": float(dE),
                "bond_index": float(bond_idx),
                # Bond currents (uniform per Kirchhoff, but global magnitude changes)
                "current_sym_a": i_sym,
                "current_asym_a": i_asym,
                # Tangential A_CMH: this IS non-uniform per bond with broken symmetry
                "a_cmh_t_sym_tm": ay_sym,
                "a_cmh_t_asym_tm": ay_asym,
                "delta_a_cmh_t_tm": ay_asym - ay_sym,
                "frac_delta_a_cmh_t": (ay_asym - ay_sym) / max(abs(ay_sym), 1.0e-300),
                # Site populations (source of the velocity asymmetry)
                "site_pop_sym": pop_sym,
                "site_pop_asym": pop_asym,
                "delta_site_pop": pop_asym - pop_sym,
            })
        # Also record field-map metrics for sym vs asym
        rows.append({
            "delta_eps_ev": float(dE),
            "bond_index": -1.0,   # sentinel: row is field-map summary, not per-bond
            "current_sym_a": float(np.mean(state_sym.bond_currents_a)),
            "current_asym_a": float(np.mean(state_asym.bond_currents_a)),
            "a_cmh_t_sym_tm": 0.0,
            "a_cmh_t_asym_tm": 0.0,
            "delta_a_cmh_t_tm": 0.0,
            "frac_delta_a_cmh_t": 0.0,
            "site_pop_sym": 0.0,
            "site_pop_asym": 0.0,
            "delta_site_pop": 0.0,
            "physical_residual_sym": fields_sym["metrics"]["physical_residual_l2"],
            "physical_residual_asym": fields_asym["metrics"]["physical_residual_l2"],
            "cosine_alignment_sym": fields_sym["metrics"]["cosine_alignment"],
            "cosine_alignment_asym": fields_asym["metrics"]["cosine_alignment"],
        })
    return rows


# ---------------------------------------------------------------------------
# E1: NICS computation
# ---------------------------------------------------------------------------

# Published GIMIC bond currents (nA/T, 1 T external field).
# Sources: Fliegl, Jusélius, Sundholm (2009); Sundholm (2016 review).
# Sign convention: diatropic (aromatic) > 0.
GIMIC_REFERENCE: dict[str, dict] = {
    "benzene":        {"ring_current_na_per_t": 12.0,  "nics1_ppm": -10.2, "aromatic": True},
    "cyclobutadiene": {"ring_current_na_per_t": -20.0, "nics1_ppm": +18.1, "aromatic": False},
    "naphthalene":    {"ring_current_na_per_t": 12.0,  "nics1_ppm": -10.0, "aromatic": True},
    "azulene":        {"ring_current_na_per_t":  5.0,  "nics1_ppm":  -5.5, "aromatic": True},
    "annulene18":     {"ring_current_na_per_t": 24.0,  "nics1_ppm": -14.0, "aromatic": True},
    "corannulene":    {"ring_current_na_per_t": 15.0,  "nics1_ppm":  -8.5, "aromatic": True},
}


def ring_centroid(geometry: "MoleculeGeometry") -> np.ndarray:
    """Mean of all site positions (mass-centre approximation for the ring)."""
    return geometry.site_positions_m.mean(axis=0)


def nics_at_z(
    geometry: "MoleculeGeometry",
    state: "RingState",
    config: MolecularConfig,
    z_values_a: Iterable[float],
    b_ext_t: float = 1.0,
) -> list[dict[str, float]]:
    """Compute NICS(d) at z = d above the ring centroid (E3).

    Three channels computed:

    BS channel  — SCF with total_flux_phase=0, cmh_coupling_eta=0, B_ext Peierls.
                  Pure quantum Hückel response, no CMH feedback.
    CMH channel — SCF with total_flux_phase=0, full cmh_coupling_eta, B_ext Peierls.
                  Self-consistent CMH feedback under B_ext.
    BS-ref      — Biot-Savart field from the CMH-channel induced currents (for
                  comparison: how different is B_BS from B_CMH at the centroid?).

    NICS sign convention (London/CSGT):
        NICS(d) [ppm] = B_z^ind(centroid + d ẑ) / B_ext × 10^6
    Diatropic (aromatic): B_z^ind < 0 at centre → NICS < 0.  Correct.
    """
    z_vals_a_list = list(z_values_a)
    z_vals_m = np.asarray(z_vals_a_list) * ANGSTROM
    centroid = ring_centroid(geometry)
    obs_pts = np.column_stack([
        np.full(len(z_vals_m), centroid[0]),
        np.full(len(z_vals_m), centroid[1]),
        centroid[2] + z_vals_m,
    ])

    # BS channel: zero CMH, only B_ext.
    cfg_bs = replace(config, total_flux_phase=0.0, cmh_coupling_eta=0.0, scf_max_iter=1)
    state_bs = run_ring_scf(cfg_bs, geometry=geometry, b_ext_t=b_ext_t)
    src_bs = source_samples_from_state(config, state_bs, geometry=geometry)
    b_field_bs = biot_savart_at_points(obs_pts, src_bs)

    # CMH channel: full coupling, B_ext Peierls, self-consistent.
    cfg_cmh = replace(config, total_flux_phase=0.0)
    state_cmh = run_ring_scf(cfg_cmh, geometry=geometry, b_ext_t=b_ext_t)
    src_cmh = source_samples_from_state(config, state_cmh, geometry=geometry)
    from cmh_reciprocal_source import cmh_physical_b_field

    b_field_bs_from_cmh = biot_savart_at_points(obs_pts, src_cmh)
    b_field_cmh = cmh_physical_b_field(obs_pts, src_cmh, state_cmh.site_positions_m, config)

    mean_bs_a = float(np.mean(np.abs(state_bs.bond_currents_a)))
    mean_cmh_a = float(np.mean(np.abs(state_cmh.bond_currents_a)))

    rows = []
    for k, z_a in enumerate(z_vals_a_list):
        bz_bs = float(b_field_bs[k, 2])
        bz_bs_from_cmh = float(b_field_bs_from_cmh[k, 2])
        bz_cmh = float(b_field_cmh[k, 2])
        rows.append({
            "z_a": float(z_a),
            # Raw B_z values (T)
            "bz_bs_t": bz_bs,
            "bz_bs_from_cmh_state_t": bz_bs_from_cmh,
            "bz_cmh_t": bz_cmh,
            # NICS in ppm
            "nics_bs_ppm": bz_bs / b_ext_t * 1.0e6,
            "nics_bs_from_cmh_ppm": bz_bs_from_cmh / b_ext_t * 1.0e6,
            "nics_cmh_ppm": bz_cmh / b_ext_t * 1.0e6,
            # CMH correction relative to BS: (NICS_CMH - NICS_BS) / NICS_BS
            "nics_cmh_correction_frac": (bz_cmh - bz_bs) / max(abs(bz_bs), 1.0e-300),
            # Induced currents for reference
            "mean_induced_current_bs_a": mean_bs_a,
            "mean_induced_current_cmh_a": mean_cmh_a,
        })
    return rows


# ---------------------------------------------------------------------------
# E1: per-molecule runner
# ---------------------------------------------------------------------------

def run_molecule(
    name: str,
    geometry: "MoleculeGeometry",
    config: MolecularConfig,
    nics_z_values_a: tuple[float, ...] = (0.0, 0.5, 1.0, 2.0, 3.0),
    obs_extent_multiplier: float = 1.5,
) -> dict:
    """Run SCF, field maps, axis sweep, and NICS for one molecule.

    obs_extent_a is set to obs_extent_multiplier × molecular half-extent so the
    observation grid always covers the molecule regardless of size.
    """
    half_extent_a = float(np.max(np.abs(geometry.site_positions_m[:, :2]))) / ANGSTROM
    obs_extent_a = max(half_extent_a * obs_extent_multiplier + 2.0, config.obs_extent_a)
    cfg = replace(
        config,
        obs_extent_a=obs_extent_a,
    )
    state = run_ring_scf(cfg, geometry=geometry)
    fields = run_fields(cfg, state, geometry=geometry)

    # Skip NICS for systems with degenerate frontier orbitals (e.g. cyclobutadiene):
    # linear response is undefined / diverges for an open-shell singlet.
    evals = np.sort(state.eigenvalues_j.real)
    pi_e = geometry.pi_electrons
    n_occ = int(math.ceil(pi_e / 2))
    homo_lumo_gap = float(evals[n_occ] - evals[n_occ - 1]) if n_occ < len(evals) else 1.0
    degenerate = homo_lumo_gap < 0.01 * abs(evals[0]) + 1.0e-6 * EV
    if degenerate:
        nics_rows: list[dict] = [
            {"z_a": float(z), "bz_bs_induced_t": float("nan"), "bz_cmh_scaled_t": float("nan"),
             "nics_bs_ppm": float("nan"), "nics_cmh_ppm": float("nan"), "mean_induced_current_a": float("nan")}
            for z in nics_z_values_a
        ]
    else:
        nics_rows = nics_at_z(geometry, state, cfg, nics_z_values_a)
    def _nics1(key: str) -> float:
        return next((r[key] for r in nics_rows if abs(r["z_a"] - 1.0) < 1e-9), float("nan"))

    nics1_bs   = _nics1("nics_bs_ppm")
    nics1_cmh  = _nics1("nics_cmh_ppm")
    nics1_corr = (_nics1("nics_cmh_correction_frac")
                  if not degenerate and "nics_cmh_correction_frac" in nics_rows[0]
                  else float("nan"))
    ref = GIMIC_REFERENCE.get(name, {})
    mean_I_na = float(np.mean(state.bond_currents_a)) * 1.0e9
    return {
        "name": name,
        "geometry": geometry,
        "state": state,
        "fields": fields,
        "config": cfg,
        "nics_rows": nics_rows,
        "degenerate": degenerate,
        "table1_row": {
            "molecule": name,
            "n_sites": geometry.n_sites,
            "n_bonds": geometry.n_bonds,
            "pi_electrons": geometry.pi_electrons,
            "mean_bond_current_na": mean_I_na,
            "gimic_ring_current_na_per_t": ref.get("ring_current_na_per_t", float("nan")),
            "nics1_bs_ppm": nics1_bs,
            "nics1_cmh_ppm": nics1_cmh,
            "nics1_cmh_correction_frac": nics1_corr,
            "nics1_published_ppm": ref.get("nics1_ppm", float("nan")),
            "delta_nics1_bs_ppm": nics1_bs - ref.get("nics1_ppm", nics1_bs),
            "delta_nics1_cmh_ppm": nics1_cmh - ref.get("nics1_ppm", nics1_cmh),
            "S_B": fields["metrics"]["field_amplitude_ratio_l2"],
            "Delta_phys": fields["metrics"]["physical_residual_l2"],
            "Delta_shape": fields["metrics"]["shape_residual_l2"],
            "cosine_alignment": fields["metrics"]["cosine_alignment"],
            "converged": state.converged,
            "iterations": state.iterations,
        },
    }


def run_all_molecules(
    config: MolecularConfig,
    molecules: Optional[dict] = None,
) -> list[dict]:
    if molecules is None:
        molecules = {
            name: MOLECULE_REGISTRY[name]
            for name in PRODUCTION_MOLECULE_NAMES
        }
    results = []
    for name, geo in molecules.items():
        print(f"[INFO]   molecule: {name}")
        results.append(run_molecule(name, geo, config))
    return results


# ---------------------------------------------------------------------------
# E1: Figure 2 / 3 / 4 plots
# ---------------------------------------------------------------------------

def plot_molecule_results(out_dir: Path, results: list[dict]) -> None:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as exc:
        print(f"[WARN] matplotlib unavailable: {exc}")
        return

    names = [r["name"] for r in results]
    n_mol = len(results)

    # --- Figure 2: B_BS and B_CMH field maps ---
    fig2, axes2 = plt.subplots(n_mol, 2, figsize=(8.5, 3.5 * n_mol), constrained_layout=True)
    if n_mol == 1:
        axes2 = axes2[None, :]
    for row_idx, res in enumerate(results):
        cfg = res["config"]
        fields = res["fields"]
        n = cfg.n_obs
        x_a = fields["x_axis_m"] / ANGSTROM
        y_a = fields["y_axis_m"] / ANGSTROM
        extent = [x_a[0], x_a[-1], y_a[0], y_a[-1]]
        mag_bs = np.linalg.norm(fields["B_BS_T"], axis=1).reshape(n, n)
        mag_cmh = np.linalg.norm(fields["B_CMH_T"], axis=1).reshape(n, n)
        vmax = max(float(np.max(mag_bs)), float(np.max(mag_cmh)))
        for col, (title_tmpl, arr) in enumerate([
            (r"$|\mathbf{{B}}_\mathrm{{BS}}|$", mag_bs),
            (r"$|\mathbf{{B}}_\mathrm{{CMH}}|$", mag_cmh),
        ]):
            ax = axes2[row_idx, col]
            im = ax.imshow(arr.T, origin="lower", extent=extent, aspect="equal", vmin=0, vmax=vmax)
            ax.set_title(f"{res['name']} {title_tmpl}")
            ax.set_xlabel(r"$x$ ($\AA$)")
            ax.set_ylabel(r"$y$ ($\AA$)")
            fig2.colorbar(im, ax=ax, shrink=0.7, label="T")
    fig2.savefig(out_dir / "fig2_field_maps.png", dpi=180)
    plt.close(fig2)

    # --- Figure 3: NICS(d) profiles ---
    fig3, ax3 = plt.subplots(figsize=(6.5, 4.5), constrained_layout=True)
    for res in results:
        nics_rows = res["nics_rows"]
        z_vals = [r["z_a"] for r in nics_rows]
        nics_bs = [r["nics_bs_ppm"] for r in nics_rows]
        ax3.plot(z_vals, nics_bs, marker="o", label=res["name"])
    # Published NICS(1) markers
    for res in results:
        ref = GIMIC_REFERENCE.get(res["name"], {})
        pub = ref.get("nics1_ppm")
        if pub is not None:
            ax3.axhline(pub, linestyle=":", linewidth=0.7, color="grey")
    ax3.axhline(0.0, color="k", linewidth=0.6)
    ax3.set_xlabel(r"$d$ above ring centroid ($\AA$)")
    ax3.set_ylabel(r"NICS($d$) (ppm)")
    ax3.set_title("NICS profiles — BS channel")
    ax3.legend(fontsize=8)
    fig3.savefig(out_dir / "fig3_nics_profiles.png", dpi=180)
    plt.close(fig3)

    # --- Figure 4: on-axis CMH/BS ratio at d/R ---
    # Use molecule half-extent as effective radius proxy.
    fig4, ax4 = plt.subplots(figsize=(6.5, 4.5), constrained_layout=True)
    for res in results:
        geo = res["geometry"]
        cfg = res["config"]
        state = res["state"]
        R_m = float(np.max(np.linalg.norm(geo.site_positions_m[:, :2], axis=1)))
        if R_m < 1.0e-15:
            continue
        heights_a = np.linspace(R_m / ANGSTROM * 0.5, R_m / ANGSTROM * 12, 20)
        heights_m = heights_a * ANGSTROM
        axis_pts = np.column_stack([np.zeros(len(heights_m)), np.zeros(len(heights_m)), heights_m])
        from cmh_reciprocal_source import cmh_physical_b_field
        src = source_samples_from_state(cfg, state, geometry=geo)
        b_bs_ax = biot_savart_at_points(axis_pts, src)
        b_cmh_ax = cmh_physical_b_field(axis_pts, src, state.site_positions_m, cfg)
        bz_bs = b_bs_ax[:, 2]
        bz_cmh = b_cmh_ax[:, 2]
        ratio = bz_cmh / np.where(np.abs(bz_bs) > 1.0e-300, bz_bs, 1.0e-300)
        dr = heights_a / (R_m / ANGSTROM)
        ax4.plot(dr, ratio, marker=".", markersize=4, label=res["name"])
    ax4.axhline(1.0, color="k", linestyle="--", linewidth=0.8)
    ax4.set_xlabel(r"$d / R_\mathrm{mol}$")
    ax4.set_ylabel(r"$\eta B_z^\mathrm{CMH} / B_z^\mathrm{BS}$")
    ax4.set_title("On-axis CMH/BS ratio")
    ax4.set_xlim(left=0)
    ax4.legend(fontsize=8)
    fig4.savefig(out_dir / "fig4_axis_ratio.png", dpi=180)
    plt.close(fig4)

    print(f"[INFO] Figures written to {out_dir}")


# ---------------------------------------------------------------------------
# E2: spatial CMH vs BS difference maps and per-bond asymmetry
# ---------------------------------------------------------------------------

def spatial_difference_map(
    res_a: dict,
    res_b: dict,
) -> dict[str, np.ndarray]:
    """Return pointwise |B_CMH| - |B_BS| and the normalised difference map.

    res_a and res_b must be outputs of run_molecule() with the same grid shape.
    Used to compare two molecules or CMH vs BS for the same molecule.
    """
    fa = res_a["fields"]
    fb = res_b["fields"]
    mag_bs_a = np.linalg.norm(fa["B_BS_T"], axis=1)
    mag_cmh_a = np.linalg.norm(fa["B_CMH_T"], axis=1)
    mag_bs_b = np.linalg.norm(fb["B_BS_T"], axis=1)
    mag_cmh_b = np.linalg.norm(fb["B_CMH_T"], axis=1)
    diff_bs = mag_bs_a - mag_bs_b
    diff_cmh = mag_cmh_a - mag_cmh_b
    floor = max(float(np.max(mag_bs_a)), float(np.max(mag_bs_b)), 1.0e-300)
    return {
        "diff_bs_t": diff_bs,
        "diff_cmh_t": diff_cmh,
        "diff_normed_bs": diff_bs / floor,
        "diff_normed_cmh": diff_cmh / floor,
        "residual_cmh_minus_bs_t": mag_cmh_a - mag_bs_a,
        "residual_normed": (mag_cmh_a - mag_bs_a) / floor,
    }


def per_bond_asymmetry(
    name: str,
    geometry: "MoleculeGeometry",
    state: "RingState",
    config: MolecularConfig,
) -> list[dict[str, float]]:
    """Per-bond A_CMH,t and current distribution for E2 analysis.

    For polycyclics, bond currents are non-uniform (unlike a single Hückel loop),
    so B_CMH and B_BS have different spatial patterns.  This function records each
    bond's current, A_CMH,t, and the fraction it carries relative to the mean.
    """
    rows = []
    mean_i = float(np.mean(np.abs(state.bond_currents_a)))
    for b_idx, (i, j) in enumerate(geometry.bonds):
        cur = float(state.bond_currents_a[b_idx])
        ay = float(state.bond_ay_t_m[b_idx])
        ri = state.site_positions_m[i] / ANGSTROM
        rj = state.site_positions_m[j] / ANGSTROM
        rows.append({
            "molecule": name,
            "bond_index": b_idx,
            "site_i": i,
            "site_j": j,
            "mid_x_a": float(0.5 * (ri[0] + rj[0])),
            "mid_y_a": float(0.5 * (ri[1] + rj[1])),
            "bond_length_a": float(geometry.bond_lengths_m[b_idx]) / ANGSTROM,
            "bond_current_a": cur,
            "bond_current_frac": cur / max(mean_i, 1.0e-300),
            "a_cmh_t_tm": ay,
            "site_pop_i": float(state.site_populations[i]),
            "site_pop_j": float(state.site_populations[j]),
        })
    return rows


def e2_bs_cmh_residual_map(
    res: dict,
) -> dict[str, np.ndarray]:
    """Pointwise |B_CMH| - |B_BS| for a single molecule result."""
    fields = res["fields"]
    mag_bs = np.linalg.norm(fields["B_BS_T"], axis=1)
    mag_cmh = np.linalg.norm(fields["B_CMH_T"], axis=1)
    floor = max(float(np.max(mag_bs)), 1.0e-300)
    diff = mag_cmh - mag_bs
    return {
        "mag_bs_t": mag_bs,
        "mag_cmh_t": mag_cmh,
        "diff_t": diff,
        "diff_normed": diff / floor,
        "x_axis_m": fields["x_axis_m"],
        "y_axis_m": fields["y_axis_m"],
    }


def plot_e2_maps(out_dir: Path, results: list[dict]) -> None:
    """Figure 5 — per-molecule |B_CMH| - |B_BS| residual maps (E2)."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.colors import TwoSlopeNorm
    except Exception as exc:
        print(f"[WARN] matplotlib unavailable: {exc}")
        return

    n_mol = len(results)
    fig, axes = plt.subplots(1, n_mol, figsize=(4.0 * n_mol, 4.0), constrained_layout=True)
    if n_mol == 1:
        axes = [axes]
    for ax, res in zip(axes, results):
        cfg = res["config"]
        rmap = e2_bs_cmh_residual_map(res)
        n = cfg.n_obs
        x_a = rmap["x_axis_m"] / ANGSTROM
        y_a = rmap["y_axis_m"] / ANGSTROM
        extent = [x_a[0], x_a[-1], y_a[0], y_a[-1]]
        arr = rmap["diff_normed"].reshape(n, n)
        vmax = max(float(np.max(np.abs(arr))), 1.0e-12)
        norm = TwoSlopeNorm(vmin=-vmax, vcenter=0.0, vmax=vmax)
        im = ax.imshow(arr.T, origin="lower", extent=extent, aspect="equal",
                       cmap="RdBu_r", norm=norm)
        fig.colorbar(im, ax=ax, shrink=0.7, label=r"$(|B_\mathrm{CMH}|-|B_\mathrm{BS}|)/\max|B_\mathrm{BS}|$")
        ax.set_title(res["name"])
        ax.set_xlabel(r"$x$ ($\AA$)")
        ax.set_ylabel(r"$y$ ($\AA$)")
        # Overlay bond skeleton
        geo = res["geometry"]
        for i, j in geo.bonds:
            xi = geo.site_positions_m[i, 0] / ANGSTROM
            xj = geo.site_positions_m[j, 0] / ANGSTROM
            yi = geo.site_positions_m[i, 1] / ANGSTROM
            yj = geo.site_positions_m[j, 1] / ANGSTROM
            ax.plot([xi, xj], [yi, yj], "k-", linewidth=0.6, alpha=0.5)
    fig.suptitle(r"E2: $|B_\mathrm{CMH}| - |B_\mathrm{BS}|$ spatial residual")
    fig.savefig(out_dir / "fig5_e2_cmh_bs_residual.png", dpi=180)
    plt.close(fig)
    print(f"[INFO] fig5_e2_cmh_bs_residual.png written")


# ---------------------------------------------------------------------------
# E4: NV magnetometry predictions
# ---------------------------------------------------------------------------
# NV centres measure the projection of B along the NV axis (typically ẑ for a
# molecule lying flat on a surface).  The completed CMH source is evaluated
# directly at each standoff so its magnitude and spatial pattern can be
# compared with the long-range Biot--Savart field.
#
# Physical scale: a 12 nA ring current (benzene at 1 T) produces at 10 nm:
#   B_z ≈ μ₀ I R² / (2(R²+d²)^{3/2}) ≈ 1.5 nT
# We normalise by B_ext so the output is in nT/T.

NV_STANDOFFS_NM: tuple[float, ...] = (5.0, 10.0, 20.0)    # nm
NV_SCAN_EXTENT_NM: float = 30.0                             # half-extent of scan plane
NV_N_SCAN: int = 61                                         # must be odd


def _nv_obs_grid(standoff_nm: float, extent_nm: float, n: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (points, x_nm, y_nm) for an NV scan plane at standoff_nm."""
    x_m = np.linspace(-extent_nm * 1.0e-9, extent_nm * 1.0e-9, n)
    y_m = np.linspace(-extent_nm * 1.0e-9, extent_nm * 1.0e-9, n)
    xg, yg = np.meshgrid(x_m, y_m, indexing="ij")
    zg = np.full_like(xg, standoff_nm * 1.0e-9)
    pts = np.stack([xg.ravel(), yg.ravel(), zg.ravel()], axis=1)
    return pts, x_m * 1.0e9, y_m * 1.0e9


def nv_field_map(
    geometry: "MoleculeGeometry",
    state: "RingState",
    config: MolecularConfig,
    standoff_nm: float,
    b_ext_t: float = 1.0,
    extent_nm: float = NV_SCAN_EXTENT_NM,
    n_scan: int = NV_N_SCAN,
) -> dict[str, np.ndarray]:
    """Compute B_BS and B_CMH on an NV scan plane at standoff_nm above the molecule.

    Uses the B_ext-induced state (same as NICS: total_flux_phase=0, B_ext Peierls)
    so the output is naturally normalised per unit applied field [T/T] → convert
    to [nT/T] by multiplying by 1e9.

    Returns a dict with 2-D arrays (shape n_scan × n_scan) and line-scan vectors.
    """
    cfg_bs = replace(config, total_flux_phase=0.0, cmh_coupling_eta=0.0, scf_max_iter=1)
    state_bs = run_ring_scf(cfg_bs, geometry=geometry, b_ext_t=b_ext_t)
    src_bs = source_samples_from_state(config, state_bs, geometry=geometry)

    cfg_cmh = replace(config, total_flux_phase=0.0)
    state_cmh = run_ring_scf(cfg_cmh, geometry=geometry, b_ext_t=b_ext_t)
    src_cmh = source_samples_from_state(config, state_cmh, geometry=geometry)

    pts, x_nm, y_nm = _nv_obs_grid(standoff_nm, extent_nm, n_scan)

    from cmh_reciprocal_source import cmh_physical_b_field
    b_bs_flat = biot_savart_at_points(pts, src_bs)
    b_bs_from_cmh = biot_savart_at_points(pts, src_cmh)
    b_cmh_flat = cmh_physical_b_field(pts, src_cmh, state_cmh.site_positions_m, config)

    # Convert T → nT/T
    scale = 1.0e9 / b_ext_t

    def _z(arr):
        return (arr[:, 2] * scale).reshape(n_scan, n_scan)
    def _mag(arr):
        return (np.linalg.norm(arr, axis=1) * scale).reshape(n_scan, n_scan)

    diff_z = (_z(b_cmh_flat) - _z(b_bs_flat))  # CMH correction to B_z in nT/T
    diff_mag = (_mag(b_cmh_flat) - _mag(b_bs_flat))

    return {
        "standoff_nm": standoff_nm,
        "x_nm": x_nm,
        "y_nm": y_nm,
        "bz_bs_nt_per_t": _z(b_bs_flat),
        "bz_cmh_nt_per_t": _z(b_cmh_flat),
        "bmag_bs_nt_per_t": _mag(b_bs_flat),
        "bmag_cmh_nt_per_t": _mag(b_cmh_flat),
        "delta_bz_nt_per_t": diff_z,          # CMH − BS correction
        "delta_bmag_nt_per_t": diff_mag,
    }


def nv_line_scan(nv_map: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
    """Extract the central x line scan (y=0) from an nv_field_map result."""
    n = nv_map["bz_bs_nt_per_t"].shape[0]
    mid = n // 2
    return {
        "x_nm": nv_map["x_nm"],
        "bz_bs_nt_per_t": nv_map["bz_bs_nt_per_t"][:, mid],
        "bz_cmh_nt_per_t": nv_map["bz_cmh_nt_per_t"][:, mid],
        "delta_bz_nt_per_t": nv_map["delta_bz_nt_per_t"][:, mid],
        "bmag_bs_nt_per_t": nv_map["bmag_bs_nt_per_t"][:, mid],
        "bmag_cmh_nt_per_t": nv_map["bmag_cmh_nt_per_t"][:, mid],
    }


def run_nv_predictions(
    mol_results: list[dict],
    standoffs_nm: tuple[float, ...] = NV_STANDOFFS_NM,
    extent_nm: float = NV_SCAN_EXTENT_NM,
    n_scan: int = NV_N_SCAN,
) -> list[dict]:
    """Run NV predictions for each molecule at each standoff.

    Skips degenerate molecules (cyclobutadiene).
    Returns a flat list of result dicts keyed by (molecule, standoff_nm).
    """
    out = []
    for res in mol_results:
        if res.get("degenerate", False):
            continue
        name = res["name"]
        geo = res["geometry"]
        cfg = res["config"]
        state = res["state"]
        for d_nm in standoffs_nm:
            print(f"[INFO]     NV {name} @ {d_nm:.0f} nm")
            nv_map = nv_field_map(geo, state, cfg, d_nm,
                                  extent_nm=extent_nm, n_scan=n_scan)
            line = nv_line_scan(nv_map)
            out.append({
                "molecule": name,
                "standoff_nm": d_nm,
                "nv_map": nv_map,
                "line_scan": line,
            })
    return out


def nv_table_rows(nv_results: list[dict]) -> list[dict[str, float]]:
    """Summary table: peak B_z (BS and CMH channels) and delta at each standoff."""
    rows = []
    for r in nv_results:
        m = r["nv_map"]
        peak_bs = float(np.max(np.abs(m["bz_bs_nt_per_t"])))
        peak_cmh = float(np.max(np.abs(m["bz_cmh_nt_per_t"])))
        peak_delta = float(np.max(np.abs(m["delta_bz_nt_per_t"])))
        rows.append({
            "molecule": r["molecule"],
            "standoff_nm": r["standoff_nm"],
            "peak_bz_bs_nt_per_t": peak_bs,
            "peak_bz_cmh_nt_per_t": peak_cmh,
            "peak_delta_bz_nt_per_t": peak_delta,
            "cmh_correction_frac": peak_delta / max(peak_bs, 1.0e-300),
        })
    return rows


def plot_e4_nv(out_dir: Path, nv_results: list[dict]) -> None:
    """Figure 6 — NV line scans: B_z (BS) and CMH correction Δ B_z vs x at each standoff."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as exc:
        print(f"[WARN] matplotlib unavailable: {exc}")
        return

    # Group by molecule
    molecules = list(dict.fromkeys(r["molecule"] for r in nv_results))
    standoffs = sorted(set(r["standoff_nm"] for r in nv_results))
    n_mol = len(molecules)
    n_soff = len(standoffs)

    # Panel layout: rows = standoffs, cols = molecules, two y-axes per panel
    fig, axes = plt.subplots(n_soff, n_mol,
                             figsize=(4.5 * n_mol, 3.5 * n_soff),
                             constrained_layout=True, squeeze=False)

    for row_idx, d_nm in enumerate(standoffs):
        for col_idx, mol in enumerate(molecules):
            ax = axes[row_idx, col_idx]
            match = next((r for r in nv_results
                          if r["molecule"] == mol and r["standoff_nm"] == d_nm), None)
            if match is None:
                ax.set_visible(False)
                continue
            ls = match["line_scan"]
            x = ls["x_nm"]
            bz_bs = ls["bz_bs_nt_per_t"]
            delta = ls["delta_bz_nt_per_t"]

            ax2 = ax.twinx()
            ax.plot(x, bz_bs, color="C0", label=r"$B_z^\mathrm{BS}$")
            ax2.plot(x, delta, color="C1", linestyle="--",
                     label=r"$\Delta B_z^\mathrm{CMH}$")
            ax.set_xlabel(r"$x$ (nm)")
            if col_idx == 0:
                ax.set_ylabel(r"$B_z^\mathrm{BS}$ (nT/T)", color="C0")
            if col_idx == n_mol - 1:
                ax2.set_ylabel(r"$\Delta B_z$ (nT/T)", color="C1")
            ax.set_title(f"{mol}  d={d_nm:.0f} nm")
            ax.tick_params(axis="y", colors="C0")
            ax2.tick_params(axis="y", colors="C1")

    fig.suptitle("E4: NV magnetometry predictions (per unit applied field)")
    fig.savefig(out_dir / "fig6_e4_nv_line_scans.png", dpi=180)
    plt.close(fig)
    print(f"[INFO] fig6_e4_nv_line_scans.png written")


# ---------------------------------------------------------------------------
# E5: temperature-dependent screening  κ(T) = κ₀ √(T / T_ref)
# ---------------------------------------------------------------------------
# Physical motivation: κ parameterises the Lorentzian envelope of the CMH
# kernel.  A Debye-Hückel-like T-dependence models the increase in thermal
# phonon / carrier scattering with temperature.  BS has no T-dependence at
# this level; any T-variation of B_CMH is a distinguishing signature.
#
# We run three observables vs T:
#   1. S_B   — near-field suppression (field-map metric)
#   2. NICS(1) — BS and CMH channels at the ring centroid
#   3. NV peak B_z — at 10 nm standoff (most relevant NV distance)

E5_T_REF_K: float = 300.0          # reference temperature (room temperature)
E5_T_VALUES_K: tuple = (100, 150, 200, 250, 300, 350, 400, 450, 500)
E5_NV_STANDOFF_NM: float = 10.0


def kappa_at_temperature(kappa0_a: float, t_k: float, t_ref_k: float = E5_T_REF_K) -> float:
    """Return κ(T) in Å using the Debye-Hückel √T law."""
    return kappa0_a * math.sqrt(max(t_k, 1.0) / t_ref_k)


def sweep_temperature(
    geometry: "MoleculeGeometry",
    config: MolecularConfig,
    t_values_k: Iterable[float] = E5_T_VALUES_K,
    nv_standoff_nm: float = E5_NV_STANDOFF_NM,
    nv_n_scan: int = 21,
) -> list[dict[str, float]]:
    """Sweep temperature for one molecule: κ(T), S_B(T), NICS(1)(T), NV peak(T).

    Each temperature sets kappa_a = κ(T) in a fresh config; everything else
    (η, geometry, bond currents from B_ext SCF) is held constant.
    """
    kappa0 = config.kappa_a
    rows = []
    for t_k in t_values_k:
        kappa_t = kappa_at_temperature(kappa0, float(t_k))
        cfg_t = replace(config, kappa_a=kappa_t)

        # S_B and Delta_phys from the driving-flux state.
        state_t = run_ring_scf(cfg_t, geometry=geometry)
        fields_t = run_fields(cfg_t, state_t, geometry=geometry)

        # NICS(1) from B_ext-induced SCF
        evals = np.sort(state_t.eigenvalues_j.real)
        pi_e = geometry.pi_electrons
        n_occ = int(math.ceil(pi_e / 2))
        homo_lumo_gap = float(evals[n_occ] - evals[n_occ - 1]) if n_occ < len(evals) else 1.0
        degenerate = homo_lumo_gap < 0.01 * abs(evals[0]) + 1.0e-6 * EV
        if degenerate:
            nics1_bs = nics1_cmh = float("nan")
        else:
            nics_rows = nics_at_z(geometry, state_t, cfg_t, (1.0,))
            nics1_bs = nics_rows[0]["nics_bs_ppm"]
            nics1_cmh = nics_rows[0]["nics_cmh_ppm"]

        # NV peak at standoff
        nv_map = nv_field_map(geometry, state_t, cfg_t, nv_standoff_nm,
                               extent_nm=NV_SCAN_EXTENT_NM, n_scan=nv_n_scan)
        peak_bz_bs = float(np.max(np.abs(nv_map["bz_bs_nt_per_t"])))
        peak_bz_cmh = float(np.max(np.abs(nv_map["bz_cmh_nt_per_t"])))
        peak_delta = float(np.max(np.abs(nv_map["delta_bz_nt_per_t"])))

        rows.append({
            "temperature_k": float(t_k),
            "kappa_a": kappa_t,
            "kappa_over_kappa0": kappa_t / kappa0,
            "S_B": fields_t["metrics"]["field_amplitude_ratio_l2"],
            "Delta_phys": fields_t["metrics"]["physical_residual_l2"],
            "Delta_shape": fields_t["metrics"]["shape_residual_l2"],
            "cosine_alignment": fields_t["metrics"]["cosine_alignment"],
            "nics1_bs_ppm": nics1_bs,
            "nics1_cmh_ppm": nics1_cmh,
            "nics1_cmh_correction_frac": (nics1_cmh - nics1_bs) / max(abs(nics1_bs), 1.0e-300),
            "peak_bz_bs_nt_per_t": peak_bz_bs,
            "peak_bz_cmh_nt_per_t": peak_bz_cmh,
            "peak_delta_bz_nt_per_t": peak_delta,
            "nv_cmh_over_bs_frac": peak_bz_cmh / max(peak_bz_bs, 1.0e-300),
        })
    return rows


def plot_e5_temperature(out_dir: Path, t_rows: list[dict], mol_name: str) -> None:
    """Figure 7 — temperature dependence: κ(T), S_B(T), NICS(1)(T), NV peak(T)."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as exc:
        print(f"[WARN] matplotlib unavailable: {exc}")
        return

    t_k = [r["temperature_k"] for r in t_rows]
    kappa = [r["kappa_a"] for r in t_rows]
    sb = [r["S_B"] for r in t_rows]
    nics_bs = [r["nics1_bs_ppm"] for r in t_rows]
    nics_cmh = [r["nics1_cmh_ppm"] for r in t_rows]
    nv_bs = [r["peak_bz_bs_nt_per_t"] for r in t_rows]
    nv_cmh = [r["peak_bz_cmh_nt_per_t"] for r in t_rows]

    fig, axes = plt.subplots(2, 2, figsize=(9.0, 6.5), constrained_layout=True)
    fig.suptitle(f"E5: temperature-dependent screening — {mol_name}")

    ax = axes[0, 0]
    ax.plot(t_k, kappa, marker="o", color="C0")
    ax.set_xlabel("T (K)")
    ax.set_ylabel(r"$\kappa(T)$ (Å)")
    ax.set_title(r"Screening length $\kappa(T) = \kappa_0\sqrt{T/T_0}$")

    ax = axes[0, 1]
    ax.plot(t_k, sb, marker="s", color="C1")
    ax.set_xlabel("T (K)")
    ax.set_ylabel(r"$\mathcal{S}_B$")
    ax.set_title("Near-field suppression vs T")

    ax = axes[1, 0]
    ax.plot(t_k, nics_bs, marker="o", color="C0", label="BS")
    ax.plot(t_k, nics_cmh, marker="s", color="C1", linestyle="--", label="CMH")
    ax.set_xlabel("T (K)")
    ax.set_ylabel("NICS(1) (ppm)")
    ax.set_title("NICS(1) vs T")
    ax.legend(fontsize=8)

    ax = axes[1, 1]
    ax.plot(t_k, nv_bs, marker="o", color="C0", label="BS")
    ax.plot(t_k, nv_cmh, marker="s", color="C1", linestyle="--", label="CMH")
    ax.set_xlabel("T (K)")
    ax.set_ylabel(f"peak $B_z$ (nT/T) @ {E5_NV_STANDOFF_NM:.0f} nm")
    ax.set_title("NV peak signal vs T")
    ax.legend(fontsize=8)

    fig.savefig(out_dir / "fig7_e5_temperature.png", dpi=180)
    plt.close(fig)
    print(f"[INFO] fig7_e5_temperature.png written")


# ---------------------------------------------------------------------------
# E6: Möbius twist sweep — B_CMH vs B_BS as a function of tube radius
# ---------------------------------------------------------------------------
# Physical argument: in a flat ring the ionic E-field at each bond midpoint
# points radially inward.  v × E_ion is therefore tangential → same direction
# as the bond current → C_i ∝ ẑ for all i → B_CMH and B_BS differ only in
# amplitude (κ-kernel vs 1/r²).
#
# In a Möbius ring the E-field has an out-of-plane component that varies with
# the twist angle.  v × E_ion acquires a spatially varying direction → B_CMH
# has a different *spatial pattern* than B_BS even for the same current topology.
# This is measured by:
#   1. Δ_BS — spatial residual ||B_BS - α B_CMH|| / ||B_BS||  (should rise with twist)
#   2. cosine alignment — cos θ between B_BS and B_CMH vectors (should fall with twist)
#   3. Bz asymmetry — |B_CMH,z(top)| / |B_CMH,z(bottom)| on a pair of on-axis points
#      (Möbius ring breaks top/bottom symmetry; B_BS is symmetric, B_CMH is not)

E6_N_VALUES: tuple[int, ...] = (18,)
E6_RING_RADII_A: dict[int, float] = {16: 1.8, 18: 2.0}
E6_TUBE_RADII_A: tuple[float, ...] = (0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.75, 1.0)


def _on_axis_bz_asymmetry(
    obs_top: np.ndarray,
    obs_bot: np.ndarray,
    src: dict[str, np.ndarray],
    state: "RingState",
    config: MolecularConfig,
) -> dict[str, float]:
    """Compute B_z asymmetry between two symmetric on-axis points."""
    from cmh_reciprocal_source import cmh_physical_b_field

    b_bs_top = biot_savart_at_points(obs_top, src)
    b_bs_bot = biot_savart_at_points(obs_bot, src)
    b_cmh_top = cmh_physical_b_field(obs_top, src, state.site_positions_m, config)
    b_cmh_bot = cmh_physical_b_field(obs_bot, src, state.site_positions_m, config)
    bz_bs_t = float(b_bs_top[0, 2])
    bz_bs_b = float(b_bs_bot[0, 2])
    bz_cmh_t = float(b_cmh_top[0, 2])
    bz_cmh_b = float(b_cmh_bot[0, 2])
    # Asymmetry: (top - bottom) / (top + bottom); zero for symmetric field
    denom_bs = abs(bz_bs_t) + abs(bz_bs_b) + 1.0e-300
    denom_cmh = abs(bz_cmh_t) + abs(bz_cmh_b) + 1.0e-300
    return {
        "bz_bs_top": bz_bs_t,
        "bz_bs_bot": bz_bs_b,
        "bz_cmh_top": bz_cmh_t,
        "bz_cmh_bot": bz_cmh_b,
        "bs_top_bot_asymmetry": (bz_bs_t - bz_bs_b) / denom_bs,
        "cmh_top_bot_asymmetry": (bz_cmh_t - bz_cmh_b) / denom_cmh,
    }


def sweep_twist(
    n: int,
    config: MolecularConfig,
    tube_radii_a: Iterable[float] = E6_TUBE_RADII_A,
    ring_radius_a: Optional[float] = None,
    obs_height_a: float = 3.0,
) -> list[dict[str, float]]:
    """Sweep tube radius (= degree of Möbius twist) for [n]annulene.

    For each tube_radius_a:
     - Build Möbius geometry
     - Run SCF (driving-flux state for S_B / Δ_BS consistency with earlier calcs)
     - Compute field maps → metrics
     - Compute on-axis B_z asymmetry between +z and -z mirror points
    """
    if ring_radius_a is None:
        ring_radius_a = E6_RING_RADII_A.get(n, 4.0)
    rows = []
    for r_a in tube_radii_a:
        r_a = float(r_a)
        geo = make_mobius_annulene(n, ring_radius_a=ring_radius_a, tube_radius_a=r_a)
        # obs_extent must cover the slightly expanded ring
        half_a = float(np.max(np.abs(geo.site_positions_m[:, :2]))) / ANGSTROM
        obs_ext = max(half_a * 1.4 + 2.0, config.obs_extent_a)
        cfg = replace(config, obs_extent_a=obs_ext)
        state = run_ring_scf(cfg, geometry=geo)
        fields = run_fields(cfg, state, geometry=geo)

        # On-axis asymmetry: one point above, one below, same d from centroid
        centroid = ring_centroid(geo)
        d_m = obs_height_a * ANGSTROM
        obs_top = (centroid + np.array([0.0, 0.0, d_m]))[None, :]
        obs_bot = (centroid - np.array([0.0, 0.0, d_m]))[None, :]
        src = source_samples_from_state(cfg, state, geometry=geo)
        asym = _on_axis_bz_asymmetry(obs_top, obs_bot, src, state, cfg)

        row = {
            "n_sites": n,
            "tube_radius_a": r_a,
            "ring_radius_a": ring_radius_a,
            "twist_ratio": r_a / ring_radius_a,
            "converged": float(state.converged),
            "iterations": float(state.iterations),
        }
        row.update(fields["metrics"])
        row.update(asym)
        rows.append(row)
    return rows


def plot_e6_twist(out_dir: Path, sweep_rows_by_n: dict[int, list[dict]]) -> None:
    """Figure 8 — Möbius twist sweep: Δ_BS, cosine alignment, and B_z asymmetry."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as exc:
        print(f"[WARN] matplotlib unavailable: {exc}")
        return

    fig, axes = plt.subplots(1, 3, figsize=(12.0, 4.5), constrained_layout=True)
    colors = {16: "C0", 18: "C1"}
    for n, rows in sweep_rows_by_n.items():
        twist = [r["twist_ratio"] for r in rows]
        delta = [r["physical_residual_l2"] for r in rows]
        cos_a = [r["cosine_alignment"] for r in rows]
        asym_bs = [r["bs_top_bot_asymmetry"] for r in rows]
        asym_cmh = [r["cmh_top_bot_asymmetry"] for r in rows]
        c = colors.get(n, "C2")
        label = f"[{n}]annulene"

        axes[0].plot(twist, delta, marker="o", color=c, label=label)
        axes[1].plot(twist, cos_a, marker="s", color=c, label=label)
        axes[2].plot(twist, asym_bs, marker="o", linestyle="--", color=c,
                     alpha=0.5, label=f"{label} BS")
        axes[2].plot(twist, asym_cmh, marker="s", linestyle="-", color=c,
                     label=f"{label} CMH")

    axes[0].set_xlabel(r"$r/R$ (twist ratio)")
    axes[0].set_ylabel(r"$\Delta_\mathrm{phys}$")
    axes[0].set_title("Physical-field residual vs twist")
    axes[0].legend(fontsize=8)

    axes[1].set_xlabel(r"$r/R$ (twist ratio)")
    axes[1].set_ylabel(r"$\cos\theta$ (B$_\mathrm{CMH}$, B$_\mathrm{BS}$)")
    axes[1].set_title("Cosine alignment vs twist")
    axes[1].set_ylim(-1.05, 1.05)
    axes[1].axhline(0.0, color="k", linewidth=0.5)
    axes[1].legend(fontsize=8)

    axes[2].axhline(0.0, color="k", linewidth=0.5)
    axes[2].set_xlabel(r"$r/R$ (twist ratio)")
    axes[2].set_ylabel(r"$B_z^\mathrm{top} - B_z^\mathrm{bot}$  asymmetry")
    axes[2].set_title(r"Top/bottom $B_z$ asymmetry (BS vs CMH)")
    axes[2].legend(fontsize=7)

    fig.suptitle("E6: Möbius twist — CMH vs BS spatial divergence")
    fig.savefig(out_dir / "fig8_e6_mobius_twist.png", dpi=180)
    plt.close(fig)
    print("[INFO] fig8_e6_mobius_twist.png written")


def write_csv(path: Path, rows: list[dict[str, float]]) -> None:
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def maybe_plot(
    out_dir: Path,
    config: MolecularConfig,
    fields: dict[str, object],
    radius_rows,
    density_rows,
    height_rows=None,
    eta_rows=None,
    axis_rows=None,
    asym_rows=None,
) -> None:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as exc:
        print(f"[WARN] matplotlib unavailable: {exc}")
        return

    n = config.n_obs
    x_a = fields["x_axis_m"] / ANGSTROM
    y_a = fields["y_axis_m"] / ANGSTROM
    extent = [x_a[0], x_a[-1], y_a[0], y_a[-1]]
    b_bs = fields["B_BS_T"]
    b_cmh = fields["B_CMH_T"]
    mag_bs = np.linalg.norm(b_bs, axis=1).reshape(n, n)
    mag_cmh = np.linalg.norm(b_cmh, axis=1).reshape(n, n)
    shared_max = max(float(np.max(mag_bs)), float(np.max(mag_cmh)))

    fig, axes = plt.subplots(1, 2, figsize=(8.5, 4.0), constrained_layout=True)
    for ax, title, arr in [
        (axes[0], r"Biot--Savart $|\mathbf{B}_{\rm BS}|$ ($\mathrm{T}$)", mag_bs),
        (axes[1], r"CMH $|\mathbf{B}_{\rm CMH}|$ ($\mathrm{T}$)", mag_cmh),
    ]:
        im = ax.imshow(arr.T, origin="lower", extent=extent, aspect="equal")
        ax.set_title(title)
        ax.set_xlabel(r"$x$ ($\AA$)")
        ax.set_ylabel(r"$y$ ($\AA$)")
        fig.colorbar(im, ax=ax, shrink=0.8)
    fig.savefig(out_dir / "molecular_field_maps.png", dpi=220)
    plt.close(fig)

    if radius_rows:
        fig, ax = plt.subplots(figsize=(5.5, 4.0), constrained_layout=True)
        ax.plot([r["ring_radius_a"] for r in radius_rows], [r["field_amplitude_ratio_l2"] for r in radius_rows], marker="o")
        ax.set_xlabel(r"ring radius $R$ ($\AA$)")
        ax.set_ylabel(r"$\mathcal{S}_B$")
        fig.savefig(out_dir / "width_scaling.png", dpi=220)
        plt.close(fig)

    if density_rows:
        fig, ax = plt.subplots(figsize=(5.5, 4.0), constrained_layout=True)
        ax.plot([r["density_scale"] for r in density_rows], [r["field_amplitude_ratio_l2"] for r in density_rows], marker="o")
        ax.set_xlabel(r"carrier-density scale $n/n_0$")
        ax.set_ylabel(r"$\mathcal{S}_B$")
        ax.set_xscale("log")
        fig.savefig(out_dir / "carrier_density_scaling.png", dpi=220)
        plt.close(fig)

    # --- Calc 1: scan-height sweep ---
    if height_rows:
        h_vals = [r["observation_height_a"] for r in height_rows]
        delta_vals = [r["physical_residual_l2"] for r in height_rows]
        sb_vals = [r["field_amplitude_ratio_l2"] for r in height_rows]
        fig, axes = plt.subplots(1, 2, figsize=(10.0, 4.0), constrained_layout=True)
        axes[0].plot(h_vals, delta_vals, marker="o")
        axes[0].set_xlabel(r"scan height $d$ ($\AA$)")
        axes[0].set_ylabel(r"$\Delta_\mathrm{phys}$")
        axes[0].set_title("Physical-field residual vs scan height")
        axes[1].plot(h_vals, sb_vals, marker="s", color="C1")
        axes[1].set_xlabel(r"scan height $d$ ($\AA$)")
        axes[1].set_ylabel(r"$\mathcal{S}_B$")
        axes[1].set_title("Near-field suppression vs scan height")
        fig.savefig(out_dir / "scan_height_sweep.png", dpi=220)
        plt.close(fig)

    # --- Calc 2: eta scan ---
    if eta_rows:
        facs = [r["eta_factor"] for r in eta_rows]
        fracs = [r["mean_fractional_di"] for r in eta_rows]
        fig, ax = plt.subplots(figsize=(5.5, 4.0), constrained_layout=True)
        ax.loglog(facs, fracs, marker="o")
        # Reference slope-1 line through first point
        f0, fr0 = facs[0], fracs[0]
        ref = [fr0 * (f / f0) for f in facs]
        ax.loglog(facs, ref, "k--", label=r"slope $1$")
        ax.set_xlabel(r"auxiliary multiplier $\lambda$")
        ax.set_ylabel(r"$\|\Delta\mathbf{I}\|/\|\mathbf{I}_0\|$")
        ax.set_title("Numerical CMH rescaling check")
        ax.legend()
        fig.savefig(out_dir / "eta_scan.png", dpi=220)
        plt.close(fig)

    # --- Calc 3: on-axis field comparison ---
    if axis_rows:
        h_r = [r["height_over_radius"] for r in axis_rows]
        ratio_cmh_over_bs = [r["ratio_cmh_over_bs_numerical"] for r in axis_rows]
        ratio_bs_num_over_analytic = [r["ratio_bs_numerical_over_analytic"] for r in axis_rows]
        fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.0), constrained_layout=True)
        axes[0].plot(h_r, ratio_bs_num_over_analytic, marker="o")
        axes[0].axhline(1.0, color="k", linestyle="--", linewidth=0.8)
        axes[0].set_xlabel(r"$d/R$")
        axes[0].set_ylabel(r"$B_z^\mathrm{BS,num}/B_z^\mathrm{BS,analytic}$")
        axes[0].set_title("Numerical BS vs analytic loop formula")
        axes[1].plot(h_r, ratio_cmh_over_bs, marker="s", color="C1")
        axes[1].set_xlabel(r"$d/R$")
        axes[1].set_ylabel(r"$B_z^\mathrm{CMH,ext}/B_z^\mathrm{BS,num}$")
        axes[1].set_title("Completed CMH / numerical BS")
        fig.savefig(out_dir / "axis_bs_recovery.png", dpi=220)
        plt.close(fig)

    # --- Calc 4: asymmetric redistribution ---
    if asym_rows:
        # Filter to per-bond rows only (bond_index >= 0)
        bond_rows = [r for r in asym_rows if r["bond_index"] >= 0]
        if bond_rows:
            delta_eps_vals = sorted(set(r["delta_eps_ev"] for r in bond_rows))
            fig, axes = plt.subplots(1, len(delta_eps_vals), figsize=(4.5 * len(delta_eps_vals), 4.0), constrained_layout=True, squeeze=False)
            for col_idx, dE in enumerate(delta_eps_vals):
                sub = [r for r in bond_rows if r["delta_eps_ev"] == dE]
                sub.sort(key=lambda r: r["bond_index"])
                bonds = [r["bond_index"] for r in sub]
                frac_a = [r["frac_delta_a_cmh_t"] for r in sub]
                axes[0, col_idx].bar(bonds, frac_a)
                axes[0, col_idx].set_xlabel(r"bond index $i$")
                axes[0, col_idx].set_ylabel(r"$\Delta A_{\mathrm{CMH},t} / A_{\mathrm{CMH},t}^{(0)}$")
                axes[0, col_idx].set_title(rf"$\Delta\epsilon={dE:.2f}$ eV")
            fig.savefig(out_dir / "asymmetric_redistribution.png", dpi=220)
            plt.close(fig)


def parse_float_list(text: str) -> list[float]:
    return [float(x.strip()) for x in text.split(",") if x.strip()]


def parse_args(argv: Optional[list[str]] = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Compute CMH observables for simple molecular ring systems.")
    p.add_argument("--n-sites", type=int, default=MolecularConfig.n_sites)
    p.add_argument("--pi-electrons", type=int, default=MolecularConfig.pi_electrons)
    p.add_argument("--ring-radius-a", type=float, default=MolecularConfig.ring_radius_a)
    p.add_argument("--hopping-ev", type=float, default=MolecularConfig.hopping_ev)
    p.add_argument("--total-flux-phase", type=float, default=MolecularConfig.total_flux_phase)
    p.add_argument("--cmh-coupling-eta", type=float, default=MolecularConfig.cmh_coupling_eta)
    p.add_argument("--hetero-site", type=int, default=MolecularConfig.hetero_site)
    p.add_argument("--hetero-onsite-ev", type=float, default=MolecularConfig.hetero_onsite_ev)
    p.add_argument("--ion-softening-a", type=float, default=MolecularConfig.ion_softening_a)
    p.add_argument("--ion-screening-a", type=float, default=MolecularConfig.ion_screening_a)
    p.add_argument("--kappa-a", type=float, default=MolecularConfig.kappa_a)
    p.add_argument("--cmh-screening-inv-a", type=float, default=MolecularConfig.cmh_screening_inv_a)
    p.add_argument("--observation-height-a", type=float, default=MolecularConfig.observation_height_a)
    p.add_argument("--obs-extent-a", type=float, default=MolecularConfig.obs_extent_a)
    p.add_argument("--n-obs", type=int, default=MolecularConfig.n_obs)
    p.add_argument("--bond-alternation", type=float, default=MolecularConfig.bond_alternation)
    p.add_argument("--bond-subdivisions", type=int, default=MolecularConfig.bond_subdivisions)
    p.add_argument("--scf-max-iter", type=int, default=MolecularConfig.scf_max_iter)
    p.add_argument("--scf-mix", type=float, default=MolecularConfig.scf_mix)
    p.add_argument("--scf-tol", type=float, default=MolecularConfig.scf_tol)
    p.add_argument("--density-scale", type=float, default=MolecularConfig.density_scale)
    p.add_argument("--density-screening-power", type=float, default=MolecularConfig.density_screening_power)
    p.add_argument("--radius-sweep-a", default="1.1,1.4,1.8,2.4,3.2", help="comma-separated ring radii in Angstrom")
    p.add_argument("--density-sweep", default="0.25,0.5,1,2,4", help="comma-separated density scales")
    # Calc 1: scan-height sweep
    p.add_argument("--height-sweep-a", default="1.0,2.0,3.0,5.0,10.0,20.0,40.0",
                   help="comma-separated observation heights in Angstrom for scan-height sweep")
    # Calc 2: eta scan
    p.add_argument("--eta-factors", default="0.1,0.3,1.0,3.0,10.0",
                   help="comma-separated multipliers of default eta for coupling scan")
    # Calc 3: on-axis heights
    p.add_argument("--axis-heights-a", default="1.0,2.0,3.0,5.0,8.0,14.0,25.0,50.0,100.0",
                   help="comma-separated on-axis observation heights in Angstrom")
    # Calc 4: asymmetric perturbation
    p.add_argument("--delta-eps-ev", default="0.1,0.3,1.0",
                   help="comma-separated heteroatom onsite shifts in eV")
    p.add_argument("--nv-n-scan", type=int, default=NV_N_SCAN,
                   help="grid points per side for NV scan plane (must be odd)")
    p.add_argument("--out-dir", type=Path, default=Path(MolecularConfig.out_dir))
    p.add_argument("--no-plots", action="store_true")
    return p.parse_args(argv)


def config_from_args(args: argparse.Namespace) -> MolecularConfig:
    if args.n_sites < 3:
        raise SystemExit("--n-sites must be >= 3")
    if args.pi_electrons <= 0 or args.pi_electrons > 2 * args.n_sites:
        raise SystemExit("--pi-electrons must be in 1..2*n_sites")
    if args.n_obs < 5 or args.n_obs % 2 == 0:
        raise SystemExit("--n-obs must be an odd integer >= 5")
    if args.bond_subdivisions < 1:
        raise SystemExit("--bond-subdivisions must be positive")
    return MolecularConfig(
        n_sites=args.n_sites,
        pi_electrons=args.pi_electrons,
        ring_radius_a=args.ring_radius_a,
        hopping_ev=args.hopping_ev,
        total_flux_phase=args.total_flux_phase,
        cmh_coupling_eta=args.cmh_coupling_eta,
        hetero_site=args.hetero_site,
        hetero_onsite_ev=args.hetero_onsite_ev,
        bond_alternation=args.bond_alternation,
        ion_softening_a=args.ion_softening_a,
        ion_screening_a=args.ion_screening_a,
        kappa_a=args.kappa_a,
        cmh_screening_inv_a=args.cmh_screening_inv_a,
        observation_height_a=args.observation_height_a,
        obs_extent_a=args.obs_extent_a,
        n_obs=args.n_obs,
        bond_subdivisions=args.bond_subdivisions,
        scf_max_iter=args.scf_max_iter,
        scf_mix=args.scf_mix,
        scf_tol=args.scf_tol,
        density_scale=args.density_scale,
        density_screening_power=args.density_screening_power,
        out_dir=str(args.out_dir),
    )


def main(argv: Optional[list[str]] = None) -> int:
    args = parse_args(argv)
    config = config_from_args(args)
    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    print("[INFO] Running molecular CMH ring calculation")
    state0 = run_ring_scf(replace(config, cmh_coupling_eta=0.0, scf_max_iter=1))
    state = run_ring_scf(config)
    fields = run_fields(config, state)

    radius_rows = sweep_radius(config, parse_float_list(args.radius_sweep_a))
    density_rows = sweep_density(config, parse_float_list(args.density_sweep))
    redist_rows = redistribution_rows(config, state0, state)

    # --- Four new calculations ---
    print("[INFO] Calc 1: scan-height sweep")
    height_rows = sweep_scan_height(config, parse_float_list(args.height_sweep_a))

    print("[INFO] Calc 2: eta scan")
    eta_rows = sweep_eta(config, parse_float_list(args.eta_factors))

    print("[INFO] Calc 3: on-axis BS recovery")
    axis_rows = axis_bz_sweep(config, parse_float_list(args.axis_heights_a))

    print("[INFO] Calc 4: asymmetric redistribution")
    asym_rows = asymmetric_redistribution(config, parse_float_list(args.delta_eps_ev))

    # --- E1: real molecules ---
    print("[INFO] E1: running all molecules")
    mol_results = run_all_molecules(config)
    table1_rows = [r["table1_row"] for r in mol_results]

    # --- E4: molecular fields at NV-scale stand-off distances ---
    print("[INFO] E4: molecular fields at NV-scale stand-off distances")
    nv_results = run_nv_predictions(mol_results, n_scan=args.nv_n_scan)
    nv_summary_rows = nv_table_rows(nv_results)

    # --- E6: Möbius twist sweep ---
    print("[INFO] E6: Möbius twist sweep")
    e6_rows_by_n: dict[int, list[dict]] = {}
    for n_mob in E6_N_VALUES:
        print(f"[INFO]   Möbius [{n_mob}]annulene")
        e6_rows_by_n[n_mob] = sweep_twist(n_mob, config)

    # --- E5: temperature-dependent screening (benzene only) ---
    print("[INFO] E5: temperature sweep")
    benzene_res = next((r for r in mol_results if r["name"] == "benzene"), None)
    e5_rows: list[dict] = []
    if benzene_res is not None:
        e5_rows = sweep_temperature(
            benzene_res["geometry"], benzene_res["config"],
            nv_n_scan=args.nv_n_scan,
        )

    summary = {
        "config": asdict(config),
        "state": {
            "converged": state.converged,
            "iterations": state.iterations,
            "site_populations": state.site_populations.tolist(),
            "bond_currents_a": state.bond_currents_a.tolist(),
            "bond_ay_t_m": state.bond_ay_t_m.tolist(),
            "eigenvalues_ev": (state.eigenvalues_j / EV).tolist(),
        },
        "metrics": fields["metrics"],
        "observable_definitions": {
            "field_amplitude_ratio_l2": "||B_CMH||_2/||B_BS||_2 for the physical fields",
            "physical_residual_l2": "||B_BS - B_CMH||_2/||B_BS||_2",
            "shape_residual_l2": "||B_BS - alpha_fit B_CMH||_2/||B_BS||_2",
            "width_scaling": "near-field metrics versus ring_radius_a",
            "carrier_density_scaling": "near-field metrics versus density_scale through kappa and ionic screening",
            "current_redistribution": "site and bond-current changes between zero-feedback and CMH-feedback fixed points",
            "scan_height_sweep": "Delta_phys and S_B versus observation height d (Angstrom)",
            "eta_scan": "fractional bond-current redistribution versus an auxiliary CMH multiplier; eta remains fixed",
            "axis_bz_sweep": "on-axis B_z (numerical BS and physical CMH) versus d/R",
            "asymmetric_redistribution": "per-bond delta_I/I_0 for heteroatom onsite shifts",
        },
        "scf_history": state.history,
    }
    (out_dir / "observables_summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True), encoding="utf-8")
    write_csv(out_dir / "width_scaling.csv", radius_rows)
    write_csv(out_dir / "carrier_density_scaling.csv", density_rows)
    write_csv(out_dir / "current_redistribution.csv", redist_rows)
    write_csv(out_dir / "scan_height_sweep.csv", height_rows)
    write_csv(out_dir / "eta_scan.csv", eta_rows)
    write_csv(out_dir / "axis_bz_sweep.csv", axis_rows)
    asym_bond_rows = [r for r in asym_rows if r.get("bond_index", -1) >= 0]
    asym_summary_rows = [r for r in asym_rows if r.get("bond_index", -1) < 0]
    write_csv(out_dir / "asymmetric_redistribution.csv", asym_bond_rows)
    write_csv(out_dir / "asymmetric_field_summary.csv", asym_summary_rows)
    write_csv(out_dir / "table1_molecules.csv", table1_rows)
    all_bond_asym: list[dict] = []
    for res in mol_results:
        mol_dir = out_dir / res["name"]
        mol_dir.mkdir(parents=True, exist_ok=True)
        write_csv(mol_dir / "nics.csv", res["nics_rows"])
        bond_rows = per_bond_asymmetry(res["name"], res["geometry"], res["state"], res["config"])
        write_csv(mol_dir / "bond_asymmetry.csv", bond_rows)
        all_bond_asym.extend(bond_rows)
        rmap = e2_bs_cmh_residual_map(res)
        np.savez(
            mol_dir / "field_maps.npz",
            obs_points_m=res["fields"]["obs_points_m"],
            B_BS_T=res["fields"]["B_BS_T"],
            B_CMH_T=res["fields"]["B_CMH_T"],
            x_axis_m=res["fields"]["x_axis_m"],
            y_axis_m=res["fields"]["y_axis_m"],
            site_positions_m=res["state"].site_positions_m,
            bond_currents_a=res["state"].bond_currents_a,
            e2_diff_normed=rmap["diff_normed"],
        )
    write_csv(out_dir / "e2_bond_asymmetry_all.csv", all_bond_asym)
    write_csv(out_dir / "e5_temperature_sweep.csv", e5_rows)
    for n_mob, rows in e6_rows_by_n.items():
        write_csv(out_dir / f"e6_mobius{n_mob}_twist_sweep.csv", rows)
    write_csv(out_dir / "e4_nv_summary.csv", nv_summary_rows)
    for r in nv_results:
        mol_dir = out_dir / r["molecule"]
        mol_dir.mkdir(parents=True, exist_ok=True)
        d_nm = int(r["standoff_nm"])
        write_csv(mol_dir / f"nv_line_scan_{d_nm}nm.csv",
                  [{k: float(v[i]) for k, v in r["line_scan"].items()}
                   for i in range(len(r["line_scan"]["x_nm"]))])

    np.savez(
        out_dir / "molecular_field_maps.npz",
        config_json=np.array(json.dumps(asdict(config), sort_keys=True)),
        metrics_json=np.array(json.dumps(fields["metrics"], sort_keys=True)),
        obs_points_m=fields["obs_points_m"],
        x_axis_m=fields["x_axis_m"],
        y_axis_m=fields["y_axis_m"],
        B_BS_T=fields["B_BS_T"],
        B_CMH_T=fields["B_CMH_T"],
        source_positions_m=fields["source_positions_m"],
        source_currents_a=fields["source_currents_a"],
        source_electron_weights=fields["source_electron_weights"],
        source_C_T=fields["source_C_T"],
        site_positions_m=state.site_positions_m,
        site_populations=state.site_populations,
        bond_currents_a=state.bond_currents_a,
        bond_ay_t_m=state.bond_ay_t_m,
    )

    if not args.no_plots:
        maybe_plot(out_dir, config, fields, radius_rows, density_rows,
                   height_rows=height_rows, eta_rows=eta_rows,
                   axis_rows=axis_rows, asym_rows=asym_rows)
        plot_molecule_results(out_dir, mol_results)
        plot_e2_maps(out_dir, mol_results)
        plot_e4_nv(out_dir, nv_results)
        if e5_rows:
            plot_e5_temperature(out_dir, e5_rows, "benzene")
        if e6_rows_by_n:
            plot_e6_twist(out_dir, e6_rows_by_n)

    print("[OK] Wrote", out_dir)
    print("[METRIC] physical field-amplitude ratio:", f"{fields['metrics']['field_amplitude_ratio_l2']:.6e}")
    print("[METRIC] physical residual:", f"{fields['metrics']['physical_residual_l2']:.6e}")
    print("[METRIC] best-fit shape residual:", f"{fields['metrics']['shape_residual_l2']:.6e}")
    print("[METRIC] cosine alignment:", f"{fields['metrics']['cosine_alignment']:.6e}")
    print("[METRIC] converged:", state.converged, "iterations:", state.iterations)
    # Summary of new calculations
    if height_rows:
        dvals = [r["physical_residual_l2"] for r in height_rows]
        print(f"[METRIC] Delta_phys at heights {[r['observation_height_a'] for r in height_rows]} A: {[f'{v:.3f}' for v in dvals]}")
    if eta_rows:
        frac_di_strs = [f"{r['mean_fractional_di']:.3e}" for r in eta_rows]
        print("[METRIC] eta-scan frac-dI:", frac_di_strs)
    if axis_rows:
        ratios = [r["ratio_cmh_over_analytic"] for r in axis_rows]
        dr_strs = [f"{r['height_over_radius']:.1f}" for r in axis_rows]
        ratio_strs = [f"{v:.3f}" for v in ratios]
        print("[METRIC] on-axis CMH/analytic ratios at d/R=", dr_strs, ":", ratio_strs)
    if table1_rows:
        print("[TABLE1] molecule | NICSzz(1)_BS | NICSzz(1)_CMH | correction | S_B | Delta_phys")
        for row in table1_rows:
            corr = row.get("nics1_cmh_correction_frac", float("nan"))
            corr_str = f"{corr:+.4f}" if corr == corr else "   nan  "
            print(f"  {row['molecule']:14s}  {row['nics1_bs_ppm']:+8.2f} ppm  "
                  f"{row['nics1_cmh_ppm']:+8.2f} ppm  "
                  f"corr={corr_str}  "
                  f"S_B={row['S_B']:.4f}  Delta_phys={row['Delta_phys']:.4f}")
    for n_mob, rows in e6_rows_by_n.items():
        print(f"[E6] Mobius [{n_mob}]annulene  r/R | Delta_phys | cos_align | BS_asym | CMH_asym")
        for row in rows:
            print(f"  r/R={row['twist_ratio']:.3f}  Delta_phys={row['physical_residual_l2']:.4f}"
                  f"  cos={row['cosine_alignment']:.4f}"
                  f"  BS_asym={row['bs_top_bot_asymmetry']:+.4f}"
                  f"  CMH_asym={row['cmh_top_bot_asymmetry']:+.4f}")
    if e5_rows:
        print("[E5] T(K)  kappa(A)  S_B    NICS(1)_BS  NICS(1)_CMH  NV_CMH/BS")
        for row in e5_rows:
            print(f"  {row['temperature_k']:4.0f}  {row['kappa_a']:.5f}  "
                  f"{row['S_B']:.4f}  {row['nics1_bs_ppm']:+7.2f} ppm  "
                  f"{row['nics1_cmh_ppm']:+8.4f} ppm  "
                  f"{row['nv_cmh_over_bs_frac']:.1f}x")
    if nv_summary_rows:
        print("[NV] molecule | standoff | peak_Bz_BS | peak_dBz_CMH | CMH/BS frac")
        for row in nv_summary_rows:
            print(f"  {row['molecule']:14s}  {row['standoff_nm']:4.0f} nm  "
                  f"peak_BS={row['peak_bz_bs_nt_per_t']:8.3f} nT/T  "
                  f"delta={row['peak_delta_bz_nt_per_t']:8.4f} nT/T  "
                  f"frac={row['cmh_correction_frac']:.4f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
