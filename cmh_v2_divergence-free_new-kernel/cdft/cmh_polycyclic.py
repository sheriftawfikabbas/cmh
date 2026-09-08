#!/usr/bin/env python3
"""CMH and Biot--Savart fields for a set of molecular Hückel graphs.

This module extends the single-ring calculation in cmh_molecular_observables.py
to a set of well-studied aromatic molecules:

    benzene           — 6-site monocycle
    naphthalene       — two fused 6-rings
    azulene           — fused 5- and 7-rings
    annulene18        — 18-site monocycle
    corannulene       — idealized planar C20 connectivity graph

For each molecule the code:
  1. Constructs the site positions and bond list
  2. Solves the Hückel Hamiltonian with an external magnetic-field Peierls phase
     (A_ext = 1/2 B_ext x r in the symmetric gauge)
  3. Extracts bond currents from the density matrix
  4. Evaluates the CMH source, vector potential, and field on an observation grid
  5. Computes the axial response B_z_induced(0,0,d) / B_ext in ppm

Both B_BS and B_CMH are computed from the same bond currents. The theory
parameters (eta = 1/c^2, kappa = 0.005816 Angstrom, k = 1 Angstrom^-1) are held
fixed at the conditional values stated in the manuscript.

Usage:
    python cmh_polycyclic.py --out-dir results/polycyclic_run
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

import numpy as np

# Reuse the kernel and constants from the working module.
from cmh_molecular_observables import (
    E_CHARGE, HBAR, C_LIGHT, ANGSTROM, EV,
    MolecularConfig,
    biot_savart_at_points,
    field_metrics,
    density_matrix_from_h,
    MOLECULE_REGISTRY,
)
from cmh_reciprocal_source import (
    cmh_physical_b_field,
    cmh_vector_potential_extended_unscaled,
)


# ---------------------------------------------------------------------------
# Molecular geometry definitions
# ---------------------------------------------------------------------------

@dataclass
class MoleculeGeometry:
    """A generic molecular geometry: site positions and undirected bonds."""
    name: str
    site_positions_m: np.ndarray  # (N, 3) in meters
    bonds: list[tuple[int, int]]  # oriented bond list (i, j) with i < j
    n_pi_electrons: int
    onsite_ev: np.ndarray = None  # (N,) onsite energies in eV; None = zero
    hopping_ev: float = 2.70      # nearest-neighbor hopping in eV

    def __post_init__(self):
        if self.onsite_ev is None:
            self.onsite_ev = np.zeros(len(self.site_positions_m))

    @property
    def n_sites(self) -> int:
        return len(self.site_positions_m)

    @property
    def n_bonds(self) -> int:
        return len(self.bonds)

    def centroid_m(self) -> np.ndarray:
        return self.site_positions_m.mean(axis=0)


def _from_shared_geometry(name: str) -> MoleculeGeometry:
    """Adapt one validated geometry from the shared molecular registry."""
    shared = MOLECULE_REGISTRY[name]
    return MoleculeGeometry(
        name=name,
        site_positions_m=shared.site_positions_m.copy(),
        bonds=list(shared.bonds),
        n_pi_electrons=shared.pi_electrons,
    )


def benzene() -> MoleculeGeometry:
    return _from_shared_geometry("benzene")


def cyclobutadiene() -> MoleculeGeometry:
    return _from_shared_geometry("cyclobutadiene")


def naphthalene() -> MoleculeGeometry:
    return _from_shared_geometry("naphthalene")


def azulene() -> MoleculeGeometry:
    return _from_shared_geometry("azulene")


def annulene18() -> MoleculeGeometry:
    return _from_shared_geometry("annulene18")


def coronene() -> MoleculeGeometry:
    """Idealized planar C24H12 coronene graph from seven fused hexagons."""
    bond_length_a = 1.42
    centers = [np.zeros(2)]
    center_radius = math.sqrt(3.0) * bond_length_a
    for k in range(6):
        angle = math.pi / 6.0 + k * math.pi / 3.0
        centers.append(center_radius * np.array([math.cos(angle), math.sin(angle)]))

    coordinate_to_index: dict[tuple[float, float], int] = {}
    coordinates: list[list[float]] = []
    bonds: set[tuple[int, int]] = set()
    for center in centers:
        hexagon_indices = []
        for k in range(6):
            angle = k * math.pi / 3.0
            point = center + bond_length_a * np.array([math.cos(angle), math.sin(angle)])
            key = (round(float(point[0]), 10), round(float(point[1]), 10))
            if key not in coordinate_to_index:
                coordinate_to_index[key] = len(coordinates)
                coordinates.append([float(point[0]), float(point[1]), 0.0])
            hexagon_indices.append(coordinate_to_index[key])
        for k in range(6):
            i = hexagon_indices[k]
            j = hexagon_indices[(k + 1) % 6]
            bonds.add((min(i, j), max(i, j)))

    geometry = MoleculeGeometry(
        name="coronene",
        site_positions_m=np.asarray(coordinates) * ANGSTROM,
        bonds=sorted(bonds),
        n_pi_electrons=24,
    )
    if geometry.n_sites != 24 or geometry.n_bonds != 30:
        raise RuntimeError(
            f"invalid coronene graph: {geometry.n_sites} sites, {geometry.n_bonds} bonds"
        )
    return geometry


def corannulene() -> MoleculeGeometry:
    """Return the shared idealized planar C20H10 corannulene graph."""
    return _from_shared_geometry("corannulene")


def all_molecules() -> dict[str, MoleculeGeometry]:
    return {
        "benzene": _from_shared_geometry("benzene"),
        "naphthalene": _from_shared_geometry("naphthalene"),
        "azulene": _from_shared_geometry("azulene"),
        "annulene18": _from_shared_geometry("annulene18"),
        "corannulene": corannulene(),
    }


# ---------------------------------------------------------------------------
# Hückel Hamiltonian with external field + CMH feedback
# ---------------------------------------------------------------------------

def peierls_phase_external_b(
    site_i: np.ndarray,
    site_j: np.ndarray,
    b_ext_t: float,
) -> float:
    """Peierls phase for a bond from site_i to site_j under B_ext = B_ext z_hat.

    Symmetric gauge A_ext = 1/2 B_ext (z_hat x r) = (1/2) B_ext (-y, x, 0).

    With ``H[i,j]`` carrying the phase for the oriented bond i -> j, gauge
    covariance of an electron Hamiltonian gives
        H_ij -> H_ij exp(+i (e/hbar) integral_i^j A dot dl).
    This is the convention used by ``huckel_hamiltonian`` in the shared
    molecular implementation.
    """
    midpoint = 0.5 * (site_i + site_j)
    a_at_mid = 0.5 * b_ext_t * np.array([-midpoint[1], midpoint[0], 0.0])
    dl = site_j - site_i
    integral = np.dot(a_at_mid, dl)  # in T * m^2
    return (E_CHARGE / HBAR) * integral


def peierls_phase_cmh(
    a_cmh_tangential_tm: float,
    bond_length_m: float,
    eta: float,
) -> float:
    """Peierls phase from the CMH vector potential along a bond.

    theta_cmh = (e / hbar) * eta * A_CMH_t * ell
    """
    return (E_CHARGE / HBAR) * eta * a_cmh_tangential_tm * bond_length_m


def build_hamiltonian(
    geometry: MoleculeGeometry,
    bond_ay_cmh_tm: np.ndarray,     # (n_bonds,) tangential CMH A on each bond
    b_ext_t: float,
    eta: float,
) -> np.ndarray:
    """Assemble the Hückel Hamiltonian in the site basis with all Peierls phases."""
    n = geometry.n_sites
    h = np.diag(geometry.onsite_ev * EV).astype(complex)
    hop = geometry.hopping_ev * EV
    for bond_idx, (i, j) in enumerate(geometry.bonds):
        ri = geometry.site_positions_m[i]
        rj = geometry.site_positions_m[j]
        bond_length = float(np.linalg.norm(rj - ri))
        theta_ext = peierls_phase_external_b(ri, rj, b_ext_t)
        theta_cmh = peierls_phase_cmh(bond_ay_cmh_tm[bond_idx], bond_length, eta)
        theta = theta_ext + theta_cmh
        hij = -hop * np.exp(1j * theta)
        h[i, j] = hij
        h[j, i] = np.conjugate(hij)
    return h


def bond_currents_from_polycyclic_h(
    h: np.ndarray,
    rho: np.ndarray,
    bonds: list[tuple[int, int]],
) -> np.ndarray:
    """Return oriented electric current on each bond.

    For ``rho[i,j] = <c_j^dagger c_i>``, continuity gives the electron-number
    flow i -> j as ``-(2/hbar) Im(H_ij rho_ji)``.  Multiplication by the
    electron charge ``-e`` therefore gives the conventional electric current
    ``+(2e/hbar) Im(H_ij rho_ji)`` along i -> j.
    """
    currents = np.zeros(len(bonds))
    for k, (i, j) in enumerate(bonds):
        currents[k] = (E_CHARGE / HBAR) * 2.0 * np.imag(h[i, j] * rho[j, i])
    return currents


# ---------------------------------------------------------------------------
# Source construction for polycyclic molecules
# ---------------------------------------------------------------------------

def source_samples_polycyclic(
    geometry: MoleculeGeometry,
    bond_currents_a: np.ndarray,
    site_populations: np.ndarray,
    density_matrix: np.ndarray,
    bond_subdivisions: int = 14,
) -> dict[str, np.ndarray]:
    """Subdivide each bond into segments and generate source samples for the CMH kernel."""
    positions = []
    tangents = []
    dl_vecs = []
    currents = []
    electron_weights = []

    for bond_idx, (i, j) in enumerate(geometry.bonds):
        ri = geometry.site_positions_m[i]
        rj = geometry.site_positions_m[j]
        vec = rj - ri
        bond_length = float(np.linalg.norm(vec))
        tangent = vec / bond_length
        dl = bond_length / bond_subdivisions
        # Dimensionless electron population assigned to the bond.  It cancels
        # the inverse population in the velocity at fixed current, but keeping
        # the stored weight dimensionless makes the discretization auditable.
        bond_e = max(0.5 * (site_populations[i] + site_populations[j]), 1.0e-14)

        for m in range(bond_subdivisions):
            u = (m + 0.5) / bond_subdivisions
            positions.append((1.0 - u) * ri + u * rj)
            tangents.append(tangent)
            dl_vecs.append(tangent * dl)
            currents.append(bond_currents_a[bond_idx])
            electron_weights.append(bond_e / bond_subdivisions)

    return {
        "positions": np.asarray(positions),
        "tangents": np.asarray(tangents),
        "dl_vecs": np.asarray(dl_vecs),
        "currents": np.asarray(currents),
        "electron_weights": np.asarray(electron_weights),
    }


# ---------------------------------------------------------------------------
# SCF driver for a polycyclic molecule under an external B field
# ---------------------------------------------------------------------------

@dataclass
class PolycyclicState:
    geometry: MoleculeGeometry
    bond_currents_a: np.ndarray
    site_populations: np.ndarray
    bond_ay_cmh_tm: np.ndarray
    density_matrix: np.ndarray
    eigenvalues_ev: np.ndarray
    b_ext_t: float
    converged: bool
    iterations: int


def _cmh_a_on_bonds(
    geometry: MoleculeGeometry,
    src: dict[str, np.ndarray],
    config: MolecularConfig,
) -> np.ndarray:
    """Evaluate the tangential CMH vector potential at each bond midpoint."""
    midpoints = []
    tangents = []
    for (i, j) in geometry.bonds:
        ri = geometry.site_positions_m[i]
        rj = geometry.site_positions_m[j]
        midpoints.append(0.5 * (ri + rj))
        tangents.append((rj - ri) / np.linalg.norm(rj - ri))
    midpoints = np.asarray(midpoints)
    tangents = np.asarray(tangents)
    avec_mid = cmh_vector_potential_extended_unscaled(
        midpoints, src, geometry.site_positions_m, config,
    )
    return np.sum(avec_mid * tangents, axis=1)


def run_polycyclic_scf(
    geometry: MoleculeGeometry,
    config: MolecularConfig,
    b_ext_t: float = 1.0,
    max_iter: int = 100,
    mix: float = 0.25,
    tol: float = 1.0e-6,
) -> PolycyclicState:
    """Solve for the CMH-self-consistent electronic state of a polycyclic molecule.

    The external magnetic field induces an equilibrium ring current via Peierls
    phases. The CMH vector potential feeds back into the Hamiltonian, producing
    a self-consistent state.
    """
    n_bonds = geometry.n_bonds
    ay = np.zeros(n_bonds)

    converged = False
    iterations = 0
    for it in range(1, max_iter + 1):
        h = build_hamiltonian(geometry, ay, b_ext_t, config.cmh_coupling_eta)
        rho, eigenvalues_j = density_matrix_from_h(h, geometry.n_pi_electrons)
        pops = np.real(np.diag(rho))
        currents = bond_currents_from_polycyclic_h(h, rho, geometry.bonds)

        src = source_samples_polycyclic(geometry, currents, pops, rho, config.bond_subdivisions)
        ay_out = _cmh_a_on_bonds(geometry, src, config)

        ay_new = (1.0 - mix) * ay + mix * ay_out
        delta_denom = float(np.linalg.norm(ay_new))
        if delta_denom < 1.0e-30:
            delta = 0.0
        else:
            delta = float(np.linalg.norm(ay_new - ay) / delta_denom)
        ay = ay_new
        iterations = it
        if delta < tol and it > 3:
            converged = True
            break

    # Final rebuild
    h = build_hamiltonian(geometry, ay, b_ext_t, config.cmh_coupling_eta)
    rho, eigenvalues_j = density_matrix_from_h(h, geometry.n_pi_electrons)
    pops = np.real(np.diag(rho))
    currents = bond_currents_from_polycyclic_h(h, rho, geometry.bonds)

    return PolycyclicState(
        geometry=geometry,
        bond_currents_a=currents,
        site_populations=pops,
        bond_ay_cmh_tm=ay,
        density_matrix=rho,
        eigenvalues_ev=eigenvalues_j / EV,
        b_ext_t=b_ext_t,
        converged=converged,
        iterations=iterations,
    )


# ---------------------------------------------------------------------------
# Observables: field maps, on-axis, NICS
# ---------------------------------------------------------------------------

def compute_field_maps(
    state: PolycyclicState,
    config: MolecularConfig,
    obs_extent_a: float = 6.0,
    n_obs: int = 41,
    obs_height_a: float = 1.0,
) -> dict[str, np.ndarray]:
    """Evaluate B_BS and the physical B_CMH on an observation plane above the molecule."""
    centroid = state.geometry.centroid_m()
    xs = np.linspace(-obs_extent_a, obs_extent_a, n_obs) * ANGSTROM
    ys = np.linspace(-obs_extent_a, obs_extent_a, n_obs) * ANGSTROM
    xg, yg = np.meshgrid(xs, ys, indexing="ij")
    zg = np.full_like(xg, obs_height_a * ANGSTROM)
    points = np.stack([xg.ravel() + centroid[0], yg.ravel() + centroid[1], zg.ravel()], axis=1)

    src = source_samples_polycyclic(
        state.geometry, state.bond_currents_a, state.site_populations,
        state.density_matrix, config.bond_subdivisions,
    )
    b_bs = biot_savart_at_points(points, src)
    b_cmh = cmh_physical_b_field(points, src, state.geometry.site_positions_m, config)

    return {
        "points_m": points,
        "xs_a": xs / ANGSTROM,
        "ys_a": ys / ANGSTROM,
        "B_BS_T": b_bs,
        "B_CMH_T": b_cmh,
    }


def compute_nics(
    state: PolycyclicState,
    config: MolecularConfig,
    heights_a: list[float],
) -> list[dict[str, float]]:
    """Compute the NICS(d) values at the ring centroid for a list of heights.

    Sign convention (Schleyer 1996): NICS = -sigma_iso where sigma is the
    isotropic shielding tensor. The isotropic shielding for a B_ext along z is
    sigma_iso = -B_z_induced / B_ext, so
        NICS(d) = B_z_induced(d) / B_ext  (in ppm).

    Aromatic (diamagnetic) molecules have B_z_induced < 0 (shielding), giving
    NICS < 0; antiaromatic (paramagnetic) molecules have B_z_induced > 0,
    giving NICS > 0.

    Reports both the BS and CMH predictions.
    """
    centroid = state.geometry.centroid_m()
    points_m = np.array([centroid + np.array([0.0, 0.0, h * ANGSTROM]) for h in heights_a])

    src = source_samples_polycyclic(
        state.geometry, state.bond_currents_a, state.site_populations,
        state.density_matrix, config.bond_subdivisions,
    )
    b_bs = biot_savart_at_points(points_m, src)
    b_cmh = cmh_physical_b_field(points_m, src, state.geometry.site_positions_m, config)

    rows = []
    for idx, h_a in enumerate(heights_a):
        b_bs_z = float(b_bs[idx, 2])
        b_cmh_z = float(b_cmh[idx, 2])
        # NICS = B_z_induced / B_ext * 1e6 (aromatic negative, antiaromatic positive).
        nics_bs_ppm = b_bs_z / state.b_ext_t * 1.0e6
        nics_cmh_ppm = b_cmh_z / state.b_ext_t * 1.0e6
        rows.append({
            "height_a": h_a,
            "b_bs_z_t": b_bs_z,
            "b_cmh_z_t": b_cmh_z,
            "nics_bs_ppm": nics_bs_ppm,
            "nics_cmh_ppm": nics_cmh_ppm,
        })
    return rows


def compute_on_axis_ratio(
    state: PolycyclicState,
    config: MolecularConfig,
    heights_a: list[float],
) -> list[dict[str, float]]:
    """On-axis B_z at multiple heights above the centroid; report CMH/BS ratio."""
    centroid = state.geometry.centroid_m()
    points_m = np.array([centroid + np.array([0.0, 0.0, h * ANGSTROM]) for h in heights_a])

    src = source_samples_polycyclic(
        state.geometry, state.bond_currents_a, state.site_populations,
        state.density_matrix, config.bond_subdivisions,
    )
    b_bs = biot_savart_at_points(points_m, src)
    b_cmh = cmh_physical_b_field(points_m, src, state.geometry.site_positions_m, config)

    rows = []
    for idx, h_a in enumerate(heights_a):
        b_bs_z = float(b_bs[idx, 2])
        b_cmh_z = float(b_cmh[idx, 2])
        denom_bs = b_bs_z if abs(b_bs_z) > 1.0e-300 else 1.0e-300
        rows.append({
            "height_a": h_a,
            "b_bs_z_t": b_bs_z,
            "b_cmh_z_t": b_cmh_z,
            "ratio_cmh_over_bs": b_cmh_z / denom_bs,
        })
    return rows


# ---------------------------------------------------------------------------
# CLI driver
# ---------------------------------------------------------------------------

def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    keys: list[str] = []
    for r in rows:
        for k in r.keys():
            if k not in keys:
                keys.append(k)
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=keys)
        writer.writeheader()
        for r in rows:
            writer.writerow({k: r.get(k, "") for k in keys})


def maybe_plot(out_dir: Path, results: dict) -> None:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as exc:
        print(f"[WARN] matplotlib unavailable: {exc}")
        return
    # Field-magnitude maps in two side-by-side two-column blocks.
    molecule_names = list(results.keys())
    n_mols = len(molecule_names)
    rows_per_block = math.ceil(n_mols / 2)
    fig, axes = plt.subplots(
        rows_per_block, 4, figsize=(10.0, 2.9 * rows_per_block),
        constrained_layout=True, squeeze=False,
    )
    for mol_idx, name in enumerate(molecule_names):
        block_idx = mol_idx // rows_per_block
        row_idx = mol_idx % rows_per_block
        col_offset = 2 * block_idx
        r = results[name]
        maps = r["field_maps"]
        n = int(math.sqrt(maps["B_BS_T"].shape[0]))
        extent = [maps["xs_a"][0], maps["xs_a"][-1], maps["ys_a"][0], maps["ys_a"][-1]]
        mag_bs = np.linalg.norm(maps["B_BS_T"], axis=1).reshape(n, n)
        mag_cmh = np.linalg.norm(maps["B_CMH_T"], axis=1).reshape(n, n)
        shared_max = max(float(np.max(mag_bs)), float(np.max(mag_cmh)))
        centroid = np.array(r["centroid_m"])
        site_pos_a = (np.array(r["site_positions_m"]) - centroid) / ANGSTROM

        for col_idx, (arr, title) in enumerate([
            (mag_bs, r"$|\mathbf{B}_{\rm BS}|$ ($\mathrm{T}$)"),
            (mag_cmh, r"$|\mathbf{B}_{\rm CMH}|$ ($\mathrm{T}$)"),
        ]):
            ax = axes[row_idx, col_offset + col_idx]
            im = ax.imshow(arr.T, origin="lower", extent=extent, aspect="equal")
            ax.scatter(site_pos_a[:, 0], site_pos_a[:, 1], s=20, edgecolor="white", facecolor="none")
            if col_idx == 0:
                ax.set_ylabel(f"{name}\n" + r"$y$ ($\AA$)")
            molecules_in_block = min(rows_per_block, n_mols - block_idx * rows_per_block)
            if row_idx == molecules_in_block - 1:
                ax.set_xlabel(r"$x$ ($\AA$)")
            if row_idx == 0:
                ax.set_title(title)
            fig.colorbar(im, ax=ax, shrink=0.7)
    for mol_idx in range(n_mols, 2 * rows_per_block):
        block_idx = mol_idx // rows_per_block
        row_idx = mol_idx % rows_per_block
        for col_idx in range(2):
            axes[row_idx, 2 * block_idx + col_idx].set_axis_off()
    fig.savefig(out_dir / "polycyclic_field_maps_full.png", dpi=180, bbox_inches="tight", pad_inches=0.10)
    plt.close(fig)

    # Two-column map sets for the main text and two full-size supplementary figures.
    field_map_sets = [
        ("polycyclic_field_maps.png", ["benzene", "naphthalene", "azulene"], 8.4),
        ("polycyclic_field_maps_supp_1.png", ["benzene", "naphthalene", "azulene"], 9.6),
        ("polycyclic_field_maps_supp_2.png", ["azulene", "annulene18", "corannulene"], 9.6),
    ]
    for output_name, selected_names, figure_height in field_map_sets:
        fig, axes = plt.subplots(len(selected_names), 2, figsize=(8.0, figure_height),
                                 constrained_layout=True, squeeze=False)
        for row_idx, name in enumerate(selected_names):
            r = results[name]
            maps = r["field_maps"]
            n = int(math.sqrt(maps["B_BS_T"].shape[0]))
            extent = [maps["xs_a"][0], maps["xs_a"][-1], maps["ys_a"][0], maps["ys_a"][-1]]
            mag_bs = np.linalg.norm(maps["B_BS_T"], axis=1).reshape(n, n)
            mag_cmh = np.linalg.norm(maps["B_CMH_T"], axis=1).reshape(n, n)
            shared_max = max(float(np.max(mag_bs)), float(np.max(mag_cmh)))
            centroid = np.array(r["centroid_m"])
            site_pos_a = (np.array(r["site_positions_m"]) - centroid) / ANGSTROM
            for col_idx, (arr, title) in enumerate([
                (mag_bs, r"$|\mathbf{B}_{\rm BS}|$ ($\mathrm{T}$)"),
                (mag_cmh, r"$|\mathbf{B}_{\rm CMH}|$ ($\mathrm{T}$)"),
            ]):
                ax = axes[row_idx, col_idx]
                im = ax.imshow(arr.T, origin="lower", extent=extent, aspect="equal")
                ax.scatter(site_pos_a[:, 0], site_pos_a[:, 1], s=20, edgecolor="white", facecolor="none")
                if col_idx == 0:
                    ax.set_ylabel(f"{name}\n" + r"$y$ ($\AA$)")
                if row_idx == len(selected_names) - 1:
                    ax.set_xlabel(r"$x$ ($\AA$)")
                if row_idx == 0:
                    ax.set_title(title)
                fig.colorbar(im, ax=ax, shrink=0.7)
        fig.savefig(out_dir / output_name, dpi=180, bbox_inches="tight", pad_inches=0.10)
        plt.close(fig)

    # Axial induced-field component (a NICS_zz-like model quantity)
    fig, ax = plt.subplots(figsize=(7.0, 4.5), constrained_layout=True)
    for name in molecule_names:
        r = results[name]
        nics_rows = r["nics"]
        heights = [row["height_a"] for row in nics_rows]
        nics_bs = [row["nics_bs_ppm"] for row in nics_rows]
        nics_cmh = [row["nics_cmh_ppm"] for row in nics_rows]
        line, = ax.plot(heights, nics_bs, marker="o", label=f"{name} (BS)")
        ax.plot(heights, nics_cmh, marker="s", linestyle="--", color=line.get_color(),
                label=f"{name} (CMH)")
    ax.axhline(0, color="k", linewidth=0.5)
    ax.set_xlabel(r"$d$ ($\AA$)")
    ax.set_ylabel(r"$\mathrm{NICS}_{zz}^{\mathrm{model}}(d)$ ($\mathrm{ppm}$)")
    ax.set_title(r"Axial induced-field response (Hückel, $\eta=1/c^2$)")
    ax.legend(loc="best", fontsize=8, ncol=2)
    fig.savefig(out_dir / "polycyclic_nics.png", dpi=180)
    plt.close(fig)

    # On-axis CMH/BS ratio plot
    fig, ax = plt.subplots(figsize=(7.0, 4.5), constrained_layout=True)
    for name in molecule_names:
        r = results[name]
        axis_rows = r["on_axis"]
        heights = [row["height_a"] for row in axis_rows]
        ratios = [row["ratio_cmh_over_bs"] for row in axis_rows]
        ax.plot(heights, ratios, marker="o", label=name)
    ax.axhline(1.0, color="k", linestyle="--", linewidth=0.8)
    ax.set_xlabel(r"$d$ ($\AA$)")
    ax.set_ylabel(r"$B_{{\rm CMH},z}/B_{{\rm BS},z}$ (on axis)")
    ax.set_title(r"On-axis CMH/BS ratio, $\eta=1/c^2$")
    ax.legend(loc="best", fontsize=9)
    fig.savefig(out_dir / "polycyclic_on_axis.png", dpi=180)
    plt.close(fig)


def parse_args(argv: Optional[list[str]] = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="CMH calculation for a set of aromatic molecules.")
    p.add_argument("--out-dir", type=Path, default=Path("results/polycyclic_run"))
    p.add_argument("--b-ext-t", type=float, default=1.0, help="External magnetic field along z, in Tesla")
    p.add_argument("--kappa-a", type=float, default=MolecularConfig.kappa_a)
    p.add_argument("--cmh-screening-inv-a", type=float, default=MolecularConfig.cmh_screening_inv_a)
    p.add_argument("--cmh-eta", type=float, default=MolecularConfig.cmh_coupling_eta,
                   help="CMH coupling; default = physical 1/c^2 value")
    p.add_argument("--no-plots", action="store_true")
    p.add_argument("--nics-heights", default="0.0,0.5,1.0,2.0,3.0")
    p.add_argument("--on-axis-heights", default="1.0,2.0,3.0,5.0,10.0,20.0")
    return p.parse_args(argv)


def parse_float_list(s: str) -> list[float]:
    return [float(x.strip()) for x in s.split(",") if x.strip()]


def main(argv: Optional[list[str]] = None) -> int:
    args = parse_args(argv)
    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    config = MolecularConfig(
        kappa_a=args.kappa_a,
        cmh_screening_inv_a=args.cmh_screening_inv_a,
        cmh_coupling_eta=args.cmh_eta,
    )
    nics_heights = parse_float_list(args.nics_heights)
    axis_heights = parse_float_list(args.on_axis_heights)

    molecules = all_molecules()

    print(f"[INFO] Running polycyclic CMH calculation")
    print(f"[INFO] eta = {config.cmh_coupling_eta:.4e} (physical 1/c^2 = {1.0/C_LIGHT**2:.4e})")
    print(f"[INFO] kappa = {config.kappa_a} A, k = {config.cmh_screening_inv_a} A^-1")
    print(f"[INFO] B_ext = {args.b_ext_t} T")

    all_results = {}
    summary_rows = []
    for name, geom in molecules.items():
        print(f"[INFO] Processing {name} ({geom.n_sites} sites, {geom.n_bonds} bonds, {geom.n_pi_electrons} pi electrons)")
        state = run_polycyclic_scf(geom, config, b_ext_t=args.b_ext_t)
        maps = compute_field_maps(state, config, obs_extent_a=6.0, n_obs=41, obs_height_a=1.0)
        nics_rows = compute_nics(state, config, nics_heights)
        axis_rows = compute_on_axis_ratio(state, config, axis_heights)

        # Field metrics on the observation plane
        b_bs = maps["B_BS_T"]
        b_cmh = maps["B_CMH_T"]
        metrics = field_metrics(b_bs, b_cmh, alpha=1.0)

        # Aggregate bond-current information
        i_min = float(np.min(state.bond_currents_a))
        i_max = float(np.max(state.bond_currents_a))
        i_mean = float(np.mean(state.bond_currents_a))
        i_mean_abs = float(np.mean(np.abs(state.bond_currents_a)))
        i_range = i_max - i_min

        all_results[name] = {
            "config_cmh_eta": config.cmh_coupling_eta,
            "geometry_name": name,
            "n_sites": geom.n_sites,
            "n_bonds": geom.n_bonds,
            "site_positions_m": geom.site_positions_m.tolist(),
            "centroid_m": geom.centroid_m().tolist(),
            "bond_currents_a": state.bond_currents_a.tolist(),
            "site_populations": state.site_populations.tolist(),
            "bond_ay_cmh_tm": state.bond_ay_cmh_tm.tolist(),
            "eigenvalues_ev": state.eigenvalues_ev.tolist(),
            "b_ext_t": state.b_ext_t,
            "converged": state.converged,
            "iterations": state.iterations,
            "field_maps": maps,
            "metrics": metrics,
            "nics": nics_rows,
            "on_axis": axis_rows,
        }

        # Per-molecule NICS(1) row for summary
        nics_1_bs = next((r["nics_bs_ppm"] for r in nics_rows if abs(r["height_a"] - 1.0) < 1e-6), None)
        nics_1_cmh = next((r["nics_cmh_ppm"] for r in nics_rows if abs(r["height_a"] - 1.0) < 1e-6), None)
        summary_rows.append({
            "molecule": name,
            "n_sites": geom.n_sites,
            "n_bonds": geom.n_bonds,
            "n_pi_electrons": geom.n_pi_electrons,
            "converged": state.converged,
            "iterations": state.iterations,
            "i_mean_a": i_mean,
            "i_mean_abs_a": i_mean_abs,
            "i_min_a": i_min,
            "i_max_a": i_max,
            "i_range_a": i_range,
            "i_range_over_mean_abs": (i_range / i_mean_abs) if i_mean_abs > 1e-30 else float("nan"),
            "nics_bs_1a_ppm": nics_1_bs,
            "nics_cmh_1a_ppm": nics_1_cmh,
            "physical_residual_l2": metrics["physical_residual_l2"],
            "shape_residual_l2": metrics["shape_residual_l2"],
            "cosine_alignment": metrics["cosine_alignment"],
            "field_amplitude_ratio_l2": metrics["field_amplitude_ratio_l2"],
        })

        print(f"   converged={state.converged} in {state.iterations} iter")
        print(f"   bond currents: min={i_min:.3e}, max={i_max:.3e}, range/mean_abs={((i_range/i_mean_abs) if i_mean_abs>1e-30 else float('nan')):.3e}")
        print(f"   NICS(1): BS={nics_1_bs:.3f} ppm, CMH={nics_1_cmh:.3f} ppm")

    # Write summary CSV and per-molecule CSVs
    write_csv(out_dir / "molecule_summary.csv", summary_rows)
    for name, r in all_results.items():
        write_csv(out_dir / f"{name}_nics.csv", r["nics"])
        write_csv(out_dir / f"{name}_on_axis.csv", r["on_axis"])
        write_csv(
            out_dir / f"{name}_bonds.csv",
            [
                {
                    "bond_index": bidx,
                    "site_i": i,
                    "site_j": j,
                    "bond_current_a": float(r["bond_currents_a"][bidx]),
                    "bond_ay_cmh_tm": float(r["bond_ay_cmh_tm"][bidx]),
                }
                for bidx, (i, j) in enumerate(molecules[name].bonds)
            ],
        )

    # NPZ dump per molecule
    for name, r in all_results.items():
        np.savez(
            out_dir / f"{name}_field_maps.npz",
            xs_a=r["field_maps"]["xs_a"],
            ys_a=r["field_maps"]["ys_a"],
            points_m=r["field_maps"]["points_m"],
            B_BS_T=r["field_maps"]["B_BS_T"],
            B_CMH_T=r["field_maps"]["B_CMH_T"],
            site_positions_m=np.asarray(r["site_positions_m"]),
            bond_currents_a=np.asarray(r["bond_currents_a"]),
        )

    # Master JSON summary
    json_summary = {
        "config": {
            "eta": config.cmh_coupling_eta,
            "kappa_a": config.kappa_a,
            "cmh_screening_inv_a": config.cmh_screening_inv_a,
            "b_ext_t": args.b_ext_t,
        },
        "molecules": {name: {
            "n_sites": r["n_sites"],
            "n_bonds": r["n_bonds"],
            "converged": r["converged"],
            "iterations": r["iterations"],
            "b_ext_t": r["b_ext_t"],
            "bond_currents_a": r["bond_currents_a"],
            "site_populations": r["site_populations"],
            "metrics": r["metrics"],
            "nics": r["nics"],
            "on_axis": r["on_axis"],
        } for name, r in all_results.items()},
    }
    (out_dir / "polycyclic_summary.json").write_text(
        json.dumps(json_summary, indent=2), encoding="utf-8",
    )

    if not args.no_plots:
        maybe_plot(out_dir, all_results)

    print(f"[OK] Wrote {out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
