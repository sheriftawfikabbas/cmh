#!/usr/bin/env python3
"""Numerical verification of the reciprocal-ion-source completion
(cmh_reciprocal_source.py), replacing the old exact-dipole+residual checks
(validate_exact_dipole_fix.py, verify_cdft_with_exact_dipole.py).

1. Pairwise Coulomb reciprocity: g(j,i) == (q_i/q_j) g(i,j) to machine
   precision, for hand-built electron/ion pairs.
2. M_total -> 0 at Z=1 (exact cancellation), to machine precision, for two
   different molecules; M_total/M -> (1 - 1/Z) for Z=2,3 (partial
   cancellation).
3. Field-energy convergence: repeats the old Part A radial-shell
   integration -- now via cmh_field_extended, no dipole/residual split --
   confirming the running total stabilizes rather than growing without
   bound.
4. NV-standoff table: Biot-Savart vs the completed CMH field, split into its
   electron-part and ion-part contributions, across all_molecules() and the
   standard standoff list (replaces verify_cdft_with_exact_dipole.py).

Usage:
    python verify_reciprocal_source.py
"""
from __future__ import annotations

import numpy as np

from cmh_molecular_observables import (
    MolecularConfig,
    MU0_OVER_4PI,
    biot_savart_at_points,
    paired_cmh_source,
)
from cmh_polycyclic import all_molecules, benzene, run_polycyclic_scf, source_samples_polycyclic
from cmh_reciprocal_source import (
    cmh_field_extended,
    intrinsic_multipole,
    reciprocal_ion_source,
    zeroth_moment,
)

MU0 = 4.0 * np.pi * MU0_OVER_4PI
NV_STANDOFFS_NM = [5.0, 10.0, 15.0, 20.0, 30.0]
NM = 1.0e-9
ANGSTROM = 1.0e-10


def _carrier_velocity(src: dict[str, np.ndarray]) -> np.ndarray:
    from cmh_molecular_observables import E_CHARGE
    weights = src["electron_weights"]
    currents = src["currents"]
    dl_lengths = np.linalg.norm(src["dl_vecs"], axis=1)
    velocity_scalar = -currents * dl_lengths / (E_CHARGE * np.maximum(weights, 1.0e-300))
    return velocity_scalar[:, None] * src["tangents"]


def _moments(src: dict[str, np.ndarray], ion_positions: np.ndarray, config: MolecularConfig):
    velocity = _carrier_velocity(src)
    weights = src["electron_weights"]
    c_electron = paired_cmh_source(src["positions"], velocity, ion_positions, config)
    c_ion = reciprocal_ion_source(ion_positions, src["positions"], velocity, weights, config)
    ion_weights = np.ones(ion_positions.shape[0])
    m = zeroth_moment(c_electron, weights)
    m_ion = zeroth_moment(c_ion, ion_weights)
    n_total = (
        intrinsic_multipole(src["positions"], c_electron, weights)
        + intrinsic_multipole(ion_positions, c_ion, ion_weights)
    )
    return m, m_ion, n_total


def check_reciprocity() -> None:
    print("=== 1. Pairwise Coulomb reciprocity: g(j,i) == (q_i/q_j) g(i,j) ===")
    rng = np.random.default_rng(0)
    config = MolecularConfig(ion_z=1.0)
    print(f"{'ion_z':>8} {'max |ratio - expected|/|g_ij|':>32}")
    for ion_z in (1.0, 1.7, 2.0, 3.0):
        config = MolecularConfig(ion_z=ion_z)
        worst = 0.0
        for _ in range(20):
            r_e = rng.uniform(-1.0, 1.0, 3) * ANGSTROM
            v_e = rng.uniform(-1.0, 1.0, 3) * 1.0e4
            r_ion = rng.uniform(-1.0, 1.0, 3) * ANGSTROM
            g_ij = paired_cmh_source(r_e[None, :], v_e[None, :], r_ion[None, :], config)[0]
            g_ji = reciprocal_ion_source(
                r_ion[None, :], r_e[None, :], v_e[None, :], np.array([1.0]), config,
            )[0]
            expected = (-1.0 / ion_z) * g_ij
            denom = max(np.linalg.norm(g_ij), 1.0e-300)
            worst = max(worst, float(np.linalg.norm(g_ji - expected)) / denom)
        print(f"{ion_z:8.2f} {worst:32.3e}")
    print()


def check_m_total_cancellation() -> None:
    print("=== 2. M_total = M + M_ion cancellation ===")
    print(f"{'molecule':<14} {'Z':>5} {'|M_total|/|M|':>16} {'expected 1-1/Z':>16}")
    for name, geometry in (("benzene", benzene()), ("naphthalene", all_molecules()["naphthalene"])):
        for ion_z in (1.0, 2.0, 3.0):
            config = MolecularConfig(bond_subdivisions=8, kernel_type="original", ion_z=ion_z)
            state = run_polycyclic_scf(geometry, config, b_ext_t=1.0)
            src = source_samples_polycyclic(
                geometry, state.bond_currents_a, state.site_populations,
                state.density_matrix, bond_subdivisions=8,
            )
            m, m_ion, _ = _moments(src, geometry.site_positions_m, config)
            ratio = float(np.linalg.norm(m + m_ion) / np.linalg.norm(m))
            expected = abs(1.0 - 1.0 / ion_z) if ion_z != 1.0 else 0.0
            print(f"{name:<14} {ion_z:5.1f} {ratio:16.3e} {expected:16.3e}")
    print("(Z=1 rows should show |M_total|/|M| at the ~1e-15 floating-point floor)")
    print()


def _fibonacci_sphere(n: int) -> np.ndarray:
    i = np.arange(n)
    golden = np.pi * (3.0 - np.sqrt(5.0))
    y = 1.0 - 2.0 * (i + 0.5) / n
    r = np.sqrt(np.clip(1.0 - y * y, 0.0, None))
    theta = golden * i
    return np.stack([r * np.cos(theta), y, r * np.sin(theta)], axis=1)


def field_energy_convergence() -> None:
    print("=== 3. Benzene total field energy, reciprocal-ion-source completion, no Lambda ===")
    config = MolecularConfig(bond_subdivisions=14, kernel_type="original", ion_z=1.0)
    geometry = benzene()
    state = run_polycyclic_scf(geometry, config, b_ext_t=1.0)
    src = source_samples_polycyclic(
        geometry, state.bond_currents_a, state.site_populations,
        state.density_matrix, config.bond_subdivisions,
    )
    ion_positions = geometry.site_positions_m
    m, m_ion, _ = _moments(src, ion_positions, config)
    print(f"|M| = {np.linalg.norm(m):.6e}, |M_total|/|M| = {np.linalg.norm(m + m_ion) / np.linalg.norm(m):.3e}")

    centroid = geometry.centroid_m()
    bond_lengths = np.linalg.norm(
        geometry.site_positions_m[[j for _, j in geometry.bonds]]
        - geometry.site_positions_m[[i for i, _ in geometry.bonds]], axis=1,
    )
    r_min_m = 0.05 * float(np.min(bond_lengths))
    r_checkpoints_m = np.array([1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1.0])
    directions = _fibonacci_sphere(600)
    all_radii = np.geomspace(r_min_m, r_checkpoints_m[-1], 400)
    shell_mean_b2 = np.empty(len(all_radii))
    for k, r in enumerate(all_radii):
        points = centroid[None, :] + r * directions
        b_total, _, _ = cmh_field_extended(points, src, ion_positions, config)
        shell_mean_b2[k] = float(np.mean(np.sum(b_total * b_total, axis=1)))
    integrand = 4.0 * np.pi * all_radii ** 2 * shell_mean_b2

    print(f"{'r_max':>12} {'running U (J)':>16} {'fractional change':>20}")
    prev = None
    for r_check in r_checkpoints_m:
        mask = all_radii <= r_check
        u = float(np.trapezoid(integrand[mask], all_radii[mask]) / (2.0 * MU0))
        frac = "" if prev is None else f"{(u - prev) / u:.3%}"
        print(f"{r_check:12.1e} {u:16.6e} {frac:>20}")
        prev = u
    print("(convergence = fractional change shrinking to ~0 as r_max grows)")
    print()


def nv_standoff_table() -> None:
    print("=== 4. NV-standoff peak field: Biot-Savart vs completed CMH (electron/ion parts) ===")
    config = MolecularConfig(bond_subdivisions=14, kernel_type="original")
    molecules = all_molecules()

    print(f"{'molecule':<14} {'d(nm)':>6} {'peak_BS(T)':>13} {'peak_CMHext(T)':>15} "
          f"{'peak_electron(T)':>17} {'peak_ion(T)':>13} {'CMHext/BS':>11}")
    for name, geometry in molecules.items():
        state = run_polycyclic_scf(geometry, config, b_ext_t=1.0)
        centroid = state.geometry.centroid_m()
        src = source_samples_polycyclic(
            state.geometry, state.bond_currents_a, state.site_populations,
            state.density_matrix, config.bond_subdivisions,
        )
        for d_nm in NV_STANDOFFS_NM:
            d_m = d_nm * NM
            extent = 40.0 * NM
            xs = np.linspace(-extent, extent, 41)
            ys = np.linspace(-extent, extent, 41)
            xg, yg = np.meshgrid(xs, ys, indexing="ij")
            zg = np.full_like(xg, d_m)
            points = np.stack([
                xg.ravel() + centroid[0], yg.ravel() + centroid[1], zg.ravel() + centroid[2],
            ], axis=1)
            b_bs = biot_savart_at_points(points, src)
            b_total, b_electron, b_ion = cmh_field_extended(
                points, src, state.geometry.site_positions_m, config,
            )
            peak_bs = float(np.max(np.linalg.norm(b_bs, axis=1)))
            peak_total = float(np.max(np.linalg.norm(b_total, axis=1)))
            peak_electron = float(np.max(np.linalg.norm(b_electron, axis=1)))
            peak_ion = float(np.max(np.linalg.norm(b_ion, axis=1)))
            ratio = peak_total / peak_bs if peak_bs > 0 else float("nan")
            print(f"{name:<14} {d_nm:6.1f} {peak_bs:13.4e} {peak_total:15.4e} "
                  f"{peak_electron:17.4e} {peak_ion:13.4e} {ratio:11.4f}")


def main() -> int:
    check_reciprocity()
    check_m_total_cancellation()
    field_energy_convergence()
    nv_standoff_table()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
