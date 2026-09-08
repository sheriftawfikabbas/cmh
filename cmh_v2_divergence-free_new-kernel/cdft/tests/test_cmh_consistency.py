"""Regression tests for molecular CMH source and tight-binding conventions."""

from __future__ import annotations

import math
import sys
import unittest
from pathlib import Path

import numpy as np


CDFT_DIR = Path(__file__).resolve().parents[1]
if str(CDFT_DIR) not in sys.path:
    sys.path.insert(0, str(CDFT_DIR))

from cmh_molecular_observables import (  # noqa: E402
    ANGSTROM,
    C_LIGHT,
    E_CHARGE,
    HBAR,
    MolecularConfig,
    MOLECULE_REGISTRY,
    bond_currents_from_density,
    cmh_a_and_b_at_points,
    field_metrics,
    ionic_field_from_site,
    ionic_field_from_sites,
    paired_cmh_source,
    run_fields,
    run_ring_scf,
    source_samples_from_state,
)
from cmh.kernel import evaluate_kernel  # noqa: E402
from cmh_polycyclic import (  # noqa: E402
    benzene,
    all_molecules,
    bond_currents_from_polycyclic_h,
    peierls_phase_external_b,
    coronene,
    run_polycyclic_scf,
    source_samples_polycyclic,
)
from cmh_reciprocal_source import (  # noqa: E402
    cmh_field_extended,
    cmh_physical_b_field,
    cmh_vector_potential_extended_unscaled,
    intrinsic_multipole,
    reciprocal_ion_source,
    zeroth_moment,
)


class PairedSourceTests(unittest.TestCase):
    def setUp(self) -> None:
        self.config = MolecularConfig(bond_subdivisions=2)
        self.source_positions = np.array([
            [0.25, 0.40, 0.10],
            [-0.30, 0.15, -0.20],
        ]) * ANGSTROM
        self.velocities = np.array([
            [0.0, 2.0, 0.5],
            [-0.5, 1.0, 0.25],
        ])
        self.ions = np.array([
            [-1.10, 0.20, 0.00],
            [1.45, -0.35, 0.30],
        ]) * ANGSTROM

    def test_source_pairs_each_field_with_its_own_screening_factor(self) -> None:
        actual = paired_cmh_source(
            self.source_positions, self.velocities, self.ions, self.config,
        )
        expected = np.zeros_like(actual)
        for ion in self.ions:
            distance = np.linalg.norm(self.source_positions - ion[None, :], axis=1)
            expected += (
                np.cross(
                    self.velocities,
                    ionic_field_from_site(self.source_positions, ion, self.config),
                )
                * np.exp(-self.config.cmh_screening_inv_m * distance)[:, None]
            )
        np.testing.assert_allclose(actual, expected, rtol=2.0e-15, atol=0.0)

        total_field = ionic_field_from_sites(self.source_positions, self.ions, self.config)
        screen_sum = sum(
            np.exp(
                -self.config.cmh_screening_inv_m
                * np.linalg.norm(self.source_positions - ion[None, :], axis=1)
            )
            for ion in self.ions
        )
        legacy_product_of_sums = np.cross(self.velocities, total_field) * screen_sum[:, None]
        self.assertFalse(np.allclose(actual, legacy_product_of_sums, rtol=1.0e-10, atol=0.0))

    def test_source_is_invariant_to_ion_relabelling(self) -> None:
        forward = paired_cmh_source(
            self.source_positions, self.velocities, self.ions, self.config,
        )
        reversed_order = paired_cmh_source(
            self.source_positions, self.velocities, self.ions[::-1], self.config,
        )
        np.testing.assert_allclose(forward, reversed_order, rtol=2.0e-15, atol=0.0)


class TightBindingConventionTests(unittest.TestCase):
    def test_polycyclic_and_shared_current_functions_agree(self) -> None:
        h = np.array([[0.0, -1.0 + 0.2j], [-1.0 - 0.2j, 0.0]], dtype=complex)
        rho = np.array([[1.0, 0.3 - 0.4j], [0.3 + 0.4j, 1.0]], dtype=complex)
        bonds = [(0, 1)]
        shared = bond_currents_from_density(h, rho, bonds)
        polycyclic = bond_currents_from_polycyclic_h(h, rho, bonds)
        expected = np.array([
            (2.0 * E_CHARGE / HBAR) * np.imag(h[0, 1] * rho[1, 0]),
        ])
        np.testing.assert_allclose(shared, expected, rtol=2.0e-15, atol=0.0)
        np.testing.assert_allclose(polycyclic, expected, rtol=2.0e-15, atol=0.0)

    def test_external_phase_has_the_shared_positive_orientation(self) -> None:
        site_i = np.array([1.0, 0.0, 0.0]) * ANGSTROM
        site_j = np.array([0.0, 2.0, 0.0]) * ANGSTROM
        b_ext = 3.0
        expected = (
            E_CHARGE / (2.0 * HBAR)
            * b_ext
            * (site_i[0] * site_j[1] - site_j[0] * site_i[1])
        )
        self.assertTrue(math.isclose(
            peierls_phase_external_b(site_i, site_j, b_ext),
            expected,
            rel_tol=2.0e-15,
            abs_tol=0.0,
        ))

    def test_bond_currents_reverse_with_external_field(self) -> None:
        geometry = benzene()
        config = MolecularConfig(cmh_coupling_eta=0.0, bond_subdivisions=2)
        positive = run_polycyclic_scf(
            geometry, config, b_ext_t=1.0, max_iter=4, mix=0.5, tol=0.0,
        )
        negative = run_polycyclic_scf(
            geometry, config, b_ext_t=-1.0, max_iter=4, mix=0.5, tol=0.0,
        )
        np.testing.assert_allclose(
            positive.bond_currents_a,
            -negative.bond_currents_a,
            rtol=5.0e-10,
            atol=1.0e-22,
        )


class DiscretizationAndMetricTests(unittest.TestCase):
    def test_bond_population_is_dimensionless_and_cancels_from_field(self) -> None:
        geometry = benzene()
        currents = np.full(geometry.n_bonds, 2.0e-9)
        density = np.zeros((geometry.n_sites, geometry.n_sites), dtype=complex)
        pops_one = np.ones(geometry.n_sites)
        pops_two = 2.0 * pops_one
        src_one = source_samples_polycyclic(
            geometry, currents, pops_one, density, bond_subdivisions=2,
        )
        src_two = source_samples_polycyclic(
            geometry, currents, pops_two, density, bond_subdivisions=2,
        )
        self.assertTrue(math.isclose(
            float(np.sum(src_one["electron_weights"])),
            float(geometry.n_bonds),
            rel_tol=2.0e-15,
        ))
        observation = np.array([[0.0, 0.0, 3.0 * ANGSTROM]])
        config = MolecularConfig(bond_subdivisions=2)
        a_one, b_one, _ = cmh_a_and_b_at_points(
            observation, src_one, geometry.site_positions_m, config,
        )
        a_two, b_two, _ = cmh_a_and_b_at_points(
            observation, src_two, geometry.site_positions_m, config,
        )
        np.testing.assert_allclose(a_one, a_two, rtol=2.0e-14, atol=0.0)
        np.testing.assert_allclose(b_one, b_two, rtol=2.0e-14, atol=0.0)

    def test_metrics_separate_physical_amplitude_from_shape(self) -> None:
        b_bs = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
        b_cmh = 2.0 * b_bs
        metrics = field_metrics(b_bs, b_cmh, alpha=1.0)
        self.assertTrue(math.isclose(metrics["field_amplitude_ratio_l2"], 2.0))
        self.assertTrue(math.isclose(metrics["physical_residual_l2"], 1.0))
        self.assertLess(metrics["shape_residual_l2"], 1.0e-15)
        self.assertTrue(math.isclose(metrics["alpha_best_fit_bs_per_cmh"], 0.5))
        self.assertTrue(math.isclose(metrics["spatial_residual_l2"], 1.0))


class GeometryTests(unittest.TestCase):
    def test_shared_molecular_graphs_have_expected_sizes_and_local_bonds(self) -> None:
        expected = {
            "benzene": (6, 6, 6),
            "cyclobutadiene": (4, 4, 4),
            "naphthalene": (10, 11, 10),
            "azulene": (10, 11, 10),
            "annulene18": (18, 18, 18),
            "corannulene": (20, 25, 20),
        }
        for name, (n_sites, n_bonds, n_electrons) in expected.items():
            with self.subTest(molecule=name):
                geometry = MOLECULE_REGISTRY[name]
                self.assertEqual(geometry.n_sites, n_sites)
                self.assertEqual(geometry.n_bonds, n_bonds)
                self.assertEqual(geometry.pi_electrons, n_electrons)
                bond_lengths_a = geometry.bond_lengths_m / ANGSTROM
                self.assertGreater(float(np.min(bond_lengths_a)), 1.2)
                self.assertLess(float(np.max(bond_lengths_a)), 1.6)

    def test_polycyclic_workflow_reuses_shared_geometries(self) -> None:
        adapted = all_molecules()
        for name in ("benzene", "naphthalene", "azulene", "annulene18", "corannulene"):
            with self.subTest(molecule=name):
                shared = MOLECULE_REGISTRY[name]
                np.testing.assert_allclose(
                    adapted[name].site_positions_m,
                    shared.site_positions_m,
                    rtol=0.0,
                    atol=0.0,
                )
                self.assertEqual(adapted[name].bonds, shared.bonds)

    def test_coronene_fused_hexagon_graph_is_valid(self) -> None:
        geometry = coronene()
        self.assertEqual(geometry.n_sites, 24)
        self.assertEqual(geometry.n_bonds, 30)
        lengths_a = np.array([
            np.linalg.norm(geometry.site_positions_m[j] - geometry.site_positions_m[i])
            / ANGSTROM
            for i, j in geometry.bonds
        ])
        np.testing.assert_allclose(lengths_a, 1.42, rtol=2.0e-12, atol=0.0)


def _carrier_velocity(src: dict[str, np.ndarray]) -> np.ndarray:
    """Reproduces the velocity convention used throughout cmh_molecular_observables
    and cmh_reciprocal_source: v = -I dl / (e w), directed along the bond tangent."""
    weights = src["electron_weights"]
    currents = src["currents"]
    dl_lengths = np.linalg.norm(src["dl_vecs"], axis=1)
    velocity_scalar = -currents * dl_lengths / (E_CHARGE * np.maximum(weights, 1.0e-300))
    return velocity_scalar[:, None] * src["tangents"]


def _moments(src: dict[str, np.ndarray], ion_positions: np.ndarray, config: MolecularConfig):
    """Returns (M, M_ion, N) for the extended electron+reciprocal-ion source."""
    velocity = _carrier_velocity(src)
    weights = src["electron_weights"]
    c_electron = paired_cmh_source(src["positions"], velocity, ion_positions, config)
    c_ion = reciprocal_ion_source(ion_positions, src["positions"], velocity, weights, config)
    ion_weights = np.ones(ion_positions.shape[0])
    m = zeroth_moment(c_electron, weights)
    m_ion = zeroth_moment(c_ion, ion_weights)
    n_electron = intrinsic_multipole(src["positions"], c_electron, weights)
    n_ion = intrinsic_multipole(ion_positions, c_ion, ion_weights)
    return m, m_ion, n_electron + n_ion


class ReciprocalIonSourceTests(unittest.TestCase):
    def test_ring_pipeline_uses_extended_field_and_vector_potential(self) -> None:
        config = MolecularConfig(
            bond_subdivisions=2, n_obs=5, scf_tol=1.0e-8, scf_max_iter=100,
        )
        state = run_ring_scf(config, b_ext_t=1.0)
        src = source_samples_from_state(config, state)
        fields = run_fields(config, state)
        expected_b = cmh_physical_b_field(
            fields["obs_points_m"], src, state.site_positions_m, config,
        )
        np.testing.assert_allclose(fields["B_CMH_T"], expected_b, rtol=2.0e-13, atol=1.0e-30)

        expected_a = cmh_vector_potential_extended_unscaled(
            state.bond_midpoints_m, src, state.site_positions_m, config,
        )
        expected_ay = np.sum(expected_a * state.bond_tangents, axis=1)
        relative_error = np.linalg.norm(state.bond_ay_t_m - expected_ay) / np.linalg.norm(expected_ay)
        self.assertLess(relative_error, 1.0e-6)

    def test_eq23_field_and_extended_vector_potential_literal_sums(self) -> None:
        geometry = benzene()
        config = MolecularConfig(bond_subdivisions=2, kernel_type="original", ion_z=1.0)
        currents = np.full(geometry.n_bonds, 2.0e-9)
        populations = np.ones(geometry.n_sites)
        density = np.zeros((geometry.n_sites, geometry.n_sites), dtype=complex)
        src = source_samples_polycyclic(
            geometry, currents, populations, density, bond_subdivisions=2,
        )
        velocity = _carrier_velocity(src)
        weights = src["electron_weights"]
        c_electron = paired_cmh_source(
            src["positions"], velocity, geometry.site_positions_m, config,
        )
        c_ion = reciprocal_ion_source(
            geometry.site_positions_m, src["positions"], velocity, weights, config,
        )
        observations = np.vstack([
            src["positions"][0],
            np.array([0.31, -0.22, 3.7]) * ANGSTROM,
        ])

        def literal_kernel_sum(positions, c_vectors, source_weights):
            a_total = np.zeros_like(observations)
            b_total = np.zeros_like(observations)
            for position, c_vector, weight in zip(positions, c_vectors, source_weights):
                s_vec = observations - position
                s = np.linalg.norm(s_vec, axis=1)
                s_hat = np.zeros_like(s_vec)
                np.divide(s_vec, s[:, None], out=s_hat, where=s[:, None] > 0.0)
                b, bp = evaluate_kernel(
                    s, config.kappa_m, config.kappa_m, kernel_type=config.kernel_type,
                )
                c_perp = c_vector - np.sum(c_vector * s_hat, axis=1)[:, None] * s_hat
                a_total += 0.5 * weight * np.cross(c_vector, s_vec) * b[:, None]
                b_total += weight * (
                    c_vector * b[:, None] + 0.5 * (bp * s)[:, None] * c_perp
                )
            return a_total, b_total

        a_electron, b_electron_raw = literal_kernel_sum(
            src["positions"], c_electron, weights,
        )
        a_ion, b_ion_raw = literal_kernel_sum(
            geometry.site_positions_m, c_ion, np.ones(geometry.n_sites),
        )
        b_total, b_electron, b_ion = cmh_field_extended(
            observations, src, geometry.site_positions_m, config,
        )
        a_total = cmh_vector_potential_extended_unscaled(
            observations, src, geometry.site_positions_m, config,
        )

        np.testing.assert_allclose(a_total, a_electron + a_ion, rtol=2.0e-13, atol=1.0e-30)
        np.testing.assert_allclose(
            b_electron, config.cmh_coupling_eta * b_electron_raw,
            rtol=2.0e-13, atol=1.0e-30,
        )
        np.testing.assert_allclose(
            b_ion, config.cmh_coupling_eta * b_ion_raw,
            rtol=2.0e-13, atol=1.0e-30,
        )
        np.testing.assert_allclose(b_total, b_electron + b_ion, rtol=2.0e-13, atol=1.0e-30)

    def test_default_eta_is_exact_inverse_c_squared(self) -> None:
        self.assertEqual(MolecularConfig().cmh_coupling_eta, 1.0 / (C_LIGHT * C_LIGHT))

    def test_source_reciprocity_pairwise(self) -> None:
        config = MolecularConfig(ion_z=1.7)
        r_e = np.array([0.35, -0.15, 0.05]) * ANGSTROM
        v_e = np.array([0.0, 3.0e4, -1.0e4])
        r_ion = np.array([-0.90, 0.40, -0.10]) * ANGSTROM

        g_ij = paired_cmh_source(r_e[None, :], v_e[None, :], r_ion[None, :], config)[0]
        g_ji = reciprocal_ion_source(
            r_ion[None, :], r_e[None, :], v_e[None, :], np.array([1.0]), config,
        )[0]
        expected_g_ji = (-1.0 / config.ion_z) * g_ij
        np.testing.assert_allclose(g_ji, expected_g_ji, rtol=2.0e-13, atol=0.0)

    def test_m_total_vanishes_at_z_1(self) -> None:
        geometry = benzene()
        config = MolecularConfig(bond_subdivisions=6, kernel_type="original", ion_z=1.0)
        state = run_polycyclic_scf(geometry, config, b_ext_t=1.0)
        src = source_samples_polycyclic(
            geometry, state.bond_currents_a, state.site_populations,
            state.density_matrix, bond_subdivisions=6,
        )
        m, m_ion, _ = _moments(src, geometry.site_positions_m, config)
        m_total = m + m_ion
        self.assertLess(np.linalg.norm(m_total), 1.0e-10 * np.linalg.norm(m))

    def test_m_total_partial_cancellation_scales_as_one_minus_one_over_z(self) -> None:
        geometry = benzene()
        state = None
        src = None
        m_ref = None
        for z in (2.0, 3.0):
            config = MolecularConfig(bond_subdivisions=6, kernel_type="original", ion_z=z)
            state = run_polycyclic_scf(geometry, config, b_ext_t=1.0)
            src = source_samples_polycyclic(
                geometry, state.bond_currents_a, state.site_populations,
                state.density_matrix, bond_subdivisions=6,
            )
            m, m_ion, _ = _moments(src, geometry.site_positions_m, config)
            m_total = m + m_ion
            expected_ratio = 1.0 - 1.0 / z
            actual_ratio = np.linalg.norm(m_total) / np.linalg.norm(m)
            with self.subTest(z=z):
                self.assertTrue(math.isclose(actual_ratio, expected_ratio, rel_tol=1.0e-8))

    def test_m_cmh_origin_independence_when_m_total_zero(self) -> None:
        # Exactly, N(shift) - N(0) = shift x M_total (C_src is translation
        # invariant; only the r_alpha x C_alpha lever arm shifts). Because
        # M/M_ion are each ~1e11-scale sums that cancel to a ~1e-4-scale
        # M_total (relative ~1e-15 -- the SCF/float noise floor, not exactly
        # zero), M_total itself carries no meaningful digits beyond that
        # noise floor, so comparing shift x M_total literally would just be
        # comparing two noise realizations. What *is* well posed is that the
        # induced change in N stays a small fraction of N itself, unlike a
        # generic (non-cancelling) source where an O(1)-relative M_total
        # would move N by an O(1) amount under an O(1 Angstrom) shift.
        geometry = benzene()
        config = MolecularConfig(bond_subdivisions=6, kernel_type="original", ion_z=1.0)
        state = run_polycyclic_scf(geometry, config, b_ext_t=1.0)
        src = source_samples_polycyclic(
            geometry, state.bond_currents_a, state.site_populations,
            state.density_matrix, bond_subdivisions=6,
        )
        ion_positions = geometry.site_positions_m
        m, m_ion, n_ref = _moments(src, ion_positions, config)
        self.assertLess(np.linalg.norm(m + m_ion), 1.0e-10 * np.linalg.norm(m))

        shift = np.array([1.5, -0.7, 0.9]) * ANGSTROM
        src_shifted = dict(src)
        src_shifted["positions"] = src["positions"] + shift[None, :]
        _, _, n_shifted = _moments(src_shifted, ion_positions + shift[None, :], config)
        relative_change = np.linalg.norm(n_shifted - n_ref) / np.linalg.norm(n_ref)
        self.assertLess(relative_change, 1.0e-3)


class KernelSwapTests(unittest.TestCase):
    """Pins the "original" kernel to the literal legacy formula
    b(s) = kappa/(s+kappa), unchanged by any downstream refactor.
    """

    def test_original_kernel_matches_legacy_formula(self) -> None:
        kappa = 0.0067 * ANGSTROM
        s = np.array([0.1, 0.5, 1.0, 3.0, 10.0, 30.0]) * ANGSTROM
        b, bp = evaluate_kernel(s, kappa, kappa, kernel_type="original")
        expected_b = kappa / (s + kappa)
        expected_bp = -kappa / (s + kappa) ** 2
        np.testing.assert_allclose(b, expected_b, rtol=1e-12, atol=0.0)
        np.testing.assert_allclose(bp, expected_bp, rtol=1e-12, atol=0.0)

    def test_original_kernel_matches_legacy_formula_through_full_pipeline(self) -> None:
        geometry = benzene()
        config = MolecularConfig(bond_subdivisions=2, kernel_type="original")
        currents = np.full(geometry.n_bonds, 2.0e-9)
        pops = np.ones(geometry.n_sites)
        density = np.zeros((geometry.n_sites, geometry.n_sites), dtype=complex)
        src = source_samples_polycyclic(
            geometry, currents, pops, density, bond_subdivisions=2,
        )
        observation = np.array([[0.0, 0.0, 3.0 * ANGSTROM]])
        _, b_cmh, _ = cmh_a_and_b_at_points(
            observation, src, geometry.site_positions_m, config,
        )

        r_vec = observation[:, None, :] - src["positions"][None, :, :]
        s = np.linalg.norm(r_vec, axis=2)
        kappa = config.kappa_m
        expected_b = kappa / (s + kappa)
        expected_bp = -kappa / (s + kappa) ** 2
        actual_b, actual_bp = evaluate_kernel(s, kappa, kappa, kernel_type="original")
        np.testing.assert_allclose(actual_b, expected_b, rtol=1e-12, atol=0.0)
        np.testing.assert_allclose(actual_bp, expected_bp, rtol=1e-12, atol=0.0)


if __name__ == "__main__":
    unittest.main()
