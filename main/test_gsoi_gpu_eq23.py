"""Regression tests for the Eq. (23) completion in GSOI_gpu.py."""
from __future__ import annotations

import sys
import unittest
from pathlib import Path

import numpy as np
import torch


MODULE_DIR = Path(__file__).resolve().parent
if str(MODULE_DIR) not in sys.path:
    sys.path.insert(0, str(MODULE_DIR))

import GSOI_gpu as gsoi  # noqa: E402


class GSOIGpuEq23Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        gsoi.setup_torch()
        _, cls.lookup_pack = gsoi.fill_lookup_table_torch(
            rangeions_x=2,
            rangeions_z=2,
            extent=2,
            k=1.0e9,
            kappa=0.0067,
            device=torch.device("cpu"),
            batch_ions=7,
            verbose=False,
        )

    def test_wire_reciprocal_moment_matches_eq28(self) -> None:
        self.assertEqual(len(self.lookup_pack), 8)
        c_x = self.lookup_pack[2].numpy()
        c_z = self.lookup_pack[3].numpy()
        c_ion_x = self.lookup_pack[6].numpy()
        c_ion_z = self.lookup_pack[7].numpy()
        m_electron = np.array([c_x.sum(), c_z.sum()])
        m_ion = np.array([c_ion_x.sum(), c_ion_z.sum()])
        scale = np.sum(np.hypot(c_x, c_z))

        self.assertLess(np.linalg.norm(m_ion + m_electron / gsoi.q) / scale, 1.0e-14)
        self.assertLess(
            gsoi.check_zeroth_moment_cancellation(self.lookup_pack, verbose=False),
            1.0e-14,
        )

    def test_batched_worker_matches_literal_eq23_sum(self) -> None:
        rangeions_x = rangeions_y = rangeions_z = 2
        field_z = 5.0
        kappa = 0.0067
        rx = np.array([-1.25, 0.4])
        b_x, b_z, _ = gsoi._gsoi_worker(
            "cpu",
            rx,
            rangeions_x,
            rangeions_y,
            rangeions_z,
            field_z,
            self.lookup_pack,
            kappa,
            rx_batch=2,
            y_batch=2,
            src_batch=None,
            num_workers=1,
            verbose=False,
        )

        e_x, e_z, c_e_x, c_e_z, i_x, i_z, c_i_x, c_i_z = self.lookup_pack
        source_x = np.concatenate([np.repeat(e_x, len(e_z)), np.repeat(i_x, len(i_z))])
        source_z = np.concatenate([np.tile(e_z, len(e_x)), np.tile(i_z, len(i_x))])
        source_c_x = np.concatenate([c_e_x.numpy().ravel(), c_i_x.numpy().ravel()])
        source_c_z = np.concatenate([c_e_z.numpy().ravel(), c_i_z.numpy().ravel()])
        y_values = np.arange(-rangeions_y, rangeions_y + 1, 2, dtype=float)
        denom = (
            (rangeions_x + 2) * gsoi.bond
            * (rangeions_z + 2) * gsoi.bond
        )

        expected = []
        for field_x in rx:
            accumulated = np.zeros(2)
            for field_y in y_values:
                dx = gsoi.bond * (field_x - source_x) / 2.0
                dy = gsoi.bond * field_y / 2.0
                dz = gsoi.bond * (field_z - source_z) / 2.0
                distance = np.sqrt(dx * dx + dy * dy + dz * dz)
                shat_x = dx / distance
                shat_z = dz / distance
                b, bp = gsoi.evaluate_kernel(
                    distance,
                    kappa * gsoi.bond,
                    kappa * gsoi.bond,
                    kernel_type=gsoi.KERNEL_TYPE,
                )
                c_dot_shat = source_c_x * shat_x + source_c_z * shat_z
                alpha = 0.5 * bp * distance
                accumulated += [
                    np.sum(source_c_x * b + alpha * (source_c_x - c_dot_shat * shat_x)),
                    np.sum(source_c_z * b + alpha * (source_c_z - c_dot_shat * shat_z)),
                ]
            expected.append(accumulated / denom)

        actual = np.column_stack([b_x, b_z])
        np.testing.assert_allclose(actual, np.asarray(expected), rtol=2.0e-13, atol=1.0e-13)


if __name__ == "__main__":
    unittest.main()
