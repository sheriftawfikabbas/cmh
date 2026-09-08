#!/usr/bin/env python3
"""Generate the tabulated results used by paper_7_CDFT main_v4 and its
Supplemental Material.

All CMH values use the reciprocal-ion-source completion implemented in
``cmh_reciprocal_source.py``: CMH's own source rule applied to both particles
in every electron-ion pair, with the exact kernel evaluated at molecular and
far-field distances and no field imported from outside CMH.

Reproduces, with the corrected field:
  1. Table I: NICS_zz^model at d=1 A for the 5 polycyclic molecules.
  2. The NV-standoff section: peak B_BS/B_CMH at 5/10/15/20/30 nm for the same 5.
  3. Test A (benzene, ion +/-z displacement) and Test C (corannulene bowl,
     now via the *differential* protocol -- same current path -- rather than
     the old independently-re-optimized-SCF comparison, since that is the
     well-posed, common-current-path test) at NV standoffs.

Writes results/v4/*.csv.
"""
from __future__ import annotations

import csv
import os
from pathlib import Path

import numpy as np

from cmh_polycyclic import all_molecules, run_polycyclic_scf, source_samples_polycyclic, corannulene, benzene
from cmh_nonplanar import bowl_corannulene, benzene_with_ion_displacement, planar_ring10, puckered_ring10
from cmh_molecular_observables import MolecularConfig, biot_savart_at_points
from cmh_reciprocal_source import cmh_physical_b_field, cmh_field_extended

NM = 1.0e-9
ANGSTROM = 1.0e-10
NV_STANDOFFS_NM = [5.0, 10.0, 15.0, 20.0, 30.0]

OUT_DIR = Path("results/v4")
OUT_DIR.mkdir(parents=True, exist_ok=True)


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    keys: list[str] = []
    for r in rows:
        for k in r.keys():
            if k not in keys:
                keys.append(k)
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def table1() -> None:
    """NICS at d=1 A using the complete Eq. (23) source sum.

    The reciprocal-ion construction applies the exact CMH kernel to an
    extended source; unlike the removed dipole approximation, it is valid at
    molecular distances as well as in the far field.
    """
    config = MolecularConfig(bond_subdivisions=14, kernel_type="original")
    rows = []
    for name, geometry in all_molecules().items():
        state = run_polycyclic_scf(geometry, config, b_ext_t=1.0)
        src = source_samples_polycyclic(
            state.geometry, state.bond_currents_a, state.site_populations,
            state.density_matrix, config.bond_subdivisions,
        )
        centroid = state.geometry.centroid_m()
        pt = (centroid + np.array([0.0, 0.0, 1.0 * ANGSTROM]))[None, :]
        b_bs = biot_savart_at_points(pt, src)
        b_cmh = cmh_physical_b_field(pt, src, state.geometry.site_positions_m, config)
        mean_i_na = float(np.mean(np.abs(state.bond_currents_a))) * 1.0e9
        rows.append({
            "molecule": name,
            "mean_abs_current_nA": mean_i_na,
            "nics_bs_ppm": float(b_bs[0, 2]) * 1.0e6,
            "nics_cmh_ppm": float(b_cmh[0, 2]) * 1.0e6,
        })
        print(f"[table1] {name:14s} BS={rows[-1]['nics_bs_ppm']:10.4f}  "
              f"CMH={rows[-1]['nics_cmh_ppm']:10.4f}")
    write_csv(OUT_DIR / "table1_nics.csv", rows)


def nv_section() -> None:
    config = MolecularConfig(bond_subdivisions=14, kernel_type="original")
    rows = []
    for name, geometry in all_molecules().items():
        state = run_polycyclic_scf(geometry, config, b_ext_t=1.0)
        src = source_samples_polycyclic(
            state.geometry, state.bond_currents_a, state.site_populations,
            state.density_matrix, config.bond_subdivisions,
        )
        centroid = state.geometry.centroid_m()
        extent = 40.0 * NM
        xs = np.linspace(-extent, extent, 41)
        ys = np.linspace(-extent, extent, 41)
        xg, yg = np.meshgrid(xs, ys, indexing="ij")
        for d_nm in NV_STANDOFFS_NM:
            zg = np.full_like(xg, d_nm * NM)
            points = np.stack([xg.ravel() + centroid[0], yg.ravel() + centroid[1], zg.ravel() + centroid[2]], axis=1)
            b_bs = biot_savart_at_points(points, src)
            b_new = cmh_physical_b_field(points, src, state.geometry.site_positions_m, config, centroid)
            peak_bs = float(np.max(np.linalg.norm(b_bs, axis=1)))
            peak_new = float(np.max(np.linalg.norm(b_new, axis=1)))
            rows.append({
                "molecule": name, "standoff_nm": d_nm,
                "peak_bs_T": peak_bs, "peak_cmh_new_T": peak_new,
                "ratio_cmh_new_over_bs": peak_new / peak_bs if peak_bs > 0 else float("nan"),
            })
        print(f"[nv] {name:14s} done")
    write_csv(OUT_DIR / "nv_standoff.csv", rows)


def differential_tests() -> None:
    config = MolecularConfig(bond_subdivisions=14, kernel_type="original")
    rows = []

    # Test A: benzene, ion +/-z displacement, same current path (the clean,
    # common-current-path differential protocol).
    geom_ref = benzene()
    state_ref = run_polycyclic_scf(geom_ref, config, b_ext_t=1.0)
    src_ref = source_samples_polycyclic(
        state_ref.geometry, state_ref.bond_currents_a, state_ref.site_populations,
        state_ref.density_matrix, config.bond_subdivisions,
    )
    centroid = state_ref.geometry.centroid_m()
    for ion_z_a in (0.1, 0.3, 0.5, 1.0):
        _, ion_disp = benzene_with_ion_displacement(ion_z_a)
        for d_nm in NV_STANDOFFS_NM:
            pt = (centroid + np.array([0.0, 0.0, d_nm * NM]))[None, :]
            b_ref = cmh_physical_b_field(pt, src_ref, state_ref.geometry.site_positions_m, config, centroid)
            b_disp = cmh_physical_b_field(pt, src_ref, ion_disp, config, centroid)
            rows.append({
                "test": "A_benzene_ion_zdisp", "amplitude_A": ion_z_a, "standoff_nm": d_nm,
                "delta_B_T": float(np.linalg.norm(b_disp[0] - b_ref[0])),
            })

    # Test C (revised): corannulene bowl-up vs bowl-down, SAME current path
    # (the clean differential protocol, replacing the old independently
    # re-optimized-SCF planar-vs-bowl comparison).
    geom_c = corannulene()
    state_c = run_polycyclic_scf(geom_c, config, b_ext_t=1.0)
    src_c = source_samples_polycyclic(
        state_c.geometry, state_c.bond_currents_a, state_c.site_populations,
        state_c.density_matrix, config.bond_subdivisions,
    )
    centroid_c = state_c.geometry.centroid_m()
    for depth_a in (0.3, 0.5, 0.87, 1.2):
        ion_up = bowl_corannulene(depth_a).site_positions_m
        ion_down = bowl_corannulene(-depth_a).site_positions_m
        for d_nm in NV_STANDOFFS_NM:
            pt = (centroid_c + np.array([0.0, 0.0, d_nm * NM]))[None, :]
            b_up = cmh_physical_b_field(pt, src_c, ion_up, config, centroid_c)
            b_down = cmh_physical_b_field(pt, src_c, ion_down, config, centroid_c)
            rows.append({
                "test": "C_corannulene_bowl_inversion", "amplitude_A": depth_a, "standoff_nm": d_nm,
                "delta_B_T": float(np.linalg.norm(b_up[0] - b_down[0])),
            })
        print(f"[differential] corannulene depth={depth_a} done")

    # Test B (revised): generic ten-site ring, symmetric +delta vs -delta
    # out-of-plane pucker, SAME current path (the fixed-current-path
    # differential protocol), replacing the retracted original Test B
    # (independently re-optimized SCF at each pucker amplitude, which mixed
    # the differential ionic-geometry mechanism with a genuine current-path
    # change). This is an unrelated ring geometry from both benzene (Test A)
    # and corannulene (Test C), so it also checks the mechanism is not
    # specific to either molecule's chemistry.
    geom_b = planar_ring10()
    state_b = run_polycyclic_scf(geom_b, config, b_ext_t=1.0)
    src_b = source_samples_polycyclic(
        state_b.geometry, state_b.bond_currents_a, state_b.site_populations,
        state_b.density_matrix, config.bond_subdivisions,
    )
    centroid_b = state_b.geometry.centroid_m()
    for pucker_a in (0.3, 0.5, 0.8, 1.2):
        ion_up = puckered_ring10(pucker_a).site_positions_m
        ion_down = puckered_ring10(-pucker_a).site_positions_m
        for d_nm in NV_STANDOFFS_NM:
            pt = (centroid_b + np.array([0.0, 0.0, d_nm * NM]))[None, :]
            b_up, _, b_ion_up = cmh_field_extended(pt, src_b, ion_up, config, centroid_b)
            b_down, _, b_ion_down = cmh_field_extended(pt, src_b, ion_down, config, centroid_b)
            rows.append({
                "test": "B_generic_ring10_pucker", "amplitude_A": pucker_a, "standoff_nm": d_nm,
                "delta_B_T": float(np.linalg.norm(b_up[0] - b_down[0])),
                "delta_B_ion_part_T": float(np.linalg.norm(b_ion_up[0] - b_ion_down[0])),
            })
        print(f"[differential] generic ring10 pucker={pucker_a} done")

    write_csv(OUT_DIR / "differential_tests.csv", rows)


def main() -> int:
    table1()
    nv_section()
    differential_tests()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
