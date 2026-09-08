#!/usr/bin/env python3
"""Non-planar and twisted geometries for CMH-vs-BS discrimination.

This module tests a specific claim of the CMH theory: the CMH field depends
on the local ionic geometry through the source C = v x E_ion, whereas the
Biot-Savart field depends only on the current path.  Therefore two systems
with the same current-line topology but different ionic arrangements should
give identical B_BS and different B_CMH.

We implement three families of tests:

  A. Controlled ionic displacement: keep the benzene ring current path exactly
     in-plane, but displace the ions out of the plane alternately by +/- delta_z.
     B_BS is exactly invariant (same current path); B_CMH changes.  This is the
     cleanest numerical test that the CMH field carries ionic-geometry
     information that Biot-Savart cannot.

  B. A planar versus puckered ten-site, ten-electron ring.  The closed-shell
     graph avoids the partially occupied degeneracy of planar
     cyclooctatetraene.  Both the current path and the ionic geometry change.

  C. Bowl-deformed corannulene graph vs its planar graph projection.  Same as
     B for an idealized 20-site polycyclic system.

For each test we compute the fields at NV-relevant standoffs and report
the discriminating ratio.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import replace
from pathlib import Path
from typing import Optional

import numpy as np

from cmh_molecular_observables import MolecularConfig, ANGSTROM, biot_savart_at_points
from cmh_reciprocal_source import cmh_physical_b_field
from cmh_polycyclic import (
    MoleculeGeometry,
    benzene, corannulene,
    run_polycyclic_scf,
    source_samples_polycyclic,
)


NM = 1.0e-9


# ---------------------------------------------------------------------------
# Non-planar geometry constructors
# ---------------------------------------------------------------------------

def planar_ring10() -> MoleculeGeometry:
    """Controlled planar ten-site, ten-electron ring with 1.40 A edges."""
    n = 10
    side_a = 1.40
    radius_a = side_a / (2.0 * math.sin(math.pi / n))
    angles = 2.0 * math.pi * np.arange(n) / n
    positions = np.column_stack([
        radius_a * np.cos(angles),
        radius_a * np.sin(angles),
        np.zeros(n),
    ])
    return MoleculeGeometry(
        name="planar_ring10",
        site_positions_m=positions * ANGSTROM,
        bonds=[(i, (i + 1) % n) for i in range(n)],
        n_pi_electrons=10,
    )


def puckered_ring10(pucker_a: float = 0.5) -> MoleculeGeometry:
    """Ten-site ring with a smooth alternating out-of-plane displacement."""
    geometry = planar_ring10()
    positions = geometry.site_positions_m.copy()
    angles = 2.0 * math.pi * np.arange(geometry.n_sites) / geometry.n_sites
    positions[:, 2] = pucker_a * ANGSTROM * np.cos(2.0 * angles)
    return MoleculeGeometry(
        name=f"puckered_ring10_p{pucker_a:.2f}",
        site_positions_m=positions,
        bonds=geometry.bonds,
        n_pi_electrons=geometry.n_pi_electrons,
    )


def bowl_corannulene(bowl_depth_a: float = 0.87) -> MoleculeGeometry:
    """Displace the idealized planar corannulene graph into a bowl.

    The z-displacement is a smooth function of radial distance.  This remains
    a controlled graph deformation, not a relaxed molecular conformation.
    """
    flat = corannulene()
    positions = flat.site_positions_m.copy()
    centroid = positions.mean(axis=0)
    xy = positions[:, :2] - centroid[:2]
    r_xy = np.linalg.norm(xy, axis=1)
    r_max = float(np.max(r_xy))
    # Paraboloid bowl: z = -bowl_depth * (r/r_max)^2
    z_new = -bowl_depth_a * ANGSTROM * (r_xy / r_max) ** 2
    positions[:, 2] = z_new
    return MoleculeGeometry(
        name=f"bowl_corannulene_d{bowl_depth_a:.2f}",
        site_positions_m=positions,
        bonds=flat.bonds,
        n_pi_electrons=flat.n_pi_electrons,
    )


# ---------------------------------------------------------------------------
# Controlled ionic-displacement test
# ---------------------------------------------------------------------------

def benzene_with_ion_displacement(
    ion_z_amplitude_a: float,
) -> tuple[MoleculeGeometry, np.ndarray]:
    """Return (benzene_geometry_for_current_path, ion_positions_shifted).

    The current-path geometry is the standard planar benzene ring.  The ions
    used in the CMH source evaluation are displaced by +/- ion_z_amplitude_a
    Angstrom alternately.  Both share the same xy positions; only the ion
    z-coordinates change.

    Callers should use `geometry` to build the Hamiltonian (current path),
    and pass `ion_positions` separately to the CMH kernel for E_ion evaluation.
    """
    geom = benzene()
    ion_positions = geom.site_positions_m.copy()
    for i in range(geom.n_sites):
        sign = 1.0 if (i % 2 == 0) else -1.0
        ion_positions[i, 2] = sign * ion_z_amplitude_a * ANGSTROM
    return geom, ion_positions


def evaluate_cmh_with_external_ions(
    state,
    ion_positions: np.ndarray,
    obs_points: np.ndarray,
    config: MolecularConfig,
) -> np.ndarray:
    """Evaluate B_CMH at obs_points using the state's current path but external ion positions.

    This decouples the CMH source's ionic geometry (through E_ion) from the
    current-carrier positions.  The current is defined by state.bond_currents_a
    on state.geometry.bonds; ion positions used in E_ion are given separately.
    """
    src = source_samples_polycyclic(
        state.geometry, state.bond_currents_a, state.site_populations,
        state.density_matrix, config.bond_subdivisions,
    )
    return cmh_physical_b_field(obs_points, src, ion_positions, config)


# ---------------------------------------------------------------------------
# Test drivers
# ---------------------------------------------------------------------------

def test_a_ionic_displacement(
    config: MolecularConfig,
    b_ext_t: float,
    ion_z_values_a: list[float],
    standoffs_nm: list[float],
) -> list[dict[str, float]]:
    """Test A: benzene current path fixed, ion positions displaced +/-z alternately.

    B_BS should be exactly invariant.  B_CMH varies with ion displacement.
    """
    rows = []
    # Reference: standard planar benzene
    geom_ref = benzene()
    state_ref = run_polycyclic_scf(geom_ref, config, b_ext_t=b_ext_t)
    src_ref = source_samples_polycyclic(
        state_ref.geometry, state_ref.bond_currents_a, state_ref.site_populations,
        state_ref.density_matrix, config.bond_subdivisions,
    )

    centroid = state_ref.geometry.centroid_m()

    for ion_z_a in ion_z_values_a:
        _, ion_pos_displaced = benzene_with_ion_displacement(ion_z_a)

        for standoff_nm in standoffs_nm:
            pt = np.array([centroid + np.array([0.0, 0.0, standoff_nm * NM])])

            # BS: unchanged from reference (current path unchanged)
            b_bs = biot_savart_at_points(pt, src_ref)
            # CMH with displaced ions. The current path is held fixed through
            # src_ref so this comparison isolates the source-geometry change.
            b_cmh_displaced = cmh_physical_b_field(pt, src_ref, ion_pos_displaced, config, centroid)
            # CMH with original ions (reference):
            b_cmh_ref = cmh_physical_b_field(pt, src_ref, state_ref.geometry.site_positions_m, config, centroid)

            bz_bs = float(b_bs[0, 2])
            bz_cmh_ref = float(b_cmh_ref[0, 2])
            bz_cmh_disp = float(b_cmh_displaced[0, 2])

            rows.append({
                "ion_z_amplitude_a": ion_z_a,
                "standoff_nm": standoff_nm,
                "bz_bs_t": bz_bs,
                "bz_cmh_ref_t": bz_cmh_ref,
                "bz_cmh_displaced_t": bz_cmh_disp,
                "bs_change_from_ref": 0.0,  # By construction, BS is invariant
                "cmh_change_from_ref": (bz_cmh_disp - bz_cmh_ref) / bz_cmh_ref if abs(bz_cmh_ref) > 1e-300 else float("nan"),
            })
    return rows


def test_b_puckered_ring(
    config: MolecularConfig,
    b_ext_t: float,
    pucker_values_a: list[float],
    standoffs_nm: list[float],
) -> list[dict[str, float]]:
    """Test B: planar versus puckered closed-shell ten-site ring."""
    rows = []
    # Planar reference
    geom_planar = planar_ring10()
    state_planar = run_polycyclic_scf(geom_planar, config, b_ext_t=b_ext_t)
    src_planar = source_samples_polycyclic(
        state_planar.geometry, state_planar.bond_currents_a, state_planar.site_populations,
        state_planar.density_matrix, config.bond_subdivisions,
    )
    centroid_planar = state_planar.geometry.centroid_m()

    for pucker_a in pucker_values_a:
        geom_puck = puckered_ring10(pucker_a)
        state_puck = run_polycyclic_scf(geom_puck, config, b_ext_t=b_ext_t)
        src_puck = source_samples_polycyclic(
            state_puck.geometry, state_puck.bond_currents_a, state_puck.site_populations,
            state_puck.density_matrix, config.bond_subdivisions,
        )
        centroid_puck = state_puck.geometry.centroid_m()

        for standoff_nm in standoffs_nm:
            pt_planar = np.array([centroid_planar + np.array([0.0, 0.0, standoff_nm * NM])])
            pt_puck = np.array([centroid_puck + np.array([0.0, 0.0, standoff_nm * NM])])

            b_bs_planar = biot_savart_at_points(pt_planar, src_planar)
            b_bs_puck = biot_savart_at_points(pt_puck, src_puck)
            b_cmh_planar = cmh_physical_b_field(
                pt_planar, src_planar, state_planar.geometry.site_positions_m, config, centroid_planar,
            )
            b_cmh_puck = cmh_physical_b_field(
                pt_puck, src_puck, state_puck.geometry.site_positions_m, config, centroid_puck,
            )

            bz_bs_planar = float(b_bs_planar[0, 2])
            bz_bs_puck = float(b_bs_puck[0, 2])
            bz_cmh_planar = float(b_cmh_planar[0, 2])
            bz_cmh_puck = float(b_cmh_puck[0, 2])

            rows.append({
                "pucker_a": pucker_a,
                "standoff_nm": standoff_nm,
                "bz_bs_planar_t": bz_bs_planar,
                "bz_bs_puckered_t": bz_bs_puck,
                "bz_cmh_planar_t": bz_cmh_planar,
                "bz_cmh_puckered_t": bz_cmh_puck,
                "bs_fractional_change": (bz_bs_puck - bz_bs_planar) / bz_bs_planar if abs(bz_bs_planar) > 1e-300 else float("nan"),
                "cmh_fractional_change": (bz_cmh_puck - bz_cmh_planar) / bz_cmh_planar if abs(bz_cmh_planar) > 1e-300 else float("nan"),
            })
    return rows


def test_c_bowl_corannulene(
    config: MolecularConfig,
    b_ext_t: float,
    bowl_depths_a: list[float],
    standoffs_nm: list[float],
) -> list[dict[str, float]]:
    """Test C: planar corannulene graph versus bowl-deformed graph."""
    rows = []
    geom_planar = corannulene()
    state_planar = run_polycyclic_scf(geom_planar, config, b_ext_t=b_ext_t)
    src_planar = source_samples_polycyclic(
        state_planar.geometry, state_planar.bond_currents_a, state_planar.site_populations,
        state_planar.density_matrix, config.bond_subdivisions,
    )
    centroid_planar = state_planar.geometry.centroid_m()

    for depth_a in bowl_depths_a:
        geom_bowl = bowl_corannulene(depth_a)
        state_bowl = run_polycyclic_scf(geom_bowl, config, b_ext_t=b_ext_t)
        src_bowl = source_samples_polycyclic(
            state_bowl.geometry, state_bowl.bond_currents_a, state_bowl.site_populations,
            state_bowl.density_matrix, config.bond_subdivisions,
        )
        centroid_bowl = state_bowl.geometry.centroid_m()

        for standoff_nm in standoffs_nm:
            pt_planar = np.array([centroid_planar + np.array([0.0, 0.0, standoff_nm * NM])])
            pt_bowl = np.array([centroid_bowl + np.array([0.0, 0.0, standoff_nm * NM])])

            b_bs_planar = biot_savart_at_points(pt_planar, src_planar)
            b_bs_bowl = biot_savart_at_points(pt_bowl, src_bowl)
            b_cmh_planar = cmh_physical_b_field(
                pt_planar, src_planar, state_planar.geometry.site_positions_m, config, centroid_planar,
            )
            b_cmh_bowl = cmh_physical_b_field(
                pt_bowl, src_bowl, state_bowl.geometry.site_positions_m, config, centroid_bowl,
            )
            bz_bs_planar = float(b_bs_planar[0, 2])
            bz_bs_bowl = float(b_bs_bowl[0, 2])
            bz_cmh_planar = float(b_cmh_planar[0, 2])
            bz_cmh_bowl = float(b_cmh_bowl[0, 2])

            rows.append({
                "bowl_depth_a": depth_a,
                "standoff_nm": standoff_nm,
                "bz_bs_planar_t": bz_bs_planar,
                "bz_bs_bowl_t": bz_bs_bowl,
                "bz_cmh_planar_t": bz_cmh_planar,
                "bz_cmh_bowl_t": bz_cmh_bowl,
                "bs_fractional_change": (bz_bs_bowl - bz_bs_planar) / bz_bs_planar if abs(bz_bs_planar) > 1e-300 else float("nan"),
                "cmh_fractional_change": (bz_cmh_bowl - bz_cmh_planar) / bz_cmh_planar if abs(bz_cmh_planar) > 1e-300 else float("nan"),
            })
    return rows


# ---------------------------------------------------------------------------
# CLI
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
        writer.writerows(rows)


def parse_float_list(s: str) -> list[float]:
    return [float(x.strip()) for x in s.split(",") if x.strip()]


def maybe_plot(out_dir: Path, results: dict) -> None:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as exc:
        print(f"[WARN] matplotlib unavailable: {exc}")
        return

    # Test A: CMH fractional change vs ion displacement at fixed standoff
    if results.get("test_a"):
        fig, ax = plt.subplots(figsize=(6.5, 4.5), constrained_layout=True)
        rows = results["test_a"]
        standoffs = sorted(set(r["standoff_nm"] for r in rows))
        for s in standoffs:
            sub = [r for r in rows if r["standoff_nm"] == s]
            sub.sort(key=lambda r: r["ion_z_amplitude_a"])
            zs = [r["ion_z_amplitude_a"] for r in sub]
            cmh_change = [r["cmh_change_from_ref"] for r in sub]
            ax.plot(zs, cmh_change, marker="o", label=rf"$d={s:.0f}\,\mathrm{{nm}}$")
        ax.axhline(0, color="k", linewidth=0.5)
        ax.set_xlabel(r"ion out-of-plane displacement $\delta z$ ($\AA$)")
        ax.set_ylabel(r"$\Delta B_{{\rm CMH},z} / B_{{\rm CMH},z}^{(0)}$")
        ax.set_title("Test A: CMH ionic sensitivity (BS is exactly invariant)")
        ax.legend(loc="best", fontsize=9)
        ax.grid(True, alpha=0.3)
        fig.savefig(out_dir / "test_a_ionic_displacement.png", dpi=180)
        plt.close(fig)

    # Test B: BS vs CMH sensitivity to pucker
    if results.get("test_b"):
        fig, ax = plt.subplots(figsize=(6.5, 4.5), constrained_layout=True)
        rows = results["test_b"]
        # Fix standoff, plot fractional changes vs pucker
        standoffs = sorted(set(r["standoff_nm"] for r in rows))
        s_ref = 10.0 if 10.0 in standoffs else standoffs[0]
        sub = [r for r in rows if r["standoff_nm"] == s_ref]
        sub.sort(key=lambda r: r["pucker_a"])
        puckers = [r["pucker_a"] for r in sub]
        bs_change = [r["bs_fractional_change"] for r in sub]
        cmh_change = [r["cmh_fractional_change"] for r in sub]
        ax.plot(puckers, bs_change, marker="o", label="BS")
        ax.plot(puckers, cmh_change, marker="s", label="CMH")
        ax.axhline(0, color="k", linewidth=0.5)
        ax.set_xlabel(r"pucker amplitude ($\AA$)")
        ax.set_ylabel(r"fractional $\Delta B_z / B_z^{\rm planar}$")
        ax.set_title(rf"Test B: ten-site ring, planar vs puckered, $d={s_ref:.0f}\,\mathrm{{nm}}$")
        ax.legend(loc="best", fontsize=9)
        ax.grid(True, alpha=0.3)
        fig.savefig(out_dir / "test_b_puckered_ring.png", dpi=180)
        plt.close(fig)

    # Test C: bowl corannulene
    if results.get("test_c"):
        fig, ax = plt.subplots(figsize=(6.5, 4.5), constrained_layout=True)
        rows = results["test_c"]
        standoffs = sorted(set(r["standoff_nm"] for r in rows))
        s_ref = 10.0 if 10.0 in standoffs else standoffs[0]
        sub = [r for r in rows if r["standoff_nm"] == s_ref]
        sub.sort(key=lambda r: r["bowl_depth_a"])
        depths = [r["bowl_depth_a"] for r in sub]
        bs_change = [r["bs_fractional_change"] for r in sub]
        cmh_change = [r["cmh_fractional_change"] for r in sub]
        ax.plot(depths, bs_change, marker="o", label="BS")
        ax.plot(depths, cmh_change, marker="s", label="CMH")
        ax.axhline(0, color="k", linewidth=0.5)
        ax.set_xlabel(r"bowl depth ($\AA$)")
        ax.set_ylabel(r"fractional $\Delta B_z / B_z^{\rm planar}$")
        ax.set_title(rf"Test C: corannulene graph, planar vs bowl, $d={s_ref:.0f}\,\mathrm{{nm}}$")
        ax.legend(loc="best", fontsize=9)
        ax.grid(True, alpha=0.3)
        fig.savefig(out_dir / "test_c_bowl.png", dpi=180)
        plt.close(fig)


def parse_args(argv: Optional[list[str]] = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Non-planar geometry tests for CMH-vs-BS discrimination.")
    p.add_argument("--out-dir", type=Path, default=Path("results/nonplanar_run"))
    p.add_argument("--b-ext-t", type=float, default=1.0)
    p.add_argument("--ion-z-values-a", default="0.0,0.1,0.3,0.5,1.0")
    p.add_argument("--pucker-values-a", default="0.0,0.1,0.3,0.5,0.8")
    p.add_argument("--bowl-depths-a", default="0.0,0.3,0.6,0.87,1.2")
    p.add_argument("--standoffs-nm", default="1,5,10,20")
    p.add_argument("--no-plots", action="store_true")
    return p.parse_args(argv)


def main(argv: Optional[list[str]] = None) -> int:
    args = parse_args(argv)
    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    config = MolecularConfig()
    ion_z_values = parse_float_list(args.ion_z_values_a)
    pucker_values = parse_float_list(args.pucker_values_a)
    bowl_depths = parse_float_list(args.bowl_depths_a)
    standoffs_nm = parse_float_list(args.standoffs_nm)

    print(f"[INFO] Non-planar geometry tests")
    print(f"[INFO] eta = {config.cmh_coupling_eta:.4e}, kappa = {config.kappa_a} A, k = {config.cmh_screening_inv_a} A^-1")
    print(f"[INFO] B_ext = {args.b_ext_t} T")

    results = {}

    print("[INFO] Test A: benzene current path fixed, ion positions displaced +/-z")
    results["test_a"] = test_a_ionic_displacement(
        config, args.b_ext_t, ion_z_values, standoffs_nm,
    )
    write_csv(out_dir / "test_a_ionic_displacement.csv", results["test_a"])

    print("[INFO] Test B: ten-site ring, planar vs puckered")
    results["test_b"] = test_b_puckered_ring(
        config, args.b_ext_t, pucker_values, standoffs_nm,
    )
    write_csv(out_dir / "test_b_puckered_ring.csv", results["test_b"])

    print("[INFO] Test C: corannulene graph, planar vs bowl-deformed")
    results["test_c"] = test_c_bowl_corannulene(
        config, args.b_ext_t, bowl_depths, standoffs_nm,
    )
    write_csv(out_dir / "test_c_bowl.csv", results["test_c"])

    # Print highlights
    print()
    print("=== Test A summary (benzene, ion +/-z displacement, d=10 nm) ===")
    for row in results["test_a"]:
        if abs(row["standoff_nm"] - 10.0) < 1e-6:
            print(f"   ion_z = {row['ion_z_amplitude_a']:.2f} A:  "
                  f"BS_change = {row['bs_change_from_ref']:.3e},  "
                  f"CMH_change = {row['cmh_change_from_ref']:.3e}")

    print()
    print("=== Test B summary (ten-site ring, planar vs puckered, d=10 nm) ===")
    for row in results["test_b"]:
        if abs(row["standoff_nm"] - 10.0) < 1e-6:
            print(f"   pucker = {row['pucker_a']:.2f} A:  "
                  f"BS_change = {row['bs_fractional_change']:.3e},  "
                  f"CMH_change = {row['cmh_fractional_change']:.3e}")

    print()
    print("=== Test C summary (corannulene graph, planar vs bowl, d=10 nm) ===")
    for row in results["test_c"]:
        if abs(row["standoff_nm"] - 10.0) < 1e-6:
            print(f"   depth = {row['bowl_depth_a']:.2f} A:  "
                  f"BS_change = {row['bs_fractional_change']:.3e},  "
                  f"CMH_change = {row['cmh_fractional_change']:.3e}")

    summary = {
        "config": {
            "eta": config.cmh_coupling_eta,
            "kappa_a": config.kappa_a,
            "cmh_screening_inv_a": config.cmh_screening_inv_a,
            "b_ext_t": args.b_ext_t,
        },
        "results": results,
    }
    (out_dir / "nonplanar_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    if not args.no_plots:
        maybe_plot(out_dir, results)

    print(f"[OK] Wrote {out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
