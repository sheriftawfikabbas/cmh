#!/usr/bin/env python3
"""Evaluate CMH and Biot--Savart model fields at NV-scale stand-off distances.

The output contains field values and CMH/Biot--Savart ratios for the same
converged molecular current.  It does not estimate detectability or
signal-to-noise: those require an NV orientation, depth, coherence time,
readout contrast, and acquisition protocol.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Optional

import numpy as np

from cmh_molecular_observables import MolecularConfig, biot_savart_at_points
from cmh_polycyclic import (
    all_molecules,
    run_polycyclic_scf,
    source_samples_polycyclic,
)
from cmh_reciprocal_source import cmh_physical_b_field


# ---------------------------------------------------------------------------
# NV experimental parameters
# ---------------------------------------------------------------------------

NV_STANDOFFS_NM = [5.0, 10.0, 15.0, 20.0, 30.0]
NM = 1.0e-9


def evaluate_field_at_nv(
    state,
    config: MolecularConfig,
    standoff_m: float,
    xy_grid_nm: float = 40.0,
    n_grid: int = 41,
) -> dict[str, np.ndarray]:
    """Evaluate B_BS and B_CMH on a plane at height `standoff_m` above the molecule.

    The evaluation grid extends xy_grid_nm on each side of the molecular centroid,
    which is much larger than any molecular dimension.
    """
    centroid = state.geometry.centroid_m()
    extent = xy_grid_nm * NM
    xs = np.linspace(-extent, extent, n_grid)
    ys = np.linspace(-extent, extent, n_grid)
    xg, yg = np.meshgrid(xs, ys, indexing="ij")
    zg = np.full_like(xg, standoff_m)
    points = np.stack([
        xg.ravel() + centroid[0],
        yg.ravel() + centroid[1],
        zg.ravel() + centroid[2],
    ], axis=1)

    src = source_samples_polycyclic(
        state.geometry, state.bond_currents_a, state.site_populations,
        state.density_matrix, config.bond_subdivisions,
    )
    b_bs = biot_savart_at_points(points, src)
    b_cmh_physical = cmh_physical_b_field(points, src, state.geometry.site_positions_m, config, centroid)

    return {
        "xs_nm": xs / NM,
        "ys_nm": ys / NM,
        "points_m": points,
        "B_BS_T": b_bs,
        "B_CMH_T": b_cmh_physical,
    }


def peak_field_summary(fields: dict[str, np.ndarray]) -> dict[str, float]:
    b_bs = fields["B_BS_T"]
    b_cmh = fields["B_CMH_T"]
    mag_bs = np.linalg.norm(b_bs, axis=1)
    mag_cmh = np.linalg.norm(b_cmh, axis=1)
    peak_bs = float(np.max(mag_bs))
    peak_cmh = float(np.max(mag_cmh))
    # Peak z-component (what an NV oriented along z would actually measure)
    peak_bz_bs = float(np.max(np.abs(b_bs[:, 2])))
    peak_bz_cmh = float(np.max(np.abs(b_cmh[:, 2])))
    return {
        "peak_bs_t": peak_bs,
        "peak_cmh_t": peak_cmh,
        "peak_bz_bs_t": peak_bz_bs,
        "peak_bz_cmh_t": peak_bz_cmh,
        "peak_ratio_cmh_over_bs": peak_cmh / peak_bs if peak_bs > 0 else float("nan"),
    }


def parse_args(argv: Optional[list[str]] = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Molecular model fields at NV stand-off distances.")
    p.add_argument("--out-dir", type=Path, default=Path("results/nv_prediction"))
    p.add_argument("--b-ext-t", type=float, default=1.0,
                   help="Applied external field along z (T).")
    p.add_argument("--standoffs-nm", default="5,10,15,20,30",
                   help="Comma-separated molecule-to-observation-plane distances in nm.")
    p.add_argument("--xy-grid-nm", type=float, default=40.0,
                   help="Half-width of the xy observation grid in nm.")
    p.add_argument("--n-grid", type=int, default=41)
    p.add_argument("--no-plots", action="store_true")
    return p.parse_args(argv)


def parse_float_list(s: str) -> list[float]:
    return [float(x.strip()) for x in s.split(",") if x.strip()]


def maybe_plot(out_dir: Path, all_results: dict, standoffs_nm: list[float]) -> None:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as exc:
        print(f"[WARN] matplotlib unavailable: {exc}")
        return

    # Panel 1: peak |B_z| vs standoff for each molecule (BS and CMH on log-log)
    fig, ax = plt.subplots(figsize=(7.0, 5.0), constrained_layout=True)
    for name, r in all_results.items():
        standoffs = [row["standoff_nm"] for row in r["nv_table"]]
        bz_bs = [row["peak_bz_bs_t"] for row in r["nv_table"]]
        bz_cmh = [row["peak_bz_cmh_t"] for row in r["nv_table"]]
        line, = ax.loglog(standoffs, bz_bs, marker="o", label=f"{name} (BS)")
        ax.loglog(standoffs, bz_cmh, marker="s", linestyle="--", color=line.get_color(),
                  label=f"{name} (CMH)")
    ax.set_xlabel(r"stand-off distance $d$ ($\mathrm{nm}$)")
    ax.set_ylabel(r"peak $|B_z|$ ($\mathrm{T}$)")
    ax.set_title("Molecular model fields versus stand-off distance")
    ax.legend(loc="best", fontsize=8, ncol=2)
    ax.grid(True, which="both", alpha=0.3)
    fig.savefig(out_dir / "nv_peak_field_vs_standoff.png", dpi=180)
    plt.close(fig)

    # Panel 2: CMH/BS ratio vs standoff (log-log)
    fig, ax = plt.subplots(figsize=(7.0, 5.0), constrained_layout=True)
    for name, r in all_results.items():
        standoffs = [row["standoff_nm"] for row in r["nv_table"]]
        ratios = [row["peak_ratio_cmh_over_bs"] for row in r["nv_table"]]
        ax.loglog(standoffs, ratios, marker="o", label=name)
    ax.axhline(1.0, color="k", linestyle="--", linewidth=0.8, label=r"ratio $=1$")
    ax.set_xlabel(r"stand-off distance $d$ ($\mathrm{nm}$)")
    ax.set_ylabel(r"peak $B_{\rm CMH}/B_{\rm BS}$")
    ax.set_title("CMH/BS peak field ratio versus stand-off distance")
    ax.legend(loc="best", fontsize=9)
    ax.grid(True, which="both", alpha=0.3)
    fig.savefig(out_dir / "nv_ratio_vs_standoff.png", dpi=180)
    plt.close(fig)

    # Panel 3: field maps at d = 10 nm for each molecule
    ref_standoff = 10.0
    molecule_names = list(all_results.keys())
    n_mols = len(molecule_names)
    fig, axes = plt.subplots(n_mols, 2, figsize=(8.0, 3.2 * n_mols),
                             constrained_layout=True, squeeze=False)
    for row_idx, name in enumerate(molecule_names):
        r = all_results[name]
        # find nearest standoff
        std_key = min(r["field_maps_by_standoff"].keys(), key=lambda s: abs(s - ref_standoff))
        maps = r["field_maps_by_standoff"][std_key]
        n = maps["xs_nm"].shape[0]
        extent = [maps["xs_nm"][0], maps["xs_nm"][-1], maps["ys_nm"][0], maps["ys_nm"][-1]]
        bz_bs = maps["B_BS_T"][:, 2].reshape(n, n)
        bz_cmh = maps["B_CMH_T"][:, 2].reshape(n, n)


        for col_idx, (arr, title) in enumerate([
            (bz_bs * 1e6, "BS $B_z$ ($\\mu$T)"),
            (bz_cmh * 1e6, r"CMH $B_z$ ($\mu$T)"),
        ]):
            ax = axes[row_idx, col_idx]
            panel_abs_max = max(float(np.max(np.abs(arr))), np.finfo(float).tiny)
            im = ax.imshow(arr.T, origin="lower", extent=extent, aspect="equal", cmap="RdBu_r", vmin=-panel_abs_max, vmax=panel_abs_max)
            if col_idx == 0:
                ax.set_ylabel(rf"{name}\n$y$ ($\mathrm{{nm}}$)")
            if row_idx == n_mols - 1:
                ax.set_xlabel(r"$x$ ($\mathrm{nm}$)")
            if row_idx == 0:
                ax.set_title(title + rf" at $d={std_key:g}\,\mathrm{{nm}}$")
            fig.colorbar(im, ax=ax, shrink=0.7)
    fig.savefig(out_dir / "nv_field_maps_10nm.png", dpi=180)
    plt.close(fig)


def main(argv: Optional[list[str]] = None) -> int:
    args = parse_args(argv)
    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    config = MolecularConfig()  # use all defaults; physical eta = 1/c^2
    standoffs_nm = parse_float_list(args.standoffs_nm)
    standoffs_m = [s * NM for s in standoffs_nm]

    print("[INFO] Molecular model fields at NV stand-off distances")
    print(f"[INFO] eta = {config.cmh_coupling_eta:.4e} (physical 1/c^2)")
    print(f"[INFO] kappa = {config.kappa_a} A, k = {config.cmh_screening_inv_a} A^-1")
    print(f"[INFO] Applied B_ext = {args.b_ext_t} T")
    print(f"[INFO] Standoffs: {standoffs_nm} nm")

    molecules = all_molecules()

    all_results = {}
    summary_rows = []
    for name, geom in molecules.items():
        print(f"[INFO] Processing {name}")
        state = run_polycyclic_scf(geom, config, b_ext_t=args.b_ext_t)

        nv_table = []
        field_maps_by_standoff = {}
        for standoff_nm, standoff_m in zip(standoffs_nm, standoffs_m):
            fields = evaluate_field_at_nv(
                state, config, standoff_m,
                xy_grid_nm=args.xy_grid_nm, n_grid=args.n_grid,
            )
            peak = peak_field_summary(fields)
            row = {"standoff_nm": standoff_nm, **peak}
            nv_table.append(row)
            field_maps_by_standoff[standoff_nm] = fields
            print(f"   d={standoff_nm:5.1f} nm  Bz_BS={peak['peak_bz_bs_t']:.3e} T  "
                  f"Bz_CMH={peak['peak_bz_cmh_t']:.3e} T  ratio={peak['peak_ratio_cmh_over_bs']:.3e}")

            summary_rows.append({
                "molecule": name,
                "standoff_nm": standoff_nm,
                **peak,
            })

        all_results[name] = {
            "geometry_name": name,
            "n_sites": geom.n_sites,
            "n_bonds": geom.n_bonds,
            "nv_table": nv_table,
            "field_maps_by_standoff": field_maps_by_standoff,
            "bond_currents_a": state.bond_currents_a.tolist(),
            "converged": state.converged,
            "iterations": state.iterations,
        }

    # Write summary CSV
    with (out_dir / "nv_summary.csv").open("w", newline="", encoding="utf-8") as f:
        if summary_rows:
            writer = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()))
            writer.writeheader()
            writer.writerows(summary_rows)

    # Per-molecule CSV
    for name, r in all_results.items():
        with (out_dir / f"{name}_nv.csv").open("w", newline="", encoding="utf-8") as f:
            if r["nv_table"]:
                writer = csv.DictWriter(f, fieldnames=list(r["nv_table"][0].keys()))
                writer.writeheader()
                writer.writerows(r["nv_table"])

    # NPZ for the field-map data at each standoff
    for name, r in all_results.items():
        for standoff_nm, maps in r["field_maps_by_standoff"].items():
            np.savez(
                out_dir / f"{name}_nv_maps_d{int(standoff_nm)}nm.npz",
                xs_nm=maps["xs_nm"], ys_nm=maps["ys_nm"],
                points_m=maps["points_m"],
                B_BS_T=maps["B_BS_T"],
                B_CMH_T=maps["B_CMH_T"],
            )

    if not args.no_plots:
        maybe_plot(out_dir, all_results, standoffs_nm)

    # Master JSON
    master = {
        "config": {
            "eta": config.cmh_coupling_eta,
            "kappa_a": config.kappa_a,
            "cmh_screening_inv_a": config.cmh_screening_inv_a,
            "b_ext_t": args.b_ext_t,
            "standoffs_nm": standoffs_nm,
        },
        "molecules": {name: {
            "n_sites": r["n_sites"],
            "n_bonds": r["n_bonds"],
            "converged": r["converged"],
            "iterations": r["iterations"],
            "bond_currents_a": r["bond_currents_a"],
            "nv_table": r["nv_table"],
        } for name, r in all_results.items()},
    }
    (out_dir / "nv_summary.json").write_text(json.dumps(master, indent=2), encoding="utf-8")

    print(f"[OK] Wrote {out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
