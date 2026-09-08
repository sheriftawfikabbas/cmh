#!/usr/bin/env python3
"""Independent brute-force check of a molecule's stored B_BS NPZ against
ground-truth Biot-Savart, computed directly from the raw XSF step directory.

Reconstructs r_m, j_src_SI, dV_m3 exactly as cmh_octopus.py's main() does
(including r_core exclusion), then does an O(N) direct sum over ALL sources
for a handful of sampled observation points:

    B(r_obs) = mu0_over_4pi * sum_src cross(j_src_SI, s_vec) * dV_src / |s_vec|^3

and compares against the stored NPZ value at the same grid index.
"""
import argparse
import numpy as np

from cmh_octopus import (
    build_single_step_from_dir,
    load_vector3_from_component_xsfs,
    load_scalar_xsf,
    xsf_grid_points,
    grad_scalar_realspace,
    read_xsf_ions,
    exp_screen_nearest,
    grids_compatible,
    E_CHARGE, E_HARTREE, HBAR, MU0_OVER_4PI,
)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--step_dir", required=True)
    ap.add_argument("--bs_npz", required=True)
    ap.add_argument("--length_unit_to_m", type=float, default=5.29177210903e-11)
    ap.add_argument("--r_core_bohr", type=float, default=1.5)
    ap.add_argument("--n_sample", type=int, default=25)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    steps = build_single_step_from_dir(args.step_dir, step_id="0000000")
    step = steps[0]
    cx, cy, cz = step.current_components
    gJ, j = load_vector3_from_component_xsfs(cx, cy, cz, reshape_order="F")
    gN = load_scalar_xsf(step.density_path, reshape_order="F")
    gV = load_scalar_xsf(step.v0_path, reshape_order="F")
    assert grids_compatible(gJ, gN) and grids_compatible(gJ, gV)

    r_xsf, dV_xsf3 = xsf_grid_points(gJ, reshape_order="F")
    R_ions_xsf = read_xsf_ions(step.density_path)

    lu = args.length_unit_to_m
    r_m = r_xsf * lu
    dV_m3 = dV_xsf3 * (lu ** 3)
    R_ions_m = R_ions_xsf * lu

    w_exp_full = exp_screen_nearest(r_m, R_ions_m, k_exp=1e9, chunk=8192)  # unused for BS, kept for parity

    core_mask = np.zeros(r_m.shape[0], dtype=bool)
    if args.r_core_bohr > 0.0:
        r_core_m = args.r_core_bohr * lu
        dmin = np.empty(r_m.shape[0], dtype=float)
        for i0 in range(0, r_m.shape[0], 8192):
            i1 = min(r_m.shape[0], i0 + 8192)
            d2 = np.sum((r_m[i0:i1, None, :] - R_ions_m[None, :, :]) ** 2, axis=-1)
            dmin[i0:i1] = np.sqrt(d2.min(axis=1))
        core_mask = dmin < r_core_m

    j_src_SI = j * (E_CHARGE * E_HARTREE / (HBAR * lu ** 2))
    j_src_SI = j_src_SI.copy()
    j_src_SI[core_mask] = 0.0

    d = np.load(args.bs_npz)
    key = next(k for k in d.files if k.startswith("B_BS_step"))
    B_stored = d[key]
    assert np.allclose(d["r_m"], r_m), "r_m mismatch between recompute and stored NPZ"

    rng = np.random.default_rng(args.seed)
    N = r_m.shape[0]
    idx_obs = rng.choice(N, size=args.n_sample, replace=False)

    print(f"N_sources={N}  sampling {args.n_sample} observation points")
    ratios = []
    for k, io in enumerate(idx_obs):
        r_obs = r_m[io]
        s = r_obs[None, :] - r_m
        dist2 = np.sum(s * s, axis=1)
        dist2[io] = np.inf  # exclude self
        inv_d3 = dist2 ** -1.5
        contrib = np.cross(j_src_SI, s) * (dV_m3 * inv_d3)[:, None]
        B_bf = MU0_OVER_4PI * contrib.sum(axis=0)
        B_st = B_stored[io]
        num = np.linalg.norm(B_bf - B_st)
        den = np.linalg.norm(B_bf)
        ratio = np.linalg.norm(B_st) / den if den > 0 else float("nan")
        ratios.append(ratio)
        print(f"  obs[{io:8d}] |B_bf|={den:12.4e}  |B_st|={np.linalg.norm(B_st):12.4e}  "
              f"ratio(st/bf)={ratio:8.5f}  rel_err={num/den if den>0 else float('nan'):.2e}")

    ratios = np.array(ratios)
    print(f"\nratio(stored/brute_force): median={np.median(ratios):.6f}  "
          f"min={ratios.min():.6f}  max={ratios.max():.6f}")


if __name__ == "__main__":
    main()
