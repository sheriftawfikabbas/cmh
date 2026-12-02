# Historical sampled-C exploration; production CMH2 is cmh/correlation.py.
# Saved results are not validation of the correlation assembly.

#!/usr/bin/env python3
"""Does the CMH2 net source S add over molecules, or cancel like a bound current?

A uniformly magnetised body has no net Amperian current in its interior: adjacent loops cancel and only a bound
surface current survives. If the CMH2 net source S behaved the same way, a bulk sample's 1/r tail would be set by
the surface current and S/M would fall as M^{-1/3}. If instead S is a local pair sum (kernel exp(-k r)/r^3, range
ell ~ 0.24 nm in liquid benzene), every molecule contributes its own S and S/M tends to a constant: the tail is
extensive in the sample volume.

This script decides it by direct computation. It builds a simple-cubic lattice of aligned benzene ring currents at
liquid density (all normals along z, all the same Hueckel current, so maximally coherent -- the upper bound), and
computes the exact CMH2 net source of the whole cluster with full pair sums: every carrier's k from every partner
in the cluster, every pair source, plus the static charges' own sources. No symmetry reduction, no multipole
approximation. The single-molecule case reproduces model2_benzene.

Usage: python cluster_scaling.py [--ncar 60] [--partners valence] [--sizes 1,2,3,4] [--shapes] [--tag name]
       -> results/cluster_<tag>.json
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

import cmh2_gpu as g

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "molecules"))
import cmh2_molecular as cm  # noqa: E402
import model2_benzene as mb  # noqa: E402

OUT = Path(__file__).resolve().parent / "results"

# liquid benzene: 0.8765 g/cm^3, M = 78.11 g/mol -> volume per molecule -> simple-cubic spacing
RHO_LIQ, M_MOL, NA = 0.8765e3, 78.11e-3, 6.02214076e23
N_LIQ = RHO_LIQ / M_MOL * NA
SPACING = N_LIQ ** (-1.0 / 3.0)


def one_molecule(ncar, partners):
    """Thin Hueckel ring of ncar carriers plus the static charge set, as in model2_benzene.build."""
    m = mb.build(partners, mb.huckel_current(mb.B0), ncar=ncar)
    return m


def _rand_rot(M, seed):
    """Uniform random rotations (unit quaternions) as (M, 3, 3)."""
    rng = np.random.default_rng(seed)
    q = rng.normal(size=(M, 4))
    q /= np.linalg.norm(q, axis=1, keepdims=True)
    w, x, y, z = q.T
    return np.stack([
        np.stack([1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)], -1),
        np.stack([2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)], -1),
        np.stack([2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)], -1)], -2)


def build_cluster(nx, ny, nz, ncar, partners, spacing=SPACING, orient="aligned", seed=0):
    """nx*ny*nz copies of the molecule on a simple-cubic lattice, centred on the origin.

    orient='aligned': every normal along z, every molecule the full Hueckel current (coherent upper bound).
    orient='random':  uniformly random normals, each molecule's current scaled by (B0.n)/B0 = R_zz as linear
                      response to B0 along z -- the physical liquid, where <(B0.n)n> = B0/3."""
    m1 = one_molecule(ncar, partners)
    off = np.stack(np.meshgrid(*(((np.arange(n) - (n - 1) / 2.0) * spacing) for n in (nx, ny, nz)),
                               indexing="ij"), -1).reshape(-1, 3)
    M = len(off)
    if orient == "aligned":
        Rs, f = np.broadcast_to(np.eye(3), (M, 3, 3)), np.ones(M)
    else:
        Rs = _rand_rot(M, seed)
        f = Rs[:, 2, 2]
    rep = lambda a: np.concatenate([a for _ in range(M)])  # noqa: E731
    return dict(car=np.concatenate([m1["car"] @ Rs[i].T + off[i] for i in range(M)]),
                car_v=np.concatenate([f[i] * (m1["car_v"] @ Rs[i].T) for i in range(M)]),
                car_w=rep(m1["car_w"]), car_q=rep(m1["car_q"]),
                spos=np.concatenate([m1["spos"] @ Rs[i].T + off[i] for i in range(M)]),
                sq=rep(m1["sq"]), sw=rep(m1["sw"])), M, m1


def net_source(nx, ny, nz, ncar, partners, orient="aligned", seed=0):
    t0 = time.time()
    m, M, m1 = build_cluster(nx, ny, nz, ncar, partners, orient=orient, seed=seed)
    res = g.run_cmh2(m, None, mb.KAPPA, mb.SOFT, fa=mb.FERMI_AMALDI)
    S = res["S_ee"] + res["S_es"] + res["S_s"]
    ke = res["k_e"]
    solv = ke > 0
    # interior molecules: those whose centre is more than one lattice spacing from the cluster's bounding box
    cen = m["car"].reshape(M, ncar, 3).mean(1)
    half = (np.array([nx, ny, nz]) - 1) / 2.0 * SPACING
    interior = np.all(np.abs(cen) <= np.maximum(half - SPACING, 0) + 1e-18, axis=1) & (min(nx, ny, nz) >= 3)
    kint = ke.reshape(M, ncar)[interior]
    return dict(
        nx=nx, ny=ny, nz=nz, M=M, ncar=ncar, partners=partners, orient=orient, seed=seed,
        n_carriers=len(m["car"]),
        n_statics=len(m["spos"]), spacing_m=SPACING,
        S_z=float(S[2]), S_ee_z=float(res["S_ee"][2]), S_es_z=float(res["S_es"][2]), S_s_z=float(res["S_s"][2]),
        S_per_mol_z=float(S[2]) / M,
        frac_k0=float(np.mean(~solv)),
        ell_median_m=float(np.median(1.0 / ke[solv])) if solv.any() else None,
        n_interior_mol=int(interior.sum()),
        ell_interior_median_m=float(np.median(1.0 / kint[kint > 0])) if kint.size and (kint > 0).any() else None,
        seconds=time.time() - t0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ncar", type=int, default=60)
    ap.add_argument("--partners", default="valence", choices=["pi", "valence"])
    ap.add_argument("--sizes", default="1,2,3,4")
    ap.add_argument("--shapes", action="store_true", help="also run matched-M slab and chain geometries")
    ap.add_argument("--orient", default="aligned", choices=["aligned", "random"])
    ap.add_argument("--seeds", default="0", help="comma-separated seeds for --orient random")
    ap.add_argument("--tag", default=None)
    args = ap.parse_args()
    tag = args.tag or f"{args.partners}_n{args.ncar}"
    print("device", g.DEV, "spacing", f"{SPACING:.3e} m", "tag", tag, flush=True)

    out = dict(tag=tag, ncar=args.ncar, partners=args.partners, spacing_m=SPACING, n_liquid_per_m3=N_LIQ,
               kappa_m=mb.KAPPA, B0_T=mb.B0, I_A=mb.huckel_current(mb.B0), cubes=[], shapes=[])
    OUT.mkdir(exist_ok=True)
    save = lambda: (OUT / f"cluster_{tag}.json").write_text(json.dumps(out, indent=1) + "\n")  # noqa: E731

    seeds = [int(s) for s in args.seeds.split(",")] if args.orient == "random" else [0]
    for n in [int(s) for s in args.sizes.split(",")]:
        for sd in seeds:
            r = net_source(n, n, n, args.ncar, args.partners, orient=args.orient, seed=sd)
            out["cubes"].append(r)
            s1 = out["cubes"][0]["S_per_mol_z"]
            print(f"cube {n}^3 seed{sd}  M={r['M']:4d}  S_z={r['S_z']:+.5e}  S/M={r['S_per_mol_z']:+.5e}"
                  f"  (S/M)/(S_1)={r['S_per_mol_z']/s1:7.4f}  M^-1/3={r['M']**(-1/3):6.4f}"
                  f"  ell_int={r['ell_interior_median_m']}  {r['seconds']:.0f}s", flush=True)
            save()

    if args.shapes:
        for (nx, ny, nz) in [(1, 1, 27), (3, 3, 3), (27, 1, 1), (9, 3, 1), (5, 5, 1), (1, 5, 5)]:
            r = net_source(nx, ny, nz, args.ncar, args.partners)
            out["shapes"].append(r)
            print(f"shape {nx}x{ny}x{nz}  M={r['M']:4d}  S/M={r['S_per_mol_z']:+.5e}  {r['seconds']:.0f}s",
                  flush=True)
            save()
    print("done", flush=True)


if __name__ == "__main__":
    main()
