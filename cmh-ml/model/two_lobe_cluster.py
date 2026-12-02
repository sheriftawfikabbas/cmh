# Historical sampled-C exploration; production CMH2 is cmh/correlation.py.
# Saved results are not validation of the correlation assembly.

#!/usr/bin/env python3
"""Bulk extensivity and self-consistency with the PHYSICAL two-lobe pi geometry.

cluster_scaling.py and self_consistency.py put the six pi carriers on a single ring in the molecular plane - which is
the nodal plane of the 2p_z density, where there are no pi electrons. That coplanar ring also places carriers on top
of the C(4+) cores and sigma bond charges, so the dominant source term S_s samples a 1/d^3 kernel at the softening
length and the result swings 4.7x over a plausible softening range. Worse, it is the only geometry in which any
carrier satisfies the CMH2 rule, and it does so only because fine discretisation piles quadrature points together.

Here each molecule's six pi electrons are split into two lobes of three at z = +-delta (delta = 0.64 A, the Slater
2p_z radial maximum 2a0/zeta = 0.651 A, i.e. the Pople two-loop picture). Total electrons, current and magnetic
moment are unchanged. Reports, per cluster size: the net source S, the fraction of carrier weight at k = 0, the
interior range ell, the self-field gain Gamma = -B_self/B0, and the shape factor f = Gamma/(kappa |s| L^2).

Usage: python two_lobe_cluster.py [--sizes 1,2,...] [--ncar 60] [--delta 0.64] [--orient both] [--tag name]
       -> results/twolobe_<tag>.json
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

import cluster_scaling as cs
import cmh2_gpu as g
import model2_benzene as mb

OUT = Path(__file__).resolve().parents[1] / "data" / "results"
OFF = np.array([[0.17e-10, 0.11e-10, 0.23e-10]])
DELTA = 0.64e-10


def two_lobe(ncar, partners, delta):
    """The model2_benzene molecule with its pi ring split into two lobes of three electrons at z = +-delta."""
    m1 = mb.build(partners, mb.huckel_current(mb.B0), ncar=ncar)
    if not delta:
        return m1
    c, v, w, q = m1["car"], m1["car_v"], m1["car_w"], m1["car_q"]
    up, dn = c.copy(), c.copy()
    up[:, 2] += delta
    dn[:, 2] -= delta
    return dict(m1, car=np.concatenate([up, dn]), car_v=np.concatenate([v, v]),
                car_w=np.concatenate([w, w]) * 0.5, car_q=np.concatenate([q, q]) * 0.5)


def cluster(n, ncar, partners, delta, orient, seed=0):
    base = two_lobe(ncar, partners, delta)
    nc1 = len(base["car"])
    off = np.stack(np.meshgrid(*(((np.arange(k) - (k - 1) / 2.0) * cs.SPACING) for k in (n, n, n)),
                               indexing="ij"), -1).reshape(-1, 3)
    M = len(off)
    if orient == "aligned":
        Rs, f = np.broadcast_to(np.eye(3), (M, 3, 3)), np.ones(M)
    else:
        Rs = cs._rand_rot(M, seed)
        f = Rs[:, 2, 2]
    rep = lambda a: np.concatenate([a for _ in range(M)])  # noqa: E731
    m = dict(car=np.concatenate([base["car"] @ Rs[i].T + off[i] for i in range(M)]),
             car_v=np.concatenate([f[i] * (base["car_v"] @ Rs[i].T) for i in range(M)]),
             car_w=rep(base["car_w"]), car_q=rep(base["car_q"]),
             spos=np.concatenate([base["spos"] @ Rs[i].T + off[i] for i in range(M)]),
             sq=rep(base["sq"]), sw=rep(base["sw"]))
    res = g.run_cmh2(m, None, mb.KAPPA, mb.SOFT, fa=mb.FERMI_AMALDI)
    S = res["S_ee"] + res["S_es"] + res["S_s"]
    pos = np.concatenate([m["car"], m["spos"]])
    C = np.concatenate([res["C_e"], res["C_s"]])
    w = np.concatenate([m["car_w"], m["sw"]])
    B = float(g.legacy_cmh_field(OFF, pos, C, w, mb.KAPPA)[0, 2])
    V, L = M * cs.SPACING**3, (M * cs.SPACING**3) ** (1 / 3.0)
    s = float(S[2]) / V
    Gam = -B / mb.B0
    ke = res["k_e"]
    cen = m["car"].reshape(M, nc1, 3).mean(1)
    half = (np.array([n, n, n]) - 1) / 2.0 * cs.SPACING
    inter = np.all(np.abs(cen) <= np.maximum(half - cs.SPACING, 0) + 1e-18, axis=1) & (n >= 3)
    kint = ke.reshape(M, nc1)[inter]
    wgt = m["car_w"]
    return dict(n=n, M=M, orient=orient, seed=seed, L_m=L, S_z=float(S[2]),
                S_ee=float(res["S_ee"][2]), S_es=float(res["S_es"][2]), S_s=float(res["S_s"][2]),
                S_per_mol=float(S[2]) / M, s_T_per_m3=s, B_self_T=B, Gamma=Gam,
                f=Gam / (mb.KAPPA * abs(s) * L**2) if s else None,
                frac_weight_k0=float(wgt[ke == 0].sum() / wgt.sum()),
                ell_interior_median_m=float(np.median(1.0 / kint[kint > 0])) if kint.size and (kint > 0).any() else None,
                n_interior=int(inter.sum()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sizes", default="1,2,3,4,5,6,7,8")
    ap.add_argument("--ncar", type=int, default=60)
    ap.add_argument("--partners", default="valence", choices=["pi", "valence"])
    ap.add_argument("--delta", type=float, default=0.64, help="lobe offset in angstrom")
    ap.add_argument("--orient", default="both", choices=["aligned", "random", "both"])
    ap.add_argument("--tag", default=None)
    args = ap.parse_args()
    tag = args.tag or f"d{args.delta}_{args.partners}"
    orients = ["aligned", "random"] if args.orient == "both" else [args.orient]
    print("device", g.DEV, "delta", args.delta, "A", "tag", tag, flush=True)
    out = dict(tag=tag, ncar=args.ncar, partners=args.partners, delta_m=args.delta * 1e-10,
               kappa_m=mb.KAPPA, B0_T=mb.B0, spacing_m=cs.SPACING, n_liquid_per_m3=cs.N_LIQ, runs=[])
    OUT.mkdir(exist_ok=True)
    save = lambda: (OUT / f"twolobe_{tag}.json").write_text(json.dumps(out, indent=1) + "\n")  # noqa: E731
    for orient in orients:
        for n in [int(s) for s in args.sizes.split(",")]:
            r = cluster(n, args.ncar, args.partners, args.delta * 1e-10, orient)
            out["runs"].append(r)
            print("%-8s %d^3 M=%3d S_z=%+.5e s=%+.4e Gamma=%.4e f=%s k0=%.3f ell_int=%s"
                  % (orient, n, r["M"], r["S_z"], r["s_T_per_m3"], r["Gamma"],
                     ("%.4f" % r["f"]) if r["f"] else "n/a", r["frac_weight_k0"],
                     ("%.3e" % r["ell_interior_median_m"]) if r["ell_interior_median_m"] else "None"), flush=True)
            save()
        sel = [r for r in out["runs"] if r["orient"] == orient and r["n"] >= 4]
        if sel:
            L = np.array([r["L_m"] for r in sel]); G = np.array([r["Gamma"] for r in sel])
            c = float(np.mean(G / L**2)); fbar = float(np.mean([r["f"] for r in sel]))
            s = sel[-1]["s_T_per_m3"]
            fit = dict(orient=orient, c_per_m2=c, exponent=float(np.polyfit(np.log(L), np.log(G), 1)[0]),
                       f_mean=fbar, s_T_per_m3=s, L_unit_gain_m=math.sqrt(1 / c),
                       B_saturated_T=mb.KAPPA * abs(s) / c, B_1m_1cm_T=mb.KAPPA * abs(s) * 1e-6 / (1 + c * 1e-4))
            out.setdefault("fits", []).append(fit)
            print("  -> c=%.4e /m^2  Gamma~L^%.3f  f=%.4f  Gamma=1 at L=%.1f nm  B_sat=%.3f T  B(1m,1cm)=%.4e T"
                  % (c, fit["exponent"], fbar, fit["L_unit_gain_m"] * 1e9, fit["B_saturated_T"], fit["B_1m_1cm_T"]),
                  flush=True)
            save()
    print("done", flush=True)


if __name__ == "__main__":
    main()
