#!/usr/bin/env python3
"""Do bigger benzene boxes cancel the CMH2 net source?

cluster_scaling.py and two_lobe_cluster.py stop at 8^3 = 512 molecules (L = 4.2 nm), where S per molecule is still
falling. This script pushes explicit liquid-density boxes to n^3 = 20^3 molecules and beyond with full pair sums (no
cut-off), and splits the net source two ways:

  by pair      intramolecular pairs vs intermolecular pairs
  by molecule  S_m of each molecule against its depth below the box surface (layer 0 = surface)

A bound-current-like cancellation would show as S_m -> 0 in the interior, with S carried by the surface layer and
S/M falling as M^(-1/3). An extensive source shows as a depth-independent interior S_m.

Conventions are those of cluster_scaling/two_lobe_cluster (thin Hueckel ring or two-lobe pi density, valence partner
set, shared refitted kappa, softening 0.2 A, receiver range) with one correction: the Fermi-Amaldi factor (N_pi-1)/N_pi
removes the self-pairs of ONE molecule's pi density, so it applies only to carrier pairs of the same molecule. The
cluster scripts apply it to every carrier pair in the box; --fa all restores that, for validation against them.

The rule is solved per receiver by Newton's method in ln k inside a bisection bracket (to 1e-13 in ln k, as the
48-step bisection of cmh2_gpu). Sources are C_i = PREF sum_j c_ij (v_j - v_i) x (r_i - r_j), c_ij = Q_ij e^{-k_i d}/d^3,
evaluated as matrix products of c with (v, r, v x r, 1), so only the pair coefficients are held in memory.

--drive grad:g scales each molecule's current by 1 + g x_m/(L/2) (a field gradient along x) to test whether S_m is
set by the molecule's own drive, i.e. whether the source responds locally.

Usage: python box_scaling.py --sizes 4,8,12,16,20 [--geom twolobe|ring] [--orient aligned|random] [--ncar 30]
                             [--fa intra|all] [--drive grad:0.5] [--tag name]   -> results/box_<tag>.json (+ .npz)
"""
from __future__ import annotations

import argparse
import json
import math
import time
from pathlib import Path

import numpy as np
import torch

import cluster_scaling as cs
import cmh2_gpu as g
import model2_benzene as mb
import two_lobe_cluster as tl

OUT = Path(__file__).resolve().parents[1] / "data" / "results"
DT, DEV = g.DT, g.DEV
OFF = np.array([0.17e-10, 0.11e-10, 0.23e-10])     # nudge off any lattice site, as self_consistency.py
LN_LO, LN_HI = math.log(1e2), math.log(1e14)


def molecule(geom, ncar, delta):
    if geom == "ring":
        return mb.build("valence", mb.huckel_current(mb.B0), ncar=ncar)
    return tl.two_lobe(ncar, "valence", delta)


def build_box(n, geom, ncar, delta, orient, seed=0, drive=None):
    """n^3 molecules on the liquid-density simple-cubic lattice; flat particle arrays with molecule ids."""
    m1 = molecule(geom, ncar, delta)
    nc, ns = len(m1["car"]), len(m1["spos"])
    idx = np.stack(np.meshgrid(*(np.arange(n),) * 3, indexing="ij"), -1).reshape(-1, 3)
    off = (idx - (n - 1) / 2.0) * cs.SPACING
    M = len(off)
    if orient == "aligned":
        Rs, f = np.broadcast_to(np.eye(3), (M, 3, 3)), np.ones(M)
    else:
        Rs = cs._rand_rot(M, seed)
        f = Rs[:, 2, 2].copy()                    # linear response to B0 along z: current ~ (B0.n)
    L = n * cs.SPACING
    if drive:
        kind, gval = drive.split(":")
        assert kind == "grad"
        f = f * (1.0 + float(gval) * off[:, 0] / (L / 2))
    p1 = np.concatenate([m1["car"], m1["spos"]])
    v1 = np.concatenate([m1["car_v"], np.zeros_like(m1["spos"])])
    pos = (np.einsum("mab,pb->mpa", Rs, p1) + off[:, None, :]).reshape(-1, 3)
    vel = (f[:, None, None] * np.einsum("mab,pb->mpa", Rs, v1)).reshape(-1, 3)
    P = nc + ns
    q1 = np.concatenate([m1["car_q"], m1["sq"]])
    aq1 = np.concatenate([m1["car_w"], np.abs(m1["sq"])])
    sw1 = np.concatenate([m1["car_w"], m1["sw"]])
    car1 = np.concatenate([np.ones(nc, bool), np.zeros(ns, bool)])
    tile = lambda a: np.tile(a, M)  # noqa: E731
    depth = np.minimum(idx, n - 1 - idx).min(1)
    return dict(pos=pos, vel=vel, q=tile(q1), aq=tile(aq1), sw=tile(sw1), car=tile(car1),
                mol=np.repeat(np.arange(M), P), M=M, P=P, nc=nc, ns=ns, n=n, L=L, centres=off, depth=depth,
                drive=f, normals=Rs[:, :, 2])


def _pair_factor(car_r, mol_r, car, mol, fa, fa_all):
    """Fermi-Amaldi factor per pair: fa for carrier-carrier pairs (same molecule only, unless fa_all)."""
    cc = car_r[:, None] & car[None, :]
    if not fa_all:
        cc = cc & (mol_r[:, None] == mol[None, :])
    return torch.where(cc, torch.full_like(cc, fa, dtype=DT), torch.ones_like(cc, dtype=DT))


def solve_k(b, kappa, soft, fa, fa_all, budget=6e7, tol=1e-13, maxit=60):
    pos, aq, car, mol = (torch.as_tensor(b[x], device=DEV) for x in ("pos", "aq", "car", "mol"))
    pos, aq = pos.to(DT), aq.to(DT)
    N = len(pos)
    rows = max(1, int(budget // N))
    lt = math.log(3.0 / kappa)
    k_out, p0_out, it_out = np.zeros(N), np.zeros(N), np.zeros(N, int)
    u_guess = math.log(1.0 / 0.3e-9)
    for i0 in range(0, N, rows):
        i1 = min(i0 + rows, N)
        r = torch.arange(i1 - i0, device=DEV)
        diff = pos[i0:i1, None, :] - pos[None, :, :]
        d = torch.sqrt((diff * diff).sum(-1) + soft * soft)
        del diff
        W = aq[None, :] * _pair_factor(car[i0:i1], mol[i0:i1], car, mol, fa, fa_all)
        W[r, r + i0] = 0.0
        d[r, r + i0] = 1.0
        p0 = (W / d).sum(1)
        ok = p0 > math.exp(lt)
        lo = torch.full((i1 - i0,), LN_LO, dtype=DT, device=DEV)
        hi = torch.full((i1 - i0,), LN_HI, dtype=DT, device=DEV)
        u = torch.full((i1 - i0,), u_guess, dtype=DT, device=DEV)
        its = torch.zeros(i1 - i0, dtype=torch.long, device=DEV)
        done = ~ok
        for _ in range(maxit):
            k = torch.exp(u)
            e = W * torch.exp(-k[:, None] * d)
            p = (e / d).sum(1)
            gval = torch.log(p) - lt
            gder = -k * e.sum(1) / p                     # d ln p / d ln k
            lo = torch.where(gval > 0, u, lo)
            hi = torch.where(gval > 0, hi, u)
            un = u - gval / gder
            bad = ~torch.isfinite(un) | (un < lo) | (un > hi)       # strict: an exact root sits on the bracket
            un = torch.where(bad, 0.5 * (lo + hi), un)
            step = (un - u).abs()
            its = its + (~done).long()
            u = torch.where(done, u, un)
            done = done | (step < tol)
            if bool(done.all()):
                break
        k_out[i0:i1] = torch.where(ok, torch.exp(u), torch.zeros_like(u)).cpu().numpy()
        p0_out[i0:i1] = p0.cpu().numpy()
        it_out[i0:i1] = its.cpu().numpy()
        u_guess = float(torch.median(u[ok])) if bool(ok.any()) else u_guess
        del d, W, e
    return k_out, p0_out, it_out


def sources(b, k, soft, fa, fa_all, budget=4e7):
    """C_i (tesla), split into intramolecular and intermolecular pairs."""
    pos, vel, q, k_t = (torch.as_tensor(b[x] if x != "k" else k, device=DEV).to(DT) for x in ("pos", "vel", "q", "k"))
    car, mol = (torch.as_tensor(b[x], device=DEV) for x in ("car", "mol"))
    N = len(pos)
    Lmom = torch.linalg.cross(vel, pos, dim=-1)                   # v_j x r_j
    X = torch.cat([vel, pos, Lmom, torch.ones(N, 1, dtype=DT, device=DEV)], 1)   # (N, 10)
    C_in = torch.zeros((N, 3), dtype=DT, device=DEV)
    C_out = torch.zeros((N, 3), dtype=DT, device=DEV)
    rows = max(1, int(budget // N))
    for i0 in range(0, N, rows):
        i1 = min(i0 + rows, N)
        r = torch.arange(i1 - i0, device=DEV)
        diff = pos[i0:i1, None, :] - pos[None, :, :]
        d = torch.sqrt((diff * diff).sum(-1) + soft * soft)
        del diff
        d[r, r + i0] = 1.0
        c = q[None, :] * _pair_factor(car[i0:i1], mol[i0:i1], car, mol, fa, fa_all) \
            * torch.exp(-k_t[i0:i1, None] * d) / d**3
        c[r, r + i0] = 0.0
        same = mol[i0:i1, None] == mol[None, :]
        ri, vi = pos[i0:i1], vel[i0:i1]
        for cc, acc in ((c * same, C_in), (c * ~same, C_out)):
            Y = cc @ X                                               # sum_j c_ij [v_j, r_j, v_j x r_j, 1]
            sv, sr, sl, s1 = Y[:, 0:3], Y[:, 3:6], Y[:, 6:9], Y[:, 9:10]
            # sum_j c_ij (v_j - v_i) x (r_i - r_j)
            acc[i0:i1] = (torch.linalg.cross(sv, ri, dim=-1) - sl - s1 * torch.linalg.cross(vi, ri, dim=-1)
                          + torch.linalg.cross(vi, sr, dim=-1))
        del d, c, same
    return (C_in * g.PREF).cpu().numpy(), (C_out * g.PREF).cpu().numpy()



def potentials(b, screening, soft, fa, fa_all, budget=2_000_000):
    """Production particle p_i, with intramolecular Fermi-Amaldi weights."""
    pos,vel,q,k=(g.T(b["pos"]),g.T(b["vel"]),g.T(b["q"]),g.T(screening))
    car,mol=(torch.as_tensor(b[x],device=DEV) for x in ("car","mol"))
    n=len(pos);rows=max(1,int(budget//max(n,1)));out=torch.zeros_like(pos)
    for start in range(0,n,rows):
        stop=min(start+rows,n)
        d=torch.sqrt(((pos[start:stop,None]-pos[None])**2).sum(-1)+soft**2)
        own=(torch.arange(stop-start,device=DEV),torch.arange(start,stop,device=DEV))
        d[own]=1.0
        c=g.assembly_torch.expn2(k[start:stop,None]*d)/d*q[None]
        c=c*_pair_factor(car[start:stop],mol[start:stop],car,mol,fa,fa_all)
        c[own]=0.0
        out[start:stop]=c@vel-vel[start:stop]*c.sum(1)[:,None]
    return (out*(g.cm.MU0/(4*np.pi)*g.cm.QE)).cpu().numpy()

def run(n, args, drive=None, keep=False):
    t0 = time.time()
    b = build_box(n, args.geom, args.ncar, args.delta * 1e-10, args.orient, args.seed, drive)
    fa_all = args.fa == "all"
    k, p0, its = solve_k(b, mb.KAPPA, mb.SOFT, mb.FERMI_AMALDI, fa_all)
    t1 = time.time()
    C_in, C_out = sources(b, k, mb.SOFT, mb.FERMI_AMALDI, fa_all)
    C = C_in + C_out
    t2 = time.time()
    M, P, nc, L = b["M"], b["P"], b["nc"], b["L"]
    w = b["sw"][:, None]
    S_in, S_out = (C_in * w).sum(0), (C_out * w).sum(0)
    S = S_in + S_out
    Sm = (C * w).reshape(M, P, 3).sum(1)
    Sm_in = (C_in * w).reshape(M, P, 3).sum(1)
    car = b["car"]
    S_car = (C * w)[car].sum(0)
    S_stat = (C * w)[~car].sum(0)
    # field: centre, axis profiles, far tail
    fr = np.array([0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.75, 1.0, 2.0, 5.0, 10.0, 30.0])
    obs = np.concatenate([OFF + np.outer(fr * L, [0, 0, 1]), OFF + np.outer(fr * L, [1, 0, 0])])
    P = potentials(b, k, mb.SOFT, mb.FERMI_AMALDI, fa_all)
    B = g.cmh_field(obs, b["pos"], P, b["sw"], mb.KAPPA)
    nf = len(fr)
    Bz_z, Bz_x = B[:nf, 2], B[nf:, 2]
    tail_z = np.array([mb.KAPPA * S[2] / r if r > 0 else np.nan for r in fr * L])     # kappa S_z / r on axis
    # per-depth layers (molecule depth below the surface, in lattice spacings)
    layers = []
    for dpt in range(int(b["depth"].max()) + 1):
        sel = b["depth"] == dpt
        layers.append(dict(depth=dpt, n_mol=int(sel.sum()), Sm_z_mean=float(Sm[sel, 2].mean()),
                           Sm_z_std=float(Sm[sel, 2].std()), Sm_intra_z_mean=float(Sm_in[sel, 2].mean())))
    kc = k[car]
    wc = b["sw"][car]
    interior = np.repeat(b["depth"] >= 2, P)
    ki = k[car & interior]
    out = dict(model_name="CMH2", assembly=g.cm.assembly.ASSEMBLY,
               sampled_C_is_diagnostic=True, **g.cm.assembly.moments(b["pos"],P,b["sw"],mb.KAPPA), n=n, M=M, P=P, L_m=L, geom=args.geom, orient=args.orient, seed=args.seed, fa=args.fa,
               ncar=args.ncar, delta_m=args.delta * 1e-10, drive=drive,
               S_z=float(S[2]), S_xy=[float(S[0]), float(S[1])], S_per_mol_z=float(S[2]) / M,
               S_intra_z=float(S_in[2]), S_inter_z=float(S_out[2]),
               S_carriers_z=float(S_car[2]), S_statics_z=float(S_stat[2]),
               s_T_per_m3=float(S[2]) / (M * cs.SPACING**3),
               B_self_centre_T=float(Bz_z[0]), Gamma=float(-Bz_z[0] / mb.B0),
               shape_factor=float(Bz_z[0] / (mb.KAPPA * (S[2] / L**3) * L**2)),
               profile_frac=fr.tolist(), Bz_on_z_T=Bz_z.tolist(), Bz_on_x_T=Bz_x.tolist(),
               historical_sampled_C_tail_T=[None if not np.isfinite(t) else float(t) for t in tail_z],
               layers=layers,
               frac_carrier_weight_k0=float(wc[kc == 0].sum() / wc.sum()),
               ell_interior_median_m=float(np.median(1 / ki[ki > 0])) if (ki > 0).any() else None,
               newton_iters_max=int(its.max()), newton_iters_mean=float(its.mean()),
               seconds_rule=t1 - t0, seconds_sources=t2 - t1)
    if keep:
        out["_arrays"] = dict(Sm=Sm, Sm_in=Sm_in, centres=b["centres"], depth=b["depth"], drive=b["drive"],
                              normals=b["normals"], k=k)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sizes", default="4,8")
    ap.add_argument("--geom", default="twolobe", choices=["twolobe", "ring"])
    ap.add_argument("--orient", default="aligned", choices=["aligned", "random"])
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--ncar", type=int, default=30, help="carriers per ring (per lobe for twolobe)")
    ap.add_argument("--delta", type=float, default=tl.DELTA * 1e10, help="lobe offset, angstrom")
    ap.add_argument("--fa", default="intra", choices=["intra", "all"])
    ap.add_argument("--drive", default=None, help="grad:g  -> current x (1 + g x/(L/2))")
    ap.add_argument("--npz", action="store_true", help="also save per-molecule arrays")
    ap.add_argument("--tag", default=None)
    args = ap.parse_args()
    tag = args.tag or f"correlation_{args.geom}_{args.orient}_nc{args.ncar}_fa{args.fa}"
    print("device", DEV, torch.cuda.get_device_name(DEV) if DEV.type == "cuda" else "", "tag", tag, flush=True)
    out = dict(tag=tag, args=vars(args), kappa_m=mb.KAPPA, soft_m=mb.SOFT, B0_T=mb.B0, spacing_m=cs.SPACING,
               n_liquid_per_m3=cs.N_LIQ, runs=[])
    OUT.mkdir(exist_ok=True)
    save = lambda: (OUT / f"box_{tag}.json").write_text(json.dumps(out, indent=1) + "\n")  # noqa: E731
    arrays = {}
    for n in [int(s) for s in args.sizes.split(",")]:
        r = run(n, args, drive=args.drive, keep=args.npz)
        if "_arrays" in r:
            for key, val in r.pop("_arrays").items():
                arrays[f"n{n}_{key}"] = val
            np.savez_compressed(OUT / f"box_{tag}.npz", **arrays)
        out["runs"].append(r)
        lay = r["layers"]
        print("%2d^3 M=%5d L=%6.3f nm  S/M=%+.5e  intra=%+.4e inter=%+.4e  surf S_m=%+.4e  deep S_m=%+.4e  "
              "Gamma=%.4e  shape=%.4f  k0=%.3f  newton<=%d  %.0f+%.0fs"
              % (n, r["M"], r["L_m"] * 1e9, r["S_per_mol_z"], r["S_intra_z"] / r["M"], r["S_inter_z"] / r["M"],
                 lay[0]["Sm_z_mean"], lay[-1]["Sm_z_mean"], r["Gamma"], r["shape_factor"],
                 r["frac_carrier_weight_k0"], r["newton_iters_max"], r["seconds_rule"], r["seconds_sources"]),
              flush=True)
        save()
    print("done", flush=True)


if __name__ == "__main__":
    main()
