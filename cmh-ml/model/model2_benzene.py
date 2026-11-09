"""Model 2 of Tawfik & Russo, PCCP 2026 (Hueckel benzene ring current) redone with CMH2.

Ring current: six-site Hueckel ring, t = 2.5 eV, R = 1.40 A, Peierls flux of B0 = 10 T (as in the PCCP model).
The six pi electrons are N_car = 180 carriers on the ring (weight 6/N_car each, true electron velocity), BS uses the
continuous loop. CMH2 variants:
  pi       : partners = pi electrons + six pi cores (+1 at the C sites)         -- the PCCP charge set
  valence  : partners = pi electrons + C(4+) cores, H(+), sigma pairs (-2 at C-C and C-H bond midpoints)
  + env    : valence molecule in a uniform medium of benzene (liquid 4.05e29, 1 atm gas 1.48e27 unsigned partners per
             m^3; 42 source particles per 60 partners), cavity radius 3.3 A (volume per molecule in the liquid).
Electron-electron pairs among the pi carriers carry the Fermi-Amaldi factor (N_pi - 1)/N_pi = 5/6.
The PCCP 2026 fixed-range CMH field is recomputed with the published script's parameters for comparison.
Production assembly: microscopic p_i in T m, point curl field; C_i and S are diagnostics only.
Usage: python model2_benzene.py [--quick] -> results/model2_correlation*.{npz,json}
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np

import cmh2_molecular as cm

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "data" / "results"
QUICK = "--quick" in sys.argv

H_PLANCK = 6.62607015e-34
PHI0 = H_PLANCK / cm.QE
T_HOP = 2.5 * cm.QE
R_RING = 1.40e-10
D_CH = 1.09e-10
B0 = 10.0
N_PI = 6
NCAR = 180
SOFT = 0.2e-10
KAPPA = cm.KAPPA_CU
FERMI_AMALDI = (N_PI - 1) / N_PI
LIQUID = dict(N=4.05e29, r_cav=3.3e-10, N_src=4.05e29 * 42 / 60)
GAS = dict(N=1.48e27, r_cav=3.3e-10, N_src=1.48e27 * 42 / 60)
ENV_GRID = (24, 16, 24) if QUICK else (40, 24, 36)
NG = 81 if QUICK else 161
LMAP = 8.0e-10
Z_OBS = 2.0e-10


def huckel_current(b0):
    def etot(phi):
        theta = 2 * math.pi / 6 * phi / PHI0
        eps = np.sort(-2 * T_HOP * np.cos(2 * math.pi * np.arange(6) / 6 + theta))
        return 2 * eps[:3].sum()
    phi = b0 * math.pi * R_RING**2
    dphi = 1e-6 * PHI0
    return -(etot(phi + dphi) - etot(phi - dphi)) / (2 * dphi)    # counter-clockwise conventional current


def build(partners: str, current: float, ncar: int = NCAR, source_weight: str = "particle"):
    """source_weight: 'particle' (each core or electron is one source) or 'charge' (|q|/e sources per core)."""
    th = (np.arange(ncar) + 0.5) * 2 * math.pi / ncar
    car = np.stack([R_RING * np.cos(th), R_RING * np.sin(th), np.zeros(ncar)], 1)
    tang = np.stack([-np.sin(th), np.cos(th), np.zeros(ncar)], 1)
    v = -2 * math.pi * R_RING * current / (N_PI * cm.QE)            # electron speed, ccw positive
    w = np.full(ncar, N_PI / ncar)
    ang = np.arange(6) * math.pi / 3
    ring = lambda r, a: np.stack([r * np.cos(a), r * np.sin(a), np.zeros_like(a)], 1)  # noqa: E731
    if partners == "pi":
        spos, sq, sw = ring(R_RING, ang), np.ones(6), np.ones(6)
    elif partners == "valence":
        spos = np.concatenate([ring(R_RING, ang), ring(R_RING + D_CH, ang),
                               ring(R_RING * math.cos(math.pi / 6), ang + math.pi / 6),
                               ring(R_RING + D_CH / 2, ang)])
        sq = np.concatenate([np.full(6, 4.0), np.ones(6), np.full(6, -2.0), np.full(6, -2.0)])
        sw = np.abs(sq) if source_weight == "charge" else np.concatenate([np.ones(12), np.full(12, 2.0)])
    else:
        raise ValueError(partners)
    return dict(car=car, car_v=v * tang, car_w=w, car_q=-w, spos=spos, sq=sq, sw=sw, v=v, theta=th)


def run_cmh2(m, env: cm.Environment | None, kappa=KAPPA, soft=SOFT, grid=ENV_GRID, split=False):
    ncar = len(m["car"])
    car_self = np.arange(ncar)
    st_self = np.arange(len(m["spos"]))
    k_e, p0_e = cm.solve_k(m["car"], [(m["spos"], np.abs(m["sq"]), None),
                                      (m["car"], m["car_w"] * FERMI_AMALDI, car_self)], kappa, soft, env)
    k_s, p0_s = cm.solve_k(m["spos"], [(m["spos"], np.abs(m["sq"]), st_self),
                                       (m["car"], m["car_w"], None)], kappa, soft, env)
    zeros_s = np.zeros((len(m["spos"]), 3))
    g_static = (m["spos"], zeros_s, m["sq"], np.ones(len(m["sq"])), None)
    g_ee = (m["car"], m["car_v"], m["car_q"], np.full(ncar, FERMI_AMALDI), car_self)
    C_es = cm.sources(m["car"], m["car_v"], k_e, [g_static], soft)
    C_ee = cm.sources(m["car"], m["car_v"], k_e, [g_ee], soft)
    C_s = cm.screened_bs(m["spos"], k_s, m["car"], m["car_v"], m["car_q"], soft)
    P_e = cm.potentials(m["car"], m["car_v"], k_e, [g_static, g_ee], soft)
    P_s = cm.potentials(m["spos"], zeros_s, k_s,
                        [(m["car"], m["car_v"], m["car_q"], np.ones(ncar), None)], soft)
    res = dict(k_e=k_e, k_s=k_s, p0_e=p0_e, p0_s=p0_s, C_e=C_es + C_ee, C_s=C_s, P_e=P_e, P_s=P_s,
               assembly=cm.assembly.ASSEMBLY, S_env=np.zeros(3),
               S_ee=(C_ee * m["car_w"][:, None]).sum(0), S_es=(C_es * m["car_w"][:, None]).sum(0),
               S_s=(C_s * m["sw"][:, None]).sum(0))
    pos = [m["car"], m["spos"]]
    Ps = [P_e, P_s]
    Cs = [res["C_e"], C_s]
    ws = [m["car_w"], m["sw"]]
    if env is not None:
        ell_b = 1.0 / env.bulk_k(kappa)
        pts, vol = cm.spherical_env_grid(env.r_cav, env.r_cav + 14 * ell_b, *grid)
        k_env, _ = cm.solve_k(pts, [(m["spos"], np.abs(m["sq"]), None), (m["car"], m["car_w"], None)],
                              kappa, soft, env)
        C_env = cm.screened_bs(pts, k_env, m["car"], m["car_v"], m["car_q"], soft)
        P_env = cm.potentials(pts, np.zeros_like(pts), k_env,
                              [(m["car"], m["car_v"], m["car_q"], np.ones(ncar), None)], soft)
        w_env = env.N_src * vol
        res.update(P_env=P_env, C_env=C_env, k_env_bulk=1 / ell_b, S_env=(C_env * w_env[:, None]).sum(0), n_env=len(pts),
                   k_env_near=float(np.median(k_env[np.linalg.norm(pts, axis=1) < env.r_cav + ell_b])))
        pos.append(pts)
        Cs.append(C_env)
        Ps.append(P_env)
        ws.append(w_env)
    res["src"] = (np.concatenate(pos), np.concatenate(Ps), np.concatenate(ws))
    res["S"] = (np.concatenate(Cs) * res["src"][2][:, None]).sum(0)  # diagnostic sampled-C moment
    res.update(cm.assembly.moments(*res["src"], kappa))
    return res


def field(res, obs, kappa=KAPPA):
    positions, potentials, weights = res["src"]
    return cm.cmh_field(obs, positions, potentials, weights, kappa)


def old_cmh(obs, current):
    """PCCP 2026 Model 2 field (qm_ring_current/main.py): fixed k, Yukawa ion field, e-ion pairs only."""
    kappa_old, k_pair, lam_e, r_soft, ncar = 0.0067e-10, 5.0e10, 2.0e-10, 2.0e-11, 180
    th = (np.arange(ncar) + 0.5) * 2 * math.pi / ncar
    rp = np.stack([R_RING * np.cos(th), R_RING * np.sin(th), np.zeros(ncar)], 1)
    tang = np.stack([-np.sin(th), np.cos(th), np.zeros(ncar)], 1)
    v = np.sign(current) * abs(current) * 2 * math.pi * R_RING / (ncar * cm.QE) * tang
    ang = np.arange(6) * math.pi / 3
    ions = np.stack([R_RING * np.cos(ang), R_RING * np.sin(ang), np.zeros(6)], 1)
    E = np.zeros_like(rp)
    for Rj in ions:
        d = rp - Rj
        r = np.linalg.norm(d, axis=1)
        rs = np.sqrt(r * r + r_soft**2)
        f = np.exp(-r / lam_e) * (1 + r / lam_e) * np.exp(-k_pair * r)
        E += cm.QE / (4 * math.pi * cm.EPS0) * (f / rs**3)[:, None] * d
    C = np.cross(v, E) / cm.C_LIGHT**2
    return cm.legacy_cmh_field(obs, rp, C, np.ones(ncar), kappa_old)


def plane(kind):
    x = np.linspace(-LMAP, LMAP, NG)
    X, Y = np.meshgrid(x, x, indexing="ij")
    if kind == "xy":
        P = np.stack([X, Y, np.full_like(X, Z_OBS)], -1)
    else:
        P = np.stack([X, np.zeros_like(X), Y], -1)
    return x, P.reshape(-1, 3)


def axis_points():
    z = np.concatenate([np.linspace(0.0, 3e-10, 31), np.geomspace(3.2e-10, 1e-8, 60)])
    return z, np.stack([np.zeros_like(z), np.zeros_like(z), z], 1)


def far_slope(z, bz):
    sel = (z >= 3e-9) & (z <= 1e-8)
    return float(np.polyfit(np.log(z[sel]), np.log(np.abs(bz[sel])), 1)[0])


def main():
    OUT.mkdir(exist_ok=True)
    t0 = time.time()
    I = huckel_current(B0)
    bs0 = cm.MU0 * I / (2 * R_RING)
    print(f"I = {I:.4e} A at B0 = {B0} T; B_BS(0) = {bs0:.4e} T", flush=True)
    z, ax_pts = axis_points()
    x, xy = plane("xy")
    _, xz = plane("xz")
    data = dict(I=I, bs0=bs0, z=z, x=x, kappa=KAPPA, soft=SOFT)
    data["bs_axis"] = cm.bs_loop(ax_pts, I, R_RING)
    data["bs_xy"] = cm.bs_loop(xy, I, R_RING)
    data["bs_xz"] = cm.bs_loop(xz, I, R_RING)
    data["old_axis"] = old_cmh(ax_pts, I)
    data["old_xy"] = old_cmh(xy, I)
    data["old_xz"] = old_cmh(xz, I)
    summary = dict(model_name="CMH2", assembly=cm.assembly.ASSEMBLY, current_A=I, B0_T=B0, B_BS_centre_T=bs0, kappa_m=KAPPA, softening_m=SOFT, n_car=NCAR,
                   env_grid=ENV_GRID, n_map=NG, variants={})
    summary["old_cmh"] = dict(Bz0_over_BS=float(data["old_axis"][0, 2] / data["bs_axis"][0, 2]),
                              Bz2A_over_BS=float(np.interp(Z_OBS, z, data["old_axis"][:, 2])
                                                 / np.interp(Z_OBS, z, data["bs_axis"][:, 2])),
                              far_slope=far_slope(z, data["old_axis"][:, 2]))
    variants = [("pi_vac", "pi", None, "particle"), ("val_vac", "valence", None, "particle"),
                ("val_gas", "valence", cm.Environment(**GAS), "particle"),
                ("val_liq", "valence", cm.Environment(**LIQUID), "particle"),
                ("val_vac_qw", "valence", None, "charge"),
                ("val_liq_qw", "valence", cm.Environment(**LIQUID), "charge")]
    for name, partners, env, sw in variants:
        t1 = time.time()
        m = build(partners, I, source_weight=sw)
        res = run_cmh2(m, env)
        b_ax = field(res, ax_pts)
        data[f"{name}_axis"] = b_ax
        data[f"{name}_k_e"] = res["k_e"]
        data[f"{name}_p0_e"] = res["p0_e"]
        data["theta"] = m["theta"]
        if name in ("pi_vac", "val_vac", "val_liq", "val_gas") and not (QUICK and name == "val_vac"):
            data[f"{name}_xy"] = field(res, xy)
            data[f"{name}_xz"] = field(res, xz)
        target = 3 / KAPPA
        ke = res["k_e"]
        info = dict(
            partners=partners, env=None if env is None else dict(N=env.N, N_src=env.N_src, r_cav=env.r_cav,
                                                                 ell_bulk_m=1 / env.bulk_k(KAPPA)),
            frac_carriers_k0=float(np.mean(ke == 0)),
            ell_carrier_median_m=float(np.median(1 / ke[ke > 0])) if np.any(ke > 0) else None,
            ell_carrier_range_m=[float(np.min(1 / ke[ke > 0])), float(np.max(1 / ke[ke > 0]))] if np.any(ke > 0) else None,
            deficit_carrier_median=float(np.median(res["p0_e"] / target)),
            deficit_carrier_range=[float(np.min(res["p0_e"] / target)), float(np.max(res["p0_e"] / target))],
            deficit_static=[float(v) for v in res["p0_s"] / target],
            sampled_C_sum_z_T=float(res["S"][2]), **cm.assembly.moments(*res["src"], KAPPA),
            S_total_z_T=float(res["S"][2]), S_ee_z_T=float(res["S_ee"][2]), S_es_z_T=float(res["S_es"][2]),
            S_static_z_T=float(res["S_s"][2]),
            S_env_z_T=float(res["S_env"][2]) if env is not None else 0.0,
            S_over_BS0=float(res["S"][2] / bs0),
            Bz0_over_BS=float(b_ax[0, 2] / data["bs_axis"][0, 2]),
            Bz2A_over_BS=float(np.interp(Z_OBS, z, b_ax[:, 2]) / np.interp(Z_OBS, z, data["bs_axis"][:, 2])),
            far_slope=far_slope(z, b_ax[:, 2]),
            Bz_10nm_over_BS=float(b_ax[-1, 2] / data["bs_axis"][-1, 2]),
            assembly=cm.assembly.ASSEMBLY,
            source_weight=sw,
            n_env=res.get("n_env", 0), seconds=time.time() - t1)
        if env is not None:
            info["k_env_near_median"] = res["k_env_near"]
        summary["variants"][name] = info
        print(name, json.dumps({k: info[k] for k in ("frac_carriers_k0", "deficit_carrier_median", "S_over_BS0",
                                                    "Bz0_over_BS", "Bz2A_over_BS", "far_slope", "seconds")}),
              flush=True)

    # environment-density sweep (valence molecule), axis only
    sweep = []
    Ns = np.geomspace(1e24, 1e31, 8 if QUICK else 15)
    for N in Ns:
        env = cm.Environment(N=N, r_cav=3.3e-10, N_src=N * 42 / 60)
        res = run_cmh2(build("valence", I), env, grid=(32, 16, 24))
        b_ax = field(res, ax_pts)
        sweep.append(dict(N=float(N), ell_bulk_m=1 / env.bulk_k(KAPPA),
                          ell_carrier_median_m=float(np.median(1 / res["k_e"])),
                          Bz0_over_BS=float(b_ax[0, 2] / data["bs_axis"][0, 2]),
                          Bz2A_over_BS=float(np.interp(Z_OBS, z, b_ax[:, 2]) / np.interp(Z_OBS, z, data["bs_axis"][:, 2])),
                          S_over_BS0=float(res["S"][2] / bs0), far_slope=far_slope(z, b_ax[:, 2])))
        print("sweep", json.dumps(sweep[-1]), flush=True)
    summary["env_sweep"] = sweep

    # convergence: carriers, softening, environment grid
    conv = []
    for ncar in (90, 180, 360):
        res = run_cmh2(build("pi", I, ncar), None)
        conv.append(dict(case=f"pi_vac ncar={ncar}", Bz0_over_BS=float(field(res, ax_pts[:1])[0, 2] / bs0)))
    for soft in (0.1e-10, 0.2e-10, 0.3e-10):
        res = run_cmh2(build("pi", I), None, soft=soft)
        conv.append(dict(case=f"pi_vac soft={soft*1e10:.1f}A", Bz0_over_BS=float(field(res, ax_pts[:1])[0, 2] / bs0)))
    for grid in ((32, 16, 24), (40, 24, 36), (56, 36, 54)):
        res = run_cmh2(build("valence", I), cm.Environment(**LIQUID), grid=grid)
        b = field(res, ax_pts[[0, 20, 60, 90]])
        conv.append(dict(case=f"val_liq grid={grid}", Bz_over_BS=[float(v) for v in b[:, 2] / data["bs_axis"][[0, 20, 60, 90], 2]],
                         z_m=[float(v) for v in z[[0, 20, 60, 90]]]))
    for kap in (6.23e-12, 6.51e-12):
        res = run_cmh2(build("valence", I), cm.Environment(**LIQUID), kappa=kap, grid=(32, 16, 24))
        conv.append(dict(case=f"val_liq kappa={kap:.3g}", Bz0_over_BS=float(field(res, ax_pts[:1], kap)[0, 2] / bs0)))
    for c in conv:
        print("conv", json.dumps(c), flush=True)
    summary["convergence"] = conv
    summary["wall_s"] = time.time() - t0
    np.savez_compressed(OUT / ("model2_quick.npz" if QUICK else "model2_correlation.npz"), **data)
    (OUT / ("model2_quick_summary.json" if QUICK else "model2_correlation_summary.json")).write_text(json.dumps(summary, indent=1))
    print(f"done in {summary['wall_s']:.0f} s")


if __name__ == "__main__":
    main()
