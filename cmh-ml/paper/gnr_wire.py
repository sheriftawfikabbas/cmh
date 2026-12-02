"""Infinite 7-AGNR carrying a transport current: field of BS, CMH-ML, L1, L2, L2' (the ribbon as a 'wire').

Geometry: armchair ribbon along y (current direction), width along x, in the plane z = 0; period L = 3 a_cc.
Unit cell: 14 C, 4 H (C-H 1.09 A), 19 C-C bonds, valence partner set of gnr_cmh / model2_benzene:
  C^{4+}, H^+ (w = 1), -2e pairs at the C-C and C-H bond midpoints (w = 2), and the 14 pi electrons per cell
  as N_PER_BOND carriers per C-C bond with velocities fixed by the bond currents.
Current pattern: Hueckel (t = 2.5 eV) Bloch state of the lowest conduction band at E_F = E_F_EV with positive group
  velocity (single channel, n-doped ribbon in a small bias); bond currents I_b = Im(H_ij psi_j psi_i*) scaled so the
  total current along +y is I_TOT. The field is linear in the current; I_TOT = 1 uA.
k rule and correlation potentials: as model2_benzene.run_cmh2 (vacuum, softening 0.2 A), with partners summed over
  2 N_IMG + 1 cells; Fermi--Amaldi factor 1 (infinite system). Thresholds 3/kappa (CMH-ML), 3/kappa_2 (others).
Field: averaged along the ribbon over one period, which is exact for the infinite periodic array:
  B(x, z) = sum_i (w_i / L) G(rho_i) p_i x (dx, 0, dz),  G(rho) = 2 int_0^inf c(rho cosh u) du,
  with c(s) the field coefficient of each kernel. Biot--Savart: the same average of the exact bond segments.
Observation: lines at z = 1 A and 3 A above the ribbon, from its centre to ten half-widths along x.
Output: results/cmh_ml_v1/gnr_wire.json, gnr_wire.npz
"""
import _setup  # noqa: F401  (puts model/ on the path)
import json
import math
import time

import numpy as np

from cmh_field_kernel import HOME, cm, mb, coeff_fn
import l2_vs_bs_consequences as lc

A_CC = 1.42e-10
L_CELL = 3 * A_CC
N_ROWS = 7
N_PER_BOND = 12
E_F_EV = 0.80
I_TOT = 1e-6
N_IMG = 600
SOFT = mb.SOFT
HEIGHTS = (1e-10, 3e-10)


def cell():
    """Unit cell with the axis along y: sites (14, 3), bonds (i, j, m) with j in cell m (m = 0, 1)."""
    a = A_CC
    pts = [((1.5 * a if k % 2 else 0.0) + off, k * math.sqrt(3) * a / 2) for k in range(N_ROWS) for off in (0.0, a)]
    xy = np.array(pts)
    xy[:, 1] -= xy[:, 1].mean()
    c = np.column_stack([-xy[:, 1], xy[:, 0], np.zeros(len(xy))])      # rotate: old x (axis) -> y
    bonds = []
    for i in range(len(c)):
        for j in range(len(c)):
            for m in (0, 1):
                if m == 0 and j <= i:
                    continue
                d = c[j] + np.array([0, m * L_CELL, 0]) - c[i]
                if abs(np.linalg.norm(d) - a) < 1e-13:
                    bonds.append((i, j, m))
    return c, np.array(bonds)


def bloch_currents(c, bonds):
    n = len(c)
    t = mb.T_HOP / cm.QE

    def H(k):
        h = np.zeros((n, n), complex)
        for i, j, m in bonds:
            h[i, j] += -t * np.exp(1j * k * m * L_CELL)
            h[j, i] = np.conj(h[i, j])
        return h
    ks = np.linspace(0, math.pi / L_CELL, 4001)
    band = np.array([np.linalg.eigvalsh(H(k))[n // 2] for k in ks])
    gap = 2 * band.min()
    i = np.where((band[:-1] - E_F_EV) * (band[1:] - E_F_EV) <= 0)[0]
    k0 = ks[i[0]] + (E_F_EV - band[i[0]]) * (ks[1] - ks[0]) / (band[i[0] + 1] - band[i[0]])
    e, v = np.linalg.eigh(H(k0))
    psi = v[:, n // 2]
    J = np.array([np.imag(-t * psi[j] * np.exp(1j * k0 * m * L_CELL) * np.conj(psi[i])) for i, j, m in bonds])
    dvec = np.array([c[j] + [0, m * L_CELL, 0] - c[i] for i, j, m in bonds])
    total = np.sum(J * dvec[:, 1]) / L_CELL
    cur = J * I_TOT / total
    kir = np.zeros(n)
    np.add.at(kir, bonds[:, 0], -cur); np.add.at(kir, bonds[:, 1], cur)
    assert np.max(np.abs(kir)) < 1e-9 * I_TOT, kir
    return cur, dvec, float(gap), float(k0), int(np.sum(np.abs(band - E_F_EV) < 0))


def hydrogens(c, bonds):
    nb = [[] for _ in c]
    for i, j, m in bonds:
        nb[i].append(c[j] + [0, m * L_CELL, 0]); nb[j].append(c[i] - [0, m * L_CELL, 0])
    hs, owner = [], []
    for i, n in enumerate(nb):
        if len(n) == 2:
            out = 2 * c[i] - n[0] - n[1]
            hs.append(c[i] + mb.D_CH * out / np.linalg.norm(out)); owner.append(i)
    return np.array(hs), np.array(owner)


def build(c, bonds, dvec, cur, hs, owner):
    n_pi = len(c)
    w = n_pi / (len(bonds) * N_PER_BOND)
    f = (np.arange(N_PER_BOND) + 0.5) / N_PER_BOND
    car, vel = [], []
    for (i, j, m), d, I in zip(bonds, dvec, cur):
        e = d / np.linalg.norm(d)
        car.append(c[i] + f[:, None] * d)
        vel.append(np.repeat((-I * np.linalg.norm(d) / (N_PER_BOND * w * cm.QE) * e)[None], N_PER_BOND, 0))
    car, vel = np.concatenate(car), np.concatenate(vel)
    mids = c[bonds[:, 0]] + dvec / 2
    spos = np.concatenate([c, hs, mids, (c[owner] + hs) / 2])
    sq = np.concatenate([np.full(len(c), 4.0), np.ones(len(hs)), np.full(len(mids) + len(hs), -2.0)])
    sw = np.concatenate([np.ones(len(c) + len(hs)), np.full(len(mids) + len(hs), 2.0)])
    assert abs(sq.sum() - n_pi) < 1e-9
    return dict(car=car, car_v=vel, car_w=np.full(len(car), w), car_q=-np.full(len(car), w),
                spos=spos, sq=sq, sw=sw)


def tile(a, n_img):
    shifts = np.arange(-n_img, n_img + 1) * L_CELL
    return np.concatenate([a + np.array([0, s, 0]) for s in shifts])


def run_periodic(m, kappa, n_img=N_IMG, chunk=8):
    """run_cmh2 with partners over 2 n_img + 1 cells and receivers in the central cell; Fermi--Amaldi 1."""
    nc, ns = len(m["car"]), len(m["spos"])
    T = lambda a: tile(a, n_img)                                       # noqa: E731
    R = lambda a: np.tile(a, 2 * n_img + 1) if a.ndim == 1 else np.tile(a, (2 * n_img + 1, 1))  # noqa: E731
    car_self, st_self = n_img * nc + np.arange(nc), n_img * ns + np.arange(ns)
    carT, spT = T(m["car"]), T(m["spos"])
    k_e, _ = cm.solve_k(m["car"], [(spT, R(np.abs(m["sq"])), None), (carT, R(m["car_w"]), car_self)],
                        kappa, SOFT, None, chunk=chunk)
    k_s, _ = cm.solve_k(m["spos"], [(spT, R(np.abs(m["sq"])), st_self), (carT, R(m["car_w"]), None)],
                        kappa, SOFT, None, chunk=chunk)
    g_static = (spT, np.zeros((len(spT), 3)), R(m["sq"]), np.ones(len(spT)), None)
    g_ee = (carT, R(m["car_v"]), R(m["car_q"]), np.ones(len(carT)), car_self)
    P_e = cm.potentials(m["car"], m["car_v"], k_e, [g_static, g_ee], SOFT, chunk=chunk)
    P_s = cm.potentials(m["spos"], np.zeros((ns, 3)), k_s,
                        [(carT, R(m["car_v"]), R(m["car_q"]), np.ones(len(carT)), None)], SOFT, chunk=chunk)
    return dict(k_e=k_e, k_s=k_s, pos=np.concatenate([m["car"], m["spos"]]),
                pot=np.concatenate([P_e, P_s]), w=np.concatenate([m["car_w"], m["sw"]]))


def G_table(c_fn, rho):
    """G(rho) = 2 int_0^inf c(rho cosh u) du, out to s = 1 mm (tail beyond < 1e-6 of G)."""
    out = np.empty_like(rho)
    for n, r in enumerate(rho):
        u = np.linspace(0, math.acosh(1e-3 / r), 40001)
        f = c_fn(r * np.cosh(u))
        out[n] = 2 * np.trapezoid(f, u)
    return out


def field_avg(obs, pos, pot, w, rho_g, G):
    """Period-averaged CMH field on obs (n, 3) (y ignored)."""
    d = obs[:, None, [0, 2]] - pos[None, :, [0, 2]]
    rho = np.linalg.norm(d, axis=2)
    g = np.interp(np.log(rho), np.log(rho_g), G * rho_g**2) / rho**2
    dx, dz = d[..., 0], d[..., 1]
    px, py, pz = (pot * w[:, None]).T
    f = g / L_CELL
    return np.stack([(f * py * dz).sum(1), (f * (pz * dx - px * dz)).sum(1), (-f * py * dx).sum(1)], 1)


def bs_avg(obs, c, bonds, dvec, cur, nq=64):
    """Period-averaged Biot--Savart field of the bond segments = 2D field of their y-currents."""
    tq, wq = np.polynomial.legendre.leggauss(nq)
    tq, wq = (tq + 1) / 2, wq / 2
    B = np.zeros_like(obs)
    for (i, j, m), d, I in zip(bonds, dvec, cur):
        p = c[i][None] + tq[:, None] * d[None]
        dx = obs[:, None, 0] - p[None, :, 0]
        dz = obs[:, None, 2] - p[None, :, 2]
        r2 = dx * dx + dz * dz
        ey = d[1] / np.linalg.norm(d)
        ex = d[0] / np.linalg.norm(d)
        fac = cm.MU0 * I * np.linalg.norm(d) / (2 * math.pi * L_CELL)
        B[:, 0] += fac * ey * np.sum(wq * dz / r2, 1)
        B[:, 1] += -fac * ex * np.sum(wq * dz / r2, 1)
        B[:, 2] += -fac * ey * np.sum(wq * dx / r2, 1)
    return B


def main():
    c, bonds = cell()
    cur, dvec, gap, k0, _ = bloch_currents(c, bonds)
    hs, owner = hydrogens(c, bonds)
    m = build(c, bonds, dvec, cur, hs, owner)
    half = float(np.max(np.abs(c[:, 0])))
    print(f"7-AGNR cell: C{len(c)}H{len(hs)}, {len(bonds)} bonds, gap {gap:.3f} eV, k_F L/pi {k0*L_CELL/math.pi:.3f}, "
          f"half-width {half*1e10:.3f} A, max |I_b| {np.max(np.abs(cur))*1e9:.1f} nA", flush=True)
    t = np.linspace(0, 10, 401)
    lines = {f"z{h*1e10:g}A": np.stack([t * half, 0 * t, np.full_like(t, h)], 1) for h in HEIGHTS}
    zf = np.geomspace(1e-10, 1e-6, 81)
    lines["axis"] = np.stack([0 * zf, 0 * zf, zf], 1)
    far = np.array([[0, 0, 1e-7]])
    B = {"BS": {k: bs_avg(v, c, bonds, dvec, cur) for k, v in lines.items()}}
    B["BS"]["far"] = bs_avg(far, c, bonds, dvec, cur)
    # carrier discretisation check: BS of the carriers as line currents vs exact segments
    qv = (m["car_q"] * cm.QE)[:, None] * m["car_v"]
    dd = lines["z3A"][:, None, [0, 2]] - m["car"][None, :, [0, 2]]
    r2 = (dd**2).sum(2)
    bz_car = -cm.MU0 / (2 * math.pi * L_CELL) * np.sum(qv[None, :, 1] * dd[..., 0] / r2, 1)
    print("carrier vs segment BS_z (3 A) max rel diff",
          float(np.max(np.abs(bz_car - B["BS"]["z3A"][:, 2])) / np.max(np.abs(B["BS"]["z3A"][:, 2]))), flush=True)
    rho_g = np.geomspace(5e-12, 2e-7, 500)
    out = dict(model=dict(rows=N_ROWS, cell_C=len(c), cell_H=len(hs), bonds=len(bonds), gap_eV=gap,
                          E_F_eV=E_F_EV, I_total_A=I_TOT, half_width_A=half * 1e10, period_A=L_CELL * 1e10,
                          images=N_IMG, bond_current_nA=(cur * 1e9).round(3).tolist(),
                          bond_dy_A=(dvec[:, 1] * 1e10).round(3).tolist()),
               kernels={})
    for name, (b_fn, kk, _) in lc.kernels().items():
        t0 = time.time()
        res = run_periodic(m, kk)
        c_fn = coeff_fn(b_fn)
        G = G_table(c_fn, rho_g)
        B[name] = {k: field_avg(v, res["pos"], res["pot"], res["w"], rho_g, G) for k, v in lines.items()}
        B[name]["far"] = field_avg(far, res["pos"], res["pot"], res["w"], rho_g, G)
        out["kernels"][name] = dict(kappa_k_pm=kk * 1e12, k_carriers_median_per_m=float(np.median(res["k_e"])),
                                    k_carriers_range=[float(res["k_e"].min()), float(res["k_e"].max())],
                                    k_static_range=[float(res["k_s"].min()), float(res["k_s"].max())],
                                    G_rho2_over_2_at_1nm_pm=float(np.interp(np.log(1e-9), np.log(rho_g), G * rho_g**2) / 2 * 1e12),
                                    seconds=round(time.time() - t0))
        print(name, out["kernels"][name], "far ratio", float(B[name]["far"][0, 0] / B["BS"]["far"][0, 0]), flush=True)
    for name, d in B.items():
        r = out["kernels"].setdefault(name, {})
        r["far_ratio_100nm"] = float(d["far"][0, 0] / B["BS"]["far"][0, 0])
        r["axis_Bx_ratio"] = (d["axis"][:, 0] / B["BS"]["axis"][:, 0]).tolist()
        for k in (k for k in lines if k != "axis"):
            bx, bz = d[k][:, 0] * 1e6, d[k][:, 2] * 1e6
            r[k] = dict(Bx_centre_uT=float(bx[0]), Bz_centre_uT=float(bz[0]),
                        Bx_max_abs_uT=float(bx[np.argmax(np.abs(bx))]), Bx_max_at=float(t[np.argmax(np.abs(bx))]),
                        Bz_max_abs_uT=float(bz[np.argmax(np.abs(bz))]), Bz_max_at=float(t[np.argmax(np.abs(bz))]),
                        Bx_at={f"{x:g}": float(np.interp(x, t, bx)) for x in (0.5, 1, 2, 5, 10)},
                        Bz_at={f"{x:g}": float(np.interp(x, t, bz)) for x in (0.5, 1, 2, 5, 10)})
    from paths import RESULTS as res_dir
    (res_dir / "gnr_wire.json").write_text(json.dumps(out, indent=2) + "\n")
    np.savez_compressed(res_dir / "gnr_wire.npz", t=t, zf=zf, half=half, c=c, bonds=bonds, cur=cur,
                        **{f"{n}_{k}": v for n, d in B.items() for k, v in d.items()})
    print("wrote", res_dir / "gnr_wire.json")


if __name__ == "__main__":
    main()
