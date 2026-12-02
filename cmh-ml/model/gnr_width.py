"""Infinite armchair graphene nanoribbons of increasing width carrying 1 uA: field of BS, CMH-ML, L1, L2, L2'.

Self-contained GPU version of de-occamisation/gnr_wire.py (needs numpy, torch; scipy only for --selftest).

Geometry: armchair ribbon of N carbon rows along y (current direction), width along x, in the plane z = 0;
  period L = 3 a_cc; hydrogen on every edge carbon (C-H 1.09 A).
Partners (valence model of the benzene calculations): C^{4+} cores and H^+ (w = 1), -2e pairs at the C-C and
  C-H bond midpoints (w = 2), and the pi electrons (one per carbon) as N_PER_BOND carriers per C-C bond.
Current: Hueckel (t = 2.5 eV) conduction states at E_F above mid-gap. Every channel crossing E_F carries the same
  current (small-bias Landauer picture); the bond currents of each crossing are normalised to unit current
  along +y (which turns every left mover into its right-moving partner), summed and scaled to I_TOT.
k rule: sum_j |q_j| exp(-k_i d_ij) / d_ij = 3 / kappa_k, d_ij = sqrt(r_ij^2 + a^2), partners from 2 N_IMG + 1
  periods, receivers in the central period, k_i = 0 if the unscreened sum is below the threshold;
  bisection in ln k over [1e2, 1e14] m^-1, 48 steps (as cmh2_molecular.solve_k). Fermi--Amaldi factor 1.
Correlation potentials: p_i = mu0/4pi sum_j q_j (v_j - v_i) E_2(k_i d_ij) / d_ij (as cmh.correlation).
Field: period average (exact for the infinite ribbon):
  B(x, z) = sum_i (w_i / L) G(rho_i) p_i x (x - x_i, 0, z - z_i),  G(rho) = 2 int_0^inf c(rho cosh u) du,
  c(s) = -2 b'(s) - s b''(s) / 2 from each kernel b(s). Biot--Savart: the same average of the bond segments.

Usage:  python gnr_width.py --selftest          (CPU is fine; checks E_2 and reproduces the 7-row reference)
        python gnr_width.py                     (all widths, all kernels; GPU)
        python gnr_width.py --rows 7 19 43      (subset)
Results are written to results/ (one JSON + NPZ per width, plus summary.json); finished (width, kernel) steps are
checkpointed in results/ckpt/ and skipped on restart.
"""
import argparse
import json
import math
import time
from pathlib import Path

import numpy as np
import torch

from kernel_net import KernelNet

HERE = Path(__file__).resolve().parent
import sys  # noqa: E401
sys.path.insert(0, str(HERE))
from paths import KERNELS as KDIR, GNR_WIDTH  # noqa: E402
F64 = torch.float64
TRAPZ = getattr(np, "trapezoid", None) or np.trapz

QE = 1.602176634e-19
MU0 = 4e-7 * math.pi
A_CC = 1.42e-10
L_CELL = 3 * A_CC
D_CH = 1.09e-10
T_HOP_EV = 2.5
SOFT = 0.2e-10
N_PER_BOND = 12
E_F_EV = 0.80
I_TOT = 1e-6
K_LO, K_HI, ITERS = 1e2, 1e14, 48
KAPPA_WIRE = 1.436e-12
ROWS_DEFAULT = (7, 19, 43, 82, 124, 163)        # 3p+1 family (semiconducting, as the 7-AGNR); 0.74 ... 19.9 nm
HEIGHTS = (1e-10, 3e-10, 1e-9)
FAR = (1e-7, 1e-6)
RUNS = {"L1": "targets_joint_L1", "L2": "targets_joint", "L2'": "targets_macro"}
KERNELS = ("CMH-ML", "L1", "L2", "L2'")


# ----------------------------------------------------------------------------- kernels
def load_kernels(device):
    out = {"CMH-ML": (lambda s: KAPPA_WIRE / (s + KAPPA_WIRE), KAPPA_WIRE)}
    for key, run in RUNS.items():
        d = json.loads((KDIR / f"kernel_net_{run}.json").read_text())["best"]["diag"]
        kn = KernelNet(anchor=(np.log(d["k1_pm"]), np.log(d["k2_pm"]), d["lam"]), width=48, depth=2)
        sd = torch.load(KDIR / f"kernel_net_{run}.pt", map_location="cpu")
        kn.load_state_dict({k: v.to(dtype=F64) for k, v in sd.items()})
        kn = kn.to(device)
        out[key] = ((lambda s, kn=kn: kn.b(s)), d["k2_pm"] * 1e-12)
    return out


def coeff_fn(b_fn, device):
    def c(s):
        st = torch.tensor(s, dtype=F64, device=device, requires_grad=True)
        b = b_fn(st)
        d1 = torch.autograd.grad(b.sum(), st, create_graph=True)[0]
        d2 = torch.autograd.grad(d1.sum(), st)[0]
        return (-2 * d1 - st * d2 / 2).detach().cpu().numpy()
    return c


def G_table(c_fn, rho):
    out = np.empty_like(rho)
    for n, r in enumerate(rho):
        u = np.linspace(0, math.acosh(max(1e-3, 1e3 * r) / r), 40001)    # tail beyond: relative 2(r/s_max)^2
        out[n] = 2 * TRAPZ(c_fn(r * np.cosh(u)), u)
    return out


# ----------------------------------------------------------------------------- E_2 in torch
EULER = 0.5772156649015329


def expn2(x):
    """E_2(x) for x >= 0 (series for x <= 1, backward continued fraction for x > 1)."""
    small = x <= 1.0
    xs = torch.where(small, x, torch.ones_like(x)).clamp_min(1e-300)
    term = torch.ones_like(xs)
    ser = torch.zeros_like(xs)
    for n in range(1, 25):
        term = term * (-xs) / n
        ser = ser + term / n
    e1 = -EULER - torch.log(xs) - ser
    e2s = torch.exp(-xs) - xs * e1
    e2s = torch.where(x == 0, torch.ones_like(x), e2s)
    xl = torch.where(small, 2 * torch.ones_like(x), x)
    nterm = 64
    t = xl + 2 + 2 * nterm
    for i in range(nterm, 0, -1):
        t = (xl + 2 * i) - i * (i + 1) / t
    e2l = torch.exp(-xl) / t
    return torch.where(small, e2s, e2l)


# ----------------------------------------------------------------------------- ribbon
def cell(n_rows):
    a = A_CC
    pts = [((1.5 * a if k % 2 else 0.0) + off, k * math.sqrt(3) * a / 2) for k in range(n_rows) for off in (0.0, a)]
    xy = np.array(pts)
    xy[:, 1] -= xy[:, 1].mean()
    c = np.column_stack([-xy[:, 1], xy[:, 0], np.zeros(len(xy))])       # axis along y
    bonds = []
    for m in (0, 1):
        d = c[None, :, :] + np.array([0, m * L_CELL, 0]) - c[:, None, :]
        ok = np.abs(np.linalg.norm(d, axis=2) - a) < 1e-13
        for i, j in zip(*np.nonzero(ok)):
            if m == 0 and j <= i:
                continue
            bonds.append((i, j, m))
    return c, np.array(bonds)


def bloch_currents(c, bonds, e_f=E_F_EV, nk=2001):
    n = len(c)
    ph = bonds[:, 2] * L_CELL

    def H(k):
        k = np.atleast_1d(k)
        h = np.zeros((len(k), n, n), complex)
        np.add.at(h, (slice(None), bonds[:, 0], bonds[:, 1]), -T_HOP_EV * np.exp(1j * k[:, None] * ph[None]))
        return h + np.conj(np.swapaxes(h, 1, 2))
    ks = np.linspace(0, math.pi / L_CELL, nk)
    E = np.concatenate([np.linalg.eigvalsh(H(ks[i:i + 100])) for i in range(0, nk, 100)])
    cb = E[:, n // 2:]
    gap = 2 * float(cb[:, 0].min())
    dvec = np.array([c[j] + [0, m * L_CELL, 0] - c[i] for i, j, m in bonds])
    J_tot = np.zeros(len(bonds))
    chans = []
    for b in range(cb.shape[1]):
        f = cb[:, b] - e_f
        for i in np.where(f[:-1] * f[1:] < 0)[0]:
            lo, hi = ks[i], ks[i + 1]
            flo = f[i]
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                fm = np.linalg.eigvalsh(H(mid))[0, n // 2 + b] - e_f
                if fm * flo > 0:
                    lo, flo = mid, fm
                else:
                    hi = mid
            k0 = 0.5 * (lo + hi)
            e, v = np.linalg.eigh(H(k0)[0])
            idx = n // 2 + b
            spacing = min(abs(e[idx] - e[idx - 1]), abs(e[idx + 1] - e[idx]) if idx + 1 < n else np.inf)
            if spacing < 1e-6:
                print(f"  warning: near-degenerate state at k={k0:.4g}, band {b}", flush=True)
            psi = v[:, idx]
            J = np.imag(-T_HOP_EV * psi[bonds[:, 1]] * np.exp(1j * k0 * ph) * np.conj(psi[bonds[:, 0]]))
            tot = np.sum(J * dvec[:, 1]) / L_CELL
            J_tot += J / tot
            chans.append(dict(band=b, k_L_over_pi=float(k0 * L_CELL / math.pi), sign=int(np.sign(tot))))
    total = np.sum(J_tot * dvec[:, 1]) / L_CELL
    cur = J_tot * I_TOT / total
    kir = np.zeros(n)
    np.add.at(kir, bonds[:, 0], -cur)
    np.add.at(kir, bonds[:, 1], cur)
    assert np.max(np.abs(kir)) < 1e-9 * I_TOT, np.max(np.abs(kir))
    return cur, dvec, gap, chans


def hydrogens(c, bonds):
    nb = [[] for _ in c]
    for i, j, m in bonds:
        nb[i].append(c[j] + [0, m * L_CELL, 0])
        nb[j].append(c[i] - [0, m * L_CELL, 0])
    hs, owner = [], []
    for i, n in enumerate(nb):
        if len(n) == 2:
            out = 2 * c[i] - n[0] - n[1]
            hs.append(c[i] + D_CH * out / np.linalg.norm(out))
            owner.append(i)
    return np.array(hs), np.array(owner)


def build(c, bonds, dvec, cur, hs, owner):
    n_pi = len(c)
    w = n_pi / (len(bonds) * N_PER_BOND)
    f = (np.arange(N_PER_BOND) + 0.5) / N_PER_BOND
    car, vel = [], []
    for (i, j, m), d, I in zip(bonds, dvec, cur):
        e = d / np.linalg.norm(d)
        car.append(c[i] + f[:, None] * d)
        vel.append(np.repeat((-I * np.linalg.norm(d) / (N_PER_BOND * w * QE) * e)[None], N_PER_BOND, 0))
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


# ----------------------------------------------------------------------------- k rule and potentials (torch)
class Pairs:
    """Receivers (n, 3) against tiled partners (M, 3); self pairs masked by index."""

    def __init__(self, recv, part, self_idx, device, mem_gb):
        self.dev = device
        self.r = torch.tensor(recv, dtype=F64, device=device)
        self.p = torch.tensor(part, dtype=F64, device=device)
        self.self_idx = None if self_idx is None else torch.tensor(self_idx, dtype=torch.long, device=device)
        self.mem = mem_gb * 1e9

    def blocks(self, bytes_per_pair=80):
        chunk = max(1, int(self.mem / (bytes_per_pair * len(self.p))))
        for i0 in range(0, len(self.r), chunk):
            i1 = min(i0 + chunk, len(self.r))
            r = self.r[i0:i1]
            d2 = (r[:, None, 0] - self.p[None, :, 0]) ** 2
            d2 += (r[:, None, 1] - self.p[None, :, 1]) ** 2
            d2 += (r[:, None, 2] - self.p[None, :, 2]) ** 2
            d = torch.sqrt_(d2.add_(SOFT * SOFT))
            mask = None
            if self.self_idx is not None:
                rows = torch.arange(i1 - i0, device=self.dev)
                cols = self.self_idx[i0:i1]
                ok = cols >= 0
                mask = (rows[ok], cols[ok])
            yield i0, i1, d, mask


def solve_k(pairs, absq, kappa):
    target = 3.0 / kappa
    w = torch.tensor(absq, dtype=F64, device=pairs.dev)
    k_out = torch.zeros(len(pairs.r), dtype=F64, device=pairs.dev)
    for i0, i1, d, mask in pairs.blocks():
        wd = w[None, :] / d
        if mask is not None:
            wd[mask] = 0.0
        p0 = wd.sum(1)
        lo = torch.full((i1 - i0,), math.log(K_LO), dtype=F64, device=pairs.dev)
        hi = torch.full((i1 - i0,), math.log(K_HI), dtype=F64, device=pairs.dev)
        buf = torch.empty_like(d)
        for _ in range(ITERS):
            mid = 0.5 * (lo + hi)
            torch.mul(d, -torch.exp(mid)[:, None], out=buf)
            buf.exp_().mul_(wd)
            big = buf.sum(1) > target
            lo = torch.where(big, mid, lo)
            hi = torch.where(big, hi, mid)
        k_out[i0:i1] = torch.where(p0 > target, torch.exp(0.5 * (lo + hi)), torch.zeros_like(lo))
        del wd, buf, d
    return k_out.cpu().numpy()


def potentials(pairs, recv_vel, k_recv, q_e, part_vel):
    rv = torch.tensor(recv_vel, dtype=F64, device=pairs.dev)
    k = torch.tensor(k_recv, dtype=F64, device=pairs.dev)
    q = torch.tensor(q_e, dtype=F64, device=pairs.dev) * QE
    pv = torch.tensor(part_vel, dtype=F64, device=pairs.dev)
    frame = rv[0].clone()
    pvf = pv - frame
    out = torch.zeros_like(rv)
    for i0, i1, d, mask in pairs.blocks(bytes_per_pair=240):
        coef = expn2(k[i0:i1, None] * d).div_(d).mul_(q[None, :])
        if mask is not None:
            coef[mask] = 0.0
        out[i0:i1] = coef @ pvf - (rv[i0:i1] - frame) * coef.sum(1)[:, None]
        del coef, d
    return (MU0 / (4 * math.pi) * out).cpu().numpy()


def run_periodic(m, kappa, n_img, device, mem_gb, k_only=False):
    nc, ns = len(m["car"]), len(m["spos"])
    R = lambda a: np.tile(a, 2 * n_img + 1) if a.ndim == 1 else np.tile(a, (2 * n_img + 1, 1))  # noqa: E731
    carT, spT = tile(m["car"], n_img), tile(m["spos"], n_img)
    part = np.concatenate([spT, carT])                    # static first, then carriers
    absq = np.concatenate([R(np.abs(m["sq"])), R(m["car_w"])])
    off = len(spT)
    car_self = off + n_img * nc + np.arange(nc)
    st_self = n_img * ns + np.arange(ns)
    pe = Pairs(m["car"], part, car_self, device, mem_gb)
    t0 = time.time()
    k_e = solve_k(pe, absq, kappa)
    print(f"    k rule, carriers: {len(m['car'])} x {len(part)} pairs, {time.time()-t0:.0f} s", flush=True)
    if k_only:
        return dict(k_e=k_e)
    ps = Pairs(m["spos"], part, st_self, device, mem_gb)
    k_s = solve_k(ps, absq, kappa)
    # potentials: carriers feel static (v = 0) and carriers; static sites feel carriers
    q_all = np.concatenate([R(m["sq"]), R(m["car_q"])])
    v_all = np.concatenate([np.zeros((len(spT), 3)), R(m["car_v"])])
    t0 = time.time()
    P_e = potentials(pe, m["car_v"], k_e, q_all, v_all)
    pc = Pairs(m["spos"], carT, None, device, mem_gb)
    P_s = potentials(pc, np.zeros((ns, 3)), k_s, R(m["car_q"]), R(m["car_v"]))
    print(f"    potentials: {time.time()-t0:.0f} s", flush=True)
    return dict(k_e=k_e, k_s=k_s, P_e=P_e, P_s=P_s)


# ----------------------------------------------------------------------------- fields
def field_avg(obs, pos, pot, w, rho_g, G):
    out = np.zeros_like(obs)
    for i0 in range(0, len(obs), 256):
        o = obs[i0:i0 + 256]
        d = o[:, None, [0, 2]] - pos[None, :, [0, 2]]
        rho = np.linalg.norm(d, axis=2)
        g = np.interp(np.log(rho), np.log(rho_g), G * rho_g**2) / rho**2
        dx, dz = d[..., 0], d[..., 1]
        px, py, pz = (pot * w[:, None]).T
        f = g / L_CELL
        out[i0:i0 + 256] = np.stack([(f * py * dz).sum(1), (f * (pz * dx - px * dz)).sum(1),
                                     (-f * py * dx).sum(1)], 1)
    return out


def bs_avg(obs, c, bonds, dvec, cur, nq=64):
    tq, wq = np.polynomial.legendre.leggauss(nq)
    tq, wq = (tq + 1) / 2, wq / 2
    B = np.zeros_like(obs)
    for (i, j, m), d, I in zip(bonds, dvec, cur):
        p = c[i][None] + tq[:, None] * d[None]
        dx = obs[:, None, 0] - p[None, :, 0]
        dz = obs[:, None, 2] - p[None, :, 2]
        r2 = dx * dx + dz * dz
        ln = np.linalg.norm(d)
        fac = MU0 * I * ln / (2 * math.pi * L_CELL)
        B[:, 0] += fac * d[1] / ln * np.sum(wq * dz / r2, 1)
        B[:, 1] += -fac * d[0] / ln * np.sum(wq * dz / r2, 1)
        B[:, 2] += -fac * d[1] / ln * np.sum(wq * dx / r2, 1)
    return B


def lines_for(half):
    t = np.linspace(0, 10, 401)
    lines = {f"z{h*1e10:g}A": np.stack([t * half, 0 * t, np.full_like(t, h)], 1) for h in HEIGHTS}
    lines["zhalf"] = np.stack([t * half, 0 * t, np.full_like(t, half)], 1)          # height = half-width
    zf = np.geomspace(1e-10, 1e-5, 101)
    lines["axis"] = np.stack([0 * zf, 0 * zf, zf], 1)
    lines["far"] = np.array([[0, 0, z] for z in FAR])
    return t, zf, lines


# ----------------------------------------------------------------------------- driver
def run_width(n_rows, kernels, names, n_img, device, mem_gb, out_dir, check_images=True):
    t_start = time.time()
    c, bonds = cell(n_rows)
    cur, dvec, gap, chans = bloch_currents(c, bonds)
    hs, owner = hydrogens(c, bonds)
    m = build(c, bonds, dvec, cur, hs, owner)
    half = float(np.max(np.abs(c[:, 0])))
    n_cell = len(m["car"]) + len(m["spos"])
    print(f"\n{n_rows}-AGNR: C{len(c)}H{len(hs)}, {len(bonds)} bonds, width {2*half*1e9:.2f} nm, gap {gap:.3f} eV, "
          f"{len(chans)} channels at E_F, {n_cell} particles per period, {n_cell*(2*n_img+1)} partners", flush=True)
    t, zf, lines = lines_for(half)
    B = {"BS": {k: bs_avg(v, c, bonds, dvec, cur) for k, v in lines.items()}}
    rho_g = np.geomspace(5e-12, 2e-5, 4001)        # every other point gives the grid check
    info = dict(rows=n_rows, cell_C=len(c), cell_H=len(hs), bonds=len(bonds), gap_eV=gap, E_F_eV=E_F_EV,
                channels=chans, I_total_A=I_TOT, half_width_A=half * 1e10, width_nm=2 * half * 1e9,
                period_A=L_CELL * 1e10, images=n_img, particles_per_period=n_cell, kernels={})
    ck = out_dir / "ckpt"
    ck.mkdir(parents=True, exist_ok=True)
    for name in names:
        b_fn, kk = kernels[name]
        f = ck / f"w{n_rows}_{name.replace(chr(39), 'p')}_img{n_img}.npz"
        t0 = time.time()
        if f.exists():
            r = dict(np.load(f))
            print(f"  {name}: loaded checkpoint", flush=True)
        else:
            print(f"  {name}: kappa_k = {kk*1e12:.4f} pm", flush=True)
            r = run_periodic(m, kk, n_img, device, mem_gb)
            np.savez(f, **r)
        pos = np.concatenate([m["car"], m["spos"]])
        pot = np.concatenate([r["P_e"], r["P_s"]])
        w = np.concatenate([m["car_w"], m["sw"]])
        gf = ck / f"G_{name.replace(chr(39), 'p')}.npy"          # G(rho) is the same for every width
        if gf.exists():
            G = np.load(gf)
        else:
            G = G_table(coeff_fn(b_fn, device), rho_g)
            np.save(gf, G)
        B[name] = {k: field_avg(v, pos, pot, w, rho_g, G) for k, v in lines.items()}
        grid_err = 0.0
        for k in ("z1A", "z3A", "zhalf"):
            coarse = field_avg(lines[k], pos, pot, w, rho_g[::2], G[::2])
            grid_err = max(grid_err, float(np.max(np.abs(coarse - B[name][k])) / np.max(np.abs(B[name][k]))))
        info["kernels"][name] = dict(G_grid_check_max_rel=grid_err,kappa_k_pm=kk * 1e12, k_carriers_median_per_m=float(np.median(r["k_e"])),
                                     k_carriers_range=[float(r["k_e"].min()), float(r["k_e"].max())],
                                     k_static_range=[float(r["k_s"].min()), float(r["k_s"].max())],
                                     carriers_without_partners=int(np.sum(r["k_e"] == 0)),
                                     seconds=round(time.time() - t0))
        print(f"  {name}: median k {np.median(r['k_e']):.3e} /m, far(100 nm) ratio "
              f"{B[name]['far'][0, 0] / B['BS']['far'][0, 0]:.4f}, G-grid check {grid_err:.1e}, "
              f"{time.time()-t0:.0f} s", flush=True)
    if check_images and "CMH-ML" in names:
        b_fn, kk = kernels["CMH-ML"]
        r = dict(np.load(ck / f"w{n_rows}_CMH-ML_img{n_img}.npz"))
        k_half = run_periodic(m, kk, n_img // 2, device, mem_gb, k_only=True)["k_e"]
        dk = float(np.max(np.abs(k_half - r["k_e"]) / np.maximum(r["k_e"], 1e-300)))
        info["image_check"] = dict(n_img_half=n_img // 2, kernel="CMH-ML", max_rel_change_k=dk)
        print(f"  image check (CMH-ML, {n_img//2} vs {n_img} periods each side): max |dk/k| = {dk:.2e}", flush=True)
    for name, d in B.items():
        r = info["kernels"].setdefault(name, {})
        r["far_ratio"] = {f"{z*1e9:g}nm": float(d["far"][i, 0] / B["BS"]["far"][i, 0]) for i, z in enumerate(FAR)}
        r["far_Bx_uT"] = {f"{z*1e9:g}nm": float(d["far"][i, 0] * 1e6) for i, z in enumerate(FAR)}
        for k in lines:
            if not k.startswith("z"):
                continue
            bx, bz = d[k][:, 0] * 1e6, d[k][:, 2] * 1e6
            ix, iz = np.argmax(np.abs(bx)), np.argmax(np.abs(bz))
            r[k] = dict(Bx_centre_uT=float(bx[0]), Bx_max_abs_uT=float(bx[ix]), Bx_max_at=float(t[ix]),
                        Bz_max_abs_uT=float(bz[iz]), Bz_max_at=float(t[iz]),
                        Bx_at={f"{x:g}": float(np.interp(x, t, bx)) for x in (0.5, 1, 2, 5, 10)},
                        Bz_at={f"{x:g}": float(np.interp(x, t, bz)) for x in (0.5, 1, 2, 5, 10)})
    info["seconds_total"] = round(time.time() - t_start)
    (out_dir / f"gnr_width_{n_rows}.json").write_text(json.dumps(info, indent=2) + "\n")
    np.savez_compressed(out_dir / f"gnr_width_{n_rows}.npz", t=t, zf=zf, far=np.array(FAR), half=half, c=c,
                        bonds=bonds, cur=cur, **{f"{n}_{k}": v for n, d in B.items() for k, v in d.items()})
    return info


def selftest(device, mem_gb):
    from scipy.special import expn
    x = np.concatenate([[0.0], np.geomspace(1e-12, 700, 4000)])
    e = expn2(torch.tensor(x, dtype=F64)).numpy()
    ref = expn(2, x)
    rel = np.max(np.abs(e - ref) / np.maximum(ref, 1e-300))
    print(f"E_2 max relative error vs scipy on [0, 700]: {rel:.2e}")
    assert rel < 1e-12, rel
    out = GNR_WIDTH / f"selftest_{device.type}"     # a GPU self-test never reuses CPU checkpoints
    out.mkdir(exist_ok=True)
    info = run_width(7, load_kernels(device), KERNELS, 600, device, mem_gb, out, check_images=False)
    ref = json.loads((GNR_WIDTH / "reference_7agnr.json").read_text())
    # k and far ratios must agree tightly; near fields of the learned kernels depend on the G(rho) grid, which is
    # finer here than in the reference run (reference grid error about 2e-4 for L2 and L2')
    worst_k, worst_near = 0.0, 0.0
    for n, r in ref.items():
        got = info["kernels"][n]
        exact = [(got["far_ratio"]["100nm"], r["far_ratio_100nm"])]
        if r["k_carriers_median_per_m"] is not None:
            exact.append((got["k_carriers_median_per_m"], r["k_carriers_median_per_m"]))
        near = [(got["z1A"]["Bx_centre_uT"], r["Bx_centre_uT_z1A"]), (got["z3A"]["Bx_centre_uT"], r["Bx_centre_uT_z3A"])]
        worst_k = max([worst_k] + [abs(a - b) / abs(b) for a, b in exact])
        worst_near = max([worst_near] + [abs(a - b) / abs(b) for a, b in near])
        print(f"  {n}: Bx(0) 1 A {got['z1A']['Bx_centre_uT']:.4f} (ref {r['Bx_centre_uT_z1A']:.4f}) uT, "
              f"far ratio {got['far_ratio']['100nm']:.6f} (ref {r['far_ratio_100nm']:.6f}), "
              f"G-grid check {got.get('G_grid_check_max_rel', 0):.1e}")
    print(f"selftest: worst relative difference from the 7-AGNR reference: k and far ratio {worst_k:.1e}, "
          f"near field {worst_near:.1e}")
    assert worst_k < 1e-5 and worst_near < 1e-3, (worst_k, worst_near)
    print("selftest passed")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rows", type=int, nargs="+", default=list(ROWS_DEFAULT))
    ap.add_argument("--kernels", nargs="+", default=list(KERNELS))
    ap.add_argument("--n-img", type=int, default=600, help="periods on each side for the k rule (default 600)")
    ap.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    ap.add_argument("--mem-gb", type=float, default=None, help="GPU memory budget for pair blocks (default 60%% free)")
    ap.add_argument("--no-image-check", action="store_true")
    ap.add_argument("--out", default=str(GNR_WIDTH))
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    dev = torch.device(a.device)
    if a.mem_gb is None:
        a.mem_gb = 0.6 * torch.cuda.mem_get_info(dev)[0] / 1e9 if dev.type == "cuda" else 4.0
    print(f"device {dev}, memory budget {a.mem_gb:.1f} GB, torch {torch.__version__}", flush=True)
    if dev.type == "cuda":
        print(torch.cuda.get_device_name(dev), flush=True)
    if a.selftest:
        selftest(dev, a.mem_gb)
        return
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    kernels = load_kernels(dev)
    summary = {}
    for n in sorted(a.rows):
        info = run_width(n, kernels, a.kernels, a.n_img, dev, a.mem_gb, out, not a.no_image_check)
        summary[n] = dict(width_nm=info["width_nm"], channels=len(info["channels"]),
                          far_ratio_100nm={k: v["far_ratio"]["100nm"] for k, v in info["kernels"].items()},
                          image_check=info.get("image_check"), seconds=info["seconds_total"])
        (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("\ndone:", json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
