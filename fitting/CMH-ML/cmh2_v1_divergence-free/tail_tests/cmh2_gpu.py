"""GPU (PyTorch, float64) port of molecules/cmh2_molecular.py: rule, sources, outer kernel, Biot-Savart.

Same equations, conventions, softening, self-pair handling and bisection as the CPU code (validated against it by
validate_gpu.py). run_cmh2 mirrors molecules/model2_benzene.run_cmh2 and optionally evaluates only a subset of the
carriers as receivers (for systems with a known symmetry; the caller replicates the result).
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import torch

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "molecules"))
import cmh2_molecular as cm  # noqa: E402
from cmh import correlation_torch as assembly_torch

DT = torch.float64
DEV = torch.device("cuda" if torch.cuda.is_available() else "cpu")
PREF = cm.PREF_C * cm.QE


def T(x):
    return torch.as_tensor(np.asarray(x, dtype=float), dtype=DT, device=DEV)


def _rows(n, budget, m):
    return max(1, min(n, int(budget // max(m, 1))))


def solve_k(recv, groups, kappa, soft, env=None, iters=48, budget=4e7, self_rows=None):
    """Per-receiver k from the rule (as cm.solve_k). groups: (pos, |q|/e weights, self_index or None).

    self_index[i] is the index of receiver i inside that group (excluded) or -1. Returns numpy (k, P0)."""
    recv_np = np.asarray(recv, float)
    rv = T(recv_np)
    n = len(rv)
    target = 3.0 / kappa
    gs = [(T(p), T(w), None if s is None else torch.as_tensor(np.asarray(s), device=DEV)) for p, w, s in groups]
    m_tot = sum(len(p) for p, _, _ in gs)
    rows = _rows(n, budget, m_tot)
    radius = np.linalg.norm(recv_np, axis=1)
    k_out = np.zeros(n)
    p0_out = np.zeros(n)
    for i0 in range(0, n, rows):
        i1 = min(i0 + rows, n)
        mats = []
        for pos, w, sidx in gs:
            diff = rv[i0:i1, None, :] - pos[None, :, :]
            d = torch.sqrt((diff * diff).sum(-1) + soft * soft)
            del diff
            if sidx is not None:
                cols = sidx[i0:i1]
                ok = cols >= 0
                r_idx = torch.arange(i1 - i0, device=DEV)[ok]
                d[r_idx, cols[ok]] = math.inf
            mats.append((d, w))
        p0 = sum((w[None, :] / d).sum(1) for d, w in mats)
        solvable = torch.ones_like(p0, dtype=torch.bool) if env is not None else p0 > target
        lo = torch.full((i1 - i0,), math.log(cm.K_LO), dtype=DT, device=DEV)
        hi = torch.full((i1 - i0,), math.log(cm.K_HI), dtype=DT, device=DEV)
        if env is not None or bool(solvable.any()):
            a = radius[i0:i1]
            for _ in range(iters):
                mid = 0.5 * (lo + hi)
                km = torch.exp(mid)
                p = sum((w[None, :] * torch.exp(-km[:, None] * d) / d).sum(1) for d, w in mats)
                if env is not None:
                    p = p + T(env.potential(a, km.cpu().numpy()))
                big = p > target
                lo = torch.where(big, mid, lo)
                hi = torch.where(big, hi, mid)
        k = torch.where(solvable, torch.exp(0.5 * (lo + hi)), torch.zeros_like(lo))
        k_out[i0:i1] = k.cpu().numpy()
        p0_out[i0:i1] = p0.cpu().numpy()
        del mats
    return k_out, p0_out


def sources(recv, recv_vel, k_recv, groups, soft, budget=1.5e7):
    """C_i (tesla) as cm.sources; groups: (pos, vel, q/e signed, pair weight, self_index or None)."""
    rv, rvel, kr = T(recv), T(recv_vel), T(k_recv)
    n = len(rv)
    out = torch.zeros((n, 3), dtype=DT, device=DEV)
    for pos, vel, q, w, sidx in groups:
        pos, vel, qw = T(pos), T(vel), T(np.asarray(q, float) * np.asarray(w, float))
        sx = None if sidx is None else torch.as_tensor(np.asarray(sidx), device=DEV)
        rows = _rows(n, budget, len(pos))
        for i0 in range(0, n, rows):
            i1 = min(i0 + rows, n)
            d = rv[i0:i1, None, :] - pos[None, :, :]                      # r_i - r_j
            dist = torch.sqrt((d * d).sum(-1) + soft * soft)
            if sx is not None:
                cols = sx[i0:i1]
                ok = cols >= 0
                r_idx = torch.arange(i1 - i0, device=DEV)[ok]
                dist[r_idx, cols[ok]] = 1.0
            coef = qw[None, :] * torch.exp(-kr[i0:i1, None] * dist) / dist**3
            if sx is not None:
                coef[r_idx, cols[ok]] = 0.0
            dv = vel[None, :, :] - rvel[i0:i1, None, :]                  # v_j - v_i
            out[i0:i1] += (torch.linalg.cross(dv, d, dim=-1) * coef[:, :, None]).sum(1)
            del d, dist, coef, dv
    return (out * PREF).cpu().numpy()


def screened_bs(points, k_points, pos, vel, q, soft):
    zero = np.zeros_like(np.asarray(points, float))
    return sources(points, zero, k_points, [(pos, vel, q, np.ones(len(q)), None)], soft)


def biot_savart(points, pos, vel, q):
    """Plain Biot-Savart field (tesla) of moving point charges q/e at points (no screening, no softening)."""
    return screened_bs(points, np.zeros(len(points)), pos, vel, q, 0.0)


def legacy_cmh_field(obs, src_pos, src_C, src_w, kappa, budget=1.5e7):
    """Outer-kernel field (as cm.cmh_field)."""
    ob, sp = T(obs), T(src_pos)
    wc = T(src_C) * T(src_w)[:, None]
    n = len(ob)
    out = torch.zeros((n, 3), dtype=DT, device=DEV)
    rows = _rows(n, budget, len(sp))
    for o0 in range(0, n, rows):
        o1 = min(o0 + rows, n)
        d = ob[o0:o1, None, :] - sp[None, :, :]
        s = torch.sqrt((d * d).sum(-1))
        b = kappa / (s + kappa)
        hb = -0.5 * kappa * s / (s + kappa) ** 2
        sh = torch.where(s[:, :, None] > 0, d / torch.where(s > 0, s, 1.0)[:, :, None], torch.zeros_like(d))
        cdot = (sh * wc[None, :, :]).sum(-1)
        out[o0:o1] = ((b + hb)[:, :, None] * wc[None]).sum(1) - ((hb * cdot)[:, :, None] * sh).sum(1)
    return out.cpu().numpy()



def potentials(recv, recv_vel, k_recv, groups, soft, budget=2_000_000):
    """p_i in T m, computed entirely with float64 device arithmetic."""
    gs = [(T(p), T(v), T(np.asarray(q)*cm.QE), T(w),
           None if idx is None else torch.as_tensor(idx, device=DEV))
          for p, v, q, w, idx in groups]
    return assembly_torch.receiver_potentials(T(recv), T(recv_vel), T(k_recv), gs,
                                             soft, budget).cpu().numpy()


def cmh_field(obs, src_pos, src_p, src_w, kappa, budget=2_000_000):
    """Production CMH2 field from p_i (T m), not diagnostic C_i (T)."""
    return assembly_torch.point_field(T(obs), T(src_pos), T(src_p), T(src_w),
                                     kappa, budget).cpu().numpy()

def run_cmh2(m, env, kappa, soft, grid=(40, 24, 36), fa=5.0 / 6.0, recv_idx=None):
    """GPU mirror of model2_benzene.run_cmh2. recv_idx: carrier indices evaluated as receivers (default all).

    Returns k, production potentials P_e/P_s/P_env, and diagnostic C/S values for the evaluated carriers, all static charges and the medium."""
    car, car_v, car_w, car_q = (np.asarray(m[x], float) for x in ("car", "car_v", "car_w", "car_q"))
    spos, sq, sw = (np.asarray(m[x], float) for x in ("spos", "sq", "sw"))
    ncar = len(car)
    ridx = np.arange(ncar) if recv_idx is None else np.asarray(recv_idx)
    rc, rv = car[ridx], car_v[ridx]
    st_self = np.arange(len(spos))
    k_e, p0_e = solve_k(rc, [(spos, np.abs(sq), None), (car, car_w * fa, ridx)], kappa, soft, env)
    k_s, p0_s = solve_k(spos, [(spos, np.abs(sq), st_self), (car, car_w, None)], kappa, soft, env)
    g_static = (spos, np.zeros_like(spos), sq, np.ones(len(sq)), None)
    g_ee = (car, car_v, car_q, np.full(ncar, fa), ridx)
    C_es = sources(rc, rv, k_e, [g_static], soft)
    C_ee = sources(rc, rv, k_e, [g_ee], soft)
    C_s = screened_bs(spos, k_s, car, car_v, car_q, soft)
    P_e = potentials(rc, rv, k_e, [g_static, g_ee], soft)
    P_s = potentials(spos, np.zeros_like(spos), k_s,
                     [(car, car_v, car_q, np.ones(ncar), None)], soft)
    wr = car_w[ridx][:, None]
    res = dict(ridx=ridx, k_e=k_e, p0_e=p0_e, k_s=k_s, p0_s=p0_s, C_e=C_es + C_ee, C_s=C_s, P_e=P_e, P_s=P_s,
               assembly=cm.assembly.ASSEMBLY,
               S_ee=(C_ee * wr).sum(0), S_es=(C_es * wr).sum(0), S_s=(C_s * sw[:, None]).sum(0), S_env=np.zeros(3))
    if env is not None:
        ell_b = 1.0 / env.bulk_k(kappa)
        pts, vol = cm.spherical_env_grid(env.r_cav, env.r_cav + 14 * ell_b, *grid)
        k_env, _ = solve_k(pts, [(spos, np.abs(sq), None), (car, car_w, None)], kappa, soft, env)
        C_env = screened_bs(pts, k_env, car, car_v, car_q, soft)
        P_env = potentials(pts, np.zeros_like(pts), k_env,
                           [(car, car_v, car_q, np.ones(ncar), None)], soft)
        w_env = env.N_src * vol
        res.update(env_pts=pts, C_env=C_env, P_env=P_env, w_env=w_env, k_env=k_env, S_env=(C_env * w_env[:, None]).sum(0))
    return res
