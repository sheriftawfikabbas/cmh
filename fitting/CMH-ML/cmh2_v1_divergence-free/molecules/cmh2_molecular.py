"""CMH2 for few-particle (molecular) systems, SI units.

Rule (each receiver i):    sum_j |q_j|/e * exp(-k_i d_ij)/d_ij  [+ P_env(r_i; k_i)]  =  3/kappa
                           k_i = 0 when the partners cannot reach 3/kappa even at k = 0 (partner deficit).
Source:                    C_i = (1/(4 pi eps0 c^2)) sum_j q_j (v_j - v_i) x (r_i - r_j) exp(-k_i d_ij)/d_ij^3
                           i.e. the rest-frame Biot-Savart field of the partners at i; the long-wavelength limit is
                           +B_BS with this order of the velocity difference.
Potential:                 p_i = (mu0/4pi) sum_j q_j (v_j-v_i) F_{k_i}(d_ij), F_k=E_2(kd)/d.
Field:                     B(r) = sum_i w_i kappa(s+2kappa)/(s+kappa)^3 (p_i x s_hat).
C_i is retained as a local diagnostic; it is not the assembled field source.
d_ij = sqrt(r_ij^2 + a^2) with a softening length a. The environment is a uniform continuum of unit-charge partners
of density N outside a spherical cavity of radius r_c centred at the origin; it is at rest, so its sources are the
range-limited Biot-Savart field of the moving molecular charges at each environment point.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path
from dataclasses import dataclass

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from cmh import correlation as assembly

EPS0 = 8.8541878128e-12
MU0 = 4e-7 * math.pi
C_LIGHT = 299792458.0
QE = 1.602176634e-19
HBAR = 1.054571817e-34
ME = 9.1093837015e-31
PREF_C = 1.0 / (4.0 * math.pi * EPS0 * C_LIGHT**2)   # = mu0/4pi

KAPPA_CU = assembly.KAPPA  # completed CMH2 assembly, refitted on the 30 nm Cu profile
K_LO, K_HI = 1e2, 1e14


@dataclass
class Environment:
    """Uniform continuum outside a sphere of radius r_cav: unsigned partner density N (sum |q|/e per m^3) and
    source-particle density N_src (each ion core and each electron is one source; defaults to N)."""
    N: float
    r_cav: float
    N_src: float | None = None

    def __post_init__(self):
        if self.N_src is None:
            self.N_src = self.N

    def potential(self, a: np.ndarray, k: np.ndarray) -> np.ndarray:
        """P_env(a; k) = N * int_{|r'|>r_cav} exp(-k|r-r'|)/|r-r'| d^3r' for receivers at radius a."""
        a = np.asarray(a, float)
        k = np.asarray(k, float)
        rc = self.r_cav
        out = np.empty(np.broadcast(a, k).shape)
        a, k = np.broadcast_arrays(a, k)
        inside = a < rc
        # inside the cavity: 4 pi N sinh(ka)/(ka) exp(-k rc)(1 + k rc)/k^2
        ai, ki = a[inside], k[inside]
        ka = ki * ai
        small = ka < 1e-4
        shk = np.where(small, np.exp(-ki * rc) * (1.0 + ka**2 / 6.0),
                       (np.exp(-ki * (rc - ai)) - np.exp(-ki * (rc + ai))) / (2.0 * np.where(small, 1.0, ka)))
        out[inside] = 4.0 * math.pi * self.N * shk * (1.0 + ki * rc) / ki**2
        # outside: 4 pi N/k^2 - 4 pi N exp(-ka) g(k rc)/(a k^3),  g(x) = x cosh x - sinh x
        ao, ko = a[~inside], k[~inside]
        x = ko * rc
        small = x < 1e-2
        ge = np.where(small, (x**3 / 3.0 + x**5 / 30.0) * np.exp(-ko * ao),
                      0.5 * ((x - 1.0) * np.exp(-ko * (ao - rc)) + (x + 1.0) * np.exp(-ko * (ao + rc))))
        out[~inside] = 4.0 * math.pi * self.N * (1.0 / ko**2 - ge / (ao * ko**3))
        return out

    def bulk_k(self, kappa: float) -> float:
        return math.sqrt(4.0 * math.pi * kappa * self.N / 3.0)


def _soft_dist(recv: np.ndarray, part: np.ndarray, soft: float, box: float | None = None):
    d = recv[:, None, :] - part[None, :, :]
    if box is not None:
        d -= box * np.rint(d / box)
    r2 = np.einsum("ijk,ijk->ij", d, d)
    return d, np.sqrt(r2 + soft * soft), r2


def solve_k(recv, groups, kappa, soft, env: Environment | None = None, chunk=4000, iters=48, box=None):
    """Per-receiver k from the rule.

    groups: list of (positions (m,3), |q|/e weights (m,), self_index (n,) or None). self_index[i] = index of receiver i
    inside that group (excluded), or -1. Returns (k, P0) where P0 is the molecular partner potential at k = 0."""
    recv = np.asarray(recv, float)
    n = len(recv)
    target = 3.0 / kappa
    k_out = np.zeros(n)
    p0_out = np.zeros(n)
    radius = np.linalg.norm(recv, axis=1)
    for i0 in range(0, n, chunk):
        i1 = min(i0 + chunk, n)
        mats = []
        for pos, w, self_idx in groups:
            _, d, _ = _soft_dist(recv[i0:i1], pos, soft, box)
            wm = np.broadcast_to(w[None, :], d.shape).copy()
            if self_idx is not None:
                rows = np.arange(i1 - i0)
                cols = self_idx[i0:i1]
                ok = cols >= 0
                wm[rows[ok], cols[ok]] = 0.0
                d[rows[ok], cols[ok]] = np.inf
            mats.append((d, wm))
        p0 = sum(np.sum(wm / d, axis=1) for d, wm in mats)
        p0_out[i0:i1] = p0
        solvable = np.ones(i1 - i0, bool) if env is not None else p0 > target
        lo = np.full(i1 - i0, math.log(K_LO))
        hi = np.full(i1 - i0, math.log(K_HI))
        a = radius[i0:i1]
        for _ in range(iters):
            mid = 0.5 * (lo + hi)
            km = np.exp(mid)
            p = sum(np.sum(wm * np.exp(-km[:, None] * d) / d, axis=1) for d, wm in mats)
            if env is not None:
                p = p + env.potential(a, km)
            too_big = p > target
            lo = np.where(too_big, mid, lo)
            hi = np.where(too_big, hi, mid)
        k_out[i0:i1] = np.where(solvable, np.exp(0.5 * (lo + hi)), 0.0)
    return k_out, p0_out


def sources(recv, recv_vel, k_recv, groups, soft, chunk=4000, box=None):
    """C_i (tesla) for receivers; groups: list of (pos, vel, q/e signed, pair weight (m,), self_index or None)."""
    recv = np.asarray(recv, float)
    out = np.zeros_like(recv)
    for i0 in range(0, len(recv), chunk):
        i1 = min(i0 + chunk, len(recv))
        for pos, vel, q, w, self_idx in groups:
            d, dist, _ = _soft_dist(recv[i0:i1], pos, soft, box)
            masked = None
            if self_idx is not None:
                rows = np.arange(i1 - i0)
                cols = self_idx[i0:i1]
                ok = cols >= 0
                masked = (rows[ok], cols[ok])
                dist[masked] = 1.0
            coef = (q * w)[None, :] * np.exp(-k_recv[i0:i1, None] * dist) / dist**3
            if masked is not None:
                coef[masked] = 0.0
            dv = vel[None, :, :] - recv_vel[i0:i1, None, :]
            out[i0:i1] += np.sum(np.cross(dv, d) * coef[:, :, None], axis=1)
    return out * PREF_C * QE


def screened_bs(points, k_points, pos, vel, q, soft, chunk=4000):
    """Range-limited Biot-Savart field of moving charges (q/e signed) at points with per-point k (tesla)."""
    zero = np.zeros_like(np.asarray(points, float))
    return sources(points, zero, k_points, [(pos, vel, q, np.ones(len(q)), None)], soft, chunk)


def legacy_cmh_field(obs, src_pos, src_C, src_w, kappa, chunk=None):
    """Outer-kernel field B(r) = sum_i w_i [C_i b + (b' s/2)(C_i - (C_i.s^)s^)], b = kappa/(s+kappa)."""
    obs = np.asarray(obs, float)
    B = np.zeros_like(obs)
    wc = src_C * src_w[:, None]
    if chunk is None:
        chunk = max(1, int(4e6 // max(len(src_pos), 1)))
    for o0 in range(0, len(obs), chunk):
        o1 = min(o0 + chunk, len(obs))
        d = obs[o0:o1, None, :] - src_pos[None, :, :]
        s = np.sqrt(np.einsum("ijk,ijk->ij", d, d))
        b = kappa / (s + kappa)
        half_bps = -0.5 * kappa * s / (s + kappa) ** 2
        with np.errstate(invalid="ignore", divide="ignore"):
            sh = np.where(s[:, :, None] > 0, d / s[:, :, None], 0.0)
        cdot = np.einsum("ijk,jk->ij", sh, wc)
        B[o0:o1] = (np.einsum("ij,jk->ik", b + half_bps, wc)
                    - np.einsum("ij,ijk->ik", half_bps * cdot, sh))
    return B



def potentials(recv, recv_vel, k_recv, groups, soft, chunk=256, box=None):
    """Correlation potentials p_i (T m); same groups as sources, q in e units."""
    groups_si = [(p, v, np.asarray(q)*QE, w, idx) for p, v, q, w, idx in groups]
    return assembly.receiver_potentials(recv, recv_vel, k_recv, groups_si, soft, chunk, box)


def cmh_field(obs, src_pos, src_p, src_w, kappa, chunk=None):
    """Production CMH2 point assembly. src_p is a correlation potential in T m."""
    budget = 2_000_000 if chunk is None else max(1, chunk*max(len(src_pos), 1))
    return assembly.point_field(obs, src_pos, src_p, src_w, kappa, budget)

def bs_loop(obs, current, radius, nseg=4000, chunk=2048):
    """Biot-Savart field of a circular loop (radius, in the xy plane, counter-clockwise current > 0)."""
    th = (np.arange(nseg) + 0.5) * 2 * math.pi / nseg
    rp = np.stack([radius * np.cos(th), radius * np.sin(th), np.zeros(nseg)], 1)
    dl = np.stack([-np.sin(th), np.cos(th), np.zeros(nseg)], 1) * radius * 2 * math.pi / nseg
    obs = np.asarray(obs, float)
    B = np.zeros_like(obs)
    for o0 in range(0, len(obs), chunk):
        o1 = min(o0 + chunk, len(obs))
        d = obs[o0:o1, None, :] - rp[None, :, :]
        s3 = np.einsum("ijk,ijk->ij", d, d) ** 1.5
        B[o0:o1] = np.sum(np.cross(dl[None, :, :], d) / s3[:, :, None], axis=1)
    return B * MU0 * current / (4 * math.pi)


def spherical_env_grid(r_in, r_out, n_r=40, n_theta=32, n_phi=48, s_min_frac=2e-3):
    """Quadrature points/volumes for the shell r_in < r < r_out (geometric spacing in r - r_in)."""
    span = r_out - r_in
    edges = np.concatenate([[0.0], np.geomspace(s_min_frac * span, span, n_r)]) + r_in
    r_mid = 0.5 * (edges[1:] + edges[:-1])
    vol = 4.0 * math.pi / 3.0 * (edges[1:] ** 3 - edges[:-1] ** 3)
    ct, wt = np.polynomial.legendre.leggauss(n_theta)
    ph = (np.arange(n_phi) + 0.5) * 2 * math.pi / n_phi
    R, CT, PH = np.meshgrid(r_mid, ct, ph, indexing="ij")
    V = vol[:, None, None] * (wt[None, :, None] / 2.0) * np.full((1, 1, n_phi), 1.0 / n_phi)
    st = np.sqrt(1 - CT**2)
    pts = np.stack([R * st * np.cos(PH), R * st * np.sin(PH), R * CT], -1).reshape(-1, 3)
    return pts, V.reshape(-1)


def W_uniform(t):
    t = np.asarray(t, float)
    return np.where(t < 1e-3, 1.0 - 0.6 * t * t, 3.0 * (t - np.arctan(t)) / np.maximum(t, 1e-300) ** 3)
