"""All-electron wire under the preprint's wire protocol, with co-located self-exclusion.

Same construction as al_wire_lattice.py (wire_lattice tables + fit_correlation_kappa.WireProfile,
infinite-wire/Oseen comparator), but each ion site holds a rest CLUSTER instead of one
pseudo-ion: nucleus (+A e) plus (A - nu) core electrons (-e each), all at the same point and at
rest. nu free electrons per atom drift (the nu = 1 / 3 electron columns of the existing code).

Per-site bookkeeping (all weights follow spec 5.2, w_i = 1 per particle, |q|/e in the k rule):
  k-rule weight of a cluster      W  = A + (A - nu) = 2A - nu     (nucleus counts A, cores count 1 each)
  net charge seen by an electron  Qn = A - (A - nu) = nu          (sum q_j (v_j - v_i), rest cluster)
  rest receivers per cluster      m  = 1 + (A - nu)               (each has the same p, see below)
Self-exclusion rule (the stated convention): a receiver never sees its own site's co-located
partners, in the k sum or the p sum. This is what the column construction already does: the
rho = 0 term in wire_lattice.columns() is the image sum along y at offsets n*B (n != 0) and
excludes the zero-offset term. The rest-rest term in p is zero anyway (v_j - v_i = 0), so
the rule only matters for the k root, where it removes an otherwise divergent 1/r at r = 0.
All cluster members therefore see the same k and the same p, so a cluster adds m * p_ion to the field.

Bulk expectation (derived separately): B_CMH/B_BS = (m + Qn)/(W + nu) = (A + 1)/(2A).

Control: W = Qn = 5.842 (Clementi-Raimondi Z_eff), m = 1, nu = 1 reproduces the published Cu wire fit.

Usage: python3 al_wire_allelectron.py R NK out.json
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.signal import fftconvolve

DF = Path(__file__).resolve().parents[3] / "CMH-ML" / "cmh2_v1_divergence-free"
sys.path.insert(0, str(DF))
import wire_lattice as wire  # noqa: E402
from fit_correlation_kappa import WireProfile  # noqa: E402

KAPPA0 = 1.4357027503708346e-12


def prepare_tables_general(R, NK, W, Qn, nu):
    """wire_lattice.prepare_tables (include_sampled=False) with separate k weight W and net charge Qn."""
    B, H = wire.B, wire.H
    start = time.time()
    kg = np.geomspace(1e5 if R < 20 else 1e8, 1e11, NK)
    idx = np.arange(-R - 1, R + 2)
    I, J = np.meshgrid(idx, idx, indexing='ij')
    ionsite = (I % 2 == 0) & (J % 2 == 0)
    ion = (ionsite & (abs(I) <= R) & (abs(J) <= R)).astype(float)
    if nu == 1:
        ele = ((I % 2 != 0) & (J % 2 != 0)).astype(float)
    elif nu == 3:
        ele = (~ionsite).astype(float)
    else:
        raise ValueError("nu must be 1 or 3")
    off = np.arange(-2 * R - 4, 2 * R + 5)
    DI, DJ = np.meshgrid(off, off, indexing='ij')
    unique, rev = np.unique((DI * DI + DJ * DJ).ravel(), return_inverse=True)
    rho = np.sqrt(unique) * H
    P = np.empty((NK,) + ion.shape); FP = np.empty_like(P)
    integ = np.zeros_like(rho); oldy = None
    for t in reversed(range(NK)):
        ks = kg[t]; y, _ = wire.columns(ks, rho)
        if oldy is not None:
            dl = np.log(kg[t + 1] / ks); mid = np.sqrt(ks * kg[t + 1]); ym, _ = wire.columns(mid, rho)
            integ += (y / ks + 4 * ym / mid + oldy / kg[t + 1]) * dl / 6
        f = ks * integ
        Y = y[rev].reshape(DI.shape); F = f[rev].reshape(DI.shape)
        P[t] = W * fftconvolve(ion, Y, mode='same') + fftconvolve(ele, Y, mode='same')
        FP[t] = Qn * fftconvolve(ion, F, mode='same') * ele + fftconvolve(ele, F, mode='same') * ion
        oldy = y
        if t % 64 == 0:
            print(f'  W={W} Qn={Qn} nu={nu} R={R} table {NK - t}/{NK} {time.time() - start:.0f}s', flush=True)
    return dict(R=R, Rz=R, NK=NK, Q=W, kg=kg, I=I, J=J, ion=ion, ele=ele, P=P, FP=FP,
                CX=None, CZ=None, prepare_seconds=time.time() - start)


class ClusterProfile(WireProfile):
    """WireProfile whose ion-site points carry m identical rest receivers."""

    def __init__(self, table, m):
        super().__init__(table)
        active = (table["ion"] + table["ele"]) > 0
        self.wt = np.where(table["ion"][active] > 0, float(m), 1.0)

    def field(self, kappa):
        prep = wire.evaluate_tables(self.table, kappa)
        py = prep["potentials_T_m"][:, 1] * self.wt
        return kappa * np.stack([self.mx @ py, self.mz @ py], 1)


def stats(prof, kappa):
    a = prof.field(kappa); b = prof.bs
    av, bv = a.ravel(), b.ravel()
    corr = float(av @ bv / np.sqrt((av @ av) * (bv @ bv)))
    return dict(kappa_over_cu=kappa / KAPPA0,
                least_squares_scale=float(av @ bv / (bv @ bv)),
                correlation=corr,
                free_amplitude_rms=float(np.sqrt(max(0.0, 1 - corr * corr))),
                fixed_kappa_rms=float(np.linalg.norm(av - bv) / np.linalg.norm(bv)))


def run_case(name, R, NK, W, Qn, m, nu, A, kscan):
    t0 = time.time()
    table = prepare_tables_general(R, NK, W, Qn, nu)
    prof = ClusterProfile(table, m)
    at_cu = stats(prof, KAPPA0)
    prep = wire.evaluate_tables(table, KAPPA0)
    kmap = prep["k_map_m_inv"]; ion = table["ion"] > 0; ele = table["ele"] > 0
    cen = (abs(table["I"]) <= R // 2) & (abs(table["J"]) <= R // 2)
    scan = []
    for r in kscan:
        try:
            scan.append(stats(prof, KAPPA0 * r))
        except ValueError as e:
            scan.append(dict(kappa_over_cu=r, error=str(e)))
        print(f'  {name} kappa/kcu={r:.3g} {scan[-1]}', flush=True)
    out = dict(name=name, A=A, nu=nu, W=W, Qn=Qn, m=m, R=R, NK=NK,
               analytic_bulk=(m + Qn) / (W + nu),
               at_cu_kappa=at_cu, kappa_scan=scan,
               screening_length_nm_ion_centre=float(1e9 / np.median(kmap[ion & cen])),
               screening_length_nm_ele_centre=float(1e9 / np.median(kmap[ele & cen])),
               seconds=time.time() - t0)
    print('RESULT', json.dumps({k: v for k, v in out.items() if k != 'kappa_scan'}), flush=True)
    return out


def main():
    R, NK, outp = int(sys.argv[1]), int(sys.argv[2]), Path(sys.argv[3])
    kscan = list(np.geomspace(0.05, 20, 13))
    cases = [  # name, W, Qn, m, nu, A
        ("control_Cu_Zeff", 5.842, 5.842, 1, 1, None),
        ("Cu_all_electron", 2 * 29 - 1, 1.0, 1 + 29 - 1, 1, 29),
        ("Al_all_electron", 2 * 13 - 3, 3.0, 1 + 13 - 3, 3, 13),
    ]
    results = []
    for name, W, Qn, m, nu, A in cases:
        results.append(run_case(name, R, NK, W, Qn, m, nu, A, kscan))
        outp.write_text(json.dumps(dict(status="partial", results=results), indent=1))
    outp.write_text(json.dumps(dict(status="complete", results=results), indent=1))
    print('wrote', outp, flush=True)


if __name__ == '__main__':
    main()
