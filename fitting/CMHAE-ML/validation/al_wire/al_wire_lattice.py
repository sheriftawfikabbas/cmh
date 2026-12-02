"""Al-lattice infinite wire under the preprint's wire benchmark protocol.

Same construction as the CMH-ML wire channel (wire_lattice.prepare_tables +
fit_correlation_kappa.WireProfile, infinite-wire/Oseen comparator), with one
change: the number of conduction electrons per ion, nu.

  nu = 1 : electron columns on odd-odd sites of the 2x2 cell (the preprint's Cu wire)
  nu = 3 : electron columns on every non-ion site (odd-odd, odd-even, even-odd), Al

Ion charge Q (in e) is a free argument (Cu preprint value 5.842 = Clementi-Raimondi
Z_eff of Cu 4s). Every electron carries -e and the same drift velocity; ions at
rest. The Biot-Savart comparator sums over the same electron columns, so the BS
current is nu times the nu=1 current. kappa is held at the published value.

Bulk analytic expectation (derived separately): B_CMH/B_BS = (1+Q)/(Q+nu).

Usage: python3 al_wire_lattice.py R NK out.json Q:nu [Q:nu ...]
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
from wire_lattice import columns  # noqa: E402
from fit_correlation_kappa import WireProfile  # noqa: E402

KAPPA = 1.4357027503708346e-12


def prepare_tables_nu(R, NK, charge, nu):
    """wire_lattice.prepare_tables (include_sampled=False) with nu electrons per ion."""
    Q = charge; B, H = wire.B, wire.H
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
        ks = kg[t]; y, _ = columns(ks, rho)
        if oldy is not None:
            dl = np.log(kg[t + 1] / ks); mid = np.sqrt(ks * kg[t + 1]); ym, _ = columns(mid, rho)
            integ += (y / ks + 4 * ym / mid + oldy / kg[t + 1]) * dl / 6
        f = ks * integ
        Y = y[rev].reshape(DI.shape); F = f[rev].reshape(DI.shape)
        P[t] = Q * fftconvolve(ion, Y, mode='same') + fftconvolve(ele, Y, mode='same')
        FP[t] = Q * fftconvolve(ion, F, mode='same') * ele + fftconvolve(ele, F, mode='same') * ion
        oldy = y
        if t % 64 == 0:
            print(f'  Q={Q} nu={nu} R={R} table {NK - t}/{NK} {time.time() - start:.0f}s', flush=True)
    return dict(R=R, Rz=R, NK=NK, Q=Q, kg=kg, I=I, J=J, ion=ion, ele=ele, P=P, FP=FP,
                CX=None, CZ=None, prepare_seconds=time.time() - start)


def run_case(R, NK, Q, nu):
    t0 = time.time()
    table = prepare_tables_nu(R, NK, Q, nu)
    prof = WireProfile(table)
    a = prof.field(KAPPA); b = prof.bs
    m = prof.metrics(a)
    av, bv = a.ravel(), b.ravel()
    ls_scale = float(av @ bv / (bv @ bv))          # best scalar c with a ~ c b
    # far-field pointwise ratio of |B| at the 20 observation points furthest out
    mag_a = np.linalg.norm(a, axis=1); mag_b = np.linalg.norm(b, axis=1)
    far = slice(0, 20)
    prep = wire.evaluate_tables(table, KAPPA)
    kmap = prep["k_map_m_inv"]; ion = table["ion"] > 0; ele = table["ele"] > 0
    cen = (abs(table["I"]) <= R // 2) & (abs(table["J"]) <= R // 2)
    out = dict(R=R, NK=NK, Q=Q, nu=nu, kappa_m=KAPPA,
               n_ion=int(ion.sum()), n_ele=int(ele.sum()),
               electrons_per_ion=float(ele.sum() / ion.sum()),
               analytic_bulk=(1 + Q) / (Q + nu),
               amplitude_preprint=m["amplitude"], correlation=m["correlation"],
               relative_rms_error=m["relative_rms_error"],
               least_squares_scale=ls_scale,
               far_ratio_mean=float((mag_a[far] / mag_b[far]).mean()),
               x_far_nm=[float(prof.x[0] * 1e9), float(prof.x[19] * 1e9)],
               screening_length_nm_ion_centre=float(1e9 / np.median(kmap[ion & cen])),
               screening_length_nm_ele_centre=float(1e9 / np.median(kmap[ele & cen])),
               seconds=time.time() - t0)
    print('RESULT', json.dumps(out), flush=True)
    return out


def main():
    R, NK, outp = int(sys.argv[1]), int(sys.argv[2]), Path(sys.argv[3])
    cases = [(float(s.split(':')[0]), int(s.split(':')[1])) for s in sys.argv[4:]]
    results = []
    for Q, nu in cases:
        results.append(run_case(R, NK, Q, nu))
        outp.write_text(json.dumps(dict(status="partial", results=results), indent=1))
    outp.write_text(json.dumps(dict(status="complete", results=results), indent=1))
    print('wrote', outp, flush=True)


if __name__ == '__main__':
    main()
