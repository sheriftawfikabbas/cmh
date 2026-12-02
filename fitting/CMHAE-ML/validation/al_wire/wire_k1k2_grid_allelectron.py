"""wire_k1k2_grid.json regenerated with all-electron cluster weights.

Same protocol as gimic_kappa/analysis/wire_k1k2_grid.py (R=200, NK=512, 24 k2 points
0.2..200 pm, split kernel: amplitude k1, screening root 3/k2, cost quadratic in k1,
Oseen comparator), but the table is built by al_wire_allelectron.prepare_tables_general and
the profile carries the cluster multiplicity m (see al_wire_allelectron.py for the
bookkeeping and the self-exclusion rule).

  control : W = Qn = 5.842, m = 1, nu = 1  -> must equal the saved preprint grid
  cu_ae   : W = 57, Qn = 1, m = 29, nu = 1 -> all-electron Cu (A = 29)

Usage: python3 wire_k1k2_grid_allelectron.py {control|cu_ae} out.json
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import al_wire_allelectron as ae  # noqa: E402
import wire_lattice as wire  # noqa: E402

R, NK = 200, 512
K2_GRID_PM = np.exp(np.linspace(np.log(0.2), np.log(200.0), 24))
CASES = {
    "control": dict(W=5.842, Qn=5.842, m=1, nu=1, A=None),
    "cu_ae": dict(W=57.0, Qn=1.0, m=29, nu=1, A=29),
}


def main():
    case, outp = sys.argv[1], Path(sys.argv[2])
    c = CASES[case]
    t0 = time.perf_counter()
    table = ae.prepare_tables_general(R, NK, c["W"], c["Qn"], c["nu"])
    prof = ae.ClusterProfile(table, c["m"])
    print(f"table ready in {time.perf_counter() - t0:.1f}s; {len(K2_GRID_PM)} k2 points", flush=True)
    rows = []
    for k2_pm in K2_GRID_PM:
        prep = wire.evaluate_tables(table, k2_pm * 1e-12)
        py = prep["potentials_T_m"][:, 1] * prof.wt
        a = np.stack([prof.mx @ py, prof.mz @ py], 1).ravel()
        b = prof.bs.ravel()
        row = dict(k2_m=float(k2_pm * 1e-12), aa=float(a @ a), ab=float(a @ b),
                   bb=prof.norm2, k2_pm=float(k2_pm))
        cmin = 1.0 - row["ab"] ** 2 / (row["aa"] * row["bb"])
        rows.append(row)
        print(f"k2={k2_pm:8.3f} pm  k1*={row['ab'] / row['aa'] * 1e12:9.4f} pm  "
              f"rel_rms_min={np.sqrt(max(cmin, 0.0)):.6g}", flush=True)
    outp.parent.mkdir(parents=True, exist_ok=True)
    outp.write_text(json.dumps(dict(
        status="wire_k1k2_grid_complete", case=case, params=c, R=R, NK=NK,
        protocol="split kernel: amplitude k1, screening root 3/k2; Oseen benchmark comparator; "
                 "cost quadratic in k1; all-electron cluster weights, co-located self-exclusion",
        rows=rows), indent=1))
    print("wrote", outp, flush=True)


if __name__ == "__main__":
    main()
