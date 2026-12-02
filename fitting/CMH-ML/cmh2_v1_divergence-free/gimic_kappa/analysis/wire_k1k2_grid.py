"""Wire benchmark response table for the CMH-ML (k1, k2, lam) kernel family.

Split-kernel generalisation of fit_correlation_kappa.py: the far-field
amplitude is k1, the receiver screening root is c/k2 (c=3, same rule as the
NMR machinery). lam does not enter this channel (wire scales >> k2).

cost(k1, k2) = (k1^2 aa - 2 k1 ab + bb) / bb   (quadratic in k1, exact)

with a = profile operator applied to p_y(3/k2), b = Oseen benchmark profile.
Saves aa, ab, bb per k2 grid point so the learner gets the wire channel
analytically in k1. Run in tmux; table prep dominates runtime.

Usage: python3 wire_k1k2_grid.py
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

DIVERGENCE_FREE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(DIVERGENCE_FREE))

import wire_lattice as wire  # noqa: E402
from fit_correlation_kappa import WireProfile  # noqa: E402

R, NK = 200, 512
K2_GRID_PM = np.exp(np.linspace(np.log(0.2), np.log(200.0), 24))
OUT = DIVERGENCE_FREE.parent / "de-occamisation" / "results" / "cmh_ml_v1" / "wire_k1k2_grid.json"


class SplitWireProfile(WireProfile):
    def quadratic(self, k2_m):
        prep = wire.evaluate_tables(self.table, k2_m)
        py = prep["potentials_T_m"][:, 1]
        a = np.stack([self.mx @ py, self.mz @ py], 1).ravel()
        b = self.bs.ravel()
        return dict(k2_m=float(k2_m), aa=float(a @ a),
                    ab=float(a @ b), bb=self.norm2)


def main():
    t0 = time.perf_counter()
    table = wire.prepare_tables(R, NK, include_sampled=False)
    table["logP"] = np.log(table["P"])
    prof = SplitWireProfile(table)
    print(f"table ready in {time.perf_counter() - t0:.1f}s; "
          f"scanning {len(K2_GRID_PM)} k2 points", flush=True)
    rows = []
    for k2_pm in K2_GRID_PM:
        row = prof.quadratic(k2_pm * 1e-12)
        row["k2_pm"] = float(k2_pm)
        k1_star = row["ab"] / row["aa"]
        cost_min = 1.0 - row["ab"] ** 2 / (row["aa"] * row["bb"])
        rows.append(row)
        print(f"k2={k2_pm:8.3f} pm  k1*={k1_star * 1e12:9.4f} pm  "
              f"rel_rms_min={np.sqrt(max(cost_min, 0.0)):.6g}", flush=True)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(dict(
        status="wire_k1k2_grid_complete", R=R, NK=NK,
        protocol="split kernel: amplitude k1, screening root 3/k2; "
                 "Oseen benchmark comparator; cost quadratic in k1",
        rows=rows), indent=1))
    print("wrote", OUT, flush=True)


if __name__ == "__main__":
    main()
