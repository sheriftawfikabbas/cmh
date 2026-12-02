"""Gate for the level-2 forward: with the zero-init KernelNet (multiplier
exactly 1), kernel_forward.nmr_shifts must reproduce every saved c=3
k1k2 slice (k1k2_lam*_fast_p1_l3_s0k38.json, excluding the _c families).

Passes if max |delta_torch - delta_saved| < GATE_PPM over both isotopes.
Exits 1 on failure. Runtime a few minutes on GPU (subsampled grids).

Usage: python3 validate_kernel_forward.py [stride]   (default stride 4)
"""
import json
import sys
from pathlib import Path

import numpy as np
import torch

sys.path.insert(0, str(Path(__file__).resolve().parent))

from kernel_forward import NMR_TABLES, KernelForward  # noqa: E402
from kernel_net import F64  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
GATE_PPM = 1e-6


def main():
    stride = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    fwd = KernelForward()
    files = sorted(p for p in NMR_TABLES.glob("k1k2_lam*_fast_p1_l3_s0k38.json")
                   if "_c" not in p.name)
    assert files, f"no c=3 slice files in {NMR_TABLES}"
    print(f"validating against {len(files)} c=3 slice files, stride {stride}")
    worst = 0.0
    worst_at = None
    report = {}
    for path in files:
        d = json.loads(path.read_text())
        lam_key = next(iter(d["grids"]))
        lam = float(lam_key)
        fwd.kernel.lam.data = torch.tensor(lam, dtype=F64,
                                           device=fwd.kernel.lam.device)
        k2_grid = np.array(d["k2_grid_pm"])
        k1_grid = np.array(d["k1_grid_pm"])
        file_worst = 0.0
        for i2 in range(0, len(k2_grid), stride):
            k2_pm = float(k2_grid[i2])
            fwd.kernel.log_k2.data = torch.tensor(
                np.log(k2_pm), dtype=F64, device=fwd.kernel.log_k2.device)
            rows = d["grids"][lam_key]
            row = next(r for r in rows["1H"] if abs(r["k2_pm"] - k2_pm)
                       < 1e-9 * k2_pm)
            rowc = next(r for r in rows["13C"] if abs(r["k2_pm"] - k2_pm)
                        < 1e-9 * k2_pm)
            for i1 in range(0, len(k1_grid), stride):
                k1_pm = float(k1_grid[i1])
                fwd.kernel.log_k1.data = torch.tensor(
                    np.log(k1_pm), dtype=F64, device=fwd.kernel.log_k1.device)
                dH, dC = fwd.nmr_shifts()
                for iso, got, want in (("1H", float(dH), row["delta_ppm"][i1]),
                                       ("13C", float(dC), rowc["delta_ppm"][i1])):
                    diff = abs(got - want)
                    if diff > file_worst:
                        file_worst = diff
                    if diff > worst:
                        worst = diff
                        worst_at = (path.name, lam, k2_pm, k1_pm, iso, got, want)
        report[path.name] = file_worst
        print(f"  {path.name}: max |diff| = {file_worst:.3e} ppm", flush=True)
    print("\nworst:", worst, "at", worst_at)
    status = "PASS" if worst < GATE_PPM else "FAIL"
    print(f"VALIDATION {status} (gate {GATE_PPM:g} ppm)")
    out = ROOT / "results" / "cmh_ml_v1" / "ml" / "kernel_forward_validation.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(dict(status=status, gate_ppm=GATE_PPM,
                                   stride=stride, worst_ppm=worst,
                                   worst_at=worst_at, per_file_ppm=report),
                              indent=1))
    print("wrote", out)
    if status != "PASS":
        sys.exit(1)


if __name__ == "__main__":
    main()
