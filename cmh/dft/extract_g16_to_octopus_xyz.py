#!/usr/bin/env python3
"""
Extract optimized geometries from Gaussian log/output files and write Octopus structure.xyz files.

Supports:
- single conversion: --gaussian_log + --out_xyz
- batch conversion from CSV mapping: --mapping_csv
"""

import argparse
import csv
from pathlib import Path
from typing import List, Tuple


ATOM_SYMBOL = {
    1: "H", 2: "He", 3: "Li", 4: "Be", 5: "B", 6: "C", 7: "N", 8: "O", 9: "F", 10: "Ne",
    11: "Na", 12: "Mg", 13: "Al", 14: "Si", 15: "P", 16: "S", 17: "Cl", 18: "Ar",
    19: "K", 20: "Ca", 21: "Sc", 22: "Ti", 23: "V", 24: "Cr", 25: "Mn", 26: "Fe", 27: "Co",
    28: "Ni", 29: "Cu", 30: "Zn", 31: "Ga", 32: "Ge", 33: "As", 34: "Se", 35: "Br", 36: "Kr",
    53: "I",
}


def _parse_orientation_block(lines: List[str], start_idx: int) -> Tuple[List[Tuple[str, float, float, float]], int]:
    i = start_idx + 1
    n = len(lines)

    # find first dashed line
    while i < n and "-----" not in lines[i]:
        i += 1
    if i >= n:
        return [], i
    i += 1

    # header lines until next dashed line
    while i < n and "-----" not in lines[i]:
        i += 1
    if i >= n:
        return [], i
    i += 1

    atoms = []
    while i < n and "-----" not in lines[i]:
        parts = lines[i].split()
        if len(parts) >= 6 and parts[0].isdigit() and parts[1].isdigit():
            anum = int(parts[1])
            x = float(parts[3])
            y = float(parts[4])
            z = float(parts[5])
            sym = ATOM_SYMBOL.get(anum, str(anum))
            atoms.append((sym, x, y, z))
        i += 1

    return atoms, i


def extract_last_geometry(path: Path) -> List[Tuple[str, float, float, float]]:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()

    blocks = []
    for i, line in enumerate(lines):
        if "Standard orientation:" in line or "Input orientation:" in line:
            atoms, _ = _parse_orientation_block(lines, i)
            if atoms:
                blocks.append(atoms)

    if not blocks:
        raise ValueError(f"No Gaussian orientation block found in {path}")
    return blocks[-1]


def write_xyz(out_path: Path, atoms: List[Tuple[str, float, float, float]], comment: str) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", encoding="utf-8") as f:
        f.write(f"{len(atoms)}\n")
        f.write(f"{comment}\n")
        for sym, x, y, z in atoms:
            f.write(f"{sym:2s}  {x: .8f}  {y: .8f}  {z: .8f}\n")


def run_single(gaussian_log: Path, out_xyz: Path, comment: str) -> None:
    atoms = extract_last_geometry(gaussian_log)
    write_xyz(out_xyz, atoms, comment)
    print(f"[OK] {gaussian_log} -> {out_xyz} ({len(atoms)} atoms)")


def run_batch(mapping_csv: Path) -> None:
    rows = list(csv.DictReader(mapping_csv.open("r", encoding="utf-8")))
    if not rows:
        raise ValueError(f"No rows in {mapping_csv}")

    ok = 0
    fail = 0
    for row in rows:
        mol = row.get("molecule", "molecule")
        glog = Path(row["gaussian_log"])
        out_xyz = Path(row["octopus_structure"])
        try:
            run_single(glog, out_xyz, f"{mol} optimized by Gaussian B3LYP")
            ok += 1
        except Exception as exc:
            print(f"[WARN] {mol}: failed ({exc})")
            fail += 1
    print(f"[DONE] success={ok}, failed={fail}")


def main() -> None:
    ap = argparse.ArgumentParser(description="Extract Gaussian optimized structures into Octopus structure.xyz")
    ap.add_argument("--gaussian_log", default=None, help="Gaussian .log/.out file")
    ap.add_argument("--out_xyz", default=None, help="Target Octopus structure.xyz path")
    ap.add_argument("--comment", default="optimized structure from Gaussian", help="XYZ comment line")
    ap.add_argument("--mapping_csv", default=None, help="CSV with columns gaussian_log, octopus_structure, molecule")
    args = ap.parse_args()

    if args.mapping_csv:
        run_batch(Path(args.mapping_csv))
        return

    if not args.gaussian_log or not args.out_xyz:
        raise SystemExit("Provide either --mapping_csv, or both --gaussian_log and --out_xyz.")

    run_single(Path(args.gaussian_log), Path(args.out_xyz), args.comment)


if __name__ == "__main__":
    main()

