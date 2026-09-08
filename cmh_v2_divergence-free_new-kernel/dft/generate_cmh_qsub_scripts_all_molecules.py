#!/usr/bin/env python3
"""Generate CMH qsub scripts for one td.* step across all molecules."""

from __future__ import annotations

import argparse
import stat
import sys
from pathlib import Path


DEFAULT_SAMPLES_DIR = Path("octopus_10p1_samples")
DEFAULT_OUT_DIR_NAME = "cmh_npz"


def normalize_td_step(value: str) -> str:
    value = value.strip()
    if not value:
        raise ValueError("empty td step")

    if value.startswith("td."):
        suffix = value.removeprefix("td.")
        if not suffix.isdigit():
            raise ValueError(f"td step must end with digits: {value}")
        return f"td.{int(suffix):07d}"

    if not value.isdigit():
        raise ValueError(f"td step must be an integer or td.XXXXXXX: {value}")
    return f"td.{int(value):07d}"


def qsub_text(step_dir: Path, out_npz: Path, args: argparse.Namespace) -> str:
    out_npz_biot = out_npz.with_name(out_npz.stem + "_biot.npz")
    return f"""#!/bin/bash
#PBS -P {args.project}
#PBS -q {args.queue}
#PBS -l walltime={args.walltime}
#PBS -l ncpus={args.ncpus}
#PBS -l mem={args.mem}
#PBS -l storage={args.storage}
#PBS -m {args.mail_events}
#PBS -l jobfs={args.jobfs}
#PBS -l wd

python3 {args.cmh_script} \\
    --kappa_m={args.kappa_m} \\
    --length_unit_to_m {args.length_unit_to_m} \\
    --r_core_bohr {args.r_core_bohr} \\
    --out_npz {out_npz.as_posix()} \\
    --compute_biot_savart \\
    --out_npz_biot {out_npz_biot.as_posix()} \\
    --step_dir {step_dir.as_posix()}/
"""


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Generate one run_qsub_cmh-style PBS script per molecule for one "
            "chosen td.* directory. If --td is omitted, the script asks for it."
        )
    )
    parser.add_argument(
        "--td",
        default=None,
        help="TD step number or name, e.g. 20 or td.0000020",
    )
    parser.add_argument(
        "--samples-dir",
        type=Path,
        default=DEFAULT_SAMPLES_DIR,
        help="Root samples directory (default: octopus_10p1_samples)",
    )
    parser.add_argument(
        "--run-dir",
        type=Path,
        default=None,
        help=(
            "Directory for generated qsub scripts "
            "(default: directory containing this generator)"
        ),
    )
    parser.add_argument(
        "--out-dir-name",
        default=DEFAULT_OUT_DIR_NAME,
        help="Per-molecule NPZ output directory under td/ (default: cmh_npz)",
    )
    parser.add_argument(
        "--script-prefix",
        default="run_qsub_cmh",
        help="Generated qsub script filename prefix (default: run_qsub_cmh)",
    )
    parser.add_argument(
        "--out-prefix",
        default="B_CMH_kappa10bohr_core15",
        help="Generated NPZ filename prefix (default: B_CMH_kappa10bohr_core15)",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Overwrite existing generated qsub scripts",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Print what would be generated without writing files",
    )

    parser.add_argument("--project", default="mo5")
    parser.add_argument("--queue", default="normal")
    parser.add_argument("--walltime", default="24:00:00")
    parser.add_argument("--ncpus", default="48")
    parser.add_argument("--mem", default="100GB")
    parser.add_argument("--storage", default="scratch/mo5+gdata/mo5")
    parser.add_argument("--mail-events", default="abe")
    parser.add_argument("--jobfs", default="200GB")

    parser.add_argument("--cmh-script", default="cmh_octopus.py")
    parser.add_argument("--kappa-m", default="5.637e-13")
    parser.add_argument("--length-unit-to-m", default="5.29177210903e-11")
    parser.add_argument("--r-core-bohr", default="1.5")
    return parser.parse_args()


def find_molecules(samples_dir: Path) -> list[Path]:
    return sorted(
        path for path in samples_dir.iterdir()
        if path.is_dir() and (path / "td" / "output_iter").is_dir()
    )


def main() -> int:
    args = parse_args()

    if args.td is None:
        args.td = input("Enter td step number, e.g. 20 for td.0000020: ")

    try:
        td_name = normalize_td_step(args.td)
    except ValueError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2

    if not args.samples_dir.is_dir():
        print(f"error: samples directory does not exist: {args.samples_dir}", file=sys.stderr)
        return 2

    molecule_dirs = find_molecules(args.samples_dir)
    if not molecule_dirs:
        print(f"error: no molecule folders with td/output_iter found in {args.samples_dir}", file=sys.stderr)
        return 2

    jobs: list[tuple[Path, Path, Path]] = []
    missing: list[Path] = []
    for molecule_dir in molecule_dirs:
        step_dir = molecule_dir / "td" / "output_iter" / td_name
        if not step_dir.is_dir():
            missing.append(molecule_dir)
            continue

        step_id = td_name.removeprefix("td.")
        run_dir = args.run_dir or Path(__file__).resolve().parent
        out_dir = molecule_dir / "td" / args.out_dir_name
        script_path = run_dir / f"{args.script_prefix}_{molecule_dir.name}_{step_id}"
        out_npz = out_dir / f"{args.out_prefix}_{step_id}.npz"
        jobs.append((step_dir, script_path, out_npz))

    print(f"Selected step: {td_name}")
    print(f"Found {len(molecule_dirs)} molecule folders")
    print(f"Ready to generate {len(jobs)} scripts")
    if missing:
        print(f"Skipping {len(missing)} molecules missing {td_name}:")
        for molecule_dir in missing:
            print(f"  {molecule_dir.name}")

    if not jobs:
        return 2

    if args.dry_run:
        print("Dry run: would generate:")
        for _, script_path, out_npz in jobs:
            print(f"  {script_path} -> {out_npz}")
        return 0

    written = 0
    skipped = 0
    for step_dir, script_path, out_npz in jobs:
        if script_path.exists() and not args.overwrite:
            skipped += 1
            continue

        script_path.parent.mkdir(parents=True, exist_ok=True)
        out_npz.parent.mkdir(parents=True, exist_ok=True)
        script_path.write_text(qsub_text(step_dir, out_npz, args), encoding="utf-8")
        current_mode = script_path.stat().st_mode
        script_path.chmod(current_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
        written += 1

    print(f"Wrote {written} scripts; skipped {skipped} existing scripts")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
