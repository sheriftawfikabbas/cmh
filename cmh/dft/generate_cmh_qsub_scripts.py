#!/usr/bin/env python3
"""Generate CMH qsub scripts for every Octopus td.* output step."""

from __future__ import annotations

import argparse
import stat
import sys
from pathlib import Path


DEFAULT_SAMPLES_DIR = Path("octopus_10p1_samples")
DEFAULT_OUT_DIR_NAME = "cmh_npz"


def td_sort_key(path: Path) -> tuple[int, str]:
    suffix = path.name.removeprefix("td.")
    try:
        return int(suffix), path.name
    except ValueError:
        return sys.maxsize, path.name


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
            "Generate one run_qsub_cmh-style PBS script for each td.* directory "
            "under octopus_10p1_samples/MOLECULE/td/output_iter/."
        )
    )
    parser.add_argument(
        "molecule",
        help="Molecule subfolder under octopus_10p1_samples, e.g. 02_benzene_C6H6",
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
        "--out-dir",
        type=Path,
        default=None,
        help=(
            "Directory for generated NPZ outputs "
            "(default: <molecule>/td/cmh_npz)"
        ),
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
    parser.add_argument("--queue", default="express")
    parser.add_argument("--walltime", default="5:00:00")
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


def main() -> int:
    args = parse_args()

    molecule_dir = args.samples_dir / args.molecule
    output_iter_dir = molecule_dir / "td" / "output_iter"
    run_dir = args.run_dir or Path(__file__).resolve().parent
    out_dir = args.out_dir or (molecule_dir / "td" / DEFAULT_OUT_DIR_NAME)

    if not molecule_dir.is_dir():
        print(f"error: molecule directory does not exist: {molecule_dir}", file=sys.stderr)
        return 2
    if not output_iter_dir.is_dir():
        print(f"error: output_iter directory does not exist: {output_iter_dir}", file=sys.stderr)
        return 2

    step_dirs = sorted(
        (path for path in output_iter_dir.iterdir() if path.is_dir() and path.name.startswith("td.")),
        key=td_sort_key,
    )
    if not step_dirs:
        print(f"error: no td.* directories found in {output_iter_dir}", file=sys.stderr)
        return 2

    print(f"Found {len(step_dirs)} td.* directories in {output_iter_dir}")
    print(f"Qsub scripts: {run_dir}")
    print(f"NPZ outputs:   {out_dir}")

    if args.dry_run:
        first = step_dirs[0].name
        last = step_dirs[-1].name
        print(f"Dry run: would generate {len(step_dirs)} scripts ({first} ... {last})")
        return 0

    run_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    written = 0
    skipped = 0
    for step_dir in step_dirs:
        step_id = step_dir.name.removeprefix("td.")
        script_path = run_dir / f"{args.script_prefix}_{step_id}"
        out_npz = out_dir / f"{args.out_prefix}_{step_id}.npz"

        if script_path.exists() and not args.overwrite:
            skipped += 1
            continue

        script_path.write_text(qsub_text(step_dir, out_npz, args), encoding="utf-8")
        current_mode = script_path.stat().st_mode
        script_path.chmod(current_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
        written += 1

    print(f"Wrote {written} scripts; skipped {skipped} existing scripts")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
