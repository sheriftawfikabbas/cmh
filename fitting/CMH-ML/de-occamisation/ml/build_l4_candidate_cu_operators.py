"""Build exact single-k2 Cu operators for frozen canonical-curl L4 candidates."""

import argparse
import json
from pathlib import Path

import numpy as np

from select_l4_variants import EXPECTED, OUT, RESULTS, load_run
from wire_profile_l4 import build_operator
import wire_lattice as wire


def build_candidate_operators(out, radius, tags):
    nk = 1024 if radius == 200 else 512
    table = wire.prepare_tables(radius, nk, include_sampled=False)
    root = RESULTS / "exact_cu_operators" / f"R{radius}"
    manifest = []
    for tag in tags:
        record = load_run(out, tag)
        k2_pm = float(record["best"]["diag"]["k2_pm"])
        path = root / f"{tag}.npz"
        if path.exists():
            with np.load(path) as saved:
                old_k2 = float(saved["k2_pm"][0])
                old_radius = int(saved["radius"])
                old_nk = int(saved["nk"])
            if (old_radius, old_nk) != (radius, nk):
                raise ValueError(f"geometry mismatch in existing {path}")
            if abs(old_k2 - k2_pm) > 1e-10 * max(1.0, abs(k2_pm)):
                raise ValueError(f"refusing to replace {path} for a different k2")
            print(f"reuse {tag} at k2={k2_pm:.10g} pm", flush=True)
        else:
            build_operator(path, radius=radius, nk=nk,
                           k2_points_pm=[k2_pm], table=table)
        manifest.append(dict(tag=tag, k2_pm=k2_pm, radius=radius, nk=nk,
                             operator=str(path)))
    manifest_path = root / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=1))
    print(f"wrote {manifest_path} for {len(tags)} exact candidate operators")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--results-dir", type=Path, default=OUT)
    parser.add_argument("--radius", type=int, choices=(100, 200, 300),
                        required=True)
    parser.add_argument("--tags", nargs="+")
    args = parser.parse_args()
    if args.tags:
        tags = args.tags
    elif args.radius == 300:
        lock = json.loads((args.results_dir / "l4_selected.json").read_text())
        tags = [lock["selected"]["tag"]]
    else:
        tags = list(EXPECTED)
    build_candidate_operators(args.results_dir, args.radius, tags)


if __name__ == "__main__":
    main()
