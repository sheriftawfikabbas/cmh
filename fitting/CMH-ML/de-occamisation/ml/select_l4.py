"""Lock L4 from its Cu-wire/NMR regularisation path before GNR evaluation."""

import json
import shutil
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "cmh_ml_v1" / "smooth_l4"
LIMIT = 1.0


def main():
    candidates = []
    for path in sorted(OUT.glob("l4_r*.json")):
        row = json.loads(path.read_text())
        z = row["best"]["z"]
        residuals = {key: abs(float(z[key]))
                     for key in ("d1H", "d13C", "wire")}
        row_summary = dict(tag=path.stem,
                           strength=float(row["regularisation_strength"]),
                           target_loss=float(row["best"]["target_loss"]),
                           regularity=float(row["best"]["regularity"]["total"]),
                           residuals=residuals,
                           passes=all(v <= LIMIT for v in residuals.values()))
        candidates.append(row_summary)
    passing = [row for row in candidates if row["passes"]]
    if not passing:
        raise SystemExit("no L4 run satisfies the predeclared one-sigma gate")
    chosen = max(passing, key=lambda row: row["strength"])
    src = OUT / f"{chosen['tag']}.pt"
    shutil.copy2(src, OUT / "l4_selected.pt")
    selection = dict(model="L4", status="locked before GNR evaluation",
                     criterion="largest regularisation strength for which "
                               "|z| <= 1 for 1H NMR, 13C NMR, and Cu wire",
                     selection_inputs=["benzene 1H NMR", "benzene 13C NMR",
                                       "Cu wire", "kernel Sobolev regularity"],
                     explicitly_excluded=["graphene nanoribbon fields",
                                          "magnetisability"],
                     selected=chosen, candidates=candidates)
    (OUT / "l4_selected.json").write_text(json.dumps(selection, indent=1))
    print(json.dumps(selection, indent=1))


if __name__ == "__main__":
    main()
