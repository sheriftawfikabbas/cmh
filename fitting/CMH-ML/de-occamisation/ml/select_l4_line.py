"""Lock generic-line-constrained L4 without using GNR in selection."""

import json
import shutil
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "cmh_ml_v1" / "line_fixed_l4"


def main():
    candidates = []
    for path in sorted(OUT.glob("line_r*.json")):
        row = json.loads(path.read_text())
        z = row["best"]["z"]
        residuals = {key: abs(float(z[key]))
                     for key in ("d1H", "d13C", "wire")}
        reg = row["best"]["regularity"]
        candidates.append(dict(
            tag=path.stem,
            strength=float(row["regularisation_strength"]),
            target_loss=float(row["best"]["target_loss"]),
            regularity=float(reg["total"]),
            line_ratio=[float(reg["ratio_min"]), float(reg["ratio_max"])],
            field_ratio=[float(reg["field_ratio_min"]),
                         float(reg["field_ratio_max"])],
            residuals=residuals,
            passes=all(v <= 1.0 for v in residuals.values())))
    passing = [row for row in candidates if row["passes"]]
    if not passing:
        raise SystemExit("no line-constrained L4 run satisfies the one-sigma gate")
    chosen = max(passing, key=lambda row: row["strength"])
    shutil.copy2(OUT / f"{chosen['tag']}.pt", OUT / "l4_selected.pt")
    selection = dict(
        model="L4, frozen-L1-anchor generic-line-response constraint",
        status="selected without GNR in objective or numerical selection",
        criterion="largest generic-line regularisation strength for which "
                  "|z| <= 1 for 1H NMR, 13C NMR, and Cu wire",
        fixed_anchor=dict(k1_pm=7.4517662320708045,
                          k2_pm=7.25535277380179,
                          lambda_value=2.7773564180352097),
        trainable_parameters=6,
        selection_inputs=["benzene 1H NMR", "benzene 13C NMR", "Cu wire",
                          "generic line-source response"],
        explicitly_excluded=["graphene nanoribbon fields", "magnetisability"],
        selected=chosen, candidates=candidates)
    (OUT / "l4_selected.json").write_text(json.dumps(selection, indent=1))
    print(json.dumps(selection, indent=1))


if __name__ == "__main__":
    main()
