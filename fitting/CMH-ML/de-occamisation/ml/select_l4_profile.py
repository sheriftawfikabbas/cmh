"""Lock a full-Cu-profile L4 using only converged Cu/NMR training runs."""

import argparse
import json
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "cmh_ml_v1" / "profile_l4"
LIMIT = 1.0


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--results-dir", type=Path, default=OUT)
    args = parser.parse_args()
    out = args.results_dir
    candidates = []
    for path in sorted(out.glob("profile_r*.json")):
        row = json.loads(path.read_text())
        z = row["best"]["z"]
        residuals = {key: abs(float(z[key]))
                     for key in ("d1H", "d13C", "wire")}
        diag = row["best"]["diag"]
        kernel_state = [float(diag[key]) for key in ("k1_pm", "k2_pm", "lam")]
        kernel_state.extend(float(value) for value in diag["coeff"])
        converged = bool(row["optimizer_result"]["success"])
        candidates.append(dict(
            tag=path.stem,
            model=row["model"],
            forward_contract=row.get("forward_contract"),
            seed=int(row["seed"]),
            strength=float(row["regularisation_strength"]),
            target_loss=float(row["best"]["target_loss"]),
            wire_z2=row["best"].get("wire_z2"),
            regularity=float(row["best"]["regularity"]["total"]),
            field_ratio=[float(row["best"]["regularity"]["ratio_min"]),
                         float(row["best"]["regularity"]["ratio_max"])],
            residuals=residuals,
            kernel_state=kernel_state,
            converged=converged,
            passes=converged and all(v <= LIMIT for v in residuals.values())))
    if len({row["forward_contract"] for row in candidates}) > 1:
        raise SystemExit("refusing to mix incompatible forward models in selection")
    passing = [row for row in candidates if row["passes"]]
    if not passing:
        raise SystemExit("no converged profile-L4 run satisfies the one-sigma gate")

    def equivalent(a, b):
        return all(abs(x - y) <= 1e-7 * max(1.0, abs(x))
                   for x, y in zip(a["kernel_state"], b["kernel_state"]))

    distinct = []
    for row in sorted(passing, key=lambda item: (item["strength"],
                                                item["target_loss"],
                                                item["tag"])):
        if not any(equivalent(row, previous) for previous in distinct):
            distinct.append(row)
    strongest = max(row["strength"] for row in distinct)
    chosen = min((row for row in distinct if row["strength"] == strongest),
                 key=lambda row: (row["target_loss"], row["tag"]))
    shutil.copy2(out / f"{chosen['tag']}.pt", out / "l4_selected.pt")
    selection = dict(
        model=candidates[0]["model"],
        forward_contract=candidates[0]["forward_contract"],
        status="selected without GNR in objective or numerical selection",
        criterion="largest converged parameter-distinct regularisation "
                  "improvement for which |z| <= 1 for 1H NMR, 13C NMR, and "
                  "full-kernel Cu; lowest target loss among independent seeds "
                  "at that strength; numerically identical states collapsed",
        trainable_parameters=9,
        n_basis=6,
        selection_inputs=["benzene 1H NMR", "benzene 13C NMR",
                          "full-kernel Cu particle-lattice profile",
                          "field-coefficient regularity"],
        explicitly_excluded=["graphene nanoribbon fields",
                             "GNR/Biot-Savart ratios", "magnetisability"],
        selected=chosen, candidates=candidates)
    (out / "l4_selected.json").write_text(json.dumps(selection, indent=1))
    print(json.dumps(selection, indent=1))


if __name__ == "__main__":
    main()
