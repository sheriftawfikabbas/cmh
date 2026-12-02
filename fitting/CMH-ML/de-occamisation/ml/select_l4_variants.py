"""Select the registered canonical-curl L4 using only 30/15 nm Cu and NMR."""

import argparse
import importlib
import json
import shutil
from pathlib import Path

import numpy as np
import torch

from kernel_net import DEVICE, F64
from wire_profile_l4 import CuWireProfile, radial_coefficient

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "cmh_ml_v1" / "profile_curl_l4"
RESULTS = ROOT / "results" / "cmh_ml_v1"
WIRE_REFERENCES = (ROOT.parent / "cmh2_v1_divergence-free" / "validation" /
                   "kappa_refit" / "wire_profiles.json")
CONTRACT = "exterior-curl NMR; two-sided absolute Cu wire_z2"
EXPECTED = (
    *(f"c3_r{strength}_s{seed}" for strength in (0, 15) for seed in (7, 11)),
    *(f"c30_r{strength}_s{seed}" for strength in (0, 15) for seed in (7, 11)),
    *(f"s30_r{strength}_s{seed}" for strength in (0, 15) for seed in (7, 11)),
    *(f"ps_{anchor}_s{seed}" for anchor in ("joint", "macro")
      for seed in (7, 11)),
    "rt_joint_r30_s7", "rt_joint_r100_s7",
    "rt_macro_r30_s11", "rt_macro_r100_s11",
)
NESTED_ZERO = {"a_c", "a_i", "alpha_raw"}


def load_run(out, tag):
    return json.loads((out / f"{tag}.json").read_text())


def reconstruct_kernel(record, state_path=None):
    recipe = record["kernel_reconstruction"]
    module = importlib.import_module(recipe["module"])
    cls = getattr(module, recipe["class_name"])
    kernel = cls(**recipe["constructor_kwargs"])
    if state_path is None:
        raise ValueError("a state path is required")
    state = torch.load(state_path, map_location=DEVICE, weights_only=True)
    kernel.load_state_dict(state)
    return kernel


def response_diagnostics(kernel):
    knots = [10e-9, torch.exp(kernel.log_k2).item() * 1e-12]
    grid = torch.logspace(-15.0, -3.0, 801, dtype=F64, device=DEVICE)
    knots = torch.as_tensor(knots, dtype=F64, device=DEVICE)
    offsets = torch.tensor([1.0 - 1e-6, 1.0, 1.0 + 1e-6],
                           dtype=F64, device=DEVICE)
    distances = torch.cat((grid, (knots[:, None] * offsets).reshape(-1)))
    distances = torch.unique(distances).requires_grad_(True)
    b = kernel.b(distances)
    curl = radial_coefficient(kernel.b, distances)
    return dict(finite=bool(torch.isfinite(b).all() and
                            torch.isfinite(curl).all()),
                b_min=float(b.min().detach()),
                curl_min=float(curl.min().detach()),
                samples=int(distances.numel()),
                radial_min_m=float(distances.min().detach()),
                radial_max_m=float(distances.max().detach()))


def reference_row(radius):
    rows = json.loads(WIRE_REFERENCES.read_text())["results"]
    matches = [row for row in rows if int(row["R"]) == int(radius)]
    if len(matches) != 1:
        raise ValueError(f"expected one saved Cu profile for R={radius}")
    return matches[0]


def use_saved_reference(profile, radius):
    row = reference_row(radius)
    expected_x = np.asarray(row["observation_x_nm"], dtype=float) * 1e-9
    actual_x = profile.observation_x.detach().cpu().numpy()
    relative_x = float(np.max(np.abs(actual_x - expected_x))
                       / np.max(np.abs(expected_x)))
    if relative_x > 1e-10:
        raise ValueError(f"operator/reference observation mismatch: {relative_x}")
    profile.reference = torch.as_tensor(row["BS_field_T"], dtype=F64,
                                        device=DEVICE)
    profile.norm2 = (profile.reference * profile.reference).sum()
    return relative_x


def score_width(record, state_path, radius, tag):
    operator = RESULTS / "exact_cu_operators" / f"R{radius}" / f"{tag}.npz"
    kernel = reconstruct_kernel(record, state_path)
    profile = CuWireProfile(operator)
    x_error = use_saved_reference(profile, radius)
    cost = float(profile.cost(kernel).detach())
    fine = CuWireProfile(operator, n_quad=384)
    use_saved_reference(fine, radius)
    fine_cost = float(fine.cost(kernel).detach())
    extended = CuWireProfile(operator, s_max=2e-3)
    use_saved_reference(extended, radius)
    extended_cost = float(extended.cost(kernel).detach())
    return dict(radius=radius,
                relative_rms=cost ** 0.5,
                cost=cost,
                cost_ref=profile.cost_ref,
                quadrature_relative=abs(cost - fine_cost) / fine_cost,
                cutoff_relative=abs(cost - extended_cost) / extended_cost,
                observation_relative_error=x_error,
                response=response_diagnostics(kernel))


def wall_reasons(record):
    reasons = []
    for check in record.get("parameter_wall_checks", {}).get("parameters", []):
        name = check["parameter"].split("[")[0]
        if name in NESTED_ZERO and check["at_lower"]:
            continue
        if check["at_lower"] or check["at_upper"]:
            reasons.append(f"wall-pinned parameter {check['parameter']}")
    return reasons


def training_reasons(record):
    reasons = []
    if record.get("forward_contract") != CONTRACT:
        reasons.append("incompatible forward contract")
    if not record["optimizer_result"]["success"]:
        reasons.append("optimiser did not converge")
    residuals = record["best"]["z"]
    for name in ("d1H", "d13C"):
        if abs(residuals[name]) > 1.0:
            reasons.append(f"{name} exceeds one sigma")
    if abs(record["best"]["wire_z2"]) > 1.0:
        reasons.append("30 nm Cu residual exceeds one sigma")
    reasons.extend(wall_reasons(record))
    return reasons


def candidate_record(record, state_path, tag):
    reasons = training_reasons(record)
    training = score_width(record, state_path, 200, tag)
    exact_wire_z2 = (training["cost"] - training["cost_ref"]) / training["cost_ref"]
    if abs(exact_wire_z2) > 1.0:
        reasons.append("exact 30 nm Cu residual exceeds one sigma")
    width = score_width(record, state_path, 100, tag)
    response = width["response"]
    if not response["finite"]:
        reasons.append("non-finite radial response")
    if response["b_min"] < 0.0:
        reasons.append("negative radial kernel")
    if response["curl_min"] < 0.0:
        reasons.append("negative canonical field coefficient")
    for name in ("quadrature_relative", "cutoff_relative"):
        if width[name] >= 2e-5:
            reasons.append(f"failed {name}")
    return dict(model=record["model"], variant=record.get("variant"),
                kernel_class=record["kernel_class"],
                trainable_parameters=record["trainable_parameters"],
                target_loss=record["best"]["target_loss"],
                residuals=record["best"]["z"],
                wire_z2_30=record["best"]["wire_z2"],
                wire_z2_exact_30=exact_wire_z2,
                optimizer_result=record["optimizer_result"],
                eligible=not reasons, exclusion_reasons=reasons,
                cu30=training, cu15=width)


def choose(candidates):
    eligible = [row for row in candidates if row["eligible"]]
    if not eligible:
        return None
    ranked = sorted(eligible, key=lambda row: row["cu15"]["relative_rms"])
    best = ranked[0]
    best_cost = best["cu15"]["relative_rms"]
    tied = []
    for row in ranked:
        tolerance = max(1e-4, row["cu15"]["quadrature_relative"],
                        row["cu15"]["cutoff_relative"],
                        best["cu15"]["quadrature_relative"],
                        best["cu15"]["cutoff_relative"])
        relative_difference = ((row["cu15"]["relative_rms"] - best_cost)
                               / best_cost)
        if relative_difference <= tolerance:
            tied.append(row)
    return min(tied, key=lambda row: (row["trainable_parameters"],
                                      row["target_loss"], row["tag"]))


def select(out):
    expected_paths = [out / f"{tag}.json" for tag in EXPECTED]
    missing = [path.name for path in expected_paths if not path.exists()]
    if missing:
        raise SystemExit(f"registered campaign incomplete; missing {missing}")
    candidates = []
    for tag in EXPECTED:
        record = load_run(out, tag)
        row = candidate_record(record, out / f"{tag}.pt", tag)
        row["tag"] = tag
        candidates.append(row)
        print(f"{tag:22s} eligible={row['eligible']} "
              f"RMS15={row['cu15']['relative_rms']:.8g} "
              f"{'; '.join(row['exclusion_reasons'])}", flush=True)
    chosen = choose(candidates)
    if chosen is None:
        report = dict(status="no eligible canonical-curl L4 candidate",
                      candidates=candidates)
        (out / "eligibility_report.json").write_text(json.dumps(report, indent=1))
        raise SystemExit("no candidate passed the locked protocol")
    chosen_tag = chosen["tag"]
    shutil.copy2(out / f"{chosen_tag}.pt", out / "l4_selected.pt")
    source = load_run(out, chosen_tag)
    lock = dict(model=source["model"], variant=source.get("variant"),
                forward_contract=CONTRACT,
                status="selected without GNR in objective or numerical selection",
                criterion="minimum eligible 15 nm Cu relative RMS; numerical "
                          "ties by fewer trainable parameters, training loss, tag",
                selection_inputs=["benzene 1H NMR", "benzene 13C NMR",
                                  "30 nm Cu training", "15 nm Cu selection"],
                explicitly_excluded=["graphene nanoribbon fields",
                                     "GNR/Biot-Savart ratios", "45 nm Cu"],
                n_basis=source["n_basis"],
                kernel_reconstruction=source["kernel_reconstruction"],
                selected=chosen, candidates=candidates)
    (out / "l4_selected.json").write_text(json.dumps(lock, indent=1))
    print(f"selected {chosen_tag}: RMS15={chosen['cu15']['relative_rms']:.9g}")
    return lock


def final45(out):
    lock_path = out / "l4_selected.json"
    lock = json.loads(lock_path.read_text())
    if lock["status"] != "selected without GNR in objective or numerical selection":
        raise SystemExit("15 nm selection is not locked")
    tag = lock["selected"]["tag"]
    record = load_run(out, tag)
    score = score_width(record, out / "l4_selected.pt", 300, tag)
    report = dict(model=lock["model"], tag=tag,
                  status="post-selection untouched Cu validation",
                  selection_lock=str(lock_path), cu45=score,
                  explicitly_excluded_from_selection=["45 nm Cu", "all GNR data"])
    (out / "cu45_holdout.json").write_text(json.dumps(report, indent=1))
    print(json.dumps(report, indent=1))
    return report


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--results-dir", type=Path, default=OUT)
    parser.add_argument("--final45", action="store_true")
    args = parser.parse_args()
    if args.final45:
        final45(args.results_dir)
    else:
        select(args.results_dir)


if __name__ == "__main__":
    main()
