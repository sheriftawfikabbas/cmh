"""Check dense L4 Cu operators against established scalar-CMH field rows."""

import argparse
import json
from pathlib import Path

import numpy as np
import torch

from kernel_net import DEVICE, F64
from wire_profile_l4 import CuWireProfile, build_operator
import wire_lattice as wire

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results" / "cmh_ml_v1"
REFERENCE = (ROOT.parent / "cmh2_v1_divergence-free" / "validation" /
             "kappa_refit" / "wire_profiles.json")
OUT = RESULTS / "ml" / "l4_cu_operator_validation.json"
RMS_TOLERANCE = 1e-4


class TailKernel:
    def __init__(self, kappa_pm):
        self.k1 = kappa_pm * 1e-12
        self.log_k2 = torch.tensor(np.log(kappa_pm), dtype=F64, device=DEVICE)

    def b(self, s):
        return self.k1 / s


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--radii", type=int, nargs="+", default=[100, 200, 300])
    args = parser.parse_args()
    saved = json.loads(REFERENCE.read_text())["results"]
    records = []
    for radius in args.radii:
        row = next(row for row in saved if int(row["R"]) == radius)
        nk = 1024 if radius == 200 else 512
        table = wire.prepare_tables(radius, nk, include_sampled=False)
        for label, kappa, field_key, section in (
                ("common", 1.4357027503708346, "CMH2_field_T", "cmh2"),
                ("previous", 6.31, "previous_calibration_field_T",
                 "previous_calibration")):
            path = (RESULTS / "exact_cu_operators" / f"R{radius}" /
                    f"scalar_{label}.npz")
            build_operator(path, radius=radius, nk=nk,
                           k2_points_pm=[kappa], table=table)
            profile = CuWireProfile(path)
            kernel = TailKernel(kappa)
            actual = profile.field(kernel).detach().cpu().numpy()
            expected = np.asarray(row[field_key])
            field_relative = float(np.linalg.norm(actual - expected)
                                   / np.linalg.norm(expected))
            difference = actual - np.asarray(row["BS_field_T"])
            rms = float(np.linalg.norm(difference) / np.linalg.norm(
                np.asarray(row["BS_field_T"])))
            expected_rms = float(row[section]["relative_rms_error"])
            rms_relative = abs(rms - expected_rms) / expected_rms
            record = dict(radius=radius, calibration=label,
                          kappa_pm=kappa,
                          field_relative_error=field_relative,
                          relative_rms=rms,
                          saved_relative_rms=expected_rms,
                          rms_relative_error=rms_relative,
                          success=rms_relative < RMS_TOLERANCE)
            records.append(record)
            print(f"R{radius} {label:8s}: field {field_relative:.3e}; "
                  f"RMS {rms:.10g} vs {expected_rms:.10g}; "
                  f"RMS relative error {rms_relative:.3e}", flush=True)
    success = all(row["success"] for row in records)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(dict(
        forward="exact full-kernel contraction of scalar Oseen profiles",
        receiver_scale="one exact solve per frozen scalar calibration",
        rms_relative_tolerance=RMS_TOLERANCE,
        success=success, rows=records), indent=1))
    print(f"operator validation success={success}; wrote {OUT}")
    if not success:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
