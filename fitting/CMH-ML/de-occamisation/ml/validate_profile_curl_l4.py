"""Validate the canonical-curl L4 on real NMR/Cu data without GNR input."""

import argparse
import json
from pathlib import Path

import torch

from kernel_forward import NMR_TABLES
from kernel_net import DEVICE, F64
from kernel_positive_sector_l4 import PositiveSectorKernelL4
from kernel_running_tail_l4 import KernelRunningTailL4
from kernel_smooth import KernelSmooth
from train_kernel_smooth import ANCHORS, CHANNELS
from wire_profile_l4 import ProfileKernelForward

ROOT = Path(__file__).resolve().parents[1]
TOLERANCE = 5e-3
STEP = 1e-5


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--variant", choices=("C3", "PS", "RT"), default="C3")
    args = parser.parse_args()
    if args.variant == "C3":
        kernel = KernelSmooth(anchor=ANCHORS["joint"])
        with torch.no_grad():
            kernel.coeff.copy_(torch.linspace(-0.2, 0.3, kernel.n_basis,
                                             dtype=F64, device=DEVICE))
    elif args.variant == "PS":
        kernel = PositiveSectorKernelL4(anchor=ANCHORS["joint"],
                                        a_c=0.8, a_i=1.3)
    else:
        kernel = KernelRunningTailL4(anchor=ANCHORS["joint"],
                                     alpha_raw=0.3, R_run_m=100e-9)
    out = ROOT / "results" / "cmh_ml_v1" / "ml" / (
        "profile_curl_l4_validation.json" if args.variant == "C3"
        else f"profile_{args.variant.lower()}_curl_l4_validation.json")
    forward = ProfileKernelForward(kernel)
    loss, _, _, aux = forward.loss_terms(CHANNELS)
    loss.backward()
    forward.accumulate_nmr_grads(aux)
    analytic = torch.cat([p.grad.detach().reshape(-1) for p in kernel.parameters()])
    d1h, d13c = forward.nmr_shifts()
    parameters = []
    for name, parameter in kernel.named_parameters():
        for index in range(parameter.numel()):
            label = name if parameter.numel() == 1 else f"{name}[{index}]"
            parameters.append((label, parameter, index))

    def value():
        total, _, _, _ = forward.loss_terms(CHANNELS)
        return float(total.detach())

    rows = []
    for (name, parameter, index), exact in zip(parameters, analytic):
        original = float(parameter.detach().reshape(-1)[index])
        with torch.no_grad():
            parameter.reshape(-1)[index] = original + STEP
        plus = value()
        with torch.no_grad():
            parameter.reshape(-1)[index] = original - STEP
        minus = value()
        with torch.no_grad():
            parameter.reshape(-1)[index] = original
        finite_difference = (plus - minus) / (2 * STEP)
        exact = float(exact)
        absolute_error = abs(exact - finite_difference)
        relative_error = absolute_error / max(abs(finite_difference), 1e-10)
        rows.append(dict(parameter=name, analytic=exact,
                         central_difference=finite_difference,
                         absolute_error=absolute_error,
                         relative_error=relative_error))
        print(f"{name:10s} analytic {exact:15.8g} FD {finite_difference:15.8g} "
              f"relative {relative_error:9.3g}", flush=True)

    worst = max(row["relative_error"] for row in rows)
    record = dict(
        model=f"canonical-curl profile L4 {args.variant}",
        kernel_class=type(kernel).__name__,
        forward_contract=forward.forward_contract,
        nmr_tables=[str(NMR_TABLES / name) for name in
                    ("benzene_pcm_screened_table_p1_l3_s0k38.npz",
                     "tms_pcm_screened_table_p1_l3_s0k38.npz")],
        fitted_channels=list(CHANNELS),
        explicitly_excluded=["graphene nanoribbon fields",
                             "GNR/Biot-Savart ratios"],
        nmr_shifts_ppm={"d1H": float(d1h), "d13C": float(d13c)},
        target_loss=float(loss.detach()),
        wire_z2=float(forward.wire_z2().detach()),
        finite_difference_step=STEP,
        tolerance=TOLERANCE,
        max_relative_error=worst,
        gradients=rows,
        success=worst < TOLERANCE)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(record, indent=1))
    print(f"max relative error {worst:.6g}; success={record['success']}")
    print("wrote", out)
    if not record["success"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
