"""Redesigned L4 with a smooth minimax bound on its field coefficient.

This wrapper reuses the Cu/NMR L-BFGS fitter but replaces the average H1
regularizer by a differentiable approximation to max[c(s)/c_L1(s)].  A small
slope term prevents a narrow peak from moving between grid points, and a
positivity barrier prevents field reversal.  No GNR quantity is loaded.
"""

import argparse
from pathlib import Path

import numpy as np
import torch

import fit_kernel_field_l4 as base
from kernel_net import DEVICE, F64, U_HI, U_LO


DEFAULT_OUTPUT_SUBDIR = "peak_fixed_l4"


def peak_regularity(kernel, n_grid=193):
    u = torch.linspace(1e-4, 1.0 - 1e-4, n_grid, dtype=F64,
                       device=DEVICE, requires_grad=True)
    s = torch.exp(torch.as_tensor(U_LO, dtype=F64, device=DEVICE)
                  + u * (U_HI - U_LO))
    c = base.radial_coefficient(kernel.b, s)
    c0 = base.radial_coefficient(kernel.b0, s)
    ratio = c / c0
    slope = torch.autograd.grad(ratio.sum(), u, create_graph=True)[0]
    beta = 24.0
    # Subtract log(N)/beta so a constant ratio maps to that same constant.
    soft_peak = (torch.logsumexp(beta * ratio, dim=0)
                 - np.log(n_grid)) / beta
    slope2 = torch.mean(slope * slope)
    positivity = torch.mean(torch.relu(0.05 - ratio) ** 2)
    total = (soft_peak + 0.0025 * kernel.width ** 2 * slope2
             + 100.0 * positivity)
    return total, dict(amplitude=soft_peak, slope=slope2,
                       positivity=positivity,
                       ratio_min=ratio.min(), ratio_max=ratio.max())


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--basis", type=int, default=6)
    parser.add_argument("--anchor", choices=base.ANCHORS, default="joint")
    parser.add_argument("--strength", type=float, required=True)
    parser.add_argument("--seed", type=int, default=3)
    parser.add_argument("--maxiter", type=int, default=100)
    parser.add_argument("--tag", required=True)
    parser.add_argument("--init", type=Path, required=True)
    parser.add_argument("--freeze-anchor", action="store_true")
    parser.add_argument("--fixed-anchor", type=float, nargs=3,
                        metavar=("K1_PM", "K2_PM", "LAMBDA"))
    parser.add_argument("--zero-coeff", action="store_true")
    parser.add_argument("--coeff-bound", type=float, default=20.0)
    parser.add_argument("--output-subdir", default=DEFAULT_OUTPUT_SUBDIR,
                        help="result directory below results/cmh_ml_v1")
    args = parser.parse_args()

    base.OUT = (base.DEOCCAM_ROOT / "results" / "cmh_ml_v1" /
                args.output_subdir)
    base.MODEL_NAME = "L4 peak-field-coefficient kernel"
    base.REGULARIZER_NAME = "smooth peak field-coefficient regularisation"
    base.SELECTION_INPUTS = ("benzene 1H NMR", "benzene 13C NMR", "Cu wire",
                             "peak field-coefficient regularity")
    base.field_regularity = peak_regularity
    base.fit(args.basis, args.anchor, args.strength, args.seed, args.maxiter,
             args.tag, args.init, args.freeze_anchor, args.fixed_anchor,
             args.zero_coeff, args.coeff_bound)


if __name__ == "__main__":
    main()
