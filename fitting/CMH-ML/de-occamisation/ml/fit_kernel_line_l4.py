"""Fit L4 against Cu/NMR while regularising a generic line-source response.

The response constraint contains no ribbon geometry or ribbon observable.  It
acts on the Abel integral of the radial field coefficient

    R(rho) = rho^2/kappa_2 * integral_0^inf c(rho cosh u) du,

which equals one for the Biot--Savart/Oseen line kernel.  A positivity barrier
and a small log-distance roughness term constrain the underlying derivative
coefficient rather than allowing cancellations between sharp oscillations.
"""

import argparse
import math
from pathlib import Path

import numpy as np
import torch

import fit_kernel_field_l4 as base
from kernel_net import DEVICE, F64, U_HI, U_LO


OUT = base.DEOCCAM_ROOT / "results" / "cmh_ml_v1" / "line_fixed_l4"


def line_regularity(kernel, n_rho=41, n_u=257, n_local=193):
    rho = torch.exp(torch.linspace(np.log(5e-12), np.log(1e-8), n_rho,
                                   dtype=F64, device=DEVICE))
    # sech^2(u) makes the omitted Oseen tail below 10^-15 at u=18.
    u = torch.linspace(0.0, 18.0, n_u, dtype=F64, device=DEVICE)
    s = (rho[:, None] * torch.cosh(u)[None, :]).reshape(-1)
    s.requires_grad_(True)
    c = base.radial_coefficient(kernel.b, s).reshape(n_rho, n_u)
    integral = torch.trapezoid(c, u, dim=1)
    kappa2 = torch.exp(kernel.log_k2) * 1e-12
    line_ratio = rho * rho * integral / kappa2

    deviation = torch.sqrt((line_ratio - 1.0) ** 2 + 1e-12)
    beta = 24.0
    soft_deviation = (torch.logsumexp(beta * deviation, dim=0)
                      - math.log(n_rho)) / beta
    line_mse = torch.mean((line_ratio - 1.0) ** 2)

    x = torch.linspace(1e-4, 1.0 - 1e-4, n_local, dtype=F64,
                       device=DEVICE, requires_grad=True)
    sl = torch.exp(torch.as_tensor(U_LO, dtype=F64, device=DEVICE)
                   + x * (U_HI - U_LO))
    cl = base.radial_coefficient(kernel.b, sl)
    c0 = base.radial_coefficient(kernel.b0, sl)
    local_ratio = cl / c0
    slope = torch.autograd.grad(local_ratio.sum(), x, create_graph=True)[0]
    roughness = torch.mean(slope * slope)
    positivity = torch.mean(torch.relu(0.05 - local_ratio) ** 2)

    total = (soft_deviation + 0.05 * line_mse
             + 0.02 * kernel.width ** 2 * roughness
             + 100.0 * positivity)
    return total, dict(amplitude=soft_deviation, slope=roughness,
                       positivity=positivity,
                       ratio_min=line_ratio.min(),
                       ratio_max=line_ratio.max(),
                       line_mse=line_mse,
                       field_ratio_min=local_ratio.min(),
                       field_ratio_max=local_ratio.max())


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--basis", type=int, default=6)
    parser.add_argument("--anchor", choices=base.ANCHORS, default="joint")
    parser.add_argument("--strength", type=float, required=True)
    parser.add_argument("--seed", type=int, default=3)
    parser.add_argument("--maxiter", type=int, default=120)
    parser.add_argument("--tag", required=True)
    parser.add_argument("--init", type=Path, required=True)
    parser.add_argument("--freeze-anchor", action="store_true")
    parser.add_argument("--fixed-anchor", type=float, nargs=3,
                        metavar=("K1_PM", "K2_PM", "LAMBDA"))
    parser.add_argument("--zero-coeff", action="store_true")
    parser.add_argument("--coeff-bound", type=float, default=20.0)
    args = parser.parse_args()

    base.OUT = OUT
    base.MODEL_NAME = "L4 generic-line-response-constrained kernel"
    base.REGULARIZER_NAME = "generic line-response regularisation"
    base.SELECTION_INPUTS = ("benzene 1H NMR", "benzene 13C NMR", "Cu wire",
                             "generic line-source response")
    base.field_regularity = line_regularity
    base.fit(args.basis, args.anchor, args.strength, args.seed, args.maxiter,
             args.tag, args.init, args.freeze_anchor, args.fixed_anchor,
             args.zero_coeff, args.coeff_bound)


if __name__ == "__main__":
    main()
