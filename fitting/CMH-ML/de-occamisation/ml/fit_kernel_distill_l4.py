"""Fit a C3-smooth, six-coefficient L4 derivative surrogate of L2.

L2 is the teacher because it is the preceding flexible CMH-ML kernel.  The
regularizer compares the radial field coefficient and its log-distance slope;
it contains no graphene-nanoribbon geometry or observable.  The L2 anchor is
fixed, so L4 learns only a compact smooth interior deformation while retaining
the Cu/NMR one-sigma selection gate.
"""

import argparse
from pathlib import Path

import torch

import fit_kernel_field_l4 as base
from kernel_net import DEVICE, F64, U_HI, U_LO


OUT = base.DEOCCAM_ROOT / "results" / "cmh_ml_v1" / "distilled_l4"
TEACHER = None


def teacher_regularity(kernel, n_grid=257):
    x = torch.linspace(1e-4, 1.0 - 1e-4, n_grid, dtype=F64,
                       device=DEVICE, requires_grad=True)
    s = torch.exp(torch.as_tensor(U_LO, dtype=F64, device=DEVICE)
                  + x * (U_HI - U_LO))
    c = base.radial_coefficient(kernel.b, s)
    ct = base.radial_coefficient(TEACHER.b, s)
    ratio = c / ct
    log_ratio = torch.log(torch.clamp(ratio, min=1e-8))
    slope = torch.autograd.grad(log_ratio.sum(), x, create_graph=True)[0]
    amplitude = torch.mean(log_ratio * log_ratio)
    roughness = torch.mean(slope * slope)
    positivity = torch.mean(torch.relu(0.02 - ratio) ** 2)
    total = (amplitude + 0.10 * kernel.width ** 2 * roughness
             + 100.0 * positivity)
    return total, dict(amplitude=amplitude, slope=roughness,
                       positivity=positivity,
                       ratio_min=ratio.min(), ratio_max=ratio.max())


def main():
    global TEACHER
    parser = argparse.ArgumentParser()
    parser.add_argument("--basis", type=int, default=6)
    parser.add_argument("--strength", type=float, required=True)
    parser.add_argument("--seed", type=int, default=3)
    parser.add_argument("--maxiter", type=int, default=140)
    parser.add_argument("--tag", required=True)
    parser.add_argument("--init", type=Path, required=True)
    parser.add_argument("--zero-coeff", action="store_true")
    parser.add_argument("--coeff-bound", type=float, default=20.0)
    args = parser.parse_args()

    # Import here to keep the base fitter independent of the application
    # loader and freeze every teacher parameter before building derivatives.
    import sys
    sys.path.insert(0, str(base.DEOCCAM_ROOT))
    from plasma_kernel import load_net
    TEACHER, k1, k2, lam = load_net("L2")
    TEACHER.eval()
    for parameter in TEACHER.parameters():
        parameter.requires_grad_(False)

    base.OUT = OUT
    base.MODEL_NAME = "L4 C3-smooth six-coefficient L2 derivative surrogate"
    base.REGULARIZER_NAME = "L2 field-coefficient distillation"
    base.SELECTION_INPUTS = ("benzene 1H NMR", "benzene 13C NMR", "Cu wire",
                             "frozen L2 field coefficient")
    base.field_regularity = teacher_regularity
    base.fit(args.basis, "joint", args.strength, args.seed, args.maxiter,
             args.tag, args.init, True, (k1, k2, lam), args.zero_coeff,
             args.coeff_bound)


if __name__ == "__main__":
    main()
