"""Fit the structural running-tail or positive-sector L4 radial kernels.

The fitted objective contains benzene 1H/13C NMR and the canonical-curl,
two-sided full-Cu-profile channel only.  There is no H1/field regulariser:
``strength=0`` and ``regularity_fn=None``.  Plasma, magnetisability, c6f6 and
GNR quantities are not fitted or used for selection.  Production artefacts
share ``results/cmh_ml_v1/profile_curl_l4`` but carry mandatory ``rt_`` or
``ps_`` prefixes so a multi-variant selector cannot confuse model classes.
"""

import argparse
from pathlib import Path

import fit_kernel_field_l4 as base
from kernel_positive_sector_l4 import PositiveSectorKernelL4
from kernel_running_tail_l4 import KernelRunningTailL4
from train_kernel_smooth import ANCHORS
from wire_profile_l4 import ProfileKernelForward

OUT = (base.DEOCCAM_ROOT / "results" / "cmh_ml_v1" / "profile_curl_l4")
VARIANT_CLASSES = {
    "RT": KernelRunningTailL4,
    "PS": PositiveSectorKernelL4,
}
MODEL_NAMES = {
    "RT": "L4 running-tail canonical-curl particle-CMH kernel",
    "PS": "L4 positive-sector canonical-curl particle-CMH kernel",
}
SELECTION_INPUTS = (
    "benzene 1H NMR", "benzene 13C NMR",
    "full-kernel Cu particle-lattice profile",
)
EXCLUDED_INPUTS = (
    "graphene nanoribbon fields", "GNR/Biot-Savart ratios",
    "magnetisability", "Zhang plasma", "c6f6",
)
SELECTION_DESCRIPTION = (
    "registered multi-variant rule: minimum eligible 15 nm Cu relative RMS "
    "after 30 nm Cu/NMR training gates; numerical ties by fewer trainable "
    "parameters, training loss, then tag; 45 nm Cu and all GNR data excluded"
)


def variant_kernel_configuration(variant, anchor, R_run_nm=100.0,
                                 alpha_raw=0.0):
    """Return a zero-argument factory and exact JSON-constructor kwargs.

    PS amplitudes deliberately have no CLI controls: their initial values are
    the constructor defaults.  They remain trainable kernel leaves, with the
    class-provided [0, 3] optimiser bounds.
    """
    if variant not in VARIANT_CLASSES:
        raise ValueError(f"unknown structural variant: {variant}")
    if variant == "RT":
        kwargs = dict(anchor=tuple(anchor), alpha_raw=float(alpha_raw),
                      R_run_m=float(R_run_nm) * 1.0e-9)
    else:
        kwargs = dict(anchor=tuple(anchor), a_c=0.0, a_i=0.0)
    kernel_class = VARIANT_CLASSES[variant]

    def factory():
        return kernel_class(**kwargs)

    return factory, kwargs


def checked_tag(variant, tag, out=OUT):
    """Enforce variant ownership and refuse to overwrite an existing run."""
    prefix = f"{variant.lower()}_"
    if not tag.startswith(prefix):
        raise ValueError(f"{variant} tags must start with {prefix!r}")
    collisions = [path for path in (out / f"{tag}.json", out / f"{tag}.pt")
                  if path.exists()]
    if collisions:
        raise FileExistsError(f"refusing to overwrite existing artefacts: "
                              f"{', '.join(str(path) for path in collisions)}")
    return tag


def fit_variant(variant, anchor, seed, tag, maxiter, init=None, jitter=0.0,
                R_run_nm=100.0, alpha_raw=0.0):
    """Shared production entry point; no regularisation or extra channels."""
    factory, constructor_kwargs = variant_kernel_configuration(
        variant, ANCHORS[anchor], R_run_nm=R_run_nm, alpha_raw=alpha_raw)
    base.OUT = OUT
    base.MODEL_NAME = MODEL_NAMES[variant]
    base.REGULARIZER_NAME = "none"
    base.SELECTION_INPUTS = SELECTION_INPUTS
    base.EXCLUDED_INPUTS = EXCLUDED_INPUTS
    checked_tag(variant, tag)
    return base.fit(
        0, anchor, 0.0, seed, maxiter, tag, init,
        forward_cls=ProfileKernelForward, jitter=jitter,
        kernel_factory=factory, regularity_fn=None,
        selection_description=SELECTION_DESCRIPTION,
        kernel_hyperparameters=constructor_kwargs, variant=variant)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--variant", choices=tuple(VARIANT_CLASSES),
                        required=True)
    parser.add_argument("--anchor", choices=tuple(ANCHORS), default="joint")
    parser.add_argument("--seed", type=int, default=3)
    parser.add_argument("--tag", required=True,
                        help="unique output tag with the rt_ or ps_ prefix")
    parser.add_argument("--maxiter", type=int, default=160)
    parser.add_argument("--init", type=Path)
    parser.add_argument("--jitter", type=float, default=0.0)
    parser.add_argument("--R-run-nm", type=float, default=100.0,
                        help="RT running scale; constructor bounds are enforced")
    parser.add_argument(
        "--alpha-raw", type=float, default=0.0,
        help="RT raw saturated-tail amplitude; alpha=alpha_limit*tanh(alpha_raw)")
    args = parser.parse_args()
    if args.variant == "PS" and (args.R_run_nm != 100.0
                                 or args.alpha_raw != 0.0):
        parser.error("--R-run-nm and --alpha-raw apply only to --variant RT")
    fit_variant(args.variant, args.anchor, args.seed, args.tag, args.maxiter,
                init=args.init, jitter=args.jitter, R_run_nm=args.R_run_nm,
                alpha_raw=args.alpha_raw)


if __name__ == "__main__":
    main()
