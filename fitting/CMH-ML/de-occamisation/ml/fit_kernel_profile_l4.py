"""Train canonical-curl L4 against exact NMR and the full Cu profile.

Only the CMH radial kernel b(s), its three anchor scalars, and the compact C3
basis amplitudes are trainable.  The receiver rule and velocity/source factor
remain canonical.  NMR and Cu use the same exterior-curl coefficient, and the
Cu objective penalises departures from its reference in both directions.  GNR
and magnetisability are excluded from fitting and selection; the approved
existing Cu comparator is the sole Biot--Savart reference in the objective.
"""

import argparse
from pathlib import Path

import fit_kernel_field_l4 as base
from train_kernel_smooth import ANCHORS
from wire_profile_l4 import ProfileKernelForward

OUT = base.DEOCCAM_ROOT / "results" / "cmh_ml_v1" / "profile_curl_l4"

C30_KAPPA_PM = 1.4357027503708346
S30_K1_PM = 4.084040332212992
S30_K2_PM = 4.036732727363122
SCALE_ANCHORS = {
    "SA-C30": dict(
        anchor=(C30_KAPPA_PM, C30_KAPPA_PM, 1.0),
        frozen=base.ANCHOR_PARAMETERS,
        source="canonical C30 30 nm Cu correlation-assembly profile refit",
    ),
    "SA-S30": dict(
        anchor=(S30_K1_PM, S30_K2_PM, None),
        frozen=("log_k1", "log_k2"),
        source="S30 30 nm Cu wire-channel scale optimum; lambda unspecified "
               "and therefore initialised by the existing anchor/init path",
    ),
}


def scale_anchor_configuration(name):
    """Return fixed values, an anchor-only freeze mask and JSON provenance."""
    if name is None:
        return None, (), None
    spec = SCALE_ANCHORS[name]
    provenance = dict(
        variant=name,
        source=spec["source"],
        training_anchor="30 nm Cu only",
        fixed_anchor=dict(zip(("k1_pm", "k2_pm", "lam"), spec["anchor"])),
        frozen_anchor_parameters=list(spec["frozen"]),
    )
    return spec["anchor"], spec["frozen"], provenance


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--basis", type=int, default=6)
    parser.add_argument("--anchor", choices=ANCHORS, default="joint")
    parser.add_argument("--strength", type=float, required=True)
    parser.add_argument("--seed", type=int, default=3)
    parser.add_argument("--maxiter", type=int, default=160)
    parser.add_argument("--tag", required=True)
    parser.add_argument("--init", type=Path)
    anchor_mode = parser.add_mutually_exclusive_group()
    anchor_mode.add_argument("--freeze-anchor", action="store_true",
                             help="freeze all three selected --anchor scalars")
    anchor_mode.add_argument(
        "--scale-anchor", choices=SCALE_ANCHORS,
        help="SA-C30: freeze k1=k2 and lambda=1; SA-S30: freeze only the "
             "30 nm Cu k1/k2 scales, leaving lambda and the C3 basis live")
    parser.add_argument("--zero-coeff", action="store_true")
    parser.add_argument("--jitter", type=float, default=0.0)
    parser.add_argument("--coeff-bound", type=float, default=20.0)
    args = parser.parse_args()

    (fixed_anchor, frozen_anchor_parameters, anchor_provenance) = \
        scale_anchor_configuration(args.scale_anchor)
    base.OUT = OUT
    base.MODEL_NAME = "L4 canonical-curl full-Cu-profile C3-smooth particle-CMH kernel"
    base.REGULARIZER_NAME = "field-coefficient H1 regularisation"
    base.SELECTION_INPUTS = ("benzene 1H NMR", "benzene 13C NMR",
                             "full-kernel Cu particle-lattice profile",
                             "field-coefficient regularity")
    base.fit(args.basis, args.anchor, args.strength, args.seed, args.maxiter,
             args.tag, args.init, args.freeze_anchor, fixed_anchor,
             args.zero_coeff, args.coeff_bound, ProfileKernelForward,
             args.jitter, frozen_anchor_parameters, anchor_provenance,
             selection_description=(
                 "registered multi-variant rule: minimum eligible 15 nm Cu "
                 "relative RMS after 30 nm Cu/NMR training gates; numerical "
                 "ties by fewer trainable parameters, training loss, then tag; "
                 "45 nm Cu and all GNR data excluded"))


if __name__ == "__main__":
    main()
