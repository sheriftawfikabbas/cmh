#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"

out="../results/cmh_ml_v1/peak_fixed_l4"
init="../results/cmh_ml_v1/smooth_l4/l4_r0.pt"
anchor=(--fixed-anchor 7.4517662320708045 7.25535277380179 2.7773564180352097
        --freeze-anchor)
mkdir -p "$out"

# With the L1 scale/range frozen, only the six compact interior coefficients
# are learned.  The continuation follows increasing minimax regularisation;
# graphene-nanoribbon quantities are absent from both fitting and selection.
python3 fit_kernel_peak_l4.py --strength 0 --maxiter 160 \
    --tag fixed_r0 --init "$init" --zero-coeff "${anchor[@]}"
python3 fit_kernel_peak_l4.py --strength 1 --maxiter 120 \
    --tag fixed_r1 --init "$out/fixed_r0.pt" "${anchor[@]}"
python3 fit_kernel_peak_l4.py --strength 10 --maxiter 120 \
    --tag fixed_r10 --init "$out/fixed_r1.pt" "${anchor[@]}"
python3 fit_kernel_peak_l4.py --strength 20 --maxiter 140 \
    --tag fixed_r20 --init "$out/fixed_r10.pt" "${anchor[@]}"
python3 fit_kernel_peak_l4.py --strength 25 --maxiter 140 \
    --tag fixed_r25 --init "$out/fixed_r20.pt" "${anchor[@]}"
python3 fit_kernel_peak_l4.py --strength 24.97 --maxiter 100 \
    --tag fixed_r24p97 --init "$out/fixed_r25.pt" "${anchor[@]}"
python3 fit_kernel_peak_l4.py --strength 30 --maxiter 140 \
    --tag fixed_r30 --init "$out/fixed_r25.pt" "${anchor[@]}"

python3 select_l4_peak_fixed.py
