#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"

out="../results/cmh_ml_v1/smooth_l4"
mkdir -p "$out"

# The unregularised local-basis anchor is fitted once with Adam.  The stiff
# nine-parameter regularisation path then uses line-searched L-BFGS-B.  These
# strengths bracket and resolve the one-sigma pass/fail boundary at 44/45.
python3 train_kernel_smooth.py \
    --basis 6 --anchor joint --strength 0 --steps 2000 --lr 0.02 \
    --seed 3 --patience 180 --tag l4_r0

python3 fit_kernel_smooth_lbfgs.py \
    --basis 6 --anchor joint --strength 0.3 --seed 3 --maxiter 120 \
    --tag l4_r0p3 --init "$out/l4_r0.pt"
python3 fit_kernel_smooth_lbfgs.py \
    --basis 6 --anchor joint --strength 3 --seed 3 --maxiter 100 \
    --tag l4_r3 --init "$out/l4_r0p3.pt"
python3 fit_kernel_smooth_lbfgs.py \
    --basis 6 --anchor joint --strength 30 --seed 3 --maxiter 100 \
    --tag l4_r30 --init "$out/l4_r3.pt"
python3 fit_kernel_smooth_lbfgs.py \
    --basis 6 --anchor joint --strength 300 --seed 3 --maxiter 100 \
    --tag l4_r300 --init "$out/l4_r30.pt"
python3 fit_kernel_smooth_lbfgs.py \
    --basis 6 --anchor joint --strength 60 --seed 3 --maxiter 100 \
    --tag l4_r60 --init "$out/l4_r30.pt"
python3 fit_kernel_smooth_lbfgs.py \
    --basis 6 --anchor joint --strength 45 --seed 3 --maxiter 90 \
    --tag l4_r45 --init "$out/l4_r30.pt"
python3 fit_kernel_smooth_lbfgs.py \
    --basis 6 --anchor joint --strength 44 --seed 3 --maxiter 70 \
    --tag l4_r44 --init "$out/l4_r45.pt"

python3 select_l4.py
