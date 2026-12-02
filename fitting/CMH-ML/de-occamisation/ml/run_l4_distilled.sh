#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"

out="../results/cmh_ml_v1/distilled_l4"
init="../results/cmh_ml_v1/smooth_l4/l4_r0.pt"
mkdir -p "$out"

# L4 learns six C3-smooth interior coefficients with the earlier L2 anchor
# fixed. Selection uses only Cu, benzene NMR, and distance to the frozen L2
# field coefficient; graphene-nanoribbon quantities are absent throughout.
python3 fit_kernel_distill_l4.py --strength 0 --maxiter 160 \
    --tag distill_r0 --init "$init" --zero-coeff
python3 fit_kernel_distill_l4.py --strength 0.1 --maxiter 140 \
    --tag distill_r0p1 --init "$out/distill_r0.pt"
python3 fit_kernel_distill_l4.py --strength 1 --maxiter 140 \
    --tag distill_r1 --init "$out/distill_r0p1.pt"
python3 fit_kernel_distill_l4.py --strength 10 --maxiter 140 \
    --tag distill_r10 --init "$out/distill_r1.pt"
python3 fit_kernel_distill_l4.py --strength 100 --maxiter 140 \
    --tag distill_r100 --init "$out/distill_r10.pt"
python3 fit_kernel_distill_l4.py --strength 110 --maxiter 120 \
    --tag distill_r110 --init "$out/distill_r100.pt"
python3 fit_kernel_distill_l4.py --strength 126.3 --maxiter 100 \
    --tag distill_r126p3 --init "$out/distill_r110.pt"
python3 fit_kernel_distill_l4.py --strength 126.4 --maxiter 100 \
    --tag distill_r126p4 --init "$out/distill_r126p3.pt"
python3 fit_kernel_distill_l4.py --strength 127.1 --maxiter 80 \
    --tag distill_r127p1 --init "$out/distill_r126p4.pt"
python3 fit_kernel_distill_l4.py --strength 127 --maxiter 70 \
    --tag distill_r127 --init "$out/distill_r127p1.pt"

python3 select_l4_distilled.py
