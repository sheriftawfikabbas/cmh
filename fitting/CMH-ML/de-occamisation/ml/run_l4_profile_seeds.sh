#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"
out="../results/cmh_ml_v1/profile_curl_l4"
seed="${1:?pass a seed and a regularisation strength}"
strength="${2:?pass a seed and a regularisation strength}"
case "$strength" in
    0.1) label="r0p1" ;;
    1) label="r1" ;;
    10) label="r10" ;;
    14) label="r14" ;;
    15) label="r15" ;;
    17) label="r17" ;;
    20) label="r20" ;;
    40) label="r40" ;;
    80) label="r80" ;;
    100) label="r100" ;;
    *) echo "no declared tag for strength $strength" >&2; exit 2 ;;
esac

python3 fit_kernel_profile_l4.py --strength 0 --maxiter 180 \
    --seed "$seed" --jitter 1 --tag "profile_r0_s${seed}"
python3 fit_kernel_profile_l4.py --strength "$strength" --maxiter 100 \
    --seed "$seed" --tag "profile_${label}_s${seed}" \
    --init "$out/profile_r0_s${seed}.pt"

python3 select_l4_profile.py --results-dir "$out"
