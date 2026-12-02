#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"

out="../results/cmh_ml_v1/profile_curl_l4"
python3 fit_kernel_profile_l4.py --strength 0.1 --maxiter 100 \
    --tag profile_r0p1 --init "$out/profile_r0.pt"
python3 fit_kernel_profile_l4.py --strength 1 --maxiter 100 \
    --tag profile_r1 --init "$out/profile_r0p1.pt"
python3 fit_kernel_profile_l4.py --strength 10 --maxiter 100 \
    --tag profile_r10 --init "$out/profile_r1.pt"
python3 fit_kernel_profile_l4.py --strength 100 --maxiter 100 \
    --tag profile_r100 --init "$out/profile_r10.pt"
python3 fit_kernel_profile_l4.py --strength 1000 --maxiter 100 \
    --tag profile_r1000 --init "$out/profile_r100.pt"
python3 fit_kernel_profile_l4.py --strength 10000 --maxiter 100 \
    --tag profile_r10000 --init "$out/profile_r1000.pt"

python3 select_l4_profile.py --results-dir "$out"
