#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"
family="${1:?choose C3, C30, S30, PS, or RT}"

fit_c3() {
    prefix="$1"
    anchor_mode="$2"
    seed="$3"
    # shellcheck disable=SC2086
    python3 fit_kernel_profile_l4.py --strength 0 --maxiter 180 \
        --seed "$seed" --jitter 1 --tag "${prefix}_r0_s${seed}" $anchor_mode
    # shellcheck disable=SC2086
    python3 fit_kernel_profile_l4.py --strength 15 --maxiter 120 \
        --seed "$seed" --tag "${prefix}_r15_s${seed}" \
        --init ../results/cmh_ml_v1/profile_curl_l4/"${prefix}_r0_s${seed}.pt" \
        $anchor_mode
}

case "$family" in
    C3)
        fit_c3 c3 "" 7
        fit_c3 c3 "" 11
        ;;
    C30)
        fit_c3 c30 "--scale-anchor SA-C30" 7
        fit_c3 c30 "--scale-anchor SA-C30" 11
        ;;
    S30)
        fit_c3 s30 "--scale-anchor SA-S30" 7
        fit_c3 s30 "--scale-anchor SA-S30" 11
        ;;
    PS)
        for anchor in joint macro; do
            for seed in 7 11; do
                python3 fit_radial_variant_l4.py --variant PS --anchor "$anchor" \
                    --seed "$seed" --jitter 0.1 --maxiter 180 \
                    --tag "ps_${anchor}_s${seed}"
            done
        done
        ;;
    RT)
        python3 fit_radial_variant_l4.py --variant RT --anchor joint \
            --seed 7 --jitter 0.1 --R-run-nm 30 --maxiter 180 --tag rt_joint_r30_s7
        python3 fit_radial_variant_l4.py --variant RT --anchor joint \
            --seed 7 --jitter 0.1 --R-run-nm 100 --maxiter 180 --tag rt_joint_r100_s7
        python3 fit_radial_variant_l4.py --variant RT --anchor macro \
            --seed 11 --jitter 0.1 --R-run-nm 30 --maxiter 180 --tag rt_macro_r30_s11
        python3 fit_radial_variant_l4.py --variant RT --anchor macro \
            --seed 11 --jitter 0.1 --R-run-nm 100 --maxiter 180 --tag rt_macro_r100_s11
        ;;
    *)
        echo "unknown family: $family" >&2
        exit 2
        ;;
esac
