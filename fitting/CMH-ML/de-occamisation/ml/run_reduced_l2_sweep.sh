#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"

for mode in targets targets_chi; do
    for n_basis in 1 2 3 4 5 6; do
        python3 train_kernel_basis.py \
            --mode "$mode" \
            --basis "$n_basis" \
            --anchor joint \
            --steps 2000 \
            --lr 0.03 \
            --seed 3 \
            --patience 150
    done
done
