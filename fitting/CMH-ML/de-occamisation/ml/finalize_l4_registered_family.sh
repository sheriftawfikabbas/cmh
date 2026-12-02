#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"

# 1. Validate the exact Cu contraction and build candidate-specific operators
#    for the fitted 30 nm and selection 15 nm wires.
python3 validate_l4_cu_operators.py --radii 100 200 300
python3 build_l4_candidate_cu_operators.py --radius 200
python3 build_l4_candidate_cu_operators.py --radius 100

# 2--3. Apply the registered eligibility/ranking rule and lock its finalist.
# The selector writes eligibility_report.json and exits nonzero when no model
# survives; in that case the untouched-holdout workflow must stop here.
python3 select_l4_variants.py

# 4. Build the finalist-only 45 nm operator and evaluate the untouched holdout.
python3 build_l4_candidate_cu_operators.py --radius 300
python3 select_l4_variants.py --final45

# 5. Only the locked finalist may enter the post-selection GNR calculation.
python3 ../gnr_wire.py
