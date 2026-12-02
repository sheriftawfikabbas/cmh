#!/bin/bash
# Activate a CUDA-enabled Python environment before launching.
set -euo pipefail

usage() {
  printf 'Usage: %s {base|ae|aefix} {joint|benzene|macro}\n' "$0" >&2
  exit 2
}

[[ $# -eq 2 ]] || usage
tag=$1
anchor=$2
case "$anchor" in joint|benzene|macro) ;; *) usage ;; esac

project_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
results_dir="$project_dir/results"
trainer_dir="$project_dir/../CMH-ML/de-occamisation"
case "$tag" in
  base)  unset CMH_WIRE_GRID CMH_WIRE_COST_REF ;;
  ae)    export CMH_WIRE_GRID="$results_dir/wire_k1k2_grid_cu_ae.json"; unset CMH_WIRE_COST_REF ;;
  aefix) export CMH_WIRE_GRID="$results_dir/wire_k1k2_grid_cu_ae.json"; export CMH_WIRE_COST_REF=3.614567275178615e-05 ;;
  *) usage ;;
esac

mkdir -p -- "${CMH_ML_OUT:-$results_dir/ml_$tag}"
CMH_ML_OUT=$(cd -- "${CMH_ML_OUT:-$results_dir/ml_$tag}" && pwd)
export CMH_ML_OUT
cd -- "$trainer_dir"
python3 ml/train_kernel_net.py --mode joint --anchor "$anchor" --steps 2000 > "$CMH_ML_OUT/train_$anchor.log" 2>&1
touch -- "$CMH_ML_OUT/train_$anchor.done"
