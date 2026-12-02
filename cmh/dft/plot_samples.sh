#!/usr/bin/env bash
# Plot CMH cross-sections for all NPZ files under octopus_10p1_samples/*/td/cmh_npz/
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SAMPLES_DIR="${SCRIPT_DIR}/octopus_10p1_samples"
PLOT_PY="${SCRIPT_DIR}/plot_cmh_cross_section.py"

for npz in "${SAMPLES_DIR}"/*/td/cmh_npz/*.npz; do
    [[ -f "${npz}" ]] || continue

    # Extract molecule label from the parent directory name (e.g. 02_benzene_C6H6)
    mol_dir="$(basename "$(dirname "$(dirname "$(dirname "${npz}")")")")"
    mol_root="${SAMPLES_DIR}/${mol_dir}"

    out_dir="${SCRIPT_DIR}/cmh_cross_sections_samples/${mol_dir}"

    echo "=== ${mol_dir}: $(basename "${npz}") ==="

    # Optional ball-and-stick overlay
    mol_args=()
    xyz="${mol_root}/structure.xyz"
    if [[ -f "${xyz}" ]]; then
        mol_args+=(--xyz "${xyz}")
        # 3-D molecules need depth filtering so only the near-plane atoms appear;
        # flat aromatics look better with all atoms projected (mol_plane_tol 0).
        case "${mol_dir}" in
            *fullerene*)
                mol_args+=(--mol_plane_tol 5e-11)  # ±0.5 Å around the slice
                ;;
        esac
    fi

    python3 "${PLOT_PY}" \
        --npz "${npz}" \
        --axis x \
        --plane_values 0 5e-10 1e-9 \
        --out_dir "${out_dir}" \
        --upsample 30 --smooth_sigma 5 --smooth_sigma_3d 2.5 \
        --levels 200 --dpi 200 \
        --vmax_pct 97 --vmax_shared \
        "${mol_args[@]}"
done

echo "Done. Outputs in ${SCRIPT_DIR}/cmh_cross_sections_samples/"
