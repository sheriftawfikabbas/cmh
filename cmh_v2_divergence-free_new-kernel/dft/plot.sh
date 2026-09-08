python3 plot_cmh_cross_section.py \
    --npz B_CMH_kappa10bohr_core15.npz \
    --axis x --plane_value 9.84e-10 \
    --out_dir cmh_cross_sections_kappa10 \
    --upsample 30 --smooth_sigma 5 --smooth_sigma_3d 2.5 \
    --levels 200 --dpi 200 \
    --vmax_pct 97 --vmax_shared \
    --lim0 6.5e-10 1.30e-9 --lim1 6.5e-10 1.30e-9
