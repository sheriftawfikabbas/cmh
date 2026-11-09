"""Thermal Weibel plasma: saturated field of the fastest-growing mode, CMH against Biot-Savart.

B_CMH / B_BS = N K_T(q) [1 - arctan(t)/t],  N = 2 n_e,  t = q/k,  k = sqrt(4 pi kappa_k N / 3),
with K_T the transverse Fourier transform of the kernel at the mode wavenumber q = k*.
"""
import numpy as np

from plasma_kernel import ratio, transverse_FT
from zhang_weibel_predictive import branch_prediction


def weibel_field(n_e, T_hot_eV, T_cold_eV, kernel, n_k=1400):
    """n_e in m^-3, temperatures in eV. Returns the fields (T), the mode and the CMH range."""
    br = branch_prediction("By", n_e, T_hot_eV, T_cold_eV, n_k, 1e-4, 0.999)
    q, b_bs = br["k_star_m1"], br["b_sat_trapping_t"]
    kt, _ = transverse_FT(kernel.b, kernel.k1, kernel.k2, kernel.lam, q)
    r, k, t = ratio(kt, kernel.kappa_k, 2 * n_e, q)
    return dict(kernel=kernel.name, n_e_m3=n_e, T_hot_eV=T_hot_eV, T_cold_eV=T_cold_eV,
                B_BS_T=float(b_bs), B_CMH_T=float(r * b_bs), ratio=float(r),
                k_star_per_m=float(q), wavelength_um=float(2e6 * np.pi / q),
                cmh_range_um=float(1e6 / k), t=float(t),
                growth_rate_per_s=float(br["gamma_star_s1"]), t_sat_ps=float(br["estimated_t_sat_ps"]))
