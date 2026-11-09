#!/usr/bin/env python3
"""No-fit Zhang thermal-Weibel predictor for the CMH/Darwin package.

This module removes the two experiment-derived nonlinear inputs used by the
older reduced benchmark: the 5% current modulation and the imposed 100/145 um
wavelengths.  It starts only from the post-laser tri-Maxwellian state reported
by Zhang et al. and predicts, independently for the two transverse Weibel
branches,

  * the linear growth-rate spectrum gamma(k) from the kinetic dispersion
    relation used in Zhang et al.;
  * the fastest-growing wavenumber k_* and wavelength lambda_*;
  * a no-fit nonlinear saturation estimate from the standard magnetic-trapping
    criterion omega_b = gamma_*;
  * the equivalent current-modulation amplitude implied by Ampere/Darwin
    magnetostatics;
  * the CMH field on exactly the same predicted current modes, while keeping
    the inherited CMH source-screening parameter fixed at k_s = 1e9 m^-1.

The saturation closure is a reduced theory, not a PIC replacement.  It is used
because linear kinetic theory alone cannot determine a saturation amplitude.
No experimental field, measured current-modulation fraction, or observed
wavelength is used to generate the predictions.  The published ~0.4 T PIC
field and experimental wavelengths are written only as external references in
the output diagnostics.

For a bi-Maxwellian branch with hot temperature T_h and cold temperature T_c,
Zhang et al. use

  1 - c^2 k^2/omega^2
    + omega_p^2/omega^2 [ A + (A+1) xi Z(xi) ] = 0,

where A=T_h/T_c-1, omega=i gamma, xi=omega/(sqrt(2) k v_h), and
v_h=sqrt(k_B T_h/m_e).  For a purely growing mode, xi=i y and
xi Z(xi) = -y sqrt(pi) erfcx(y), which makes the root solve real.

The magnetic-trapping estimate is obtained from

  omega_b^2 = e k v_h B / m_e,

with omega_b=gamma_*, giving

  B_sat = m_e gamma_*^2 / (e k_* v_h).

A thermal-noise seed is used only to generate a time axis:

  B_seed^2/(2 mu0) * lambda_*^3 = (1/2) k_B T_h.

Thus the saturation field and wavelength do not depend on the seed choice.
"""
from __future__ import annotations

import argparse
import csv
import json
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import erfcx

from units import C_PHYSICAL, E_CHARGE, EPS0, KAPPA_METRES, MU0

M_ELECTRON = 9.1093837015e-31
CMH_SOURCE_SCREENING_INV_M = 1.0e9  # Fixed by user: do not fit or scan.
ZHANG_PIC_REFERENCE_T = 0.4
ZHANG_EXP_BX_EARLY_UM = 50.0
ZHANG_EXP_BY_LATE_UM = 145.0


@dataclass(frozen=True)
class PredictiveConfig:
    # Zhang 3-D PIC density, not the experimental 1.8e24 m^-3 density.
    density_m3: float = 1.0e24
    tx_ev: float = 80.0
    ty_ev: float = 30.0
    tz_ev: float = 150.0
    # Spectral resolution of the kinetic root solve.
    n_k: int = 1400
    k_min_fraction: float = 1.0e-4
    k_max_fraction: float = 0.999
    # Time series ends after the slower predicted branch reaches saturation.
    post_saturation_ps: float = 15.0
    n_times: int = 500
    grid_n: int = 256


def electron_plasma_frequency(n_m3: float) -> float:
    return float(np.sqrt(n_m3 * E_CHARGE**2 / (M_ELECTRON * EPS0)))


def thermal_speed_sigma(t_ev: float) -> float:
    """One-component Maxwellian sigma = sqrt(k_B T/m) with T in eV."""
    return float(np.sqrt(t_ev * E_CHARGE / M_ELECTRON))


def one_sided_thermal_current(n_m3: float, tz_ev: float) -> float:
    """J0=e n <v_z 1_{v_z>0}> = e n sigma_z/sqrt(2*pi)."""
    return float(E_CHARGE * n_m3 * thermal_speed_sigma(tz_ev) / np.sqrt(2.0*np.pi))


def kinetic_growth_rate(k_m1: float, n_m3: float, t_hot_ev: float,
                        t_cold_ev: float) -> float:
    """Solve Zhang's purely-growing thermal-Weibel dispersion relation.

    Returns gamma [s^-1].  Outside the unstable range it returns 0.
    """
    wp = electron_plasma_frequency(n_m3)
    A = t_hot_ev/t_cold_ev - 1.0
    if A <= 0.0 or k_m1 <= 0.0:
        return 0.0
    k_cut = np.sqrt(A) * wp / C_PHYSICAL
    if k_m1 >= k_cut:
        return 0.0
    vh = thermal_speed_sigma(t_hot_ev)

    def residual(gamma: float) -> float:
        y = gamma / (np.sqrt(2.0) * k_m1 * vh)
        xi_z = -y * np.sqrt(np.pi) * erfcx(y)
        # From omega^2 - c^2 k^2 + wp^2[A+(A+1)xi Z]=0, omega=i gamma.
        return (gamma*gamma + (C_PHYSICAL*k_m1)**2
                - wp*wp * (A + (A+1.0)*xi_z))

    # residual(0)<0 for k<k_cut.  A generous upper bracket is sufficient.
    hi = wp * max(1.0, np.sqrt(A))
    while residual(hi) <= 0.0:
        hi *= 2.0
        if hi > 100.0*wp:
            raise RuntimeError("failed to bracket thermal-Weibel growth root")
    return float(brentq(residual, 0.0, hi, xtol=1e-10, rtol=1e-12, maxiter=200))


def growth_spectrum(n_m3: float, t_hot_ev: float, t_cold_ev: float,
                    n_k: int, k_min_fraction: float,
                    k_max_fraction: float) -> dict:
    wp = electron_plasma_frequency(n_m3)
    A = t_hot_ev/t_cold_ev - 1.0
    if A <= 0.0:
        raise ValueError("thermal-Weibel branch requires T_hot>T_cold")
    k_cut = np.sqrt(A) * wp / C_PHYSICAL
    k = np.linspace(k_min_fraction*k_cut, k_max_fraction*k_cut, n_k)
    gamma = np.array([kinetic_growth_rate(ki, n_m3, t_hot_ev, t_cold_ev)
                      for ki in k], dtype=float)
    idx = int(np.nanargmax(gamma))
    k_star = float(k[idx])
    gamma_star = float(gamma[idx])
    return {
        "A": float(A),
        "k_cut_m1": float(k_cut),
        "k_m1": k,
        "gamma_s1": gamma,
        "k_star_m1": k_star,
        "lambda_star_m": float(2.0*np.pi/k_star),
        "gamma_star_s1": gamma_star,
        "gamma_star_over_wp": float(gamma_star/wp),
        "k_star_c_over_wp": float(k_star*C_PHYSICAL/wp),
    }


def magnetic_trapping_saturation(k_m1: float, gamma_s1: float,
                                  t_hot_ev: float) -> float:
    """No-fit magnetic trapping estimate B_sat [T]."""
    vh = thermal_speed_sigma(t_hot_ev)
    return float(M_ELECTRON * gamma_s1**2 / (E_CHARGE * k_m1 * vh))


def thermal_mode_seed_t(t_hot_ev: float, wavelength_m: float) -> float:
    """Equipartition-scale seed for one cubic coherence volume lambda^3.

    B^2/(2 mu0) V = (1/2) k_B T, with k_B T expressed as T[eV]*e.
    This seed controls only the plotted saturation time, not B_sat or k_*.
    """
    return float(np.sqrt(MU0 * t_hot_ev * E_CHARGE / wavelength_m**3))


def smooth_growth_to_saturation(t_s: np.ndarray, gamma_s1: float,
                                b_seed_t: float, b_sat_t: float) -> np.ndarray:
    if b_seed_t <= 0.0 or b_sat_t <= 0.0:
        raise ValueError("seed and saturation fields must be positive")
    if b_seed_t >= b_sat_t:
        return np.full_like(t_s, b_sat_t, dtype=float)
    a = (b_sat_t/b_seed_t)**2 - 1.0
    return b_sat_t / np.sqrt(1.0 + a*np.exp(-2.0*gamma_s1*t_s))


def screened_current_transfer(k_mode_m1: float,
                              screening_inv_m: float = CMH_SOURCE_SCREENING_INV_M) -> float:
    """Fourier transfer of exp(-alpha r) r/r^3 relative to the unscreened kernel."""
    if screening_inv_m <= 0.0:
        raise ValueError("CMH source screening is fixed and must be positive")
    t = float(k_mode_m1/screening_inv_m)
    if abs(t) < 1.0e-3:
        t2 = t*t
        return float(t2/3.0 - t2*t2/5.0 + t2*t2*t2/7.0)
    return float(1.0 - np.arctan(t)/t)


def cmh_mode_transfer(ne_m3: float, k_mode_m1: float) -> dict:
    """Existing CMH long-wavelength transverse transfer, fixed k_s=1e9 m^-1."""
    n_total = 2.0*ne_m3  # neutral H
    outer = 4.0*np.pi*KAPPA_METRES/(k_mode_m1*k_mode_m1)
    source = screened_current_transfer(k_mode_m1, CMH_SOURCE_SCREENING_INV_M)
    ratio = n_total * outer * source
    return {
        "screening_inv_m": CMH_SOURCE_SCREENING_INV_M,
        "screening_length_m": 1.0/CMH_SOURCE_SCREENING_INV_M,
        "outer_transverse_m3": float(outer),
        "source_screen_transfer": float(source),
        "cmh_over_darwin": float(ratio),
        "kappa_k": float(KAPPA_METRES*k_mode_m1),
    }


def branch_prediction(name: str, n_m3: float, t_hot_ev: float,
                      t_cold_ev: float, n_k: int,
                      k_min_fraction: float, k_max_fraction: float) -> dict:
    spec = growth_spectrum(n_m3, t_hot_ev, t_cold_ev, n_k,
                           k_min_fraction, k_max_fraction)
    kstar = spec["k_star_m1"]
    lam = spec["lambda_star_m"]
    gamma = spec["gamma_star_s1"]
    b_sat = magnetic_trapping_saturation(kstar, gamma, t_hot_ev)
    b_seed = thermal_mode_seed_t(t_hot_ev, lam)
    j0 = one_sided_thermal_current(n_m3, t_hot_ev)
    # Equivalent net-current modulation required by B=mu0 J/k.
    jhat = kstar*b_sat/MU0
    epsilon = jhat/j0
    t_sat = np.log(max(b_sat/b_seed, 1.0))/gamma
    cmh = cmh_mode_transfer(n_m3, kstar)
    return {
        "name": name,
        "hot_temperature_ev": float(t_hot_ev),
        "cold_temperature_ev": float(t_cold_ev),
        **{k: v for k, v in spec.items() if k not in ("k_m1", "gamma_s1")},
        "b_seed_t": float(b_seed),
        "b_sat_trapping_t": float(b_sat),
        "equivalent_jhat_a_m2": float(jhat),
        "one_sided_thermal_current_a_m2": float(j0),
        "equivalent_current_modulation": float(epsilon),
        "estimated_t_sat_ps": float(t_sat*1e12),
        "cmh": cmh,
        "cmh_b_sat_t": float(cmh["cmh_over_darwin"]*b_sat),
        "spectrum_k_m1": spec["k_m1"],
        "spectrum_gamma_s1": spec["gamma_s1"],
    }


def run_prediction(cfg: PredictiveConfig, output_dir: Path) -> dict:
    output_dir.mkdir(parents=True, exist_ok=True)
    wp = electron_plasma_frequency(cfg.density_m3)

    # Bx has k along y and is driven by Tz/Ty; By has k along x and Tz/Tx.
    bx = branch_prediction("Bx(k_y): Tz/Ty", cfg.density_m3, cfg.tz_ev, cfg.ty_ev,
                           cfg.n_k, cfg.k_min_fraction, cfg.k_max_fraction)
    by = branch_prediction("By(k_x): Tz/Tx", cfg.density_m3, cfg.tz_ev, cfg.tx_ev,
                           cfg.n_k, cfg.k_min_fraction, cfg.k_max_fraction)

    t_end_ps = max(bx["estimated_t_sat_ps"], by["estimated_t_sat_ps"]) + cfg.post_saturation_ps
    t_ps = np.linspace(0.0, t_end_ps, cfg.n_times)
    t_s = t_ps*1e-12
    bx_t = smooth_growth_to_saturation(t_s, bx["gamma_star_s1"], bx["b_seed_t"], bx["b_sat_trapping_t"])
    by_t = smooth_growth_to_saturation(t_s, by["gamma_star_s1"], by["b_seed_t"], by["b_sat_trapping_t"])
    brms_t = np.sqrt(0.5*(bx_t*bx_t + by_t*by_t))

    bx_cmh_t = bx["cmh"]["cmh_over_darwin"]*bx_t
    by_cmh_t = by["cmh"]["cmh_over_darwin"]*by_t
    brms_cmh_t = np.sqrt(0.5*(bx_cmh_t*bx_cmh_t + by_cmh_t*by_cmh_t))

    j0 = one_sided_thermal_current(cfg.density_m3, cfg.tz_ev)
    eps_bx_t = bx["k_star_m1"]*bx_t/(MU0*j0)
    eps_by_t = by["k_star_m1"]*by_t/(MU0*j0)

    rows = []
    for i in range(len(t_ps)):
        rows.append({
            "time_ps": float(t_ps[i]),
            "bx_darwin_t": float(bx_t[i]),
            "by_darwin_t": float(by_t[i]),
            "brms_darwin_t": float(brms_t[i]),
            "epsilon_bx_predicted": float(eps_bx_t[i]),
            "epsilon_by_predicted": float(eps_by_t[i]),
            "bx_cmh_t": float(bx_cmh_t[i]),
            "by_cmh_t": float(by_cmh_t[i]),
            "brms_cmh_t": float(brms_cmh_t[i]),
        })
    with (output_dir/"zhang_nofit_timeseries.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)

    # Final co-registered mode map at predicted wavelengths.
    lx = 4.0*by["lambda_star_m"]
    ly = 4.0*bx["lambda_star_m"]
    x = np.linspace(0.0, lx, cfg.grid_n, endpoint=False)
    y = np.linspace(0.0, ly, cfg.grid_n, endpoint=False)
    xx, yy = np.meshgrid(x, y, indexing="xy")
    bxf = bx_t[-1]*np.cos(bx["k_star_m1"]*yy)
    byf = by_t[-1]*np.cos(by["k_star_m1"]*xx)
    z = np.zeros_like(bxf)
    bxcf = bx["cmh"]["cmh_over_darwin"]*bxf
    bycf = by["cmh"]["cmh_over_darwin"]*byf
    np.savez_compressed(
        output_dir/"zhang_nofit_final_fields.npz",
        x_m=x, y_m=y,
        b_darwin_x_t=bxf, b_darwin_y_t=byf, b_darwin_z_t=z,
        b_bs_x_t=bxf, b_bs_y_t=byf, b_bs_z_t=z,
        b_cmh_x_t=bxcf, b_cmh_y_t=bycf, b_cmh_z_t=z,
        cmh_screening_inv_m=CMH_SOURCE_SCREENING_INV_M,
        k_bx_m1=bx["k_star_m1"], k_by_m1=by["k_star_m1"],
    )

    # Spectra table for reproducibility.
    max_len = max(len(bx["spectrum_k_m1"]), len(by["spectrum_k_m1"]))
    with (output_dir/"zhang_nofit_growth_spectra.csv").open("w", newline="") as f:
        fieldnames = ["k_bx_m1", "gamma_bx_s1", "k_by_m1", "gamma_by_s1"]
        w = csv.DictWriter(f, fieldnames=fieldnames); w.writeheader()
        for i in range(max_len):
            w.writerow({
                "k_bx_m1": float(bx["spectrum_k_m1"][i]) if i < len(bx["spectrum_k_m1"]) else "",
                "gamma_bx_s1": float(bx["spectrum_gamma_s1"][i]) if i < len(bx["spectrum_gamma_s1"]) else "",
                "k_by_m1": float(by["spectrum_k_m1"][i]) if i < len(by["spectrum_k_m1"]) else "",
                "gamma_by_s1": float(by["spectrum_gamma_s1"][i]) if i < len(by["spectrum_gamma_s1"]) else "",
            })

    def compact(b: dict) -> dict:
        return {k: v for k, v in b.items() if not k.startswith("spectrum_")}

    final_brms = float(brms_t[-1])
    final_cmh = float(brms_cmh_t[-1])
    summary = {
        "model": "no-fit reduced kinetic thermal-Weibel predictor",
        "config": asdict(cfg),
        "cmh_source_screening_fixed": {
            "k_inv_m": CMH_SOURCE_SCREENING_INV_M,
            "correlation_length_m": 1.0/CMH_SOURCE_SCREENING_INV_M,
            "fitted": False,
            "note": "This CMH k is fixed at the inherited value and is neither scanned nor inferred from the Zhang field.",
        },
        "derived": {
            "omega_pe_rad_s": wp,
            "electron_skin_depth_m": C_PHYSICAL/wp,
            "Bx_branch": compact(bx),
            "By_branch": compact(by),
            "final_darwin_bs_brms_t": final_brms,
            "final_cmh_brms_t": final_cmh,
            "cmh_over_darwin_brms": float(final_cmh/final_brms),
        },
        "external_references_not_used_as_inputs": {
            "Zhang_3D_PIC_rms_peak_t": ZHANG_PIC_REFERENCE_T,
            "Zhang_early_Bx_wavelength_um": ZHANG_EXP_BX_EARLY_UM,
            "Zhang_late_By_wavelength_um": ZHANG_EXP_BY_LATE_UM,
            "darwin_relative_error_to_0p4": float((final_brms-ZHANG_PIC_REFERENCE_T)/ZHANG_PIC_REFERENCE_T),
        },
        "limits": [
            "The fastest-growing wavelengths come from Zhang's linear kinetic dispersion relation, not from measured wavelengths.",
            "The saturation amplitude uses the magnetic-trapping closure omega_b=gamma; linear kinetic theory alone cannot predict saturation.",
            "The model does not include nonlinear filament coalescence, so it should not be expected to predict the late 145-um mode merger.",
            "The thermal-fluctuation seed controls only the saturation time, not k_star or B_sat.",
            "CMH uses k=1e9 m^-1 exactly; no CMH fit or screening scan is performed.",
        ],
    }
    (output_dir/"zhang_nofit_summary.json").write_text(json.dumps(summary, indent=2))

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        # Growth spectra.
        fig, ax = plt.subplots(figsize=(6.2,4.2))
        ax.plot(bx["spectrum_k_m1"]*C_PHYSICAL/wp,
                bx["spectrum_gamma_s1"]/wp, label=r"$B_x(k_y)$, $T_z/T_y$")
        ax.plot(by["spectrum_k_m1"]*C_PHYSICAL/wp,
                by["spectrum_gamma_s1"]/wp, label=r"$B_y(k_x)$, $T_z/T_x$")
        ax.scatter([bx["k_star_c_over_wp"], by["k_star_c_over_wp"]],
                   [bx["gamma_star_over_wp"], by["gamma_star_over_wp"]])
        ax.set_xlabel(r"$kc/\omega_{pe}$")
        ax.set_ylabel(r"$\gamma/\omega_{pe}$")
        ax.grid(True, alpha=0.25); ax.legend()
        fig.tight_layout(); fig.savefig(output_dir/"zhang_nofit_growth_spectra.png", dpi=200); fig.savefig(output_dir/"zhang_nofit_growth_spectra.pdf"); plt.close(fig)

        # Time evolution.
        fig, ax = plt.subplots(figsize=(6.2,4.2))
        ax.plot(t_ps, brms_t, label="Darwin/BS prediction")
        ax.plot(t_ps, brms_cmh_t, label="CMH, fixed k=1e9 m^-1")
        ax.axhline(ZHANG_PIC_REFERENCE_T, linestyle="--", label="Zhang 3-D PIC reference 0.4 T")
        ax.set_yscale("log"); ax.set_xlabel("time (ps)"); ax.set_ylabel("RMS |B| (T)")
        ax.grid(True, which="both", alpha=0.25); ax.legend(fontsize=8)
        fig.tight_layout(); fig.savefig(output_dir/"zhang_nofit_brms.png", dpi=200); fig.savefig(output_dir/"zhang_nofit_brms.pdf"); plt.close(fig)

        # Wavelength comparison.
        fig, ax = plt.subplots(figsize=(5.8,4.0))
        labels = ["Bx predicted", "Bx exp. early", "By predicted", "By exp. late"]
        vals = [bx["lambda_star_m"]*1e6, ZHANG_EXP_BX_EARLY_UM,
                by["lambda_star_m"]*1e6, ZHANG_EXP_BY_LATE_UM]
        ax.bar(np.arange(4), vals)
        ax.set_xticks(np.arange(4), labels, rotation=20, ha="right")
        ax.set_ylabel("wavelength (um)")
        fig.tight_layout(); fig.savefig(output_dir/"zhang_nofit_wavelengths.png", dpi=200); fig.savefig(output_dir/"zhang_nofit_wavelengths.pdf"); plt.close(fig)
    except Exception as exc:
        print(f"plotting skipped: {exc}")

    return summary


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--output-dir", type=Path, default=Path("results/zhang_weibel_nofit"))
    p.add_argument("--density-m3", type=float, default=1.0e24)
    p.add_argument("--tx-ev", type=float, default=80.0)
    p.add_argument("--ty-ev", type=float, default=30.0)
    p.add_argument("--tz-ev", type=float, default=150.0)
    p.add_argument("--n-k", type=int, default=1400)
    p.add_argument("--n-times", type=int, default=500)
    p.add_argument("--grid-n", type=int, default=256)
    return p.parse_args()


def main() -> int:
    a = parse_args()
    cfg = PredictiveConfig(density_m3=a.density_m3, tx_ev=a.tx_ev,
                           ty_ev=a.ty_ev, tz_ev=a.tz_ev,
                           n_k=a.n_k, n_times=a.n_times, grid_n=a.grid_n)
    out = run_prediction(cfg, a.output_dir)
    d = out["derived"]
    print(json.dumps({
        "Bx_lambda_pred_um": d["Bx_branch"]["lambda_star_m"]*1e6,
        "Bx_gamma_over_wp": d["Bx_branch"]["gamma_star_over_wp"],
        "Bx_Bsat_trapping_T": d["Bx_branch"]["b_sat_trapping_t"],
        "Bx_epsilon_pred": d["Bx_branch"]["equivalent_current_modulation"],
        "By_lambda_pred_um": d["By_branch"]["lambda_star_m"]*1e6,
        "By_gamma_over_wp": d["By_branch"]["gamma_star_over_wp"],
        "By_Bsat_trapping_T": d["By_branch"]["b_sat_trapping_t"],
        "By_epsilon_pred": d["By_branch"]["equivalent_current_modulation"],
        "Darwin_BS_final_Brms_T": d["final_darwin_bs_brms_t"],
        "CMH_fixed_k_final_Brms_T": d["final_cmh_brms_t"],
        "CMH_k_inv_m": CMH_SOURCE_SCREENING_INV_M,
        "reference_0p4_T_not_used_as_input": ZHANG_PIC_REFERENCE_T,
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
