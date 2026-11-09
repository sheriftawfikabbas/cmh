"""Armchair graphene nanoribbon carrying 1 uA: period-averaged field, CMH against Biot-Savart.

Bond currents come from the tight-binding Bloch states at E_F; carriers, cores and bond charges
are repeated along the ribbon (n_img periods on each side enter the k rule). The paper uses
n_img = 600; wide ribbons are practical on a GPU (python model/gnr_width.py --rows ... --device cuda).
"""
import math

import numpy as np

import gnr_width as gw


def _G(kernel, n_rho, n_u):
    rho = np.geomspace(5e-12, 2e-5, n_rho)
    out = np.empty_like(rho)
    for n, r in enumerate(rho):
        u = np.linspace(0, math.acosh(max(1e-3, 1e3 * r) / r), n_u)
        out[n] = 2 * gw.TRAPZ(kernel.c(r * np.cosh(u)), u)
    return rho, out


def ribbon_field(kernel, n_rows=7, n_img=200, heights_A=(1.0, 3.0, 10.0), far_nm=(100.0, 1000.0),
                 n_rho=801, n_u=4001, mem_gb=2.0):
    """Lateral profiles B_x(x) at the given heights above the ribbon and the far field on its axis."""
    c, bonds = gw.cell(n_rows)
    cur, dvec, gap, chans = gw.bloch_currents(c, bonds)
    hs, owner = gw.hydrogens(c, bonds)
    m = gw.build(c, bonds, dvec, cur, hs, owner)
    half = float(np.max(np.abs(c[:, 0])))
    x = np.linspace(0, 10, 201) * half
    lines = {h: np.stack([x, 0 * x, np.full_like(x, h * 1e-10)], 1) for h in heights_A}
    far = np.array([[0, 0, z * 1e-9] for z in far_nm])
    r = gw.run_periodic(m, kernel.kappa_k, n_img, __import__("torch").device(kernel.device), mem_gb)
    pos = np.concatenate([m["car"], m["spos"]])
    pot = np.concatenate([r["P_e"], r["P_s"]])
    w = np.concatenate([m["car_w"], m["sw"]])
    rho, G = _G(kernel, n_rho, n_u)

    def cmh(o):
        return gw.field_avg(o, pos, pot, w, rho, G)

    def bs(o):
        return gw.bs_avg(o, c, bonds, dvec, cur)

    Bf_c, Bf_b = cmh(far), bs(far)
    return dict(kernel=kernel.name, rows=n_rows, width_nm=2 * half * 1e9, gap_eV=gap, current_A=gw.I_TOT,
                x_nm=x * 1e9, heights_A=list(heights_A),
                Bx_CMH_uT={h: cmh(o)[:, 0] * 1e6 for h, o in lines.items()},
                Bx_BS_uT={h: bs(o)[:, 0] * 1e6 for h, o in lines.items()},
                far_nm=list(far_nm), far_Bx_CMH_uT=Bf_c[:, 0] * 1e6, far_Bx_BS_uT=Bf_b[:, 0] * 1e6,
                k_carriers_median_per_m=float(np.median(r["k_e"])))
