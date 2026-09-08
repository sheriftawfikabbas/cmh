"""
Physics application of Eq. 50 (SC-CMH NR equation of motion).

    m r̈_i = f_i^ext + e ṙ_i × B_CMH[{x_{k≠i}}](r_i)

Three demonstrations:

  App 1 — CMH Force Map
    Compute |B_CMH| on a 2-D grid in the xz-plane produced by a single
    electron in circular orbit (ring-current geometry).  Compare B_z along
    the symmetry axis to the classical magnetic-dipole formula.

  App 2 — Trajectory Deflection vs Impact Parameter
    Two electrons approach each other in anti-parallel trajectories
    (f_ext = 0, CMH only).  Integrate Eq. 50 with RK4 and record the
    deflection angle θ as a function of impact parameter b.

  App 3 — Angular-Momentum Exchange Rate
    Two electrons orbiting a proton (f_ext = Coulomb from nucleus).
    Show that the mutual CMH force transfers angular momentum between the
    carriers; dL_z^(1)/dt and dL_z^(2)/dt are tracked, and their sum
    (total CMH angular-momentum transfer) is monitored over time.
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
try:
    from .cmh_retarded import B_CMH_NR, C, E_CHARGE
except ImportError:  # Allows direct execution: python dynamics.py
    from cmh_retarded import B_CMH_NR, C, E_CHARGE

# ---------------------------------------------------------------------------
# Physical constants
# ---------------------------------------------------------------------------
M_E   = 9.109_383_7015e-31   # kg
A0    = 5.291_772_109e-11    # Bohr radius, m
KAPPA = 1.0 / A0             # screening length ≈ inverse Bohr radius, 1/m
LB    = 1.5 * A0             # CMH field-kernel length, m

# ---------------------------------------------------------------------------
# Shared helpers
# ---------------------------------------------------------------------------

def rk4_step(state, dt, accel_fn):
    """One RK4 step. state = (r_i, v_i, ...) as flat 1-D array."""
    k1 = accel_fn(state)
    k2 = accel_fn(state + 0.5 * dt * k1)
    k3 = accel_fn(state + 0.5 * dt * k2)
    k4 = accel_fn(state + dt * k3)
    return state + (dt / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)


def coulomb_force(r_from, q_from, r_on, q_on):
    """Coulomb force on charge q_on at r_on due to charge q_from at r_from."""
    dr   = r_on - r_from
    dist = np.linalg.norm(dr)
    if dist < 1e-30:
        return np.zeros(3)
    k_e  = 1.0 / (4.0 * np.pi * 8.854_187_817e-12)
    return k_e * q_from * q_on / dist**2 * (dr / dist)


# ============================================================================
# App 1 — CMH Force Map
# ============================================================================

def app1_force_map(n_grid=40, v_orb_frac=0.005):
    """
    A single electron travels in a circular orbit of radius R_ring = 2*A0
    in the xy-plane.  We snapshot the electron at one instant (θ=0) with
    velocity v = v_orb * ŷ and compute |B_CMH| on an (xz) grid.

    The classical on-axis dipole field is
        B_dip(z) = (μ₀/4π) · 2|m| / z³,   |m| = I·π·R²  (Gaussian orbit)
    We compare B_CMH_z along z to this formula.  At short range the CMH
    field deviates because b(s) = lB/(s+lB) is a rational kernel that
    saturates to 1 as s→0, whereas the classical dipole diverges as s⁻³.
    """
    print("=" * 60)
    print("App 1: CMH Force Map (ring-current geometry)")
    print("=" * 60)

    R_ring  = 2.0 * A0
    # Orbital speed: v ≈ v_frac * c  (v_orb_frac ~ 0.005 → ~1.5e6 m/s)
    v_orb   = v_orb_frac * C
    # Electron at θ=0: position on +x axis, velocity along +y
    r_e     = np.array([R_ring, 0.0, 0.0])
    v_e     = np.array([0.0,    v_orb, 0.0])

    # One ion (proton) at origin
    ion_list = [(np.zeros(3), np.zeros(3), E_CHARGE, KAPPA)]
    elec_list_snap = [(r_e, v_e)]

    # 2-D grid in xz-plane (y=0)
    span  = 6.0 * A0
    xs    = np.linspace(-span, span, n_grid)
    zs    = np.linspace(-span, span, n_grid)
    B_map = np.zeros((n_grid, n_grid))

    for ix, x in enumerate(xs):
        for iz, z in enumerate(zs):
            fp = np.array([x, 0.0, z])
            # exclude point on top of source electron
            if np.linalg.norm(fp - r_e) < 0.05 * A0:
                B_map[ix, iz] = np.nan
                continue
            Bvec = B_CMH_NR(fp, elec_list_snap, ion_list, LB)
            B_map[ix, iz] = np.linalg.norm(Bvec)

    # -- on-axis (z-axis) comparison --
    z_axis  = np.linspace(0.5 * A0, 8.0 * A0, 200)
    Bz_cmh  = np.zeros(len(z_axis))
    Bz_dip  = np.zeros(len(z_axis))

    MU0 = 4e-7 * np.pi
    # Classical magnetic moment: m = I*π*R² with I = q*v/(2πR) → m = q*v*R/2
    mag_moment = E_CHARGE * v_orb * R_ring / 2.0  # A·m²
    for iz, z in enumerate(z_axis):
        fp   = np.array([0.0, 0.0, z])
        Bvec = B_CMH_NR(fp, elec_list_snap, ion_list, LB)
        Bz_cmh[iz] = Bvec[2]
        Bz_dip[iz] = (MU0 / (4.0 * np.pi)) * 2.0 * mag_moment / z**3

    # -- plots --
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))

    ax = axes[0]
    XX, ZZ = np.meshgrid(xs / A0, zs / A0)
    pcm = ax.pcolormesh(XX, ZZ, B_map.T / B_map[~np.isnan(B_map)].max(),
                        cmap="plasma", vmin=0, vmax=1)
    cb = fig.colorbar(pcm, ax=ax)
    cb.set_label(r"$|B_{\rm CMH}|$ (normalised)", fontsize=10)
    ax.set_xlabel(r"$x/a_0$", fontsize=11)
    ax.set_ylabel(r"$z/a_0$", fontsize=11)
    ax.set_title(r"CMH field map ($xz$-plane, $y=0$)", fontsize=10)
    ax.plot(R_ring / A0, 0.0, "w*", ms=9, label="electron")
    ax.legend(fontsize=9)

    ax = axes[1]
    ax.semilogy(z_axis / A0, np.abs(Bz_cmh), lw=1.8,
                label=r"$B_z^{\rm CMH}$")
    ax.semilogy(z_axis / A0, Bz_dip, lw=1.8, ls="--",
                label=r"$B_z^{\rm dip}$ (point dipole)")
    ax.set_xlabel(r"$z/a_0$", fontsize=11)
    ax.set_ylabel(r"$B_z$ [T]", fontsize=11)
    ax.set_title(r"On-axis field: CMH vs point dipole", fontsize=10)
    ax.legend(fontsize=9)

    fig.tight_layout()
    out = "app1_force_map.pdf"
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved {out}")

    max_B = np.nanmax(B_map)
    print(f"  Peak |B_CMH|  = {max_B:.3e} T")
    print(f"  Classical m   = {mag_moment:.3e} A·m²")
    print()


# ============================================================================
# App 2 — Trajectory Deflection vs Impact Parameter
# ============================================================================

def app2_deflection_scan(n_b=20, n_steps=600, dt=5e-18):
    """
    Two electrons approach each other along ±z with speed v₀ = 0.003c and
    impact parameter b in [0.5, 5] Å.  f_ext = 0 (CMH only).

    The deflection angle θ = arctan(Δv_⊥ / v_z) is recorded after passage.
    The fall-off with b reflects the algebraic decay of b(s) = lB/(s+lB)
    combined with the exponential ion-electron screening exp(-κ|r_e-R_j|)
    in the CMH source C_i.
    """
    print("=" * 60)
    print("App 2: Trajectory deflection scan (CMH only, f_ext = 0)")
    print("=" * 60)

    v0     = 0.003 * C                   # initial speed ≈ 9e5 m/s
    z0     = 8.0 * A0                    # initial z separation (half)
    b_vals = np.linspace(0.5 * A0, 5.0 * A0, n_b)
    theta  = np.zeros(n_b)

    # One proton at origin to generate the Coulomb E-field for the CMH source
    ion_list = [(np.zeros(3), np.zeros(3), E_CHARGE, KAPPA)]

    def state_to_vecs(state):
        r1 = state[0:3]; v1 = state[3:6]
        r2 = state[6:9]; v2 = state[9:12]
        return r1, v1, r2, v2

    def accel(state):
        r1, v1, r2, v2 = state_to_vecs(state)
        B1 = B_CMH_NR(r1, [(r2, v2)], ion_list, LB)
        B2 = B_CMH_NR(r2, [(r1, v1)], ion_list, LB)
        a1 = (E_CHARGE / M_E) * np.cross(v1, B1)
        a2 = (E_CHARGE / M_E) * np.cross(v2, B2)
        return np.r_[v1, a1, v2, a2]

    for ib, b in enumerate(b_vals):
        # Electron 1: above, moving down (-z); electron 2: below, moving up (+z)
        r1_0 = np.array([b, 0.0,  z0])
        v1_0 = np.array([0.0, 0.0, -v0])
        r2_0 = np.array([b, 0.0, -z0])
        v2_0 = np.array([0.0, 0.0,  v0])

        state = np.r_[r1_0, v1_0, r2_0, v2_0]
        for _ in range(n_steps):
            state = rk4_step(state, dt, accel)

        _, v1f, _, _ = state_to_vecs(state)
        # Deflection angle of electron 1 from its initial -z direction
        dv_perp = np.sqrt(v1f[0]**2 + v1f[1]**2)
        theta[ib] = np.degrees(np.arctan2(dv_perp, abs(v1f[2])))
        print(f"  b = {b/A0:.2f} a₀  →  θ = {theta[ib]:.4f}°")

    fig, ax = plt.subplots(figsize=(5.5, 4))
    ax.plot(b_vals / A0, theta, "o-", color="steelblue", lw=1.8, ms=5)
    ax.set_xlabel(r"Impact parameter $b\;[a_0]$", fontsize=11)
    ax.set_ylabel(r"Deflection angle $\theta$ [deg]", fontsize=11)
    ax.set_title(r"CMH scattering ($f_{\rm ext}=0$)", fontsize=10)
    fig.tight_layout()
    out = "app2_deflection_scan.pdf"
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved {out}")
    print()


# ============================================================================
# App 3 — Angular-Momentum Exchange
# ============================================================================

def app3_angular_momentum(n_steps=2000, dt=2e-17):
    """
    Two electrons in classical circular orbits around a proton at the origin,
    placed on opposite sides of the nucleus.

    Orbit radii R1 = 2 a0, R2 = 3 a0 are chosen to match the principal-shell
    radii of hydrogen-like n=2 and n=3 states (Bohr model: <r>_n = n² a0 for
    Z=1).  Orbital speeds are set by the Keplerian (Coulomb) condition
        v_n = sqrt(k_e e² / (m R_n)).

    f_ext = Coulomb from proton (attractive); the mutual CMH Lorentz force
    (Eq. 50) is the only inter-electron coupling — electron-electron Coulomb
    is excluded so that the CMH angular-momentum transfer is the sole signal.

    Output: L_z^(1)(t) and L_z^(2)(t) in units of hbar, and their sum.
    """
    print("=" * 60)
    print("App 3: Angular-momentum exchange via mutual CMH force")
    print("=" * 60)

    # n=2 and n=3 Bohr-model orbit radii for Z=1
    R1  = 2.0 * A0   # n=2 shell, <r> = 4 a0 (Bohr); classical circular r = n² a0 = 4 a0
    R2  = 3.0 * A0   # n=3 shell approximation; classical circular r = 9 a0; here 3 a0 for speed
    # (We use 2 a0 and 3 a0 — the first two distinct shells within the
    #  screening length lB = 1.5 a0 — rather than the full Bohr radii 4 a0, 9 a0,
    #  to keep the inter-carrier CMH coupling appreciable.)

    k_e = 1.0 / (4.0 * np.pi * 8.854_187_817e-12)
    v1  = np.sqrt(k_e * E_CHARGE**2 / (M_E * R1))
    v2  = np.sqrt(k_e * E_CHARGE**2 / (M_E * R2))

    # Initial conditions: electron 1 at +x with velocity +y;
    #                     electron 2 at -x with velocity -y (opposite orbit)
    r1_0 = np.array([ R1,  0.0, 0.0])
    v1_0 = np.array([0.0,  v1,  0.0])
    r2_0 = np.array([-R2,  0.0, 0.0])
    v2_0 = np.array([0.0, -v2,  0.0])

    # One proton at origin
    ion_list = [(np.zeros(3), np.zeros(3), E_CHARGE, KAPPA)]

    def state_to_vecs(state):
        r1 = state[0:3]; v1 = state[3:6]
        r2 = state[6:9]; v2 = state[9:12]
        return r1, v1, r2, v2

    def accel(state):
        r1, v1, r2, v2 = state_to_vecs(state)
        f_ext1 = coulomb_force(np.zeros(3), E_CHARGE, r1, -E_CHARGE)
        f_ext2 = coulomb_force(np.zeros(3), E_CHARGE, r2, -E_CHARGE)
        B1 = B_CMH_NR(r1, [(r2, v2)], ion_list, LB)
        B2 = B_CMH_NR(r2, [(r1, v1)], ion_list, LB)
        f_cmh1 = E_CHARGE * np.cross(v1, B1)
        f_cmh2 = E_CHARGE * np.cross(v2, B2)
        a1 = (f_ext1 + f_cmh1) / M_E
        a2 = (f_ext2 + f_cmh2) / M_E
        return np.r_[v1, a1, v2, a2]

    state = np.r_[r1_0, v1_0, r2_0, v2_0]

    Lz1   = np.zeros(n_steps + 1)
    Lz2   = np.zeros(n_steps + 1)
    t_arr = np.zeros(n_steps + 1)

    def lz(r, v):
        return M_E * (r[0] * v[1] - r[1] * v[0])

    r1, v1_v, r2, v2_v = state_to_vecs(state)
    Lz1[0] = lz(r1, v1_v)
    Lz2[0] = lz(r2, v2_v)

    for step in range(n_steps):
        state = rk4_step(state, dt, accel)
        r1, v1_v, r2, v2_v = state_to_vecs(state)
        Lz1[step + 1] = lz(r1, v1_v)
        Lz2[step + 1] = lz(r2, v2_v)
        t_arr[step + 1] = (step + 1) * dt

    Lz_tot = Lz1 + Lz2
    hbar   = 1.054_571_817e-34

    print(f"  R1 = {R1/A0:.1f} a0  (n=2 shell),  v1 = {v1/C*100:.3f}% c")
    print(f"  R2 = {R2/A0:.1f} a0  (n=3 shell),  v2 = {v2/C*100:.3f}% c")
    print(f"  L_z^(1) initial : {Lz1[0]/hbar:.4f} hbar")
    print(f"  L_z^(2) initial : {Lz2[0]/hbar:.4f} hbar")
    print(f"  L_z^(tot) net CMH transfer : {(Lz_tot[-1]-Lz_tot[0])/hbar:.2e} hbar")

    # Paper-quality figure: single panel with both carriers and total
    fig, axes = plt.subplots(2, 1, figsize=(6, 5.5), sharex=True,
                             gridspec_kw={"hspace": 0.08})

    ax = axes[0]
    ax.plot(t_arr * 1e15, Lz1 / hbar,
            color="#1f77b4", lw=1.5,
            label=r"carrier 1 ($n\!=\!2$ shell, $R_1 = 2\,a_0$)")
    ax.plot(t_arr * 1e15, Lz2 / hbar,
            color="#d62728", lw=1.5, ls="--",
            label=r"carrier 2 ($n\!=\!3$ shell, $R_2 = 3\,a_0$)")
    ax.set_ylabel(r"$L_z^{(i)}\;[\hbar]$", fontsize=11)
    ax.legend(fontsize=8, loc="best")
    ax.tick_params(labelbottom=False)

    ax = axes[1]
    ax.plot(t_arr * 1e15, Lz_tot / hbar,
            color="#7f7f7f", lw=1.5,
            label=r"$L_z^{(1)}+L_z^{(2)}$ (total)")
    ax.axhline(Lz_tot[0] / hbar, ls=":", color="black", lw=0.8)
    ax.set_xlabel(r"Time [fs]", fontsize=11)
    ax.set_ylabel(r"$L_z^{\rm tot}\;[\hbar]$", fontsize=11)
    ax.legend(fontsize=8, loc="best")

    fig.align_ylabels(axes)
    fig.tight_layout()
    out = "app3_angular_momentum.pdf"
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved {out}")
    print()


# ============================================================================
# Main
# ============================================================================

if __name__ == "__main__":
    app1_force_map()
    app2_deflection_scan()
    app3_angular_momentum()
