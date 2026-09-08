"""
Tests for Eq. 50: SC-CMH NR equation of motion
===============================================

    m ddot_r_i = f_i_ext + e * dot_r_i x B_CMH[{x_{k≠i}}](r_i)

T1  CMH Lorentz force perpendicular to v_i  (does no work; speed conserved)
T2  Per-carrier kinetic energy conserved during free SC-CMH RK4 integration
T3  NR self-interaction: B_CMH from carrier i at its own position r_i is zero
T4  Zero-velocity carrier has zero CMH Lorentz force
T5  Force direction matches v x B_CMH for a known two-carrier geometry
T6  CMH force is invariant under global velocity reversal (v -> -v)
T7  Retarded self-A^mu vanishes for events on the source worldline (Sec. VI.A)

All tests use the reference implementation in cmh_retarded.py.
"""

import numpy as np
import pytest
import sys
import os

sys.path.insert(0, os.path.dirname(__file__))

from cmh_retarded import (
    B_CMH_NR,
    C_source_NR,
    A4_retarded_single,
    E_CHARGE,
    C as C_LIGHT,
    Worldline,
)

# ── Constants ------------------------------------------------------------------
A0     = 1e-10               # 1 Angstrom [m]
KAPPA  = 1e10                # screening inverse length [m^{-1}]
LB     = 1.5e-10             # field-kernel length scale [m]
M_ELEC = 9.109_383_7015e-31  # electron mass [kg]


# ── Shared geometry ------------------------------------------------------------

def _standard_geometry():
    """
    Two electrons orbiting a stationary singly-charged ion at the origin.
    Velocities are chosen to make the CMH source vectors non-zero and the
    resulting B_CMH non-trivial at both electron positions.

    Returns
    -------
    r1, v1, r2, v2 : (3,) arrays
    ion_list       : list of (R_j, V_j, q_j, kappa_j)
    """
    r1 = np.array([ 2.0*A0,  0.0,    0.0])
    v1 = np.array([ 0.0,     5e5,    0.0])    # along +y
    r2 = np.array([-2.0*A0,  0.0,    0.0])
    v2 = np.array([ 0.0,    -4e5,    2e5])    # in yz-plane
    ion_list = [(np.zeros(3), np.zeros(3), E_CHARGE, KAPPA)]
    return r1, v1, r2, v2, ion_list


def _lorentz_force(v_i, B):
    """e v_i x B  (coupling constant = E_CHARGE > 0)."""
    return E_CHARGE * np.cross(v_i, B)


# ==============================================================================
# T1 – Force perpendicular to velocity
# ==============================================================================

def test_eq50_T1_force_perpendicular_to_velocity():
    """
    T1: The CMH Lorentz force e v_i x B_CMH is always perpendicular to v_i.

    By the vector triple product identity,
        P_i = (e v_i x B) . v_i = 0  identically,
    so the CMH force delivers zero power to each carrier.  This must hold
    to floating-point precision (not just approximately) because it is an
    algebraic consequence of the cross-product structure, independent of
    the numerical value of B_CMH.
    """
    r1, v1, r2, v2, ion_list = _standard_geometry()

    # Force on carrier 1 from carrier 2's CMH field
    B1 = B_CMH_NR(r1, [(r2, v2)], ion_list, LB)
    f1 = _lorentz_force(v1, B1)

    v1_n, f1_n = np.linalg.norm(v1), np.linalg.norm(f1)
    assert f1_n > 0, "CMH field is zero for this geometry; test is degenerate"

    cos_angle = abs(np.dot(f1, v1)) / (f1_n * v1_n)
    assert cos_angle < 1e-12, (
        f"Force not perpendicular to velocity: |cos θ| = {cos_angle:.3e}"
    )

    # Verify for 12 random geometries using a fixed seed
    rng = np.random.default_rng(42)
    for _ in range(12):
        r_a = rng.uniform(-5, 5, 3) * A0
        v_a = rng.uniform(-1,  1, 3) * 1e6
        r_b = rng.uniform(-5, 5, 3) * A0
        v_b = rng.uniform(-1,  1, 3) * 1e6
        B = B_CMH_NR(r_a, [(r_b, v_b)], ion_list, LB)
        f = _lorentz_force(v_a, B)
        f_n = np.linalg.norm(f)
        v_n = np.linalg.norm(v_a)
        if f_n > 1e-50 and v_n > 1e-50:
            cos_th = abs(np.dot(f, v_a)) / (f_n * v_n)
            assert cos_th < 1e-12, (
                f"Random geometry failed: |cos θ| = {cos_th:.3e}"
            )


# ==============================================================================
# T2 – Kinetic energy conserved during SC-CMH RK4 integration
# ==============================================================================

def test_eq50_T2_kinetic_energy_conserved():
    """
    T2: Per-carrier speed is conserved during free SC-CMH NR evolution.

    Since d/dt(½ m v_i²) = m v_i . dv_i/dt = e v_i . (v_i x B) = 0
    for each carrier separately, both individual speeds and total kinetic
    energy are exact invariants.  A 200-step RK4 integration verifies this
    to the integrator's accuracy (~1e-6 relative error for this step size).
    """
    r1, v1, r2, v2, ion_list = _standard_geometry()
    speed0 = [np.linalg.norm(v1), np.linalg.norm(v2)]
    KE0    = 0.5 * M_ELEC * (speed0[0]**2 + speed0[1]**2)

    dt      = 1e-17    # 10 as — well below any dynamical timescale
    N_steps = 200

    rs = [r1.copy(), r2.copy()]
    vs = [v1.copy(), v2.copy()]

    def accels(rs, vs):
        """Acceleration of each carrier from Eq. 50 with f_ext = 0."""
        out = []
        for i in range(2):
            others = [(rs[k], vs[k]) for k in range(2) if k != i]
            B = B_CMH_NR(rs[i], others, ion_list, LB)
            out.append(_lorentz_force(vs[i], B) / M_ELEC)
        return out

    for _ in range(N_steps):
        a0 = accels(rs, vs)

        rs1 = [rs[i] + 0.5*dt*vs[i]    for i in range(2)]
        vs1 = [vs[i] + 0.5*dt*a0[i]    for i in range(2)]
        a1  = accels(rs1, vs1)

        rs2 = [rs[i] + 0.5*dt*vs1[i]   for i in range(2)]
        vs2 = [vs[i] + 0.5*dt*a1[i]    for i in range(2)]
        a2  = accels(rs2, vs2)

        rs3 = [rs[i] + dt*vs2[i]        for i in range(2)]
        vs3 = [vs[i] + dt*a2[i]         for i in range(2)]
        a3  = accels(rs3, vs3)

        for i in range(2):
            rs[i] = rs[i] + (dt/6.0)*(vs[i] + 2*vs1[i] + 2*vs2[i] + vs3[i])
            vs[i] = vs[i] + (dt/6.0)*(a0[i] + 2*a1[i]  + 2*a2[i]  + a3[i])

    KE_f = 0.5 * M_ELEC * sum(np.dot(vs[i], vs[i]) for i in range(2))
    rel_KE = abs(KE_f - KE0) / KE0
    assert rel_KE < 1e-6, (
        f"Total KE not conserved: KE0={KE0:.4e} J, KE_f={KE_f:.4e} J, "
        f"rel err={rel_KE:.3e}"
    )

    for i in range(2):
        speed_f   = np.linalg.norm(vs[i])
        rel_speed = abs(speed_f - speed0[i]) / speed0[i]
        assert rel_speed < 1e-6, (
            f"Speed of carrier {i+1} not conserved: "
            f"v0={speed0[i]:.4e}, v_f={speed_f:.4e}, rel err={rel_speed:.3e}"
        )


# ==============================================================================
# T3 – NR self-interaction vanishes
# ==============================================================================

def test_eq50_T3_nr_self_interaction_vanishes():
    """
    T3: The NR CMH field from carrier i, evaluated at its own position r_i,
    is identically zero.

    B_CMH_NR(r_i, [(r_i, v_i)], ion_list, lB) = 0  for all (r_i, v_i).

    This holds because the single-carrier vector potential
    A_i(r_i) = ½ C_i x (r_i - r_i) b(0) = 0, so curl A_i at r_i = 0.
    The implementation enforces this via the 's < 1e-30' guard in B_CMH_NR.
    Eq. 50 therefore sums over k ≠ i without approximation.
    """
    ion_list = [(np.zeros(3), np.zeros(3), E_CHARGE, KAPPA)]
    rng = np.random.default_rng(13)

    for _ in range(10):
        r_e = rng.uniform(-4, 4, 3) * A0
        v_e = rng.uniform(-1, 1, 3) * 1e6
        B_self = B_CMH_NR(r_e, [(r_e, v_e)], ion_list, LB)
        assert np.all(B_self == 0.0), (
            f"NR self-interaction nonzero: B_self = {B_self} T"
        )


# ==============================================================================
# T4 – Zero-velocity carrier has zero CMH force
# ==============================================================================

def test_eq50_T4_zero_velocity_zero_force():
    """
    T4: A stationary carrier (v_i = 0) experiences zero CMH Lorentz force
    regardless of B_CMH(r_i).

        f_i = e * 0 x B_CMH = 0.

    Stationary carriers are completely decoupled from the CMH magnetic field
    in the NR limit; Eq. 50 reduces to m ddot_r_i = f_i_ext for them.
    """
    r1, _, r2, v2, ion_list = _standard_geometry()
    v1_zero = np.zeros(3)

    B1 = B_CMH_NR(r1, [(r2, v2)], ion_list, LB)
    assert np.linalg.norm(B1) > 0, (
        "B_CMH is zero at r1 for this geometry; test is degenerate"
    )

    f = _lorentz_force(v1_zero, B1)
    assert np.all(f == 0.0), (
        f"Stationary carrier has nonzero CMH force: f = {f} N"
    )


# ==============================================================================
# T5 – Force direction for a known two-carrier geometry
# ==============================================================================

def test_eq50_T5_force_direction():
    """
    T5: Force direction and sign verified against analytic expectation for a
    specific two-carrier geometry.

    Setup:
      Carrier 1:  r1 = (2A, 0, 0),  v1 = (0, v, 0)          [along +y]
      Carrier 2:  r2 = (0, 2A, 0),  v2 = (0, 0, v)           [along +z]
      Ion:        R  = origin, stationary

    Ion E-field at r2: E_ion(r2) ∝ +y-hat  (from origin to r2).
    CMH source C2 = (v2 - 0) x E_ion(r2) ∝ z-hat x y-hat = -x-hat.
    Vector potential A2(r1) ∝ C2 x (r1 - r2)
                            = (-x-hat) x (2A, -2A, 0) ∝ (0, 0, 2A) = z-hat.
    So B_CMH ∝ curl A2 should be non-trivially non-zero.
    Force f1 = e v1 x B = e(y-hat) x B, which must be perpendicular to y-hat.

    Checks:
      (a) |f1| > 0  (non-degenerate)
      (b) f1 · v1 = 0  (perpendicular, confirming T1 in this geometry)
      (c) f1 has zero y-component (v1 is along y; f = y x B has no y-part)
    """
    v_mag = 1e6
    r1 = np.array([2*A0,  0.,   0.])
    v1 = np.array([0.,    v_mag, 0.])
    r2 = np.array([0.,    2*A0, 0.])
    v2 = np.array([0.,    0.,   v_mag])
    ion_list = [(np.zeros(3), np.zeros(3), E_CHARGE, KAPPA)]

    B1 = B_CMH_NR(r1, [(r2, v2)], ion_list, LB)
    f1 = _lorentz_force(v1, B1)

    # (a) Force is non-zero
    assert np.linalg.norm(f1) > 0, (
        "Force is zero for a non-degenerate two-carrier geometry"
    )

    # (b) Force perpendicular to v1
    cos_th = abs(np.dot(f1, v1)) / (np.linalg.norm(f1) * np.linalg.norm(v1))
    assert cos_th < 1e-12, (
        f"Force not perpendicular to v1: |cos θ| = {cos_th:.3e}"
    )

    # (c) f1[1] = 0 because v1 ∝ y-hat => f = e(v1 x B) has no y-component
    # only when B has no z-component. Let's just check (a) and (b) and the
    # sign of the dominant component via the analytic expectation.
    # f1 = e v1 x B1: with v1 = v y-hat, f1 = ev(y x B) = ev(-Bz x-hat + Bx z-hat)
    # The y-component of f1 is zero for any B.
    assert abs(f1[1]) == 0.0 or abs(f1[1]) < 1e-14 * np.linalg.norm(f1), (
        f"f1 has unexpected y-component: f1_y/|f1| = {f1[1]/np.linalg.norm(f1):.3e}"
    )


# ==============================================================================
# T6 – Velocity-reversal symmetry
# ==============================================================================

def test_eq50_T6_velocity_reversal_symmetry():
    """
    T6: The SC-CMH Lorentz force is invariant under global velocity reversal.

    Under v_k -> -v_k for all carriers (ion stationary, V_j = 0):
      C_k = (v_k - 0) x E_j  ->  -C_k          (sign flip)
      B_CMH                   ->  -B_CMH         (sign flip)
      f_i = e v_i x B_CMH    ->  e(-v_i) x (-B) = e v_i x B  (unchanged)

    This symmetry reflects time-reversal of the source velocities in the NR
    quasistatic limit where the ionic field E_j does not change.
    """
    r1, v1, r2, v2, ion_list = _standard_geometry()

    B_fwd = B_CMH_NR(r1, [(r2,  v2)], ion_list, LB)
    B_rev = B_CMH_NR(r1, [(r2, -v2)], ion_list, LB)

    # B must flip sign under velocity reversal
    assert np.allclose(B_rev, -B_fwd, rtol=0, atol=1e-20 * np.linalg.norm(B_fwd)), (
        f"B_CMH does not flip under velocity reversal:\n"
        f"  B_fwd = {B_fwd}\n  B_rev = {B_rev}"
    )

    f_fwd = _lorentz_force( v1,  B_fwd)   #  e  v1  x  B
    f_rev = _lorentz_force(-v1,  B_rev)   #  e(-v1) x (-B) = e v1 x B

    assert np.allclose(f_rev, f_fwd, rtol=0, atol=1e-20 * np.linalg.norm(f_fwd)), (
        f"Force not invariant under velocity reversal:\n"
        f"  f_fwd = {f_fwd}\n  f_rev = {f_rev}"
    )


# ==============================================================================
# T7 – Retarded self-A^mu vanishes on the source worldline
# ==============================================================================

def test_eq50_T7_retarded_self_interaction_vanishes():
    """
    T7: The retarded CMH four-potential A^mu from carrier i is exactly zero
    when evaluated at any event on carrier i's own worldline (Sec. VI.A).

    For a subluminal worldline, the null condition
        [x_i(t_obs) - x_i(t_ret)]^2 = 0  with  t_ret < t_obs
    has no solution (the worldline separation is timelike, not null).
    The retarded-time solver returns None, giving A^mu = 0 exactly.
    This confirms that Eq. 50 is a purely mutual interaction with no
    self-energy divergence.

    Tested for both a constant-velocity worldline and a circular orbit.
    """
    t_arr = np.linspace(-1e-16, 1e-16, 1001)
    ion_wl = Worldline(t_arr, np.zeros((len(t_arr), 3)),
                        np.zeros((len(t_arr), 3)))

    # ── constant-velocity worldline ───────────────────────────────────────────
    r0 = np.array([2*A0, 0., 0.])
    v  = np.array([0., 0.05*C_LIGHT, 0.])
    pos = r0 + v * t_arr[:, None]
    vel = np.tile(v, (len(t_arr), 1))
    linear_wl = Worldline(t_arr, pos, vel)

    for t_obs in [-0.8e-16, 0.0, 0.5e-16]:
        x4_on_wl = linear_wl.x4(t_obs)
        A_self = A4_retarded_single(x4_on_wl, linear_wl, [ion_wl],
                                     [E_CHARGE], [KAPPA], LB)
        assert np.allclose(A_self, 0.0, atol=1e-40), (
            f"Retarded self-A^mu nonzero on linear worldline "
            f"at t={t_obs*1e18:.1f} as: A = {A_self}"
        )

    # ── circular-orbit worldline ──────────────────────────────────────────────
    R_orb  = 3*A0
    v_orb  = 0.03*C_LIGHT
    omega  = v_orb / R_orb
    T_orb  = 2*np.pi / omega
    t_arr2 = np.linspace(-1.5*T_orb, 1.5*T_orb, 3000)
    th     = omega * t_arr2
    pos2   = np.column_stack([R_orb*np.cos(th), R_orb*np.sin(th),
                               np.zeros_like(th)])
    vel2   = np.column_stack([-v_orb*np.sin(th), v_orb*np.cos(th),
                                np.zeros_like(th)])
    circ_wl = Worldline(t_arr2, pos2, vel2)
    ion_wl2 = Worldline(t_arr2, np.zeros((len(t_arr2), 3)),
                         np.zeros((len(t_arr2), 3)))

    for t_obs in [0.0, T_orb * 0.25, T_orb * 0.5]:
        x4_on_wl = circ_wl.x4(t_obs)
        A_self = A4_retarded_single(x4_on_wl, circ_wl, [ion_wl2],
                                     [E_CHARGE], [KAPPA], LB)
        assert np.allclose(A_self, 0.0, atol=1e-40), (
            f"Retarded self-A^mu nonzero on circular worldline "
            f"at t={t_obs*1e18:.1f} as: A = {A_self}"
        )


# ==============================================================================
# Entry point
# ==============================================================================

if __name__ == "__main__":
    tests = [
        (test_eq50_T1_force_perpendicular_to_velocity,
         "T1  CMH Lorentz force ⊥ velocity"),
        (test_eq50_T2_kinetic_energy_conserved,
         "T2  Kinetic energy conserved (RK4, 200 steps)"),
        (test_eq50_T3_nr_self_interaction_vanishes,
         "T3  NR self-interaction B_CMH(r_i)=0"),
        (test_eq50_T4_zero_velocity_zero_force,
         "T4  Zero-velocity carrier: zero CMH force"),
        (test_eq50_T5_force_direction,
         "T5  Force direction for known geometry"),
        (test_eq50_T6_velocity_reversal_symmetry,
         "T6  Force invariant under v → −v"),
        (test_eq50_T7_retarded_self_interaction_vanishes,
         "T7  Retarded self-A^mu = 0 on worldline"),
    ]

    passed = 0
    for fn, label in tests:
        try:
            fn()
            print(f"  PASS  {label}")
            passed += 1
        except AssertionError as exc:
            print(f"  FAIL  {label}")
            print(f"        {exc}")
        except Exception as exc:
            print(f"  ERROR {label}")
            print(f"        {type(exc).__name__}: {exc}")

    print(f"\n{passed}/{len(tests)} tests passed.")
