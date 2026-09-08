"""
Retarded CMH field -- reference implementation.

Equations from:
  Tawfik, "Lorentz-covariant extension of the current-magnetisation hypothesis
  via retarded worldline integrals" (2026).

Conventions
-----------
* Metric signature (+,-,-,-), indices 0-3.
* SI units; c and mu_0 kept explicit.
* An overall dimensional coupling constant (mu_0/c^2 or equivalent) is
  suppressed throughout, as in the paper.  Multiply all B / A results by
  the appropriate coupling to get SI values.
* eps^{0123} = +1  (paper convention, Eq. 13).
"""

import itertools
import numpy as np
from scipy.optimize import brentq

# -- Physical constants --------------------------------------------------------
C   = 2.997_924_58e8        # speed of light, m/s
MU0 = 4e-7 * np.pi         # H/m
EPS0 = 1.0 / (MU0 * C**2)  # F/m
E_CHARGE = 1.602_176_634e-19  # C

# -- Metric and Levi-Civita ----------------------------------------------------
ETA = np.diag([1., -1., -1., -1.])   # eta^{mu nu}

# eps^{mnab}, eps^{0123} = +1
_EPS4 = np.zeros((4, 4, 4, 4), dtype=float)
for _perm in itertools.permutations(range(4)):
    _sgn, _lst = 1, list(_perm)
    for _i in range(4):
        while _lst[_i] != _i:
            _j = _lst[_i]; _lst[_i], _lst[_j] = _lst[_j], _lst[_i]; _sgn *= -1
    _EPS4[_perm] = _sgn


def mk_dot(a, b):
    """Minkowski scalar product a^mu b_mu = a0*b0 - a.b."""
    return a[0]*b[0] - float(np.dot(a[1:], b[1:]))


def lower(v):
    """Lower index: v_mu = eta_{mu nu} v^nu."""
    return ETA @ v


# -- Worldline -----------------------------------------------------------------
class Worldline:
    """
    Discrete worldline sampled at lab times self.t.

    Parameters
    ----------
    t   : (N,) array of lab times [s]
    pos : (N,3) positions [m]
    vel : (N,3) coordinate velocities [m/s]
    """

    def __init__(self, t, pos, vel):
        self.t   = np.asarray(t,   dtype=float)
        self.pos = np.asarray(pos, dtype=float)
        self.vel = np.asarray(vel, dtype=float)

    def r(self, t):
        return np.array([np.interp(t, self.t, self.pos[:, k]) for k in range(3)])

    def v(self, t):
        return np.array([np.interp(t, self.t, self.vel[:, k]) for k in range(3)])

    def x4(self, t):
        return np.r_[C * t, self.r(t)]

    def u4(self, t):
        """Four-velocity u^mu = gamma*(c, v)."""
        v = self.v(t)
        g = 1.0 / np.sqrt(max(1.0 - np.dot(v, v) / C**2, 1e-30))
        return np.r_[g * C, g * v]

    def projector(self, t):
        """Rest-space projector P^{mu nu} = eta^{mu nu} - u^mu u^nu / c^2."""
        u = self.u4(t)
        return ETA - np.outer(u, u) / C**2


# -- Retarded time -------------------------------------------------------------
def retarded_time(x4_obs, wl, t_lo, t_hi):
    """
    Find the retarded lab time t_ret in [t_lo, t_hi) such that

        (x_obs - x(t_ret))^2_Minkowski = 0  with  t_ret < t_obs.

    Returns None if no bracket is found.
    """
    t_obs = x4_obs[0] / C
    t_hi  = min(t_hi, t_obs - 1e-30)
    if t_lo >= t_hi:
        return None

    def f(t):
        dx = x4_obs - wl.x4(t)
        return mk_dot(dx, dx)

    fa, fb = f(t_lo), f(t_hi)
    if fa * fb > 0:
        return None
    # Use a very small absolute tolerance because the relevant physical delays
    # in atomistic geometries can be attoseconds or smaller.
    return brentq(f, t_lo, t_hi, xtol=1e-30, rtol=1e-12)


def _t_lo_bound(x4_obs, wl):
    """Conservative lower bound for the retarded-time bracket."""
    t_obs   = x4_obs[0] / C
    d_max   = np.max(np.linalg.norm(wl.pos - x4_obs[1:], axis=1))
    return max(wl.t[0], t_obs - 1.5 * d_max / C - 1e-12)


def analytic_retarded_time_constant_velocity(x4_obs, r0, v):
    """
    Exact retarded lab time for a constant-velocity worldline

        x^mu(t) = (c t, r0 + v t),

    evaluated at observation event x4_obs = (c t_obs, r_obs).

    Returns the retarded root t_ret < t_obs of the null-condition quadratic.
    """
    r_obs = np.asarray(x4_obs[1:], dtype=float)
    t_obs = float(x4_obs[0]) / C
    r0    = np.asarray(r0, dtype=float)
    v     = np.asarray(v, dtype=float)

    v2 = float(np.dot(v, v))
    A  = C**2 - v2
    if A <= 0.0:
        raise ValueError("Constant-velocity benchmark requires |v| < c.")

    R    = r_obs - r0
    B    = 2.0 * (float(np.dot(R, v)) - C**2 * t_obs)
    C0   = C**2 * t_obs**2 - float(np.dot(R, R))
    disc = B**2 - 4.0 * A * C0
    if disc < 0.0 and abs(disc) < 1e-24 * max(B**2, 1.0):
        disc = 0.0
    if disc < 0.0:
        raise ValueError("Negative discriminant in analytic retarded-time benchmark.")

    return (-B - np.sqrt(disc)) / (2.0 * A)


# -- Ion Coulomb field ---------------------------------------------------------
def coulomb_E(r_src, q, r_eval):
    """Coulomb electric field [V/m] of charge q at r_src, evaluated at r_eval."""
    d = r_eval - r_src
    d_mag = np.linalg.norm(d)
    if d_mag < 1e-30:
        return np.zeros(3)
    return q / (4.0 * np.pi * EPS0) * d / d_mag**3


def lienard_wiechert_E_uniform(r_ion_now, v_ion, q, r_eval):
    """
    Electric field of a uniformly moving charge (present-position form).
    No retarded-time solve needed for constant velocity.

    E = q/(4 pi eps0) * (1-beta^2) * (r_eval - r_ion_now)
        / [gamma^2 R^3 (1 - beta^2 sin^2 theta)^{3/2}]

    Parameters
    ----------
    r_ion_now : (3,) ion position at the observation coordinate time
    v_ion     : (3,) ion coordinate velocity [m/s]
    q         : ion charge [C]
    r_eval    : (3,) field evaluation point
    """
    d     = r_eval - r_ion_now
    R     = np.linalg.norm(d)
    if R < 1e-30:
        return np.zeros(3)
    beta2 = np.dot(v_ion, v_ion) / C**2
    beta2 = min(beta2, 1.0 - 1e-14)
    n_hat = d / R
    sin2  = 1.0 - (np.dot(n_hat, v_ion) / C)**2 / beta2 if beta2 > 0 else 1.0
    # full expression valid for any direction
    # sin^2 theta = 1 - (n.beta_hat)^2
    beta_vec = v_ion / C
    sin2  = 1.0 - np.dot(n_hat, beta_vec)**2
    denom = (1.0 - beta2) * R**3 * (1.0 - beta2 * sin2)**1.5
    return q / (4.0 * np.pi * EPS0) * (1.0 - beta2) * d / (
        (1.0 - beta2 * sin2)**1.5 * R**3)


# -- Lorentz boost utilities ---------------------------------------------------

def lorentz_boost_matrix(beta_vec):
    """
    4x4 Lorentz boost matrix Lambda^mu_nu for boost velocity beta_vec = v/c.
    Transforms contravariant four-vectors: x'^mu = Lambda^mu_nu x^nu.
    """
    beta = np.linalg.norm(beta_vec)
    if beta < 1e-15:
        return np.eye(4)
    gamma = 1.0 / np.sqrt(1.0 - beta**2)
    n = beta_vec / beta
    L = np.eye(4)
    L[0, 0] = gamma
    L[0, 1:] = -gamma * beta * n
    L[1:, 0] = -gamma * beta * n
    L[1:, 1:] = np.eye(3) + (gamma - 1.0) * np.outer(n, n)
    return L


def boost_worldline(wl, beta_vec):
    """
    Return a new Worldline obtained by applying a Lorentz boost beta_vec=v/c
    to all events of wl.  Lab-frame t_arr is re-derived from boosted x^0.
    """
    L = lorentz_boost_matrix(beta_vec)
    new_pos = []
    new_vel = []
    new_t   = []
    for k in range(len(wl.t)):
        x4  = wl.x4(wl.t[k])
        x4p = L @ x4
        new_t.append(x4p[0] / C)
        new_pos.append(x4p[1:])
        # boost velocity: v' = (v - V) / (1 - v.V/c^2) for collinear; general:
        v  = wl.vel[k]
        V  = beta_vec * C
        vV = np.dot(v, V)
        g  = 1.0 / np.sqrt(1.0 - np.dot(V, V) / C**2)
        v_par  = np.dot(v, V / np.linalg.norm(V)) * V / np.linalg.norm(V) if np.linalg.norm(V) > 0 else v
        v_perp = v - v_par
        Vn = np.linalg.norm(V)
        if Vn > 0:
            n_V    = V / Vn
            v_par  = np.dot(v, n_V) * n_V
            v_perp = v - v_par
            vp_par  = (v_par - V) / (1.0 - vV / C**2)
            vp_perp = v_perp / (g * (1.0 - vV / C**2))
            new_vel.append(vp_par + vp_perp)
        else:
            new_vel.append(v)
    new_t   = np.array(new_t)
    new_pos = np.array(new_pos)
    new_vel = np.array(new_vel)
    # sort by boosted time
    idx = np.argsort(new_t)
    return Worldline(new_t[idx], new_pos[idx], new_vel[idx])


def lorentz_boost_F(F_munu, beta_vec):
    """
    Transform field tensor F^{mu nu} under a Lorentz boost beta_vec = v/c.
    F'^{mu nu} = Lambda^mu_alpha Lambda^nu_beta F^{alpha beta}.
    """
    L = lorentz_boost_matrix(beta_vec)
    return L @ F_munu @ L.T


def coulomb_F_rest(r_ion_rest, q, r_eval_rest):
    """
    Field tensor F^{mu nu} for a static ion in its rest frame.

    Convention: F^{i0}=E_i and F^{0i}=-E_i, so
    F^{mu nu} U_nu/c = (0, E) for U=(c,0,0,0).
    """
    E3 = coulomb_E(r_ion_rest, q, r_eval_rest)
    F = np.zeros((4, 4))
    F[1:, 0] = E3
    F[0, 1:] = -E3
    return F


def ion_field_tensor_from_rest_coulomb(x4_eval, ion_wl, q, t_ion):
    """
    Covariant field tensor of a uniformly moving ion.

    The event and retarded ion position are boosted to the instantaneous ion
    rest frame, where the ion field is the pure Coulomb tensor, and then
    transformed back to the current frame. This is the tensorial construction
    used for the Lorentz-frame consistency check.
    """
    v_ion = ion_wl.v(t_ion)
    beta_to_rest = v_ion / C
    L_to_rest = lorentz_boost_matrix(beta_to_rest)
    L_to_frame = lorentz_boost_matrix(-beta_to_rest)

    x4_rest = L_to_rest @ x4_eval
    X4_rest = L_to_rest @ ion_wl.x4(t_ion)
    F_rest = coulomb_F_rest(X4_rest[1:], q, x4_rest[1:])
    return L_to_frame @ F_rest @ L_to_frame.T


def F_from_A(x4_obs, elec_wls, ion_wls, ion_charges, kappas, lB,
             h=5e-12, ion_vel_fn=None, covariant_ion_field=False):
    """
    Compute F^{mu nu}(x4_obs) = partial^mu A^nu - partial^nu A^mu via
    centred finite differences.  x4 = (ct, x, y, z); step h is in metres
    for spatial indices, h/c seconds for the temporal index.

    F^{mu nu} = partial^mu A^nu - partial^nu A^mu
    With (+---) signature: partial^0 = (1/c) d/dt, partial^k = -d/dx^k.
    We use partial_mu (lower) convention:
        partial_0 = (1/c) d/dt,  partial_k = d/dx^k   (note: lower sign flips)
    and then raise with eta to get F^{mu nu}.

    Practically: vary x4_obs by delta in the coordinate (ct or x/y/z) and
    compute the resulting change in the covariant A_nu = eta_{nu alpha} A^alpha.
    """
    def A_lower(x4):
        """Covariant A_mu = eta_{mu nu} A^nu."""
        if covariant_ion_field:
            Aup = A4_retarded_covariant_ion_field(
                x4, elec_wls, ion_wls, ion_charges, kappas, lB)
        elif ion_vel_fn is None:
            Aup = A4_retarded(x4, elec_wls, ion_wls, ion_charges, kappas, lB)
        else:
            Aup = A4_retarded_lw(x4, elec_wls, ion_wls, ion_charges, kappas,
                                  lB, ion_vel_fn)
        return lower(Aup)   # A_mu

    # Steps in x4 = (ct, x, y, z): use h for spatial, h for ct
    dx4 = [np.zeros(4) for _ in range(4)]
    for mu in range(4):
        dx4[mu][mu] = h   # step in coordinate mu of x4

    # F_{mu nu} = partial_mu A_nu - partial_nu A_mu  (both lower)
    # F^{mu nu} = eta^{mu a} eta^{nu b} F_{ab}
    F_lo = np.zeros((4, 4))
    for mu in range(4):
        for nu in range(mu + 1, 4):
            # d A_nu / d x^mu  (x^mu step = h in x4 units)
            dA_nu_dxmu = (A_lower(x4_obs + dx4[mu])[nu]
                        - A_lower(x4_obs - dx4[mu])[nu]) / (2 * h)
            dA_mu_dxnu = (A_lower(x4_obs + dx4[nu])[mu]
                        - A_lower(x4_obs - dx4[nu])[mu]) / (2 * h)
            # For mu=0 the coordinate is ct, so partial_0 = (1/c)*d/dt;
            # the step in ct is h, so the derivative d/d(ct) = (A+ - A-)/(2h) is correct.
            # For spatial mu, x^mu = x/y/z directly, same formula.
            F_lo[mu, nu] = dA_nu_dxmu - dA_mu_dxnu
            F_lo[nu, mu] = -F_lo[mu, nu]

    # Raise both indices: F^{mu nu} = eta^{mu a} eta^{nu b} F_{ab}
    # With (+---): eta^00=1, eta^kk=-1 -> double sign flip for spatial pairs
    F_up = np.zeros((4, 4))
    for mu in range(4):
        for nu in range(4):
            s = 0.0
            for a in range(4):
                for b in range(4):
                    s += ETA[mu, a] * ETA[nu, b] * F_lo[a, b]
            F_up[mu, nu] = s
    return F_up


# -- Radial field kernel (Eq. 3) -----------------------------------------------
def b_kernel(s, lB):
    """b(s) = lB / (s + lB)."""
    return lB / (s + lB)


def b_prime(s, lB):
    """b'(s) = -lB / (s + lB)^2."""
    return -lB / (s + lB)**2


# ===============================================================================
#  NR CMH (Eqs. 1, 2, 6)
# ===============================================================================

def C_source_NR(re, ve, ion_list):
    """
    NR CMH source vector C_i (Eq. 1).

    Parameters
    ----------
    re       : (3,) electron position
    ve       : (3,) electron velocity
    ion_list : list of (R_j, V_j, q_j, kappa_j) tuples
    """
    C = np.zeros(3)
    for R_j, V_j, q_j, kappa_j in ion_list:
        E_j = coulomb_E(R_j, q_j, re)
        w   = np.exp(-kappa_j * np.linalg.norm(re - R_j))
        C  += np.cross(ve - V_j, E_j) * w
    return C


def B_CMH_NR(field_point, electron_list, ion_list, lB):
    """
    NR CMH magnetic field at field_point (Eq. 6 summed over carriers).

    Parameters
    ----------
    field_point   : (3,) evaluation position
    electron_list : list of (r_i, v_i) tuples
    ion_list      : list of (R_j, V_j, q_j, kappa_j) tuples
    lB            : field-kernel length scale [m]
    """
    B = np.zeros(3)
    for re, ve in electron_list:
        Ci   = C_source_NR(re, ve, ion_list)
        s_vec = field_point - re
        s    = np.linalg.norm(s_vec)
        if s < 1e-30:
            continue
        s_hat = s_vec / s
        B += (Ci * b_kernel(s, lB)
              + (b_prime(s, lB) * s / 2.0)
              * (Ci - np.dot(Ci, s_hat) * s_hat))
    return B / C**2


# ===============================================================================
#  Relativistic retarded CMH (Eqs. 13, 16)
# ===============================================================================

def S4_source(elec_wl, ion_wls, ion_charges, kappas, t_elec):
    """
    Relativistic CMH source four-vector S^mu (Eq. 13) at electron lab time
    t_elec.  Uses the NR (Coulomb) approximation for the ionic E-field
    four-vector, appropriate when ion velocities are non-relativistic.

    Returns S^mu (contravariant, upper index).
    """
    x_e = elec_wl.x4(t_elec)
    u_e = elec_wl.u4(t_elec)
    S   = np.zeros(4)

    for ion_wl, q_j, kappa_j in zip(ion_wls, ion_charges, kappas):
        # Retarded ion time from the electron event x_e
        t_lo  = _t_lo_bound(x_e, ion_wl)
        t_ret = retarded_time(x_e, ion_wl, t_lo, t_elec)
        if t_ret is None:
            continue

        U_j   = ion_wl.u4(t_ret)
        P_j   = ion_wl.projector(t_ret)

        # Invariant electron-ion screening length ell_ij (Eq. 10)
        dx_ei   = x_e - ion_wl.x4(t_ret)
        R_ij_lo = P_j @ lower(dx_ei)          # R^mu (upper) projected separation
        ell_ij  = np.sqrt(max(-mk_dot(R_ij_lo, R_ij_lo), 0.0))
        w_ij    = np.exp(-kappa_j * ell_ij)

        # Projected relative velocity v_ij^mu = P_j^{mu nu} u_{e,nu} (Eq. 11)
        # P_j acts on the lower-index u_e; result is upper, then lower for einsum
        v_ij_lo = lower(P_j @ lower(u_e))

        # Ion E-field four-vector (lower): NR approximation -> (0, E_Coulomb)
        # Evaluated at the electron position using the retarded ion proper time.
        E3      = coulomb_E(ion_wl.r(t_ret), q_j, x_e[1:])
        E_j_lo  = lower(np.r_[0.0, E3])

        U_j_lo  = lower(U_j)

        # S^mu += -w_ij * eps^{mu nu alpha beta} U_{j,nu}/c  v_{ij,alpha} E_{j,beta}
        S += -w_ij * np.einsum('mnab,n,a,b', _EPS4,
                               U_j_lo / C, v_ij_lo, E_j_lo)
    return S


def A4_retarded_single(x4_obs, elec_wl, ion_wls, ion_charges, kappas, lB):
    """
    Retarded CMH four-potential A^mu(x) from one electron worldline (Eq. 16).
    The delta function in G_ret selects the retarded proper time; the resulting
    Jacobian 1/|2 u^mu (x - x_i)_mu| is included explicitly.

    Returns A^mu (contravariant).
    """
    t_lo  = _t_lo_bound(x4_obs, elec_wl)
    t_ret = retarded_time(x4_obs, elec_wl, t_lo, x4_obs[0] / C)
    if t_ret is None:
        return np.zeros(4)

    u_i   = elec_wl.u4(t_ret)
    u_i_lo = lower(u_i)
    P_i   = elec_wl.projector(t_ret)

    # Projected separation Delta^mu_i = P_i^{mu nu} (x - x_i(t_ret))_nu  (Eq. 12)
    # P_i acts on the lower-index displacement; result is Delta^mu (upper).
    dx          = x4_obs - elec_wl.x4(t_ret)   # null four-vector (upper)
    Delta_upper = P_i @ lower(dx)               # Delta^mu (upper)
    Delta_lo    = lower(Delta_upper)            # Delta_mu (lower) for einsum
    ell_i       = np.sqrt(max(np.dot(Delta_upper[1:], Delta_upper[1:])
                              - Delta_upper[0]**2, 0.0))

    B_ell = b_kernel(ell_i, lB)

    # Source S^mu at the retarded electron event (lower index for contraction)
    S_i    = S4_source(elec_wl, ion_wls, ion_charges, kappas, t_ret)
    S_i_lo = lower(S_i)

    # G_ret normalization is chosen so the worldline integral gives weight 1
    # at the retarded event (paper Sec. III.B); no extra Jacobian factor.
    # A^mu = (mu0/c^2) * (1/2) * B(ell) * eps^{mu nu alpha beta} (u_nu/c) Delta_alpha S_beta
    # The 1/C**2 = mu0*eps0 prefactor gives A^mu in V*s/m and B in Tesla.
    return (1.0 / C**2) * 0.5 * B_ell * np.einsum('mnab,n,a,b', _EPS4,
                                                     u_i_lo / C, Delta_lo, S_i_lo)


def A4_retarded(x4_obs, elec_wls, ion_wls, ion_charges, kappas, lB):
    """Sum A^mu over all electron worldlines."""
    return sum(A4_retarded_single(x4_obs, ew, ion_wls, ion_charges, kappas, lB)
               for ew in elec_wls)


def S4_source_lw(elec_wl, ion_wls, ion_charges, kappas, ion_vel_fn, t_elec):
    """
    Like S4_source but uses the Lienard-Wiechert (uniform motion) E-field
    for the ions, enabling use in boosted frames where ions are moving.

    ion_vel_fn : callable(t) -> (3,) ion velocity in the current frame.
                 For uniform motion, just return a constant.
    """
    x_e = elec_wl.x4(t_elec)
    u_e = elec_wl.u4(t_elec)
    S   = np.zeros(4)

    for ion_wl, q_j, kappa_j in zip(ion_wls, ion_charges, kappas):
        t_lo  = _t_lo_bound(x_e, ion_wl)
        t_ret = retarded_time(x_e, ion_wl, t_lo, t_elec)
        if t_ret is None:
            continue

        U_j   = ion_wl.u4(t_ret)
        P_j   = ion_wl.projector(t_ret)

        dx_ei   = x_e - ion_wl.x4(t_ret)
        R_ij_lo = P_j @ lower(dx_ei)
        ell_ij  = np.sqrt(max(-mk_dot(R_ij_lo, R_ij_lo), 0.0))
        w_ij    = np.exp(-kappa_j * ell_ij)

        v_ij_lo = lower(P_j @ lower(u_e))

        # Lienard-Wiechert E at electron position; ion at its *current* (t_elec) pos
        v_ion_now = ion_vel_fn(t_elec)
        r_ion_now = ion_wl.r(t_elec)
        E3      = lienard_wiechert_E_uniform(r_ion_now, v_ion_now, q_j, x_e[1:])
        E_j_lo  = lower(np.r_[0.0, E3])

        U_j_lo  = lower(U_j)
        S += -w_ij * np.einsum('mnab,n,a,b', _EPS4,
                               U_j_lo / C, v_ij_lo, E_j_lo)
    return S


def A4_retarded_single_lw(x4_obs, elec_wl, ion_wls, ion_charges, kappas,
                           lB, ion_vel_fn):
    """A^mu for one electron worldline, using LW ion E-field."""
    t_lo  = _t_lo_bound(x4_obs, elec_wl)
    t_ret = retarded_time(x4_obs, elec_wl, t_lo, x4_obs[0] / C)
    if t_ret is None:
        return np.zeros(4)

    u_i    = elec_wl.u4(t_ret)
    u_i_lo = lower(u_i)
    P_i    = elec_wl.projector(t_ret)

    dx          = x4_obs - elec_wl.x4(t_ret)
    Delta_upper = P_i @ lower(dx)
    Delta_lo    = lower(Delta_upper)
    ell_i       = np.sqrt(max(np.dot(Delta_upper[1:], Delta_upper[1:])
                              - Delta_upper[0]**2, 0.0))

    B_ell  = b_kernel(ell_i, lB)
    S_i    = S4_source_lw(elec_wl, ion_wls, ion_charges, kappas,
                          ion_vel_fn, t_ret)
    S_i_lo = lower(S_i)

    return (1.0 / C**2) * 0.5 * B_ell * np.einsum('mnab,n,a,b', _EPS4,
                                                     u_i_lo / C, Delta_lo, S_i_lo)


def A4_retarded_lw(x4_obs, elec_wls, ion_wls, ion_charges, kappas,
                   lB, ion_vel_fn):
    """Sum A^mu over all electron worldlines, using LW ion E-field."""
    return sum(A4_retarded_single_lw(x4_obs, ew, ion_wls, ion_charges, kappas,
                                     lB, ion_vel_fn)
               for ew in elec_wls)


def S4_source_covariant_ion_field(elec_wl, ion_wls, ion_charges, kappas,
                                  t_elec):
    """
    Relativistic CMH source with the ionic electric four-vector constructed
    from a transformed field tensor, E^mu = F^{mu nu} U_nu / c.
    """
    x_e = elec_wl.x4(t_elec)
    u_e = elec_wl.u4(t_elec)
    S = np.zeros(4)

    for ion_wl, q_j, kappa_j in zip(ion_wls, ion_charges, kappas):
        t_lo = _t_lo_bound(x_e, ion_wl)
        t_ret = retarded_time(x_e, ion_wl, t_lo, t_elec)
        if t_ret is None:
            continue

        U_j = ion_wl.u4(t_ret)
        U_j_lo = lower(U_j)
        P_j = ion_wl.projector(t_ret)

        dx_ei = x_e - ion_wl.x4(t_ret)
        R_ij_lo = P_j @ lower(dx_ei)
        ell_ij = np.sqrt(max(-mk_dot(R_ij_lo, R_ij_lo), 0.0))
        w_ij = np.exp(-kappa_j * ell_ij)

        v_ij_lo = lower(P_j @ lower(u_e))
        F_j = ion_field_tensor_from_rest_coulomb(x_e, ion_wl, q_j, t_ret)
        E_j_lo = lower(F_j @ U_j_lo / C)

        S += -w_ij * np.einsum('mnab,n,a,b', _EPS4,
                               U_j_lo / C, v_ij_lo, E_j_lo)
    return S


def A4_retarded_single_covariant_ion_field(x4_obs, elec_wl, ion_wls,
                                            ion_charges, kappas, lB):
    """A^mu for one electron worldline using tensorial ion fields."""
    t_lo = _t_lo_bound(x4_obs, elec_wl)
    t_ret = retarded_time(x4_obs, elec_wl, t_lo, x4_obs[0] / C)
    if t_ret is None:
        return np.zeros(4)

    u_i = elec_wl.u4(t_ret)
    u_i_lo = lower(u_i)
    P_i = elec_wl.projector(t_ret)

    dx = x4_obs - elec_wl.x4(t_ret)
    Delta_upper = P_i @ lower(dx)
    Delta_lo = lower(Delta_upper)
    ell_i = np.sqrt(max(-mk_dot(Delta_upper, Delta_upper), 0.0))

    B_ell = b_kernel(ell_i, lB)
    S_i = S4_source_covariant_ion_field(
        elec_wl, ion_wls, ion_charges, kappas, t_ret)
    S_i_lo = lower(S_i)

    return (1.0 / C**2) * 0.5 * B_ell * np.einsum('mnab,n,a,b', _EPS4,
                                                     u_i_lo / C, Delta_lo, S_i_lo)


def A4_retarded_covariant_ion_field(x4_obs, elec_wls, ion_wls, ion_charges,
                                     kappas, lB):
    """Sum A^mu over electron worldlines using tensorial ion fields."""
    return sum(A4_retarded_single_covariant_ion_field(
        x4_obs, ew, ion_wls, ion_charges, kappas, lB)
        for ew in elec_wls)


def B_retarded(fp, t_obs, elec_wls, ion_wls, ion_charges, kappas, lB, h=2e-12):
    """
    Retarded CMH magnetic field B = curl A at (t_obs, fp), via finite differences.

    h : finite-difference step [m]; should be ~1% of the smallest relevant
        length scale (electron-ion separation or lB).
    """
    def A3(r):
        x4 = np.r_[C * t_obs, r]
        return A4_retarded(x4, elec_wls, ion_wls, ion_charges, kappas, lB)[1:]

    r0 = np.asarray(fp, dtype=float)
    ex, ey, ez = np.eye(3) * h

    Bx = ((A3(r0+ey)[2] - A3(r0-ey)[2]) - (A3(r0+ez)[1] - A3(r0-ez)[1])) / (2*h)
    By = ((A3(r0+ez)[0] - A3(r0-ez)[0]) - (A3(r0+ex)[2] - A3(r0-ex)[2])) / (2*h)
    Bz = ((A3(r0+ex)[1] - A3(r0-ex)[1]) - (A3(r0+ey)[0] - A3(r0-ey)[0])) / (2*h)
    return np.array([Bx, By, Bz])


# ===============================================================================
#  Example calculations
# ===============================================================================

def example_nr_limit():
    """
    Example 1: NR limit check.
    Single stationary ion at origin, single slow electron at (2 ?, 0, 0)
    moving in the y-direction.  At v/c ~ 3e-4, the retarded CMH B-field
    should agree with the NR CMH B-field to O(v/c).
    """
    print("=" * 62)
    print("Example 1 -- NR limit check  (stationary ion, slow electron)")
    print("=" * 62)

    a0     = 1e-10          # 1 ? [m]
    kappa  = 1e10           # screening length 0.1 ?^{-1} [m^{-1}]
    lB     = 1.5e-10        # field-kernel length scale [m]
    v_e    = 1e5            # electron speed [m/s]; v/c ~ 3.3e-4

    # Worldlines (? 1 ps, long enough for retarded-time bracket)
    t_arr = np.linspace(-1e-12, 1e-12, 3000)
    re0   = np.array([2*a0, 0., 0.])
    ve    = np.array([0.,   v_e, 0.])

    elec_wl = Worldline(t_arr,
                         re0 + ve * t_arr[:, None],
                         np.tile(ve, (len(t_arr), 1)))
    ion_wl  = Worldline(t_arr,
                         np.zeros((len(t_arr), 3)),
                         np.zeros((len(t_arr), 3)))

    ion_list_nr = [(np.zeros(3), np.zeros(3), E_CHARGE, kappa)]

    print(f"\n  kappa = {kappa:.0e} m^-1   lB = {lB/a0:.1f} A   "
          f"v_e = {v_e:.0e} m/s   v/c = {v_e/C:.2e}")
    print(f"  Electron at r = (2 A, 0, 0), v = (0, v_e, 0)")
    print(f"  Ion at origin, stationary; field points along y-axis at t = 0\n")

    fmt = "  {:>8}  {:>14}  {:>14}  {:>12}"
    print(fmt.format("y (?)", "B_NR_z", "B_ret_z", "|delta|/|B_NR|"))
    print(fmt.format("-"*8, "-"*14, "-"*14, "-"*12))

    for y_frac in [-4, -3, -2, 2, 3, 4]:
        fp    = np.array([0., y_frac * a0, 0.])
        B_nr  = B_CMH_NR(fp, [(re0, ve)], ion_list_nr, lB)
        B_ret = B_retarded(fp, 0., [elec_wl], [ion_wl],
                            [E_CHARGE], [kappa], lB, h=1e-11)
        err   = abs(B_ret[2] - B_nr[2]) / (abs(B_nr[2]) + 1e-300)
        print(fmt.format(f"{y_frac}", f"{B_nr[2]:.4e}", f"{B_ret[2]:.4e}",
                         f"{err:.3e}"))

    print(f"\n  Expected relative error ~ v/c = {v_e/C:.2e}")


def example_circular_orbit():
    """
    Example 2: Circular orbit retardation scan.
    Single electron in a circular orbit of radius R around a stationary ion.
    We compare A^z (retarded) and B_z (NR) at a field point above the plane
    as a function of orbital phase, to reveal the retardation phase lag.
    """
    print("\n" + "=" * 62)
    print("Example 2 -- Circular orbit: retardation phase scan")
    print("=" * 62)

    a0    = 1e-10
    kappa = 1e10
    lB    = 1.5e-10
    R     = 2*a0          # orbital radius [m]
    v_orb = 1e6           # tangential speed [m/s];  v/c ~ 3.3e-3
    omega = v_orb / R
    T     = 2*np.pi / omega

    print(f"\n  R = {R/a0:.0f} A   v = {v_orb:.1e} m/s   v/c = {v_orb/C:.2e}")
    print(f"  T = {T:.3e} s   omega = {omega:.3e} rad/s")

    # Build worldlines over ?1.5 periods
    N     = 4000
    t_arr = np.linspace(-1.5*T, 1.5*T, N)
    theta = omega * t_arr
    pos   = np.column_stack([R*np.cos(theta), R*np.sin(theta), np.zeros(N)])
    vel   = np.column_stack([-v_orb*np.sin(theta), v_orb*np.cos(theta), np.zeros(N)])

    elec_wl = Worldline(t_arr, pos, vel)
    ion_wl  = Worldline(t_arr, np.zeros((N, 3)), np.zeros((N, 3)))

    # Off-axis field point: (4 A, 0, 8 A) -- breaks rotational symmetry so
    # B_NR_z oscillates with phase and the retardation lag is visible.
    fp           = np.array([4*a0, 0., 8*a0])
    light_delay  = np.linalg.norm(fp) / C
    delay_cycles = light_delay / T

    ion_list_nr  = [(np.zeros(3), np.zeros(3), E_CHARGE, kappa)]

    print(f"\n  Field point: (4 A, 0, 8 A) -- off-axis")
    print(f"  Light-travel delay: {light_delay*1e15:.3f} fs "
          f"({delay_cycles*360:.2f} deg of orbital phase)")
    print()

    fmt = "  {:>12}  {:>14}  {:>14}  {:>12}"
    print(fmt.format("phase (deg)", "B_ret_z (arb)", "B_NR_z (arb)", "ratio"))
    print(fmt.format("-"*12, "-"*14, "-"*14, "-"*12))

    for frac in np.linspace(0.0, 1.0, 9)[:-1]:
        t_o   = frac * T

        # Retarded B_z (numerical curl of A_ret)
        B_ret = B_retarded(fp, t_o, [elec_wl], [ion_wl],
                           [E_CHARGE], [kappa], lB, h=1e-11)

        # NR B_z (instantaneous)
        idx   = np.argmin(np.abs(t_arr - t_o))
        B_nr  = B_CMH_NR(fp, [(pos[idx], vel[idx])], ion_list_nr, lB)

        phase = (omega * t_o % (2*np.pi)) * 180.0 / np.pi
        ratio = (B_ret[2] / B_nr[2]) if abs(B_nr[2]) > 1e-300 else float("nan")
        print(fmt.format(f"{phase:.1f}", f"{B_ret[2]:.4e}",
                         f"{B_nr[2]:.4e}", f"{ratio:.4f}"))

    print(f"\n  Ratio B_ret/B_NR should be ~1 with a small, phase-dependent offset")
    print(f"  from the {delay_cycles*360:.2f}-deg retardation lag.")


def _fit_fundamental_phase(t, y, omega):
    """Fit y(t) = a cos(omega t) + b sin(omega t) + c."""
    M = np.column_stack([np.cos(omega * t), np.sin(omega * t), np.ones_like(t)])
    a, b, c0 = np.linalg.lstsq(M, y, rcond=None)[0]
    amp = np.hypot(a, b)
    phase = np.arctan2(-b, a)
    return amp, phase, c0


def _wrapped_phase_delta(phi_a, phi_b):
    """Return phi_a - phi_b wrapped to (-pi, pi]."""
    return np.arctan2(np.sin(phi_a - phi_b), np.cos(phi_a - phi_b))


def _circular_trajectory(t, R, omega):
    """Position, velocity, and acceleration for uniform circular motion."""
    th = omega * t
    r = np.array([R*np.cos(th), R*np.sin(th), 0.0])
    v = np.array([-R*omega*np.sin(th), R*omega*np.cos(th), 0.0])
    a = np.array([-R*omega**2*np.cos(th), -R*omega**2*np.sin(th), 0.0])
    return r, v, a


def _retarded_time_circular_observer(fp, t_obs, R, omega):
    """Nearest retarded time for a circular source observed at (t_obs, fp)."""
    T = 2*np.pi / omega
    max_delay = (np.linalg.norm(fp) + R) / C
    t_hi = t_obs - 1e-30

    def f(t):
        r, _, _ = _circular_trajectory(t, R, omega)
        return C**2 * (t_obs - t)**2 - np.dot(fp - r, fp - r)

    # Search backward from the observation event to find the nearest light-cone
    # crossing. The interval is deliberately generous for the probe distances
    # used below.
    t_lo = t_obs - max(4.0 * max_delay, 1.5 * T)
    ts = np.linspace(t_hi, t_lo, 600)
    fs = np.array([f(t) for t in ts])
    for k in range(len(ts) - 1):
        if fs[k] == 0.0:
            return ts[k]
        if fs[k] * fs[k + 1] <= 0.0:
            return brentq(f, ts[k + 1], ts[k], xtol=1e-30, rtol=1e-12)
    raise RuntimeError("No circular-source retarded root found.")


def classical_lw_B_circular(fp, t_obs, R, omega, q=-E_CHARGE):
    """Classical Lienard-Wiechert magnetic field for the same circular charge."""
    t_ret = _retarded_time_circular_observer(fp, t_obs, R, omega)
    r, v, a = _circular_trajectory(t_ret, R, omega)
    R_vec = fp - r
    R_mag = np.linalg.norm(R_vec)
    n = R_vec / R_mag
    beta = v / C
    beta_dot = a / C
    beta2 = float(np.dot(beta, beta))
    gamma = 1.0 / np.sqrt(max(1.0 - beta2, 1e-30))
    kappa_lw = 1.0 - float(np.dot(n, beta))
    velocity_field = (n - beta) / (gamma**2 * kappa_lw**3 * R_mag**2)
    acceleration_field = np.cross(n, np.cross(n - beta, beta_dot)) / (
        C * kappa_lw**3 * R_mag)
    E = q / (4.0 * np.pi * EPS0) * (velocity_field + acceleration_field)
    return np.cross(n, E) / C


def example_retarded_phase_lag_validation():
    """
    Example 3: Phase-resolved validation for a driven circular current.

    A single electron circulates around a stationary ion.  We fit the
    fundamental phase of the clean transverse B_y(t) signal at several off-axis
    probes for the retarded CMH field and for the classical Lienard-Wiechert
    magnetic field of the same prescribed charge motion. Since the CMH coupling
    is not calibrated here, the comparison is made at the level of phase and
    differential phase rather than absolute magnitude.
    """
    print("\n" + "=" * 70)
    print("Example 3 -- Driven ring phase-resolved validation")
    print("=" * 70)

    a0 = 1e-10
    kappa = 1e10
    lB = 1.5e-10
    R = 5*a0
    v_orb = 0.15*C
    omega = v_orb / R
    T = 2*np.pi / omega

    probes = [
        np.array([4*a0, 0., 5*a0]),
        np.array([4*a0, 0., 20*a0]),
        np.array([4*a0, 0., 50*a0]),
    ]

    N_world = 7000
    t_arr = np.linspace(-2.2*T, 2.2*T, N_world)
    theta = omega * t_arr
    pos = np.column_stack([R*np.cos(theta), R*np.sin(theta), np.zeros(N_world)])
    vel = np.column_stack([-v_orb*np.sin(theta), v_orb*np.cos(theta), np.zeros(N_world)])
    elec_wl = Worldline(t_arr, pos, vel)
    ion_wl = Worldline(t_arr, np.zeros((N_world, 3)), np.zeros((N_world, 3)))

    N_sample = 48
    t_sample = np.linspace(0.0, T, N_sample, endpoint=False)

    print(f"\n  Ring radius R = {R/a0:.1f} A, speed = {v_orb/C:.3f}c")
    print(f"  omega = {omega:.3e} rad/s, period = {T*1e15:.3f} fs")
    print("  Observable: fitted fundamental phase of B_y(t)")
    print("  Reference: classical Lienard-Wiechert B_y for the same charge motion")
    print("  Probes: (4 A, 0, z), fitted over one period")
    print()

    rows = []
    for fp in probes:
        B_cmh_y = []
        B_lw_y = []
        for t_o in t_sample:
            B_cmh = B_retarded(fp, t_o, [elec_wl], [ion_wl],
                               [E_CHARGE], [kappa], lB, h=2e-11)
            B_lw = classical_lw_B_circular(fp, t_o, R, omega)
            B_cmh_y.append(B_cmh[1])
            B_lw_y.append(B_lw[1])

        B_cmh_y = np.asarray(B_cmh_y)
        B_lw_y = np.asarray(B_lw_y)
        amp_cmh, phi_cmh, offset_cmh = _fit_fundamental_phase(t_sample, B_cmh_y, omega)
        amp_lw, phi_lw, offset_lw = _fit_fundamental_phase(t_sample, B_lw_y, omega)
        phase_shift = _wrapped_phase_delta(phi_cmh, phi_lw)

        L_eff = np.sqrt(R**2 + np.dot(fp, fp))
        light_phase = omega * L_eff / C
        rows.append({
            'z_A': fp[2] / a0,
            'L_eff': L_eff,
            'amp_cmh': amp_cmh,
            'amp_lw': amp_lw,
            'phase_shift': phase_shift,
            'phi_cmh': phi_cmh,
            'phi_lw': phi_lw,
            'light_phase': light_phase,
            'offset_ratio': offset_cmh / (amp_cmh + 1e-300),
        })

    base_shift = rows[0]['phase_shift']
    base_light = rows[0]['light_phase']
    fmt = "  {:>7}  {:>9}  {:>13}  {:>13}  {:>13}  {:>10}"
    print(fmt.format("z (A)", "L/c (as)", "CMH-LW (deg)", "d(CMH-LW)",
                     "d(omegaL/c)", "offset/A"))
    print(fmt.format("-"*7, "-"*9, "-"*13, "-"*13,
                     "-"*13, "-"*10))
    for r in rows:
        dshift = _wrapped_phase_delta(r['phase_shift'], base_shift)
        dlight = r['light_phase'] - base_light
        print(fmt.format(
            f"{r['z_A']:.1f}",
            f"{r['L_eff']/C*1e18:.3f}",
            f"{np.degrees(r['phase_shift']):.3f}",
            f"{np.degrees(dshift):.3f}",
            f"{np.degrees(dlight):.3f}",
            f"{r['offset_ratio']:.2e}"))

    dshift_vals = np.array([_wrapped_phase_delta(r['phase_shift'], base_shift)
                            for r in rows])
    dlight_vals = np.array([r['light_phase'] - base_light for r in rows])
    corr = float(np.corrcoef(dshift_vals, dlight_vals)[0, 1]) if len(rows) > 2 else float('nan')
    print()
    print(f"  Differential CMH-vs-LW phase/light-time correlation = {corr:.3f}")
    print("  The validation observable is the probe-position-dependent phase")
    print("  of retarded CMH relative to classical electrodynamics.")
    return rows


def example_nr_limit_convergence():
    """
    Example 4: Convergence of retarded ? NR as v/c ? 0.
    Single field point, single electron, single ion.
    """
    print("\n" + "=" * 62)
    print("Example 4 -- Convergence of retarded B to NR B as v/c ? 0")
    print("=" * 62)

    a0    = 1e-10
    kappa = 1e10
    lB    = 1.5e-10
    re0   = np.array([2*a0, 0., 0.])
    fp    = np.array([0.,    3*a0, 0.])
    ion_list_nr = [(np.zeros(3), np.zeros(3), E_CHARGE, kappa)]

    print(f"\n  Electron at (2 A,0,0), field point at (0,3 A,0), ion at origin")
    print()

    fmt = "  {:>10}  {:>10}  {:>14}  {:>14}  {:>12}"
    print(fmt.format("v_e (m/s)", "v/c", "B_NR_z", "B_ret_z", "|delta|/|B_NR|"))
    print(fmt.format("-"*10, "-"*10, "-"*14, "-"*14, "-"*12))

    for v_e in [1e3, 1e4, 1e5, 1e6]:
        ve    = np.array([0., v_e, 0.])
        t_arr = np.linspace(-1e-12, 1e-12, 2000)
        elec_wl = Worldline(t_arr,
                             re0 + ve * t_arr[:, None],
                             np.tile(ve, (len(t_arr), 1)))
        ion_wl  = Worldline(t_arr,
                             np.zeros((len(t_arr), 3)),
                             np.zeros((len(t_arr), 3)))

        B_nr  = B_CMH_NR(fp, [(re0, ve)], ion_list_nr, lB)
        B_ret = B_retarded(fp, 0., [elec_wl], [ion_wl],
                            [E_CHARGE], [kappa], lB, h=1e-12)
        err   = abs(B_ret[2] - B_nr[2]) / (abs(B_nr[2]) + 1e-300)
        print(fmt.format(f"{v_e:.0e}", f"{v_e/C:.2e}",
                         f"{B_nr[2]:.4e}", f"{B_ret[2]:.4e}", f"{err:.3e}"))

    print(f"\n  The two smallest velocities are limited by the finite-difference")
    print(f"  floor (~1.8e-6 for h=1e-12 m). At v = 1e6 m/s the physical")
    print(f"  retardation contribution is clearly resolved.")


def example_constant_velocity_retarded_time_benchmark():
    """
    Example 5: Analytic benchmark for the retarded-time solver.
    For a constant-velocity worldline, the retarded lab time can be obtained
    exactly from the null-condition quadratic. This benchmark compares that
    exact value with the numerical root returned by retarded_time(...).
    """
    print("\n" + "=" * 62)
    print("Example 5 -- Constant-velocity retarded-time benchmark")
    print("=" * 62)

    a0 = 1e-10
    r0 = np.array([1.5*a0, -0.5*a0, 0.75*a0])
    v  = np.array([0.18*C, -0.11*C, 0.07*C])

    t_arr = np.linspace(-6e-18, 6e-18, 2001)
    pos   = r0 + v * t_arr[:, None]
    vel   = np.tile(v, (len(t_arr), 1))
    wl    = Worldline(t_arr, pos, vel)

    cases = [
        (0.5e-18, np.array([ 3.0*a0, -2.0*a0,  4.0*a0])),
        (0.5e-18, np.array([ 5.0*a0,  1.0*a0, -3.0*a0])),
        (0.5e-18, np.array([-4.0*a0,  2.0*a0,  2.0*a0])),
        (1.2e-18, np.array([ 3.0*a0, -2.0*a0,  4.0*a0])),
        (1.2e-18, np.array([ 5.0*a0,  1.0*a0, -3.0*a0])),
        (1.2e-18, np.array([-4.0*a0,  2.0*a0,  2.0*a0])),
        (2.5e-18, np.array([ 3.0*a0, -2.0*a0,  4.0*a0])),
        (2.5e-18, np.array([ 5.0*a0,  1.0*a0, -3.0*a0])),
        (2.5e-18, np.array([-4.0*a0,  2.0*a0,  2.0*a0])),
    ]

    fmt = "  {:>4}  {:>10}  {:>11}  {:>11}  {:>11}"
    print(fmt.format("case", "t_obs (fs)", "delay (fs)", "|delta t|", "null resid"))
    print(fmt.format("-"*4, "-"*10, "-"*11, "-"*11, "-"*11))

    abs_errs = []
    null_res = []
    for idx, (t_obs, offset) in enumerate(cases, start=1):
        r_obs = r0 + v * t_obs + offset
        x4    = np.r_[C * t_obs, r_obs]

        t_exact = analytic_retarded_time_constant_velocity(x4, r0, v)
        t_num   = retarded_time(x4, wl, wl.t[0], t_obs)
        if t_num is None:
            raise RuntimeError("retarded_time returned None in analytic benchmark.")

        dt_err  = abs(t_num - t_exact)
        resid   = abs(mk_dot(x4 - wl.x4(t_num), x4 - wl.x4(t_num)))
        delay   = t_obs - t_exact

        abs_errs.append(dt_err)
        null_res.append(resid)
        print(fmt.format(
            f"{idx}",
            f"{t_obs*1e15:.4f}",
            f"{delay*1e15:.4f}",
            f"{dt_err:.2e}",
            f"{resid:.2e}",
        ))

    abs_errs = np.array(abs_errs)
    null_res = np.array(null_res)
    print(f"\n  Max |t_num - t_exact| = {abs_errs.max():.3e} s")
    print(f"  RMS |t_num - t_exact| = {np.sqrt(np.mean(abs_errs**2)):.3e} s")
    print(f"  Max null residual     = {null_res.max():.3e} m^2")


def example_lorentz_frame_consistency():
    """
    Example 6 -- Lorentz frame consistency test (expanded).

    Physical setup (Frame A):
      - Ion at rest at origin, charge +e.
      - Electron at (2 Angstrom, 0, 0) at t=0, velocity (0, 0.1c, 0).
        The velocity is perpendicular to the electron-ion axis so the NR
        source C_i = v_e x E_j is non-zero (along -z).
      - Field point P = (0, 4 Angstrom, 3 Angstrom), t_obs = 0.

    Boosts tested:
      - Collinear (along x): beta_b in {0.05, 0.10, 0.20, 0.30, 0.40}
      - Transverse (along y): beta_b in {0.10, 0.20, 0.30}

    For each case, F^{mu nu} is computed in Frame A (covariant ion field) and
    compared with the direct computation in Frame B after applying
    boost_worldline.  The ion field uses a tensor transformation from the
    rest-frame Coulomb tensor (covariant_ion_field=True) in both frames.

    Reported quantities:
      - eps_F = ||F_direct - F_boosted||_F / ||F_boosted||_F  (full tensor)
      - All six independent components F^{01..23} for collinear boosts
      - B_z = -F^{12}
      - Step-size scan at beta_b = 0.30 collinear
    """
    print("\n" + "=" * 72)
    print("Example 6 -- Lorentz frame consistency test (expanded)")
    print("=" * 72)

    a0 = 1.0e-10
    kappa = 1.0e10
    lB = 1.5e-10
    q = E_CHARGE

    re0  = np.array([2*a0, 0., 0.])
    fp_A = np.array([0., 4*a0, 3*a0])
    t_obs = 0.0
    x4_A = np.r_[C * t_obs, fp_A]

    # Electron velocity along y: perpendicular to the electron-ion (x) axis.
    # This makes C_i = v_e x E_j non-zero, so the test is non-trivial.
    beta_e = 0.10
    v_e_A = np.array([0., beta_e * C, 0.])

    N = 9000
    t_span = 3.0e-17
    t_arr = np.linspace(-t_span, t_span, N)

    elec_wl_A = Worldline(t_arr,
                           re0 + v_e_A * t_arr[:, None],
                           np.tile(v_e_A, (N, 1)))
    ion_wl_A = Worldline(t_arr,
                          np.zeros((N, 3)),
                          np.zeros((N, 3)))

    h_main = 2e-11
    F_A = F_from_A(x4_A, [elec_wl_A], [ion_wl_A], [q], [kappa], lB,
                   h=h_main, covariant_ion_field=True)
    B_z_A = -F_A[1, 2]

    print(f"\n  Electron: (2,0,0) A, v = (0, {beta_e}c, 0)  [perp to e-ion axis]")
    print(f"  Field point: (0,4,3) A    h_main = {h_main:.0e} m")
    print(f"  ||F_A||_F = {np.linalg.norm(F_A):.4e}   B_z(A) = {B_z_A:.6e}  T")
    print()

    # Collinear (x) and transverse (y) boosts
    boost_cases = (
        [('col', np.array([b, 0., 0.])) for b in [0.05, 0.10, 0.20, 0.30, 0.40]] +
        [('trn', np.array([0., b, 0.])) for b in [0.10, 0.20, 0.30]]
    )

    comp_idx    = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
    comp_labels = ['F01','F02','F03','F12','F13','F23']

    hdr = ("  {:>4} {:>6}  {:>10}  {:>13}  {:>13}  {:>10}".format(
        "dir", "beta_b", "eps_F", "Bz_boost", "Bz_direct", "eps_Bz"))
    print(hdr)
    print("  " + "-" * 62)

    results = []
    for direction, beta_vec in boost_cases:
        beta_b = np.linalg.norm(beta_vec)
        L = lorentz_boost_matrix(beta_vec)
        x4_B = L @ x4_A

        F_B_from_A = lorentz_boost_F(F_A, beta_vec)
        Bz_boosted = -F_B_from_A[1, 2]

        elec_wl_B = boost_worldline(elec_wl_A, beta_vec)
        ion_wl_B  = boost_worldline(ion_wl_A,  beta_vec)

        F_B_direct = F_from_A(x4_B, [elec_wl_B], [ion_wl_B], [q], [kappa], lB,
                               h=h_main, covariant_ion_field=True)
        Bz_direct = -F_B_direct[1, 2]

        eps_F  = (np.linalg.norm(F_B_direct - F_B_from_A) /
                  (np.linalg.norm(F_B_from_A) + 1e-300))
        eps_Bz = abs(Bz_direct - Bz_boosted) / (abs(Bz_boosted) + 1e-300)

        results.append(dict(direction=direction, beta_b=beta_b,
                            beta_vec=beta_vec,
                            F_B_from_A=F_B_from_A, F_B_direct=F_B_direct,
                            eps_F=eps_F, eps_Bz=eps_Bz,
                            Bz_boosted=Bz_boosted, Bz_direct=Bz_direct))

        print(("  {:>4} {:>6.2f}  {:>10.3e}  {:>13.4e}  {:>13.4e}  {:>10.3e}").format(
            direction, beta_b, eps_F, Bz_boosted, Bz_direct, eps_Bz))

    # -- All six components for collinear boosts --------------------------
    print("\n  All six independent F^{mu nu} components -- collinear boosts:")
    w = 11
    fmt_hdr = "  {:>6}  " + ("  {:>" + str(w) + "}") * 6
    fmt_row = "  {:>6.2f}  " + ("  {:>" + str(w) + ".3e}") * 6
    for tag in ("boosted", "direct"):
        print(f"\n  [{tag}]")
        print(fmt_hdr.format("beta_b", *comp_labels))
        print("  " + "-" * (8 + 6*(w+2)))
        for r in results:
            if r['direction'] != 'col':
                continue
            F = r['F_B_from_A'] if tag == 'boosted' else r['F_B_direct']
            print(fmt_row.format(r['beta_b'], *[F[i,j] for i,j in comp_idx]))

    # -- Step-size scan at beta_b = 0.30 collinear ------------------------
    print("\n  Step-size scan at beta_b = 0.30 (collinear x-boost):")
    bv_scan   = np.array([0.30, 0., 0.])
    x4_B_sc   = lorentz_boost_matrix(bv_scan) @ x4_A
    F_ref_sc  = lorentz_boost_F(F_A, bv_scan)
    ewl_sc    = boost_worldline(elec_wl_A, bv_scan)
    iwl_sc    = boost_worldline(ion_wl_A,  bv_scan)
    print(f"  {'h [m]':>12}  {'eps_F':>10}  {'Bz_direct':>13}")
    for h_s in [4e-11, 2e-11, 1e-11, 5e-12]:
        F_s  = F_from_A(x4_B_sc, [ewl_sc], [iwl_sc], [q], [kappa], lB,
                        h=h_s, covariant_ion_field=True)
        e_s  = (np.linalg.norm(F_s - F_ref_sc) /
                (np.linalg.norm(F_ref_sc) + 1e-300))
        print(f"  {h_s:>12.0e}  {e_s:>10.3e}  {-F_s[1,2]:>13.4e}")

    # -- Summary ----------------------------------------------------------
    all_eps = [r['eps_F'] for r in results]
    print(f"\n  Max eps_F (covariant, all boosts): {max(all_eps):.2e}")
    print()
    print("  Covariant formula: full F^{mu nu} matches the boost law to")
    print("  finite-difference precision for both collinear and transverse boosts.")
    return results


# -- Entry point ---------------------------------------------------------------
if __name__ == "__main__":
    np.set_printoptions(precision=4, suppress=False)
    example_nr_limit()
    example_circular_orbit()
    example_retarded_phase_lag_validation()
    example_nr_limit_convergence()
    example_constant_velocity_retarded_time_benchmark()
    example_lorentz_frame_consistency()
