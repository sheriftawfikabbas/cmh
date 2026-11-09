"""Production CMH2: microscopic correlation potentials and their curl assembly.

Positions/velocities are SI, partner charges are coulombs, p_i is T m.
No current-density input is used. The normalized source distribution is
h_i = delta(x-r_i); source weights count particles or quadrature elements.
The previous sampled-C assembly is available only for historical comparisons.
"""
from __future__ import annotations

import numpy as np
from scipy.special import expn

MODEL_NAME = "CMH2"
ASSEMBLY = "correlation_point"
KAPPA = 1.4357027503708346e-12  # 30 nm correlation-assembly profile refit
MU0 = 4e-7 * np.pi
QE = 1.602176634e-19


def radial_potential(distance, screening):
    """F_k(d)=E_2(kd)/d; F_0=1/d and F'_k=-exp(-kd)/d**2."""
    distance, screening = np.broadcast_arrays(
        np.asarray(distance, float), np.asarray(screening, float))
    if np.any(distance <= 0) or np.any(screening < 0):
        raise ValueError("Distances must be positive and screening nonnegative")
    # Masked self-pairs can have d=inf, including at k=0.
    finite = np.isfinite(distance)
    x = np.zeros_like(distance)
    np.multiply(screening, distance, out=x, where=finite)
    return np.where(finite, expn(2, x) / distance, 0.0)


def receiver_potentials(recv, recv_vel, screening, groups, softening=0.0,
                        chunk=256, box=None):
    """p_i=(mu0/4pi) sum_j q_j(v_j-v_i) F_{k_i}(d_ij).

    groups: (positions, velocities, charges_C, pair_weights, self_indices).
    self_indices maps each receiver into a partner group; -1 means absent.
    Pair weights may have shape (partners,) or (receivers, partners).
    box applies minimum-image distances to the *inner* pair calculation;
    point_field is an open-space field, not a periodic Ewald evaluation.
    """
    recv, recv_vel = np.asarray(recv, float), np.asarray(recv_vel, float)
    screening = np.broadcast_to(np.asarray(screening, float), (len(recv),))
    if softening < 0 or chunk < 1:
        raise ValueError("Softening must be nonnegative and chunk positive")
    out = np.zeros_like(recv)
    frame = recv_vel[0] if len(recv_vel) else np.zeros(3)
    for start in range(0, len(recv), chunk):
        stop = min(start + chunk, len(recv))
        for pos, vel, charge, weight, self_indices in groups:
            pos, vel = np.asarray(pos, float), np.asarray(vel, float)
            delta = recv[start:stop, None] - pos[None]
            if box is not None:
                delta -= box * np.rint(delta / box)
            distance = np.sqrt(np.sum(delta * delta, axis=-1) + softening**2)
            masked = None
            if self_indices is not None:
                cols = np.asarray(self_indices)[start:stop]
                ok = cols >= 0
                masked = (np.arange(stop-start)[ok], cols[ok])
                distance[masked] = 1.0
            weight = np.asarray(weight, float)
            if weight.ndim == 2:
                weight = weight[start:stop]
            coefficient = radial_potential(distance, screening[start:stop, None])
            coefficient *= np.asarray(charge, float)[None] * weight
            if masked is not None:
                coefficient[masked] = 0.0
            # Remove a common velocity before matrix products to preserve
            # boost invariance when the laboratory drift is much larger
            # than the relative velocities that generate the source.
            out[start:stop] += coefficient @ (vel-frame) - (recv_vel[start:stop]-frame) * coefficient.sum(1)[:, None]
    return MU0 / (4*np.pi) * out


def particle_potentials(positions, velocities, charges, screening,
                       softening=0.0, chunk=256, pair_weights=None, box=None):
    """Convenience API for explicit particles, charges in coulombs."""
    weights = np.ones(len(positions)) if pair_weights is None else pair_weights
    return receiver_potentials(positions, velocities, screening,
        [(positions, velocities, charges, weights, np.arange(len(positions)))],
        softening, chunk, box)


def point_field(points, positions, potentials, weights=None, kappa=KAPPA,
                pair_budget=2_000_000):
    """B=sum_i w_i kappa(s+2kappa)/(s+kappa)^3 (p_i x s_hat).

    Potentials are T m, not the diagnostic axial C_i in tesla.
    The own-particle contribution at coincidence is its symmetric limit, zero.
    Finite distributions h_i would define a different near-field model.
    """
    points, positions = np.asarray(points, float), np.asarray(positions, float)
    if kappa <= 0 or pair_budget < 1:
        raise ValueError("kappa and pair_budget must be positive")
    weights = np.ones(len(positions)) if weights is None else np.asarray(weights, float)
    weighted = np.asarray(potentials, float) * weights[:, None]
    if weighted.shape != positions.shape:
        raise ValueError("One three-component potential is required per source")
    out = np.zeros_like(points)
    rows = max(1, int(pair_budget // max(len(positions), 1)))
    for start in range(0, len(points), rows):
        stop = min(start+rows, len(points))
        delta = points[start:stop, None] - positions[None]
        distance = np.linalg.norm(delta, axis=-1)
        direction = np.divide(delta, distance[..., None], out=np.zeros_like(delta),
                              where=distance[..., None] > 0)
        coefficient = kappa*(distance+2*kappa)/(distance+kappa)**3
        out[start:stop] = np.sum(coefficient[..., None] *
            np.cross(weighted[None], direction), axis=1)
    return out


def moments(positions, potentials, weights, kappa=KAPPA):
    """The 1/r source moment is zero structurally; Pi controls the 1/r^2 tail.

    B_2=kappa Pi x r_hat/r^2. Pi=0 does not alone guarantee a pure
    vacuum magnetic dipole: the first P tensor must also be examined.
    """
    positions = np.asarray(positions, float)
    weighted = np.asarray(potentials, float)*np.asarray(weights, float)[:, None]
    total = weighted.sum(0)
    tensor = positions.T @ weighted
    scale = np.linalg.norm(weighted, axis=1).sum()
    tensor_scale = np.linalg.norm(tensor)
    return dict(integral_P_T_m=total.tolist(),
        relative_P_closure=float(np.linalg.norm(total)/scale) if scale else 0.0,
        first_P_moment_T_m2=tensor.tolist(),
        relative_symmetric_first_P_moment=float(np.linalg.norm((tensor+tensor.T)/2)/tensor_scale) if tensor_scale else 0.0,
        effective_magnetic_moment_A_m2=(2*np.pi*kappa/MU0*np.cross(positions, weighted).sum(0)).tolist())
