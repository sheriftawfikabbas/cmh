"""Float64 PyTorch backend of the particle correlation-potential assembly."""
import torch
import numpy as np
from .correlation import MU0, KAPPA


def expn2(x):
    """E_2(x), x>=0: convergent E1 series below 1, E2 continued fraction above.

    Entirely device arithmetic; no pair matrices are copied back to the CPU.
    The continued fraction is the standard incomplete-gamma representation.
    """
    small = x <= 1
    xs = torch.where(small & (x > 0), x, torch.ones_like(x))
    term = -xs
    series = term.clone()
    for j in range(2, 25):
        term = term * (-xs/j)
        series = series + term/j
    e1 = -0.5772156649015328606 - torch.log(xs) - series
    low = torch.exp(-xs) - xs*e1
    xl = torch.where(small, torch.ones_like(x), x)
    b = xl + 2
    c = torch.full_like(x, 1e300)
    d = 1/b
    h = d.clone()
    for j in range(1, 81):
        a = -j*(j+1.0)
        b = b+2
        d = 1/(a*d+b)
        c = b+a/c
        h = h*c*d
    high = h*torch.exp(-xl)
    return torch.where(x == 0, torch.ones_like(x), torch.where(small, low, high))


def receiver_potentials(recv, recv_vel, screening, groups, softening=0.0,
                        budget=2_000_000, box=None):
    """As correlation.receiver_potentials, with input tensors on one device."""
    out = torch.zeros_like(recv)
    frame = recv_vel[0] if len(recv_vel) else torch.zeros(3, dtype=recv.dtype, device=recv.device)
    for pos, vel, charge, weight, self_indices in groups:
        rows = max(1, int(budget // max(len(pos), 1)))
        for start in range(0, len(recv), rows):
            stop = min(start+rows, len(recv))
            delta = recv[start:stop, None]-pos[None]
            if box is not None:
                delta -= box*torch.round(delta/box)
            distance = torch.sqrt((delta*delta).sum(-1)+softening**2)
            masked = None
            if self_indices is not None:
                cols = self_indices[start:stop]
                ok = cols >= 0
                masked = (torch.arange(stop-start, device=recv.device)[ok], cols[ok])
                distance[masked] = 1.0
            w = weight[start:stop] if weight.ndim == 2 else weight
            coefficient = expn2(screening[start:stop, None]*distance)/distance*charge[None]*w
            if masked is not None:
                coefficient[masked] = 0.0
            out[start:stop] += coefficient@(vel-frame)-(recv_vel[start:stop]-frame)*coefficient.sum(1)[:, None]
    return MU0/(4*np.pi)*out


def point_field(points, positions, potentials, weights, kappa=KAPPA, budget=2_000_000):
    out = torch.zeros_like(points)
    weighted = potentials*weights[:, None]
    rows = max(1, int(budget//max(len(positions), 1)))
    for start in range(0, len(points), rows):
        stop = min(start+rows, len(points))
        delta = points[start:stop, None]-positions[None]
        distance = torch.linalg.vector_norm(delta, dim=-1)
        direction = delta/torch.where(distance > 0, distance, 1.0)[..., None]
        coefficient = kappa*(distance+2*kappa)/(distance+kappa)**3
        out[start:stop] = (coefficient[..., None]*torch.linalg.cross(weighted[None], direction, dim=-1)).sum(1)
    return out
