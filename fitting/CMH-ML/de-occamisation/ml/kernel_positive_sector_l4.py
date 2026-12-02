"""Positive-sector L4 kernel with separate contact and interior responses.

All parameters are raw, trainable scalar leaves.  Distances passed to ``b0``
and ``b`` are in metres; ``log_k1`` and ``log_k2`` are natural logarithms of
lengths expressed in pm, matching ``KernelSmooth``.  Bounded optimisers can
consume :meth:`parameter_bounds` directly.  In particular, the amplitudes
satisfy ``0 <= a_c, a_i <= 3`` when those bounds are enforced, so the radial
kernel is positive for positive distances and nonnegative at the origin.

The two quartic windows vanish with their first three radial derivatives at
both joins.  Thus the response is C3, not C4: fourth derivatives generally
jump at s=k2 and s=R.  This module contains no physical-channel evaluator.
"""

import numpy as np
import torch
import torch.nn as nn

from kernel_net import DEVICE, F64


class PositiveSectorKernelL4(nn.Module):
    """L1 anchor deformed by nonnegative contact/interior sector windows."""

    R_M = 10e-9
    _BOUNDS = {
        "log_k1": (float(np.log(0.3)), float(np.log(350.0))),
        "log_k2": (float(np.log(0.3)), float(np.log(190.0))),
        "lam": (0.0, 4.0),
        "a_c": (0.0, 3.0),
        "a_i": (0.0, 3.0),
    }

    def __init__(self, anchor=(np.log(45.8), np.log(23.2), 1.81),
                 a_c=0.0, a_i=0.0):
        super().__init__()
        initial = dict(log_k1=anchor[0], log_k2=anchor[1], lam=anchor[2],
                       a_c=a_c, a_i=a_i)
        for name, value in initial.items():
            lower, upper = self._BOUNDS[name]
            if not lower <= float(value) <= upper:
                raise ValueError(f"{name} must lie in [{lower}, {upper}]")
        for name, value in initial.items():
            setattr(self, name, nn.Parameter(
                torch.tensor(value, dtype=F64, device=DEVICE)))
        self.register_buffer("R", torch.tensor(self.R_M, dtype=F64,
                                               device=DEVICE))

    def parameter_bounds(self):
        """Return ``(name, parameter, (lower, upper))`` trainer records.

        ``log_k1`` and ``log_k2`` bounds are on log(pm), while the remaining
        bounds are on dimensionless raw parameters.  The returned parameters
        are the actual leaves, in ``named_parameters()`` order, for direct use
        by a bounded trainer or a projection routine.
        """
        return tuple((name, parameter, self._BOUNDS[name])
                     for name, parameter in self.named_parameters())

    def _distance(self, s_m):
        if not isinstance(s_m, torch.Tensor):
            s_m = torch.as_tensor(s_m)
        return s_m.to(dtype=self.log_k1.dtype, device=self.log_k1.device)

    def _k2_m(self):
        return torch.exp(self.log_k2) * 1e-12

    def H_c(self, s_m):
        """Contact window ``(1-s/k2)^4`` on ``0 <= s < k2``."""
        s = self._distance(s_m)
        y = torch.clamp(1.0 - s / self._k2_m(), min=0.0, max=1.0)
        inside = (s >= 0.0) & (s < self._k2_m())
        return torch.where(inside, y ** 4, torch.zeros_like(y))

    def H_i(self, s_m):
        """Interior quartic log-distance window on ``k2 < s < R``."""
        s = self._distance(s_m)
        k2 = self._k2_m()
        # The lower clamp only makes log(0) finite.  That point is outside the
        # interior mask, so it does not change either the function or its
        # active-domain derivatives.
        ratio = torch.clamp(s / k2, min=torch.finfo(s.dtype).tiny)
        x_raw = torch.log(ratio) / torch.log(self.R / k2)
        x = torch.clamp(x_raw, min=0.0, max=1.0)
        inside = (s > k2) & (s < self.R)
        value = 256.0 * x ** 4 * (1.0 - x) ** 4
        return torch.where(inside, value, torch.zeros_like(value))

    def b0(self, s_m):
        """Undeformed L1 anchor, with k1 and k2 converted from pm to m."""
        s = self._distance(s_m)
        k1 = torch.exp(self.log_k1) * 1e-12
        k2 = self._k2_m()
        return k1 * (s + self.lam * k2) / (s + k2) ** 2

    def b(self, s_m):
        """Positive-sector response ``b0 * (1 + a_c H_c + a_i H_i)``."""
        s = self._distance(s_m)
        return self.b0(s) * (1.0 + self.a_c * self.H_c(s)
                             + self.a_i * self.H_i(s))

    def diagnostics(self):
        """Return detached parameter values and declared-bound status."""
        with torch.no_grad():
            return dict(
                k1_pm=float(torch.exp(self.log_k1)),
                k2_pm=float(torch.exp(self.log_k2)),
                lam=float(self.lam),
                a_c=float(self.a_c),
                a_i=float(self.a_i),
                R_m=float(self.R),
                bounds_satisfied=all(
                    bool(lower <= parameter.item() <= upper)
                    for _, parameter, (lower, upper) in self.parameter_bounds()
                ),
            )
