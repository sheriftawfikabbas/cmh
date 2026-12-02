"""Running-tail L4 deformation of the parametric radial CMH kernel.

The anchor is

    b0(s) = k1 (s + lam k2) / (s + k2)^2,

with k1 and k2 stored as natural logarithms in pm.  Outside R = 10 nm,

    b(s) = b0(s) exp(q(s)),
    q(s) = alpha [1 - exp(-(log(s/R) / tau)^4)],
    tau = log(R_run/R),

and q is exactly zero for s < R.  Because q = O(log(s/R)^4) at the join,
the deformation and its first three log-radial derivatives vanish there;
multiplication by the smooth anchor therefore preserves C3 continuity of
b and its first three radial derivatives.

The only trainables are the five radial-kernel scalars log_k1, log_k2,
lam, alpha_raw, and log_R_run_m.  In particular, eta and the local
receiver rule are deliberately not represented here.  The map
alpha = log(4) tanh(alpha_raw) enforces |alpha| < log(4), while direct
logarithmic bounds keep R_run in [11 nm, 1 micrometre].  The default
alpha_raw = 0 is an exact, parameter-for-parameter nesting of b0.

Later integration gates: this tail is not compactly supported.  Any
quadrature must resolve the log-radial running region and demonstrate
convergence under increased node count and upper cutoff.  Beyond the
running region the exact remainder is a saturated k1*exp(alpha)/s tail;
a truncation that assumes an undeformed k1/s tail is not valid.
"""

import math

import torch
import torch.nn as nn

from kernel_net import DEVICE, F64


class KernelRunningTailL4(nn.Module):
    """Five-parameter running-tail radial kernel, with trainer bounds."""

    R_M = 10.0e-9
    R_RUN_LIMITS_M = (11.0e-9, 1.0e-6)
    K1_LIMITS_PM = (0.3, 350.0)
    K2_LIMITS_PM = (0.3, 190.0)
    LAM_LIMITS = (0.0, 4.0)
    ALPHA_LIMIT = math.log(4.0)
    DEFAULT_ANCHOR = (math.log(45.8), math.log(23.2), 1.81)

    def __init__(self, anchor=DEFAULT_ANCHOR, alpha_raw=0.0,
                 R_run_m=100.0e-9):
        super().__init__()
        if len(anchor) != 3:
            raise ValueError("anchor must be (log_k1_pm, log_k2_pm, lam)")
        if not self.R_RUN_LIMITS_M[0] <= R_run_m <= self.R_RUN_LIMITS_M[1]:
            raise ValueError("R_run_m must lie in [11 nm, 1 micrometre]")
        self.log_k1 = nn.Parameter(torch.tensor(anchor[0], dtype=F64,
                                                device=DEVICE))
        self.log_k2 = nn.Parameter(torch.tensor(anchor[1], dtype=F64,
                                                device=DEVICE))
        self.lam = nn.Parameter(torch.tensor(anchor[2], dtype=F64,
                                             device=DEVICE))
        self.alpha_raw = nn.Parameter(torch.tensor(alpha_raw, dtype=F64,
                                                   device=DEVICE))
        self.log_R_run_m = nn.Parameter(torch.tensor(math.log(R_run_m),
                                                      dtype=F64, device=DEVICE))

    @property
    def alpha(self):
        """Saturated log deformation, constrained to (-log(4), log(4))."""
        return self.ALPHA_LIMIT * torch.tanh(self.alpha_raw)

    @property
    def R_run_m(self):
        """Running scale in metres (a value, not a sixth trainable)."""
        return torch.exp(self.log_R_run_m)

    @property
    def tau(self):
        """Dimensionless log-radial running width log(R_run/R)."""
        return self.log_R_run_m - math.log(self.R_M)

    @classmethod
    def parameter_bounds(cls):
        """Bounds keyed by ``named_parameters()`` names.

        Logarithms are natural logs; k1/k2 bounds are converted from pm and
        log_R_run_m bounds from metres.  Infinite alpha_raw bounds indicate
        that no wall is needed because tanh enforces the physical alpha
        bound directly.
        """
        return {
            "log_k1": tuple(math.log(v) for v in cls.K1_LIMITS_PM),
            "log_k2": tuple(math.log(v) for v in cls.K2_LIMITS_PM),
            "lam": cls.LAM_LIMITS,
            "alpha_raw": (-math.inf, math.inf),
            "log_R_run_m": tuple(math.log(v) for v in cls.R_RUN_LIMITS_M),
        }

    def bounds_penalty(self, scale=1.0e6):
        """Differentiable two-sided squared wall in raw parameter space."""
        parameters = dict(self.named_parameters())
        if set(parameters) != set(self.parameter_bounds()):
            raise RuntimeError("parameter bounds do not match trainable parameters")
        total = self.log_k1.new_zeros(())
        for name, (lower, upper) in self.parameter_bounds().items():
            parameter = parameters[name]
            if math.isfinite(lower):
                total = total + torch.relu(parameter.new_tensor(lower)
                                           - parameter) ** 2
            if math.isfinite(upper):
                total = total + torch.relu(parameter
                                           - parameter.new_tensor(upper)) ** 2
        return self.log_k1.new_tensor(scale) * total

    def b0(self, s_m):
        """Undeformed anchor; s_m is a torch tensor of distances in metres."""
        k1_m = torch.exp(self.log_k1) * 1.0e-12
        k2_m = torch.exp(self.log_k2) * 1.0e-12
        return k1_m * (s_m + self.lam * k2_m) / (s_m + k2_m) ** 2

    def q(self, s_m):
        """Piecewise log multiplier; identically zero for s < R."""
        log_ratio = (torch.log(torch.clamp(s_m, min=1.0e-30))
                     - math.log(self.R_M))
        fourth_power = (log_ratio / self.tau) ** 4
        # -expm1(-x) is an accurate 1-exp(-x) near the quartic join.
        running = -self.alpha * torch.expm1(-fourth_power)
        return torch.where(log_ratio >= 0.0, running,
                           torch.zeros_like(running))

    def multiplier(self, s_m):
        return torch.exp(self.q(s_m))

    def b(self, s_m):
        return self.b0(s_m) * self.multiplier(s_m)

    def field_kernel(self, s_m):
        """Return -b'(s), retaining the standard exact-forward interface."""
        s = s_m.detach().clone().requires_grad_(True)
        value = self.b(s)
        derivative = torch.autograd.grad(value.sum(), s, create_graph=True)[0]
        return -derivative

    def tail_amplitude_pm(self):
        """Asymptotic coefficient of s*b(s), expressed in pm."""
        return torch.exp(self.log_k1 + self.alpha)

    def diagnostics(self):
        with torch.no_grad():
            return {
                "k1_pm": float(torch.exp(self.log_k1)),
                "k2_pm": float(torch.exp(self.log_k2)),
                "lam": float(self.lam),
                "alpha_raw": float(self.alpha_raw),
                "alpha": float(self.alpha),
                "alpha_limit": self.ALPHA_LIMIT,
                "R_m": self.R_M,
                "R_run_m": float(self.R_run_m),
                "R_run_nm": float(self.R_run_m) * 1.0e9,
                "tau": float(self.tau),
                "tail_amplitude_pm": float(self.tail_amplitude_pm()),
            }
