"""Smooth, derivative-controlled CMH kernel used by model L4.

The L1 anchor is multiplied by ``exp(g(u))``, where ``u`` is log distance
scaled to the molecular-interior interval and

    g(u) = w(u) sum_j a_j exp[-(u-c_j)^2/(2 h^2)].

The centres and width are fixed before fitting.  The fourth-order compact
window ``w`` makes the deformation and its first three derivatives vanish at
both ends of the interval.  Consequently b, b', b'', and b''' join the L1
anchor without the derivative step present in the lower-order L3 window.
Only the local-basis amplitudes and the three L1 anchor parameters are learned.
"""

import numpy as np
import torch
import torch.nn as nn

from kernel_net import DEVICE, F64, U_HI, U_LO


class KernelSmooth(nn.Module):
    """L1 anchor with a compact, locally controlled smooth deformation."""

    def __init__(self, anchor=(np.log(45.8), np.log(23.2), 1.81), n_basis=6):
        super().__init__()
        if n_basis < 2:
            raise ValueError("n_basis must be at least 2")
        self.n_basis = int(n_basis)
        self.log_k1 = nn.Parameter(torch.tensor(anchor[0], dtype=F64, device=DEVICE))
        self.log_k2 = nn.Parameter(torch.tensor(anchor[1], dtype=F64, device=DEVICE))
        self.lam = nn.Parameter(torch.tensor(anchor[2], dtype=F64, device=DEVICE))
        self.coeff = nn.Parameter(torch.zeros(self.n_basis, dtype=F64, device=DEVICE))

        centres = torch.linspace(0.08, 0.92, self.n_basis,
                                 dtype=F64, device=DEVICE)
        self.register_buffer("centres", centres)
        # Slightly broader than the centre spacing: local control without
        # gaps in which the NMR receiver distribution cannot move the kernel.
        self.width = 1.08 * float(centres[1] - centres[0])

    @staticmethod
    def window(u):
        """Compact C3 window, normalized to one at u=1/2."""
        t = torch.clamp(u, 0.0, 1.0)
        inside = (u > 0.0) & (u < 1.0)
        value = 256.0 * t ** 4 * (1.0 - t) ** 4
        return torch.where(inside, value, torch.zeros_like(value))

    def u_of(self, s_m):
        return (torch.log(torch.clamp(s_m, min=1e-30)) - U_LO) / (U_HI - U_LO)

    def basis_values(self, u):
        x = (u[..., None] - self.centres) / self.width
        return torch.exp(-0.5 * x * x)

    def log_multiplier_u(self, u):
        return self.window(u) * (self.basis_values(u) @ self.coeff)

    def multiplier(self, s_m):
        return torch.exp(self.log_multiplier_u(self.u_of(s_m)))

    def b0(self, s_m):
        k1 = torch.exp(self.log_k1) * 1e-12
        k2 = torch.exp(self.log_k2) * 1e-12
        return k1 * (s_m + self.lam * k2) / (s_m + k2) ** 2

    def b(self, s_m):
        return self.b0(s_m) * self.multiplier(s_m)

    def field_kernel(self, s_m):
        s = s_m.detach().clone().requires_grad_(True)
        bval = self.b(s)
        grad = torch.autograd.grad(bval.sum(), s, create_graph=True)[0]
        return -grad

    def tail_amplitude_pm(self):
        return torch.exp(self.log_k1)

    def diagnostics(self):
        with torch.no_grad():
            u = torch.linspace(0.0, 1.0, 401, dtype=F64, device=DEVICE)
            g = self.log_multiplier_u(u)
            return dict(k1_pm=float(torch.exp(self.log_k1)),
                        k2_pm=float(torch.exp(self.log_k2)),
                        lam=float(self.lam),
                        coeff=[float(v) for v in self.coeff],
                        centres=[float(v) for v in self.centres],
                        width=float(self.width),
                        mult_min=float(torch.exp(g).min()),
                        mult_max=float(torch.exp(g).max()))
