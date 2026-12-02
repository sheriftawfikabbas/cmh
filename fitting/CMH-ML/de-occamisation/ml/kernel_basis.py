"""Reduced-parameter L2 kernel with a compact polynomial interior factor.

The L1 anchor is multiplied by

    exp[bump(u) * sum_n a_n P_n(2u - 1)],

where P_n are Legendre polynomials and the learned coefficients a_n are
the only interior-shape parameters.  The bump has compact support, so the
far tail remains exactly the L1 tail.
"""

import numpy as np
import torch
import torch.nn as nn

from kernel_net import Bump, DEVICE, F64, U_HI, U_LO


class KernelBasis(nn.Module):
    def __init__(self, anchor=(np.log(45.8), np.log(23.2), 1.81), n_basis=2):
        super().__init__()
        if n_basis < 1:
            raise ValueError("n_basis must be at least 1")
        self.n_basis = int(n_basis)
        self.log_k1 = nn.Parameter(torch.tensor(anchor[0], dtype=F64, device=DEVICE))
        self.log_k2 = nn.Parameter(torch.tensor(anchor[1], dtype=F64, device=DEVICE))
        self.lam = nn.Parameter(torch.tensor(anchor[2], dtype=F64, device=DEVICE))
        self.coeff = nn.Parameter(torch.zeros(self.n_basis, dtype=F64, device=DEVICE))
        self.bump = Bump()

    def u_of(self, s_m):
        return (torch.log(torch.clamp(s_m, min=1e-30)) - U_LO) / (U_HI - U_LO)

    def basis_values(self, u):
        """P_0, ..., P_(n_basis-1) on the compact interval."""
        x = 2.0 * torch.clamp(u, 0.0, 1.0) - 1.0
        values = [torch.ones_like(x)]
        if self.n_basis > 1:
            values.append(x)
        for n in range(2, self.n_basis):
            values.append(((2 * n - 1) * x * values[-1]
                           - (n - 1) * values[-2]) / n)
        return torch.stack(values, dim=-1)

    def multiplier(self, s_m):
        u = self.u_of(s_m)
        raw = self.basis_values(u) @ self.coeff
        return torch.exp(self.bump(u) * raw)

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
            s = torch.logspace(np.log10(1e-12), np.log10(5e-9), 200,
                               dtype=F64, device=DEVICE)
            m = self.multiplier(s)
            return dict(k1_pm=float(torch.exp(self.log_k1)),
                        k2_pm=float(torch.exp(self.log_k2)),
                        lam=float(self.lam),
                        coeff=[float(v) for v in self.coeff],
                        mult_min=float(m.min()), mult_max=float(m.max()))

