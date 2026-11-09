"""KernelNet: the de-Occamised CMH-ML level-2 kernel.

    b(s) = b0(s; k1, k2, lam) * exp( MLP(u(s)) ),   u = scaled log s

with b0 the trained b-family anchor kernel and MLP a small network whose
final layer is zero-initialised: at init b == b0 exactly. The MLP has hard
compact support in u: outside [U_LO, U_HI] the multiplier is exactly 1, so
the far tail of b is EXACTLY the anchor tail ~ k1/s — the wire and plasma
channels (which read only the tail amplitude and the 3/k2 screening root)
remain analytically exact under kernel perturbation.

Physics constraints by construction:
  * b(s) > 0 (exp structure, k1 > 0 via log param);
  * far-field kernel amplitude exactly k1 (trainable scalar);
  * smooth bump perturbations restricted to the molecular-interior window
    (default s in [0.5 pm, 10 nm]);
  * the NN adds theory structure (a learned response shape), not an
    additive data-space correction: predictions stay replacement-only.
"""
import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as Fn

U_LO = np.log(5e-13)    # 0.5 pm
U_HI = np.log(1e-8)     # 10 nm

DEVICE = "cuda" if torch.cuda.is_available() else "cpu"
F64 = torch.float64


class Bump(nn.Module):
    """Compact-support smooth window on u: 0 outside [0,1], C2 bump inside."""

    def forward(self, t):
        w = torch.zeros_like(t)
        inside = (t > 0) & (t < 1)
        ti = t[inside]
        # C2 bump: 30 t^2 (1-t)^2, max 30/16 at t=1/2
        w[inside] = 30.0 * ti ** 2 * (1.0 - ti) ** 2
        return w


class KernelNet(nn.Module):
    def __init__(self, anchor=(np.log(45.8), np.log(23.2), 1.81), width=48,
                 depth=2):
        super().__init__()
        self.log_k1 = nn.Parameter(torch.tensor(anchor[0], dtype=F64, device=DEVICE))
        self.log_k2 = nn.Parameter(torch.tensor(anchor[1], dtype=F64, device=DEVICE))
        self.lam = nn.Parameter(torch.tensor(anchor[2], dtype=F64, device=DEVICE))
        # MLP on u in [0,1] with sine features
        self.inp = nn.Linear(6, width, dtype=F64, device=DEVICE)
        self.hidden = nn.ModuleList(
            [nn.Linear(width, width, dtype=F64, device=DEVICE)
             for _ in range(depth - 1)])
        self.out = nn.Linear(width, 1, dtype=F64, device=DEVICE)
        nn.init.zeros_(self.out.weight)
        nn.init.zeros_(self.out.bias)
        self.bump = Bump()

    def u_of(self, s_m):
        # clamp keeps log finite at coincident probe/receiver points (s = 0);
        # below U_LO the bump is exactly 0, so the clamp is physics-neutral
        return (torch.log(torch.clamp(s_m, min=1e-30)) - U_LO) / (U_HI - U_LO)

    def multiplier(self, s_m):
        u = self.u_of(s_m)
        feats = [torch.sin(2 ** n * np.pi * u) for n in range(3)]
        feats += [torch.cos(2 ** n * np.pi * u) for n in range(3)]
        z = torch.stack(feats, dim=-1)
        h = Fn.silu(self.inp(z))
        for layer in self.hidden:
            h = Fn.silu(layer(h))
        raw = self.out(h)[..., 0]
        return torch.exp(self.bump(u) * raw)

    def b0(self, s_m):
        k1 = torch.exp(self.log_k1) * 1e-12
        k2 = torch.exp(self.log_k2) * 1e-12
        return k1 * (s_m + self.lam * k2) / (s_m + k2) ** 2

    def b(self, s_m):
        return self.b0(s_m) * self.multiplier(s_m)

    def field_kernel(self, s_m):
        """-b'(s) via autograd — the field kernel carried by the theory."""
        s = s_m.detach().clone().requires_grad_(True)
        bval = self.b(s)
        grad = torch.autograd.grad(bval.sum(), s, create_graph=True)[0]
        return -grad

    def tail_amplitude_pm(self):
        """far-tail coefficient s*b(s) in pm — exact (multiplier=1 far out)."""
        return torch.exp(self.log_k1)

    def diagnostics(self):
        with torch.no_grad():
            s = torch.logspace(np.log10(1e-12), np.log10(5e-9), 200,
                               dtype=F64, device=DEVICE)
            m = self.multiplier(s)
            return dict(k1_pm=float(torch.exp(self.log_k1)),
                        k2_pm=float(torch.exp(self.log_k2)),
                        lam=float(self.lam),
                        mult_min=float(m.min()), mult_max=float(m.max()))
