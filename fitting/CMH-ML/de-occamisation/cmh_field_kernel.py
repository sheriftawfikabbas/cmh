"""Benzene-model CMH field with the kernels L0--L4 (point-limit curl).

Sources and correlation potentials p_i come from the molecular code (k rule with kappa_k:
kappa for L0, kappa_2 for L1--L3, vacuum, six-site Hueckel ring, valence partners).
Field: B(r) = sum_i w_i c(s) p_i x s^,  c(s) = -2 b'(s) - s b''(s)/2,  s = r - r_i.
For b = kappa/(s+kappa) this is kappa (s+2 kappa)/(s+kappa)^3.
"""
import sys
from pathlib import Path

import numpy as np
import torch

HOME = Path(__file__).resolve().parent
MOL = HOME.parent / "cmh2_v1_divergence-free" / "molecules"
sys.path.insert(0, str(MOL))
sys.path.insert(0, str(HOME))
import cmh2_molecular as cm      # noqa: E402
import model2_benzene as mb      # noqa: E402
from plasma_kernel import load_net, load_l3, load_l4, KAPPA_WIRE_PM, F64, DEVICE   # noqa: E402


def coeff_fn(b_fn):
    """c(s) for numpy s (m) from b(s) by autograd, double derivative included."""
    def c(s):
        st = torch.tensor(s, dtype=F64, device=DEVICE, requires_grad=True)
        b = b_fn(st)
        d1 = torch.autograd.grad(b.sum(), st, create_graph=True)[0]
        d2 = torch.autograd.grad(d1.sum(), st)[0]
        return (-2 * d1 - st * d2 / 2).detach().cpu().numpy()
    return c


def kernel_defs():
    kw = KAPPA_WIRE_PM
    out = {"CMH-ML": (lambda s: kw * 1e-12 / (s + kw * 1e-12), kw * 1e-12)}
    for key in ("L1", "L2"):
        kn, k1, k2, lam = load_net(key)
        out[key] = ((lambda s, kn=kn: kn.b(s)), k2 * 1e-12)
    kn, k1, k2, lam = load_l3()
    out["L3"] = ((lambda s, kn=kn: kn.b(s)), k2 * 1e-12)
    kn, k1, k2, lam = load_l4()
    out["L4"] = ((lambda s, kn=kn: kn.b(s)), k2 * 1e-12)
    return out


def point_field(obs, pos, pot, w, c_fn, chunk=2000):
    B = np.zeros_like(obs)
    for o0 in range(0, len(obs), chunk):
        o1 = min(o0 + chunk, len(obs))
        d = obs[o0:o1, None, :] - pos[None, :, :]
        s = np.linalg.norm(d, axis=2)
        coef = c_fn(np.clip(s, 1e-14, None).ravel()).reshape(s.shape)
        sh = d / np.clip(s, 1e-14, None)[:, :, None]
        cr = np.cross(pot[None, :, :], sh)
        B[o0:o1] = np.sum((coef * w[None, :])[:, :, None] * cr, axis=1)
    return B


def check_identity():
    kappa = 1.436e-12
    c_fn = coeff_fn(lambda s: kappa / (s + kappa))
    s = np.logspace(-13, -8, 7)
    ref = kappa * (s + 2 * kappa) / (s + kappa) ** 3
    print("identity max rel diff:", np.max(np.abs(c_fn(s) / ref - 1)))


if __name__ == "__main__":
    check_identity()
