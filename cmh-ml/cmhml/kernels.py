"""The four kernels b(s) of the paper and the coefficient c(s) = -2 b' - s b''/2 of the field."""
import json
from dataclasses import dataclass
from functools import lru_cache
from typing import Callable

import numpy as np
import torch

from kernel_net import F64, KernelNet
from paths import KERNELS as KDIR

KAPPA_WIRE = 1.436e-12                       # m; CMH-ML, refitted on the 30 nm Cu wire (1.436 pm)
RUNS = {"L1": "targets_joint_L1", "L2": "targets_joint", "L2'": "targets_macro"}
KERNELS = ("CMH-ML", "L1", "L2", "L2'")
DESCRIPTION = {
    "CMH-ML": "b = kappa/(s + kappa), kappa fitted to the Cu wire",
    "L1": "three-scalar form k1 (s + lam k2)/(s + k2)^2, fitted to the wire and benzene NMR",
    "L2": "L1 times a learned interior factor, fitted to the wire and benzene NMR",
    "L2'": "learned interior factor fitted to the wire and plasma only",
}


@dataclass(frozen=True)
class Kernel:
    """b(s): torch tensor (m) -> tensor. kappa_k sets the k rule; k1 is the far-tail amplitude (b -> k1/s)."""
    name: str
    b: Callable
    kappa_k: float
    k1: float
    k2: float
    lam: float
    device: str = "cpu"

    def b_np(self, s):
        with torch.no_grad():
            return self.b(torch.as_tensor(np.asarray(s, float), dtype=F64, device=self.device)).cpu().numpy()

    def c(self, s):
        """Field coefficient c(s) on a numpy grid (m), by automatic differentiation."""
        st = torch.tensor(np.asarray(s, float), dtype=F64, device=self.device, requires_grad=True)
        b = self.b(st)
        d1 = torch.autograd.grad(b.sum(), st, create_graph=True)[0]
        d2 = torch.autograd.grad(d1.sum(), st)[0]
        return (-2 * d1 - st * d2 / 2).detach().cpu().numpy()


@lru_cache(maxsize=None)
def load_kernel(name="L2", device="cpu"):
    """Load one of "CMH-ML", "L1", "L2", "L2'" (L2 is the paper's main kernel)."""
    if name == "CMH-ML":
        kw = KAPPA_WIRE
        return Kernel(name, lambda s: kw / (s + kw), kw, kw, kw, 1.0, device)
    if name not in RUNS:
        raise ValueError(f"unknown kernel {name!r}; choose from {KERNELS}")
    d = json.loads((KDIR / f"kernel_net_{RUNS[name]}.json").read_text())["best"]["diag"]
    kn = KernelNet(anchor=(np.log(d["k1_pm"]), np.log(d["k2_pm"]), d["lam"]), width=48, depth=2)
    sd = torch.load(KDIR / f"kernel_net_{RUNS[name]}.pt", map_location="cpu")
    kn.load_state_dict({k: v.to(dtype=F64) for k, v in sd.items()})
    kn = kn.to(device).eval()
    return Kernel(name, kn.b, d["k2_pm"] * 1e-12, d["k1_pm"] * 1e-12, d["k2_pm"] * 1e-12, d["lam"], device)
