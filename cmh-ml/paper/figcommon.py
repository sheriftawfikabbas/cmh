"""Shared helpers for the paper figures: fitted kernel records, kernel loading, saving."""
import json

import matplotlib.pyplot as plt
import numpy as np
import torch

from kernel_net import DEVICE, F64, KernelNet
from paths import IMAGES, KERNELS

GREEN, GREY, PURPLE, ORANGE = "#1b9e77", "#888888", "#7570b3", "#d95f02"
RUNS = {"L2": "targets_joint", "L1": "targets_joint_L1"}
R = {k: json.loads((KERNELS / f"kernel_net_{v}.json").read_text()) for k, v in RUNS.items()}
for _d in R.values():                      # report the best-loss record of each run
    _d["z_final"] = _d["best"]["z"]
    _d["holdout_c6f6_z"] = _d["best"]["holdout"]
    _d["k1_pm"], _d["k2_pm"], _d["lam"] = (_d["best"]["diag"][k] for k in ("k1_pm", "k2_pm", "lam"))


def net(key):
    d = R[key]
    kn = KernelNet(anchor=(np.log(d["k1_pm"]), np.log(d["k2_pm"]), d["lam"]), width=48, depth=2)
    sd = torch.load(KERNELS / f"kernel_net_{RUNS[key]}.pt", map_location=DEVICE)
    kn.load_state_dict({k: v.to(dtype=F64, device=DEVICE) for k, v in sd.items()})
    return kn


def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(IMAGES / f"{name}.{ext}", bbox_inches="tight", dpi=300)
    plt.close(fig)
    print("wrote", name)
