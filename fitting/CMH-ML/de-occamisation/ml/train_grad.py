"""Gradient training for CMH-ML on the torch forward.

Modes:
  benzene   : 3 channels {d1H, d13C, dChi_benzene} -> exact joint corner
  molecular : + dChi_c6f6            -> v1 molecular optimum (validation)
  joint     : + wire                 -> v2 joint optimum (validation)

The validation gate: gradient training on the differentiable forward must
reproduce the Nelder-Mead optima of cmh_ml_learn.py (numbers from
results/cmh_ml_v1/learn_results.json and learn_v1_results.json).

Usage: python3 train_grad.py --mode joint --steps 4000
"""
import argparse
import json
from pathlib import Path

import numpy as np
import torch

HOME = Path(__file__).resolve().parents[1]
ML_OUT = HOME / "results" / "cmh_ml_v1" / "ml"
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(HOME))
from cmh_ml_learn import SIG_SYS  # noqa: E402
from torch_forward import DEVICE, TorchForward, TorchForwardC  # noqa: E402

# Nelder-Mead reference optima (from learn_results.json / learn_v1_results.json)
REFERENCE = {
    "benzene": dict(lam=1.996, k1=48.708, k2=25.890, loss=2.26e-12),
    "molecular": dict(lam=1.810, k1=45.8, k2=23.2, loss=5.23),
    "joint": dict(lam=2.956, k1=3.351, k2=3.322, loss=748.6),
}
CHANNELS = {
    "benzene": ("d1H", "d13C", "dChi_benzene"),
    "molecular": ("d1H", "d13C", "dChi_benzene", "dChi_c6f6"),
    "joint": ("d1H", "d13C", "dChi_benzene", "wire"),
}
C4_MODES = {"molecular_c", "joint_c", "joint_cfc"}
CHANNELS.update({"molecular_c": CHANNELS["molecular"],
                 "joint_c": CHANNELS["joint"],
                 "joint_cfc": CHANNELS["joint"]})


def loss_of(fwd, lam, log_k2, log_k1, channels, log_c=None):
    if log_c is None:
        z, hold = fwd.z_all(lam, log_k2, log_k1, SIG_SYS)
    else:
        z, hold = fwd.z_all_c(lam, log_k2, log_k1, log_c, SIG_SYS)
    tot = 0.0
    for ch in channels:
        tot = tot + (z[ch] if ch in z else hold) ** 2
    return tot, z, hold


def train(mode, steps, lr, seed, starts=1):
    torch.manual_seed(seed)
    c4 = mode in C4_MODES
    fwd = TorchForwardC() if c4 else TorchForward()
    best = None
    for s in range(starts):
        rng = np.random.default_rng(seed * 1000 + s)
        if s == 0:
            init = (1.0, 10.0, 10.0, 3.0)
        else:
            init = (rng.uniform(0.05, 3.95), np.exp(rng.uniform(np.log(0.4), np.log(150))),
                    np.exp(rng.uniform(np.log(0.4), np.log(300))),
                    float(np.exp(rng.uniform(np.log(2), np.log(6)))))
        if starts > 1:
            print(f"-- start {s + 1}/{starts} init lam={init[0]:.2f}"
                  f" k2={init[1]:.2f} k1={init[2]:.2f} c={init[3]:.2f}", flush=True)
        res = train_single(fwd, mode, steps, lr, init, c4)
        if best is None or res["loss"] < best["loss"]:
            best = res
            best["init"] = init
    best["starts"] = starts
    return best


def train_single(fwd, mode, steps, lr, init, c4=False):
    lam = torch.tensor(init[0], dtype=torch.float64, device=DEVICE, requires_grad=True)
    log_k2 = torch.tensor(np.log(init[1]), dtype=torch.float64, device=DEVICE,
                          requires_grad=True)
    log_k1 = torch.tensor(np.log(init[2]), dtype=torch.float64, device=DEVICE,
                          requires_grad=True)
    log_c = torch.tensor(np.log(init[3]), dtype=torch.float64, device=DEVICE,
                         requires_grad=(c4 and mode != "joint_cfc"))
    params = [lam, log_k2, log_k1] + ([log_c] if (c4 and mode != "joint_cfc") else [])
    opt = torch.optim.Adam(params, lr=lr, foreach=False)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=steps)
    channels = CHANNELS[mode]
    if mode == "joint_cfc":
        log_c = log_c.detach()  # frozen-c validation gate
    hist = []
    for step in range(steps):
        tot, z, hold = loss_of(fwd, lam, log_k2, log_k1, channels,
                               log_c if c4 else None)
        # hard-ish domain walls matching the interpolant support
        wall = (torch.relu(lam - 4.0) ** 2 + torch.relu(-lam - 0.0) ** 2
                + torch.relu(log_k2 - np.log(190.0)) ** 2
                + torch.relu(np.log(0.3) - log_k2) ** 2
                + torch.relu(log_k1 - np.log(350.0)) ** 2
                + torch.relu(np.log(0.3) - log_k1) ** 2) * 1e6
        if c4:
            wall = wall + (torch.relu(log_c - np.log(6.0)) ** 2
                           + torch.relu(np.log(2.0) - log_c) ** 2) * 1e6
        (tot + wall).backward()
        opt.step(); sched.step(); opt.zero_grad()
        if step % (steps // 10) == 0 or step == steps - 1:
            hist.append(dict(step=step, loss=float(tot),
                             lam=float(lam), k1=float(torch.exp(log_k1)),
                             k2=float(torch.exp(log_k2)),
                             c=float(torch.exp(log_c))))
            print(f"step {step:5d} loss {float(tot):12.4f} lam {float(lam):7.3f}"
                  f" k1 {hist[-1]['k1']:8.3f} k2 {hist[-1]['k2']:8.3f}"
                  f" c {hist[-1]['c']:5.2f}", flush=True)
    with torch.no_grad():
        tot, z, hold = loss_of(fwd, lam, log_k2, log_k1, channels,
                               log_c if c4 else None)
        result = dict(mode=mode, steps=steps, loss=float(tot),
                      lam=float(lam), k1_pm=float(torch.exp(log_k1)),
                      k2_pm=float(torch.exp(log_k2)),
                      z={k: float(v) for k, v in z.items()},
                      holdout_c6f6_z=float(hold), history=hist)
        if c4:
            result["c"] = float(torch.exp(log_c))
        if mode in REFERENCE:
            result["reference"] = REFERENCE[mode]
            ref = REFERENCE[mode]
            rel = {key: abs(result[f"{key}_pm" if key.startswith("k") else key]
                              / ref[key] - 1)
                   for key in ("lam", "k1", "k2") if ref[key] > 0}
            result["param_dev_vs_nelder_mead"] = rel
            ok = (max(rel.values()) < 0.05
                  and abs(result["loss"] / ref["loss"] - 1)
                  < (0.1 if ref["loss"] > 1 else 1e9))
            result["VALIDATION"] = "PASS" if ok else "FAIL"
        if mode == "joint_cfc":
            ref = REFERENCE["joint"]
            result["reference"] = ref
            rel = {key: abs(result[f"{key}_pm" if key.startswith("k") else key]
                              / ref[key] - 1)
                   for key in ("lam", "k1", "k2")}
            result["param_dev_vs_nelder_mead"] = rel
            result["VALIDATION"] = ("PASS" if max(rel.values()) < 0.05
                                    and abs(result["loss"] / ref["loss"] - 1) < 0.1
                                    else "FAIL")
    return result


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=list(CHANNELS), default="joint")
    ap.add_argument("--steps", type=int, default=4000)
    ap.add_argument("--lr", type=float, default=3e-2)
    ap.add_argument("--seed", type=int, default=3)
    ap.add_argument("--starts", type=int, default=1)
    args = ap.parse_args()
    ML_OUT.mkdir(parents=True, exist_ok=True)
    res = train(args.mode, args.steps, args.lr, args.seed, args.starts)
    print(json.dumps({k: v for k, v in res.items() if k != "history"}, indent=1))
    out = ML_OUT / f"train_grad_{args.mode}.json"
    out.write_text(json.dumps(res, indent=1))
    print("wrote", out)


if __name__ == "__main__":
    main()
