"""KernelNet (CMH-ML level-2) gradient training.

Trains the learned-kernel model of kernel_net.py — parameters
(log k1, log k2, lam, MLP weights) — on the joint benchmark set with the
exact multiplier-aware forward of kernel_forward.py:

  joint   : {d1H, d13C, dChi_benzene, wire}   (c6f6 dChi holdout)
  benzene : {d1H, d13C, dChi_benzene}                 (control)

The multiplier starts at exactly 1 (zero-init head), so training begins on
the b-family anchor and every loss-vs-family-optimum difference is the
genuine level-2 (learned kernel shape) increment.

Usage: python3 train_kernel_net.py --anchor joint --steps 2000
"""
import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import torch

HOME = Path(__file__).resolve().parents[1]
ML_OUT = HOME / "results" / "cmh_ml_v1" / "ml"
import os  # noqa: E402
if os.environ.get("CMH_ML_OUT"):  # optional override (all-electron study); default unchanged
    ML_OUT = Path(os.environ["CMH_ML_OUT"])
sys.path.insert(0, str(HOME))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from cmh_ml_learn import SIG_SYS  # noqa: E402
from kernel_forward import KernelForward  # noqa: E402
from kernel_net import F64, KernelNet  # noqa: E402

# (log k1/pm, log k2/pm, lam): the three v1/v2 landmark corners
ANCHORS = {
    "benzene": (np.log(48.708), np.log(25.890), 1.996),  # molecular corner
    "joint": (np.log(3.351), np.log(3.322), 2.956),      # failed joint fit
    "macro": (np.log(1.52), np.log(1.52), 2.956),        # macro (wire) corner
}
CHANNELS = {
    "joint": ("d1H", "d13C", "dChi_benzene", "wire"),
    "benzene": ("d1H", "d13C", "dChi_benzene"),
    "targets": ("d1H", "d13C", "wire"),   # wire + NMR; plasma, chi are predictions (not in the loss)
}


def walls(kernel):
    k = kernel
    return (torch.relu(k.lam - 4.0) ** 2 + torch.relu(-k.lam) ** 2
            + torch.relu(k.log_k2 - np.log(190.0)) ** 2
            + torch.relu(np.log(0.3) - k.log_k2) ** 2
            + torch.relu(k.log_k1 - np.log(350.0)) ** 2
            + torch.relu(np.log(0.3) - k.log_k1) ** 2) * 1e6


def train(mode, anchor, steps, lr, seed, level1=False, patience=0):
    started = time.time()
    torch.manual_seed(seed)
    kernel = KernelNet(anchor=ANCHORS[anchor])
    fwd = KernelForward(kernel)
    if level1:
        for mod in (kernel.inp, kernel.hidden, kernel.out):
            for prm in mod.parameters():
                prm.requires_grad_(False)
    opt = torch.optim.Adam([q for q in kernel.parameters() if q.requires_grad],
                           lr=lr, foreach=False)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=steps)
    channels = CHANNELS[mode]
    hist = []
    best = None
    initial = None
    mark_step, mark_loss = 0, None
    for step in range(steps):
        kernel.zero_grad(set_to_none=True)
        tot, z, hold, aux = fwd.loss_terms(channels, SIG_SYS)
        if initial is None:
            initial = dict(loss=float(tot),
                           z={k: float(v) for k, v in z.items()},
                           holdout=float(hold), diag=kernel.diagnostics())
        (tot + walls(kernel)).backward()
        fwd.accumulate_nmr_grads(aux)
        opt.step()
        sched.step()
        loss = float(tot)
        if best is None or loss < best["loss"]:
            best = dict(step=step, loss=loss,
                        z={k: float(v) for k, v in z.items()},
                        holdout=float(hold),
                        diag=kernel.diagnostics(),
                        state={k: v.detach().clone()
                               for k, v in kernel.state_dict().items()})
        if patience:
            if mark_loss is None or best["loss"] < mark_loss * (1 - 1e-3) - 1e-4:
                mark_step, mark_loss = step, best["loss"]
            elif step - mark_step >= patience:
                print(f"early exit at step {step}: best loss "
                      f"{best['loss']:.6g} unchanged since step {mark_step}",
                      flush=True)
                break
        if step % max(1, steps // 20) == 0 or step == steps - 1:
            d = kernel.diagnostics()
            row = dict(step=step, loss=loss,
                       k1_pm=d["k1_pm"], k2_pm=d["k2_pm"], lam=d["lam"],
                       mult_min=d["mult_min"], mult_max=d["mult_max"])
            hist.append(row)
            print(f"step {step:5d} loss {loss:12.4f} k1 {d['k1_pm']:8.3f}"
                  f" k2 {d['k2_pm']:8.3f} lam {float(kernel.lam):6.3f}"
                  f" mult [{d['mult_min']:.3f},{d['mult_max']:.3f}]",
                  flush=True)
    diag = kernel.diagnostics()
    result = dict(mode=mode, anchor=anchor, steps=steps, steps_run=step + 1,
                  patience=patience, lr=lr, seed=seed,
                  final_loss=float(tot),
                  k1_pm=diag["k1_pm"], k2_pm=diag["k2_pm"], lam=diag["lam"],
                  mult_min=diag["mult_min"], mult_max=diag["mult_max"],
                  z_final={k: float(v) for k, v in z.items()},
                  holdout_c6f6_z=float(hold),
                  initial=initial, history=hist,
                  best={k: v for k, v in best.items() if k != "state"},
                  elapsed_s=time.time() - started)
    ML_OUT.mkdir(parents=True, exist_ok=True)
    tag = f"kernel_net_{mode}_{anchor}" + ("_L1" if level1 else "")
    kernel.load_state_dict(best["state"])
    torch.save(kernel.state_dict(), ML_OUT / f"{tag}.pt")
    (ML_OUT / f"{tag}.json").write_text(json.dumps(result, indent=1))
    print(json.dumps({k: v for k, v in result.items() if k != "history"},
                     indent=1))
    print("wrote", ML_OUT / f"{tag}.json", "and", ML_OUT / f"{tag}.pt")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=list(CHANNELS), default="joint")
    ap.add_argument("--anchor", choices=list(ANCHORS), default="joint")
    ap.add_argument("--steps", type=int, default=2000)
    ap.add_argument("--lr", type=float, default=3e-2)
    ap.add_argument("--seed", type=int, default=3)
    ap.add_argument("--level1", action="store_true")
    ap.add_argument("--patience", type=int, default=0,
                    help="stop when best loss improves <0.1%% over this many steps")
    args = ap.parse_args()
    train(args.mode, args.anchor, args.steps, args.lr, args.seed, args.level1, args.patience)


if __name__ == "__main__":
    main()
