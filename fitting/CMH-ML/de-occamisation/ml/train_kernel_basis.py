"""Fit reduced-parameter L2 kernels to the published three targets."""

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import torch

DEOCCAM_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(DEOCCAM_ROOT))

from cmh_ml_learn import SIG_SYS
from kernel_basis import KernelBasis
from kernel_forward import KernelForward


OUT = DEOCCAM_ROOT / "results" / "cmh_ml_v1" / "reduced_l2"
ANCHORS = {
    "joint": (np.log(3.351), np.log(3.322), 2.956),
    "macro": (np.log(1.52), np.log(1.52), 2.956),
}
CHANNELS = {
    "targets": ("d1H", "d13C", "wire"),
    "targets_chi": ("d1H", "d13C", "dChi_benzene", "wire"),
}


def walls(kernel):
    return (torch.relu(kernel.lam - 4.0) ** 2
            + torch.relu(-kernel.lam) ** 2
            + torch.relu(kernel.log_k2 - np.log(190.0)) ** 2
            + torch.relu(np.log(0.3) - kernel.log_k2) ** 2
            + torch.relu(kernel.log_k1 - np.log(350.0)) ** 2
            + torch.relu(np.log(0.3) - kernel.log_k1) ** 2) * 1e6


def train(mode, n_basis, anchor, steps, lr, seed, patience):
    started = time.time()
    torch.manual_seed(seed)
    kernel = KernelBasis(anchor=ANCHORS[anchor], n_basis=n_basis)
    fwd = KernelForward(kernel)
    trainable = sum(p.numel() for p in kernel.parameters() if p.requires_grad)
    opt = torch.optim.Adam(kernel.parameters(), lr=lr, foreach=False)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=steps)
    best = None
    initial = None
    history = []
    mark_step, mark_loss = 0, None

    channels = CHANNELS[mode]
    print(f"mode={mode} basis={n_basis} trainable={trainable} "
          f"anchor={anchor} seed={seed}", flush=True)
    for step in range(steps):
        kernel.zero_grad(set_to_none=True)
        total, z, holdout, aux = fwd.loss_terms(channels, SIG_SYS)
        if initial is None:
            initial = dict(loss=float(total),
                           z={k: float(v) for k, v in z.items()},
                           holdout=float(holdout), diag=kernel.diagnostics())
        (total + walls(kernel)).backward()
        fwd.accumulate_nmr_grads(aux)
        opt.step()
        sched.step()
        loss = float(total)
        if best is None or loss < best["loss"]:
            best = dict(step=step, loss=loss,
                        z={k: float(v) for k, v in z.items()},
                        holdout=float(holdout), diag=kernel.diagnostics(),
                        state={k: v.detach().clone()
                               for k, v in kernel.state_dict().items()})
        if patience:
            if mark_loss is None or best["loss"] < mark_loss * (1 - 1e-3) - 1e-4:
                mark_step, mark_loss = step, best["loss"]
            elif step - mark_step >= patience:
                print(f"early exit at step {step}: best loss {best['loss']:.6g} "
                      f"unchanged since step {mark_step}", flush=True)
                break
        if step % max(1, steps // 20) == 0 or step == steps - 1:
            diag = kernel.diagnostics()
            row = dict(step=step, loss=loss, **diag)
            history.append(row)
            print(f"step {step:5d} loss {loss:12.6g} "
                  f"k1 {diag['k1_pm']:8.3f} k2 {diag['k2_pm']:8.3f} "
                  f"lam {diag['lam']:6.3f} "
                  f"mult [{diag['mult_min']:.3f},{diag['mult_max']:.3f}]",
                  flush=True)

    final_diag = kernel.diagnostics()
    result = dict(model="polynomial-bump L2", mode=mode, n_basis=n_basis,
                  trainable_parameters=trainable, fitted_targets=list(channels),
                  anchor=anchor, steps=steps, steps_run=step + 1,
                  patience=patience, lr=lr, seed=seed,
                  final_loss=float(total), final=final_diag,
                  z_final={k: float(v) for k, v in z.items()},
                  holdout_c6f6_z=float(holdout), initial=initial,
                  history=history,
                  best={k: v for k, v in best.items() if k != "state"},
                  elapsed_s=time.time() - started)
    OUT.mkdir(parents=True, exist_ok=True)
    tag = f"kernel_basis{n_basis}_{mode}_{anchor}_seed{seed}"
    kernel.load_state_dict(best["state"])
    torch.save(kernel.state_dict(), OUT / f"{tag}.pt")
    (OUT / f"{tag}.json").write_text(json.dumps(result, indent=1))
    print(json.dumps({k: v for k, v in result.items() if k != "history"},
                     indent=1), flush=True)
    print("wrote", OUT / f"{tag}.json", "and", OUT / f"{tag}.pt", flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=CHANNELS, default="targets")
    parser.add_argument("--basis", type=int, required=True)
    parser.add_argument("--anchor", choices=ANCHORS, default="joint")
    parser.add_argument("--steps", type=int, default=2000)
    parser.add_argument("--lr", type=float, default=3e-2)
    parser.add_argument("--seed", type=int, default=3)
    parser.add_argument("--patience", type=int, default=150)
    args = parser.parse_args()
    train(args.mode, args.basis, args.anchor, args.steps, args.lr, args.seed,
          args.patience)


if __name__ == "__main__":
    main()

