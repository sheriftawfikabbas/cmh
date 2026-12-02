"""Fit the derivative-regularised, Cu-wire/NMR-only L4 kernel.

No graphene-nanoribbon quantity is imported, evaluated, or used for model or
hyperparameter selection here.  The regularisation path is selected only by
the three declared fit channels and an a-priori Sobolev roughness measure.
"""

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
from kernel_forward import KernelForward
from kernel_net import DEVICE, F64
from kernel_smooth import KernelSmooth


OUT = DEOCCAM_ROOT / "results" / "cmh_ml_v1" / "smooth_l4"
ANCHORS = {
    "joint": (np.log(3.351), np.log(3.322), 2.956),
    "macro": (np.log(1.52), np.log(1.52), 2.956),
}
CHANNELS = ("d1H", "d13C", "wire")
SELECTION_INPUTS = ("benzene 1H NMR", "benzene 13C NMR", "Cu wire",
                    "kernel Sobolev regularity")
EXCLUDED_INPUTS = ("graphene nanoribbon fields", "magnetisability")


def walls(kernel):
    return (torch.relu(kernel.lam - 4.0) ** 2
            + torch.relu(-kernel.lam) ** 2
            + torch.relu(kernel.log_k2 - np.log(190.0)) ** 2
            + torch.relu(np.log(0.3) - kernel.log_k2) ** 2
            + torch.relu(kernel.log_k1 - np.log(350.0)) ** 2
            + torch.relu(np.log(0.3) - kernel.log_k1) ** 2) * 1e6


def sobolev_terms(kernel, n_grid=257):
    """Dimensionless H2 penalty for g=log(b/b0) on normalized log distance."""
    u = torch.linspace(1e-5, 1.0 - 1e-5, n_grid, dtype=F64,
                       device=DEVICE, requires_grad=True)
    g = kernel.log_multiplier_u(u)
    d1 = torch.autograd.grad(g.sum(), u, create_graph=True)[0]
    d2 = torch.autograd.grad(d1.sum(), u, create_graph=True)[0]
    # The fixed length is the local basis width.  These powers make the
    # amplitude, slope, and curvature contributions comparable for a feature
    # at the declared resolution, rather than tuning them from a GNR result.
    ell = kernel.width
    amp = torch.mean(g * g)
    slope = torch.mean(d1 * d1)
    curvature = torch.mean(d2 * d2)
    total = amp + ell ** 2 * slope + ell ** 4 * curvature
    return total, {"amplitude": amp, "slope": slope,
                   "curvature": curvature}


def detached_regularity(kernel):
    total, parts = sobolev_terms(kernel)
    return dict(total=float(total.detach()),
                amplitude=float(parts["amplitude"].detach()),
                slope=float(parts["slope"].detach()),
                curvature=float(parts["curvature"].detach()))


def train(n_basis, anchor, strength, steps, lr, seed, patience, tag, init):
    started = time.time()
    torch.manual_seed(seed)
    kernel = KernelSmooth(anchor=ANCHORS[anchor], n_basis=n_basis)
    if init is not None:
        kernel.load_state_dict(torch.load(init, map_location=DEVICE,
                                          weights_only=True))
    fwd = KernelForward(kernel)
    trainable = sum(p.numel() for p in kernel.parameters() if p.requires_grad)
    opt = torch.optim.Adam(kernel.parameters(), lr=lr, foreach=False)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=steps)
    best = None
    initial = None
    history = []
    mark_step, mark_objective = 0, None

    print(f"model=L4 basis={n_basis} trainable={trainable} anchor={anchor} "
          f"strength={strength:g} seed={seed}", flush=True)
    for step in range(steps):
        kernel.zero_grad(set_to_none=True)
        target_loss, z, holdout, aux = fwd.loss_terms(CHANNELS, SIG_SYS)
        regularity, reg_parts = sobolev_terms(kernel)
        objective = target_loss + strength * regularity + walls(kernel)
        if initial is None:
            initial = dict(target_loss=float(target_loss.detach()),
                           objective=float(objective.detach()),
                           z={k: float(v.detach()) for k, v in z.items()},
                           regularity=detached_regularity(kernel),
                           diag=kernel.diagnostics())
        obj = float(objective.detach())
        if best is None or obj < best["objective"]:
            best = dict(step=step, objective=obj,
                        target_loss=float(target_loss.detach()),
                        z={k: float(v.detach()) for k, v in z.items()},
                        regularity={"total": float(regularity.detach()),
                                    **{k: float(v.detach())
                                       for k, v in reg_parts.items()}},
                        diag=kernel.diagnostics(),
                        state={k: v.detach().clone()
                               for k, v in kernel.state_dict().items()})
        objective.backward()
        fwd.accumulate_nmr_grads(aux)
        opt.step()
        sched.step()

        if patience:
            improved = (mark_objective is None
                        or best["objective"]
                        < mark_objective * (1.0 - 1e-4) - 1e-6)
            if improved:
                mark_step, mark_objective = step, best["objective"]
            elif step - mark_step >= patience:
                print(f"early exit at step {step}: best objective "
                      f"{best['objective']:.6g} unchanged since {mark_step}",
                      flush=True)
                break
        if step % max(1, steps // 20) == 0 or step == steps - 1:
            diag = kernel.diagnostics()
            row = dict(step=step, objective=obj,
                       target_loss=float(target_loss.detach()),
                       regularity=float(regularity.detach()), **diag)
            history.append(row)
            print(f"step {step:5d} obj {obj:11.5g} target "
                  f"{float(target_loss.detach()):10.5g} R "
                  f"{float(regularity.detach()):10.5g} "
                  f"k1 {diag['k1_pm']:7.3f} k2 {diag['k2_pm']:7.3f} "
                  f"lam {diag['lam']:6.3f}", flush=True)

    kernel.load_state_dict(best["state"])
    result = dict(model="L4 smooth local-basis kernel",
                  model_selection="strongest regularisation with all fitted "
                                  "channel residuals within one declared sigma",
                  n_basis=n_basis, trainable_parameters=trainable,
                  fitted_targets=list(CHANNELS),
                  selection_inputs=list(SELECTION_INPUTS),
                  explicitly_excluded=list(EXCLUDED_INPUTS),
                  anchor=anchor, regularisation_strength=strength,
                  steps=steps, steps_run=step + 1, patience=patience,
                  lr=lr, seed=seed, initialized_from=str(init) if init else None,
                  initial=initial, history=history,
                  best={k: v for k, v in best.items() if k != "state"},
                  elapsed_s=time.time() - started)
    OUT.mkdir(parents=True, exist_ok=True)
    torch.save(kernel.state_dict(), OUT / f"{tag}.pt")
    (OUT / f"{tag}.json").write_text(json.dumps(result, indent=1))
    print(json.dumps({k: v for k, v in result.items() if k != "history"},
                     indent=1), flush=True)
    print("wrote", OUT / f"{tag}.json", "and", OUT / f"{tag}.pt", flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--basis", type=int, default=6)
    parser.add_argument("--anchor", choices=ANCHORS, default="joint")
    parser.add_argument("--strength", type=float, required=True)
    parser.add_argument("--steps", type=int, default=2000)
    parser.add_argument("--lr", type=float, default=2e-2)
    parser.add_argument("--seed", type=int, default=3)
    parser.add_argument("--patience", type=int, default=180)
    parser.add_argument("--tag", required=True)
    parser.add_argument("--init", type=Path)
    args = parser.parse_args()
    train(args.basis, args.anchor, args.strength, args.steps, args.lr,
          args.seed, args.patience, args.tag, args.init)


if __name__ == "__main__":
    main()
