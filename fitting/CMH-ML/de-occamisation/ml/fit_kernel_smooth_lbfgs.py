"""Line-searched L-BFGS continuation for the nine-parameter L4 kernel.

This uses exactly the Cu-wire/NMR target loss and Sobolev regularity defined in
``train_kernel_smooth``.  GNR data are neither loaded nor evaluated.
"""

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import torch
from scipy.optimize import minimize

DEOCCAM_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(DEOCCAM_ROOT))

from cmh_ml_learn import SIG_SYS
from kernel_forward import KernelForward
from kernel_net import DEVICE
from kernel_smooth import KernelSmooth
from train_kernel_smooth import (ANCHORS, CHANNELS, EXCLUDED_INPUTS, OUT,
                                 SELECTION_INPUTS, sobolev_terms, walls)


def fit(n_basis, anchor, strength, seed, maxiter, tag, init):
    started = time.time()
    torch.manual_seed(seed)
    kernel = KernelSmooth(anchor=ANCHORS[anchor], n_basis=n_basis)
    kernel.load_state_dict(torch.load(init, map_location=DEVICE,
                                      weights_only=True))
    fwd = KernelForward(kernel)
    params = list(kernel.parameters())
    sizes = [p.numel() for p in params]
    evaluations = 0
    best = None
    trace = []

    def pack():
        return np.concatenate([p.detach().cpu().numpy().ravel()
                               for p in params])

    def unpack(x):
        offset = 0
        with torch.no_grad():
            for p, size in zip(params, sizes):
                value = torch.as_tensor(x[offset:offset + size],
                                        dtype=p.dtype, device=p.device)
                p.copy_(value.reshape_as(p))
                offset += size

    def value_grad(x):
        nonlocal evaluations, best
        unpack(x)
        kernel.zero_grad(set_to_none=True)
        target_loss, z, _holdout, aux = fwd.loss_terms(CHANNELS, SIG_SYS)
        regularity, parts = sobolev_terms(kernel)
        objective = target_loss + strength * regularity + walls(kernel)
        obj = float(objective.detach())
        current = dict(evaluation=evaluations, objective=obj,
                       target_loss=float(target_loss.detach()),
                       z={k: float(v.detach()) for k, v in z.items()},
                       regularity={"total": float(regularity.detach()),
                                   **{k: float(v.detach())
                                      for k, v in parts.items()}},
                       diag=kernel.diagnostics())
        if best is None or obj < best["objective"]:
            best = {**current, "state": {k: v.detach().clone()
                                          for k, v in kernel.state_dict().items()}}
        objective.backward()
        fwd.accumulate_nmr_grads(aux)
        grad = np.concatenate([p.grad.detach().cpu().numpy().ravel()
                               for p in params])
        if evaluations % 10 == 0:
            trace.append({k: v for k, v in current.items() if k != "diag"})
            print(f"eval {evaluations:4d} obj {obj:11.5g} target "
                  f"{current['target_loss']:10.5g} "
                  f"R {current['regularity']['total']:10.5g} "
                  f"|g| {np.linalg.norm(grad):10.4g}", flush=True)
        evaluations += 1
        return obj, grad

    x0 = pack()
    bounds = [(np.log(0.3), np.log(350.0)),
              (np.log(0.3), np.log(190.0)),
              (0.0, 4.0)] + [(-5.0, 5.0)] * n_basis
    print(f"model=L4 optimizer=L-BFGS-B basis={n_basis} strength={strength:g} "
          f"init={init}", flush=True)
    result = minimize(value_grad, x0, method="L-BFGS-B", jac=True,
                      bounds=bounds,
                      options=dict(maxiter=maxiter, maxls=30, ftol=1e-12,
                                   gtol=1e-8, maxfun=maxiter * 4))

    kernel.load_state_dict(best["state"])
    OUT.mkdir(parents=True, exist_ok=True)
    torch.save(kernel.state_dict(), OUT / f"{tag}.pt")
    record = dict(model="L4 smooth local-basis kernel",
                  optimizer="L-BFGS-B with line search",
                  model_selection="strongest regularisation with all fitted "
                                  "channel residuals within one declared sigma",
                  n_basis=n_basis,
                  trainable_parameters=sum(sizes),
                  fitted_targets=list(CHANNELS),
                  selection_inputs=list(SELECTION_INPUTS),
                  explicitly_excluded=list(EXCLUDED_INPUTS),
                  anchor=anchor, regularisation_strength=strength,
                  seed=seed, initialized_from=str(init), maxiter=maxiter,
                  evaluations=evaluations,
                  optimizer_result=dict(success=bool(result.success),
                                        status=int(result.status),
                                        message=str(result.message),
                                        nit=int(result.nit),
                                        nfev=int(result.nfev),
                                        final_objective=float(result.fun)),
                  trace=trace,
                  best={k: v for k, v in best.items() if k != "state"},
                  elapsed_s=time.time() - started)
    (OUT / f"{tag}.json").write_text(json.dumps(record, indent=1))
    print(json.dumps({k: v for k, v in record.items() if k != "trace"},
                     indent=1), flush=True)
    print("wrote", OUT / f"{tag}.json", "and", OUT / f"{tag}.pt", flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--basis", type=int, default=6)
    parser.add_argument("--anchor", choices=ANCHORS, default="joint")
    parser.add_argument("--strength", type=float, required=True)
    parser.add_argument("--seed", type=int, default=3)
    parser.add_argument("--maxiter", type=int, default=120)
    parser.add_argument("--tag", required=True)
    parser.add_argument("--init", type=Path, required=True)
    args = parser.parse_args()
    fit(args.basis, args.anchor, args.strength, args.seed, args.maxiter,
        args.tag, args.init)


if __name__ == "__main__":
    main()
