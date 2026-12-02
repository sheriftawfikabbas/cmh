"""Fit redesigned L4 by regularising its actual field coefficient.

The fitted channels remain benzene 1H/13C NMR and the Cu wire.  The added
physics term acts on

    c(s) = -2 b'(s) - s b''(s)/2,

which is the radial coefficient used by molecular and conductor field
calculations.  No graphene-nanoribbon quantity is loaded or evaluated here.
"""

import argparse
import json
import sys
import time
from collections.abc import Mapping
from pathlib import Path

import numpy as np
import torch
from scipy.optimize import minimize

DEOCCAM_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(DEOCCAM_ROOT))

from cmh_ml_learn import SIG_SYS
from kernel_forward import KernelForward
from kernel_net import DEVICE, F64, U_HI, U_LO
from kernel_smooth import KernelSmooth
from train_kernel_smooth import ANCHORS, CHANNELS, walls


OUT = DEOCCAM_ROOT / "results" / "cmh_ml_v1" / "field_l4"
MODEL_NAME = "L4 field-coefficient-regularised kernel"
REGULARIZER_NAME = "field-coefficient H1 regularisation"
SELECTION_INPUTS = ("benzene 1H NMR", "benzene 13C NMR", "Cu wire",
                    "field-coefficient regularity")
EXCLUDED_INPUTS = ("graphene nanoribbon fields", "magnetisability")
ANCHOR_PARAMETERS = ("log_k1", "log_k2", "lam")


def apply_fixed_anchor(kernel, fixed_anchor):
    """Reassert (k1_pm, k2_pm, lambda); None leaves that component alone."""
    if fixed_anchor is None:
        return
    k1, k2, lam = fixed_anchor
    with torch.no_grad():
        if k1 is not None:
            kernel.log_k1.copy_(torch.as_tensor(np.log(k1), dtype=F64,
                                                device=DEVICE))
        if k2 is not None:
            kernel.log_k2.copy_(torch.as_tensor(np.log(k2), dtype=F64,
                                                device=DEVICE))
        if lam is not None:
            kernel.lam.copy_(torch.as_tensor(lam, dtype=F64, device=DEVICE))


def configure_anchor_trainability(kernel, freeze_anchor=False,
                                  frozen_anchor_parameters=()):
    """Apply the legacy all-anchor switch or an explicit anchor-only mask."""
    requested = (ANCHOR_PARAMETERS if freeze_anchor
                 else tuple(frozen_anchor_parameters))
    unknown = set(requested).difference(ANCHOR_PARAMETERS)
    if unknown:
        raise ValueError(f"unknown anchor parameters: {sorted(unknown)}")
    frozen = tuple(name for name in ANCHOR_PARAMETERS if name in requested)
    for name in ANCHOR_PARAMETERS:
        getattr(kernel, name).requires_grad_(name not in frozen)
    return frozen


DEFAULT_REGULARITY = object()
WALL_ATOL = 1.0e-9
WALL_RTOL = 1.0e-7


def resolve_parameter_bounds(kernel, coeff_bound=20.0, overrides=None):
    """Return named raw-parameter bounds for any supported kernel API.

    KernelSmooth uses the historical fallback below.  Structural kernels may
    instead expose either a name-to-bounds mapping or ``(name, parameter,
    bounds)`` records.  Explicit overrides take precedence and are validated
    against actual parameter names so a misspelling cannot silently unbound a
    fit.
    """
    bounds = {"log_k1": (np.log(0.3), np.log(350.0)),
              "log_k2": (np.log(0.3), np.log(190.0)),
              "lam": (0.0, 4.0),
              "coeff": (-coeff_bound, coeff_bound)}
    declared = getattr(kernel, "parameter_bounds", None)
    if declared is not None:
        declared = declared() if callable(declared) else declared
        if isinstance(declared, Mapping):
            bounds.update(declared)
        else:
            bounds.update({name: interval
                           for name, _parameter, interval in declared})
    names = {name for name, _parameter in kernel.named_parameters()}
    bounds = {name: interval for name, interval in bounds.items()
              if name in names}
    overrides = {} if overrides is None else overrides
    unknown = set(overrides).difference(names)
    if unknown:
        raise ValueError(f"bounds for unknown parameters: {sorted(unknown)}")
    bounds.update(overrides)
    missing = sorted(names.difference(bounds))
    if missing:
        raise ValueError(f"missing parameter bounds: {missing}")
    return {name: (float(interval[0]), float(interval[1]))
            for name, interval in bounds.items()}


def finite_or_none(value):
    """JSON-safe representation of an optimiser bound (infinity is null)."""
    return float(value) if np.isfinite(value) else None


def parameter_wall_checks(kernel, named_params, bounds):
    """Declare and evaluate optimiser-convergence wall-pinned diagnostics."""
    checks = []
    for name, parameter in named_params:
        lower, upper = bounds[name]
        values = parameter.detach().cpu().numpy().reshape(-1)
        for index, raw_value in enumerate(values):
            value = float(raw_value)
            lower_distance = (value - lower) if np.isfinite(lower) else None
            upper_distance = (upper - value) if np.isfinite(upper) else None
            at_lower = (lower_distance is not None and
                        lower_distance <= WALL_ATOL + WALL_RTOL *
                        max(1.0, abs(lower)))
            at_upper = (upper_distance is not None and
                        upper_distance <= WALL_ATOL + WALL_RTOL *
                        max(1.0, abs(upper)))
            checks.append(dict(
                parameter=name if parameter.numel() == 1 else f"{name}[{index}]",
                value=value, lower=finite_or_none(lower),
                upper=finite_or_none(upper),
                distance_to_lower=finite_or_none(lower_distance)
                if lower_distance is not None else None,
                distance_to_upper=finite_or_none(upper_distance)
                if upper_distance is not None else None,
                at_lower=bool(at_lower), at_upper=bool(at_upper)))
    return dict(atol=WALL_ATOL, rtol=WALL_RTOL, parameters=checks)


def radial_coefficient(b_fn, s):
    b = b_fn(s)
    d1 = torch.autograd.grad(b.sum(), s, create_graph=True)[0]
    d2 = torch.autograd.grad(d1.sum(), s, create_graph=True)[0]
    return -2.0 * d1 - 0.5 * s * d2


def field_regularity(kernel, n_grid=161):
    """H1 distance of c(s) from the live L1 anchor on log distance."""
    u = torch.linspace(1e-4, 1.0 - 1e-4, n_grid, dtype=F64,
                       device=DEVICE, requires_grad=True)
    s = torch.exp(torch.as_tensor(U_LO, dtype=F64, device=DEVICE)
                  + u * (U_HI - U_LO))
    c = radial_coefficient(kernel.b, s)
    c0 = radial_coefficient(kernel.b0, s)
    ratio = c / c0
    slope = torch.autograd.grad(ratio.sum(), u, create_graph=True)[0]
    amplitude = torch.mean((ratio - 1.0) ** 2)
    slope2 = torch.mean(slope * slope)
    positivity = torch.mean(torch.relu(0.05 - ratio) ** 2)
    total = amplitude + kernel.width ** 2 * slope2 + 100.0 * positivity
    return total, dict(amplitude=amplitude, slope=slope2,
                       positivity=positivity,
                       ratio_min=ratio.min(), ratio_max=ratio.max())


def fit(n_basis, anchor, strength, seed, maxiter, tag, init,
        freeze_anchor=False, fixed_anchor=None, zero_coeff=False,
        coeff_bound=20.0, forward_cls=KernelForward, jitter=0.0,
        frozen_anchor_parameters=(), anchor_provenance=None,
        kernel_factory=None, regularity_fn=DEFAULT_REGULARITY,
        parameter_bound_overrides=None, selection_description=None,
        kernel_hyperparameters=None, variant=None):
    """Fit KernelSmooth or an injected structural kernel with one optimiser.

    ``kernel_factory`` is a zero-argument callable.  Its constructor arguments
    should be supplied as ``kernel_hyperparameters`` so the saved state and
    JSON are sufficient to rebuild the exact model.  Passing
    ``regularity_fn=None`` disables the extra term without inventing ratio
    diagnostics.  The sentinel default deliberately resolves the module-level
    ``field_regularity`` at call time, preserving existing variant wrappers
    which replace that function before calling this one.
    """
    started = time.time()
    torch.manual_seed(seed)
    if kernel_factory is None:
        kernel = KernelSmooth(anchor=ANCHORS[anchor], n_basis=n_basis)
        inferred_hyperparameters = dict(anchor=list(ANCHORS[anchor]),
                                       n_basis=int(n_basis))
    else:
        kernel = kernel_factory()
        # This fallback covers constructors which take only the selected
        # anchor; wrappers with additional structure should declare it fully.
        inferred_hyperparameters = dict(anchor=list(ANCHORS[anchor]))
    if kernel_hyperparameters is not None:
        inferred_hyperparameters = dict(kernel_hyperparameters)
    active_regularity = (field_regularity
                         if regularity_fn is DEFAULT_REGULARITY
                         else regularity_fn)
    if init is not None:
        kernel.load_state_dict(torch.load(init, map_location=DEVICE,
                                          weights_only=True))
    if zero_coeff:
        if not hasattr(kernel, "coeff"):
            raise ValueError("zero_coeff requires a kernel with coefficients")
        with torch.no_grad():
            kernel.coeff.zero_()
    bound_for = resolve_parameter_bounds(kernel, coeff_bound,
                                         parameter_bound_overrides)
    if jitter:
        generator = torch.Generator(device=DEVICE).manual_seed(seed)
        with torch.no_grad():
            # named_parameters order gives the historical KernelSmooth noise
            # sequence exactly while also covering structural scalar leaves.
            for parameter in kernel.parameters():
                noise = torch.randn(parameter.shape, generator=generator,
                                    dtype=F64, device=DEVICE)
                parameter.add_(0.1 * jitter * noise)
            kernel.lam.clamp_(0.0, 4.0)
            # Keep new structural parameters inside their declared physical
            # domain.  Legacy log-anchor/coefficient jitter is left unchanged;
            # L-BFGS-B handles those initial values exactly as before.
            for name, parameter in kernel.named_parameters():
                if name in ANCHOR_PARAMETERS or name == "coeff":
                    continue
                lower, upper = bound_for[name]
                if np.isfinite(lower):
                    parameter.clamp_(min=lower)
                if np.isfinite(upper):
                    parameter.clamp_(max=upper)
    # A requested scale is a hard initial/frozen reference, not jitter input.
    apply_fixed_anchor(kernel, fixed_anchor)
    frozen = configure_anchor_trainability(kernel, freeze_anchor,
                                           frozen_anchor_parameters)
    fwd = forward_cls(kernel)
    named_params = [(name, p) for name, p in kernel.named_parameters()
                    if p.requires_grad]
    params = [p for _, p in named_params]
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
        if active_regularity is None:
            regularity = target_loss.new_zeros(())
            parts = {}
        else:
            regularity, parts = active_regularity(kernel)
        objective = target_loss + strength * regularity + walls(kernel)
        obj = float(objective.detach())
        current = dict(evaluation=evaluations, objective=obj,
                       target_loss=float(target_loss.detach()),
                       wire_z2=float(fwd.wire_z2().detach()),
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
            reg = current["regularity"]
            ratio_report = ""
            if "ratio_min" in reg and "ratio_max" in reg:
                ratio_report = (f" c/c0 [{reg['ratio_min']:.3g},"
                                f"{reg['ratio_max']:.3g}]")
            print(f"eval {evaluations:4d} obj {obj:11.5g} target "
                  f"{current['target_loss']:10.5g} R {reg['total']:10.5g}"
                  f"{ratio_report} |g| {np.linalg.norm(grad):10.4g}",
                  flush=True)
        evaluations += 1
        return obj, grad

    bounds = []
    for name, p in named_params:
        bounds.extend([bound_for[name]] * p.numel())
    regularizer_name = (REGULARIZER_NAME if active_regularity is not None
                        else "none")
    selection_inputs = SELECTION_INPUTS
    if active_regularity is None:
        selection_inputs = tuple(item for item in selection_inputs
                                 if "regularity" not in item)
    model_selection = (selection_description or
                       f"strongest {regularizer_name} with every fitted "
                       "channel within one sigma")
    print(f"model={type(kernel).__name__} regularizer={regularizer_name} "
          f"basis={n_basis} strength={strength:g} init={init} "
          f"trainable={sum(sizes)} frozen_anchor={list(frozen)}", flush=True)
    result = minimize(value_grad, pack(), method="L-BFGS-B", jac=True,
                      bounds=bounds,
                      options=dict(maxiter=maxiter, maxls=30, ftol=1e-12,
                                   gtol=1e-8, maxfun=maxiter * 4))

    kernel.load_state_dict(best["state"])
    wall_checks = parameter_wall_checks(kernel, named_params, bound_for)
    OUT.mkdir(parents=True, exist_ok=True)
    torch.save(kernel.state_dict(), OUT / f"{tag}.pt")
    record = dict(model=MODEL_NAME,
                  variant=variant or type(kernel).__name__,
                  kernel_class=type(kernel).__qualname__,
                  kernel_reconstruction=dict(
                      module=type(kernel).__module__,
                      class_name=type(kernel).__qualname__,
                      constructor_kwargs=inferred_hyperparameters),
                  forward_contract=getattr(
                      fwd, "forward_contract",
                      "legacy NMR coefficient; one-sided Cu wire_z2"),
                  optimizer="L-BFGS-B with line search",
                  model_selection=model_selection,
                  n_basis=n_basis, trainable_parameters=sum(sizes),
                  trainable_parameter_counts={
                      name: int(parameter.numel())
                      for name, parameter in named_params},
                  frozen_anchor_parameters=list(frozen),
                  trainable_anchor_parameters=[
                      name for name in ANCHOR_PARAMETERS
                      if getattr(kernel, name).requires_grad],
                  anchor_provenance=anchor_provenance,
                  fitted_targets=list(CHANNELS),
                  selection_inputs=list(selection_inputs),
                  explicitly_excluded=list(EXCLUDED_INPUTS),
                  anchor=anchor, regularisation_strength=strength,
                  regularity_enabled=active_regularity is not None,
                  seed=seed, initialized_from=str(init), maxiter=maxiter,
                  anchor_frozen=freeze_anchor, initial_jitter=jitter,
                  fixed_anchor=(list(fixed_anchor)
                                if fixed_anchor is not None else None),
                  zero_initialized_coefficients=zero_coeff,
                  coefficient_bound=coeff_bound,
                  evaluations=evaluations,
                  optimizer_result=dict(success=bool(result.success),
                                        status=int(result.status),
                                        message=str(result.message),
                                        nit=int(result.nit),
                                        nfev=int(result.nfev),
                                        final_objective=float(result.fun)),
                  parameter_wall_checks=wall_checks,
                  trace=trace,
                  best={k: v for k, v in best.items() if k != "state"},
                  elapsed_s=time.time() - started)
    (OUT / f"{tag}.json").write_text(json.dumps(record, indent=1,
                                                 allow_nan=False))
    print(json.dumps({k: v for k, v in record.items() if k != "trace"},
                     indent=1, allow_nan=False), flush=True)
    print("wrote", OUT / f"{tag}.json", "and", OUT / f"{tag}.pt", flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--basis", type=int, default=6)
    parser.add_argument("--anchor", choices=ANCHORS, default="joint")
    parser.add_argument("--strength", type=float, required=True)
    parser.add_argument("--seed", type=int, default=3)
    parser.add_argument("--maxiter", type=int, default=100)
    parser.add_argument("--tag", required=True)
    parser.add_argument("--init", type=Path, required=True)
    parser.add_argument("--freeze-anchor", action="store_true")
    parser.add_argument("--fixed-anchor", type=float, nargs=3,
                        metavar=("K1_PM", "K2_PM", "LAMBDA"))
    parser.add_argument("--zero-coeff", action="store_true")
    parser.add_argument("--coeff-bound", type=float, default=20.0)
    args = parser.parse_args()
    fit(args.basis, args.anchor, args.strength, args.seed, args.maxiter,
        args.tag, args.init, args.freeze_anchor, args.fixed_anchor,
        args.zero_coeff, args.coeff_bound)


if __name__ == "__main__":
    main()
