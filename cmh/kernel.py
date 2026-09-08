"""Radial kernels b(R) for the CMH divergence-free field construction.

    B_i(r) = b(R) C_i + (R b'(R)/2) [C_i - (C_i . R_hat) R_hat]

This is the single source of truth for b(R): both the CPU/multiprocessing
pipeline (cmh/b_cmh.py, scalar/numpy s) and the batched GPU pipeline
(cmh_v2_divergence-free_new-kernel/GSOI_gpu.py, torch-tensor s) call
`evaluate_kernel` directly. The kernel below is written with plain
elementwise arithmetic (+, -, *, /, **), so it works unchanged on a Python
float, a numpy array, or a torch tensor -- whichever `s` (and the other
args) happen to be.

Only one kernel is available, selected by name via `evaluate_kernel`:

  "original" (alias: "b0")
      b_0(R) = a / (R + kappa)
      The kernel used throughout the CMH/GSOI codebase. With the default
      a == kappa it reduces to b_0(R) = kappa/(R+kappa), regular at the
      origin and recovering the Biot-Savart 1/rho wire field. Its far tail
      (R >> kappa) falls off as 1/R, so an isolated bounded source with a
      nonzero zeroth CMH moment has divergent magnetic self-energy. Bounded
      molecular calculations remove that moment with the reciprocal-ion
      source completion in cdft/cmh_reciprocal_source.py, without modifying
      b(R) itself.
"""
import numpy as np


def b_original(s, a, kappa):
    denom = s + kappa + 1e-30
    b = a / denom
    b_prime = -a / (denom * denom)
    return b, b_prime


_KERNELS = {
    "original": b_original,
    "b0": b_original,
}


def evaluate_kernel(s, a, kappa, kernel_type="original"):
    """Return (b(s), b'(s)) for the named kernel.

    `s`, `a`, and `kappa` may be Python floats, numpy arrays, or torch
    tensors (any mix); `kernel_type` is always a plain Python value.
    """
    try:
        fn = _KERNELS[kernel_type]
    except KeyError:
        raise ValueError(
            f"Unknown CMH kernel_type '{kernel_type}'. "
            f"Available: {sorted(set(_KERNELS))}"
        )
    return fn(s, a, kappa)
