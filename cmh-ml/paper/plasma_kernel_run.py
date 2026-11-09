"""Recompute data/results/plasma_kernel.json (Weibel field for CMH-ML, L1, L2 at the paper's two densities)."""
import _setup  # noqa: F401  (puts model/ on the path)
import plasma_kernel

plasma_kernel.run()
