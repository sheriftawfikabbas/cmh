"""Compute benzene B_z maps (xz plane through the ring axis) for BS, CMH-ML, L1, L2."""
import _setup  # noqa: F401  (puts model/ on the path)
import time
import numpy as np
from cmh_field_kernel import cm, mb, kernel_defs, coeff_fn, point_field, HOME

L, NG = 6.0e-10, 121
x = np.linspace(-L, L, NG)
X, Z = np.meshgrid(x, x, indexing="ij")
obs = np.stack([X, np.zeros_like(X), Z], -1).reshape(-1, 3)
I = mb.huckel_current(mb.B0)
out = dict(x=x, I=I, bs=cm.bs_loop(obs, I, mb.R_RING).reshape(NG, NG, 3))
m = mb.build("valence", I)
for name, (b_fn, kk) in kernel_defs().items():
    t0 = time.time()
    res = mb.run_cmh2(m, None, kappa=kk)
    pos, pot, w = res["src"]
    B = point_field(obs, pos, pot, w, coeff_fn(b_fn))
    out[name] = B.reshape(NG, NG, 3)
    out[name + "_ke_median"] = float(np.median(res["k_e"][res["k_e"] > 0])) if np.any(res["k_e"] > 0) else 0.0
    out[name + "_frac_k0"] = float(np.mean(res["k_e"] == 0))
    print(name, f"{time.time()-t0:.0f}s", "kk", kk, "frac_k0", out[name + "_frac_k0"],
          "Bz(0)/BS(0)", out[name][NG // 2, NG // 2, 2] / out["bs"][NG // 2, NG // 2, 2], flush=True)
np.savez_compressed(__import__("paths").RESULTS / "benzene_field_maps.npz", **out)
