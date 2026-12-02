"""Section 5 molecular tests for L0, L1, L2, L2' and L3.

Same boxes, k solver and correlation potentials as tail_tests/assess_correlation_assembly.py and
verify_correlation_assembly.box_counterexample; only the kernel changes:
  k rule threshold 3/kappa_k  (kappa for L0, kappa_2 for L1--L3 and L2'),
  field B = sum_i w_i c(s) p_i x s^ with c(s) from the kernel's own b(s) (cmh_field_kernel.coeff_fn),
  m_eff = (2 pi kappa_1/mu0) sum_i w_i r_i x p_i, kappa_1 = amplitude of the far tail kappa_1/s.
CMH-ML must reproduce the published values of calibration_values.tex.
Output: results/cmh_ml_v1/molecular_tests_levels.json
"""
import json
import sys

import numpy as np

from cmh_field_kernel import HOME, coeff_fn, point_field
import plasma_kernel as pk

sys.path.insert(0, str(HOME.parent / "cmh2_v1_divergence-free" / "tail_tests"))
import box_scaling as bs              # noqa: E402
import cmh2_gpu as g                  # noqa: E402
import correlation_assembly as ca     # noqa: E402
import model2_benzene as mb           # noqa: E402

pk.RUNS["L2'"] = "targets_macro"
PUBLISHED = {"ring": dict(centre=0.2193, moment=0.2394, closure=0.01785989, slope=-2.000098),
             "twolobe": dict(centre=0.1300, moment=0.1262, closure=0.03627361, slope=-2.000066)}


def kernels():
    kw = mb.KAPPA
    out = {"CMH-ML": (lambda s: kw / (s + kw), kw, kw)}
    for key in ("L1", "L2", "L2'"):
        kn, k1, k2, lam = pk.load_net(key)
        out[key] = ((lambda s, kn=kn: kn.b(s)), k1 * 1e-12, k2 * 1e-12)
    kn, k1, k2, lam = pk.load_l3()
    out["L3"] = ((lambda s, kn=kn: kn.b(s)), k1 * 1e-12, k2 * 1e-12)
    return out


def potentials(box, kappa_k):
    k, _, _ = bs.solve_k(box, kappa_k, mb.SOFT, mb.FERMI_AMALDI, False, budget=2_000_000)
    return k, ca.particle_potentials(box, k, mb.SOFT)


def isolated(geom, b_fn, k1, kappa_k):
    box = bs.build_box(1, geom, 180, 0.64e-10, "aligned", 0)
    k, p = potentials(box, kappa_k)
    mom = ca.moments(box["pos"], p, box["sw"], k1)
    moving = np.any(box["vel"] != 0, axis=1)
    phys = (0.5 * mb.cm.QE * np.cross(box["pos"], box["vel"]) * box["q"][:, None]).sum(0)
    centre = np.zeros((1, 3))
    bs0 = g.biot_savart(centre, box["pos"][moving], box["vel"][moving], box["q"][moving])[0, 2]
    b0 = point_field(centre, box["pos"], p, box["sw"], coeff_fn(b_fn))[0, 2]
    wp = p * box["sw"][:, None]
    return dict(frac_k0=float(np.mean(k == 0)),
                closure=float(np.linalg.norm(wp.sum(0)) / np.linalg.norm(wp, axis=1).sum()),
                centre_over_BS=float(b0 / bs0),
                moment_over_physical=float(mom["effective_magnetic_moment_A_m2"][2] / phys[2]))


def random_box(geom, b_fn, kappa_k):
    box = bs.build_box(2, geom, 180, 0.64e-10, "random", 0)
    k, p = potentials(box, kappa_k)
    radius = box["L"] * np.geomspace(1e3, 1e5, 24)
    obs = np.concatenate([radius[:, None] * axis for axis in np.eye(3)])
    field = point_field(obs, box["pos"], p, box["sw"], coeff_fn(b_fn)).reshape(3, -1, 3)
    slopes = [float(np.polyfit(np.log(radius[-10:]), np.log(np.linalg.norm(f[-10:], axis=1)), 1)[0])
              for f in field]
    wp = p * box["sw"][:, None]
    return dict(frac_k0=float(np.mean(k == 0)),
                closure=float(np.linalg.norm(wp.sum(0)) / np.linalg.norm(wp, axis=1).sum()),
                far_slopes_xyz=slopes)


def main():
    out = {}
    for name, (b_fn, k1, kk) in kernels().items():
        out[name] = dict(kappa1_pm=k1 * 1e12, kappa_k_pm=kk * 1e12)
        for geom in ("ring", "twolobe"):
            out[name][geom] = dict(isolated=isolated(geom, b_fn, k1, kk), random8=random_box(geom, b_fn, kk))
            print(name, geom, json.dumps(out[name][geom]), flush=True)
    for geom, ref in PUBLISHED.items():
        r = out["CMH-ML"][geom]
        assert abs(r["isolated"]["centre_over_BS"] - ref["centre"]) < 1e-4
        assert abs(r["isolated"]["moment_over_physical"] - ref["moment"]) < 1e-4
        assert abs(r["random8"]["closure"] / ref["closure"] - 1) < 1e-4
        assert abs(r["random8"]["far_slopes_xyz"][0] - ref["slope"]) < 1e-4
    path = HOME / "results" / "cmh_ml_v1" / "molecular_tests_levels.json"
    path.write_text(json.dumps(out, indent=2) + "\n")
    print("wrote", path)


if __name__ == "__main__":
    main()
