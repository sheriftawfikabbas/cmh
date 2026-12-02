"""Where the fitted kernels depart from Biot--Savart: benzene-model field observables.

Same model as run_field_maps.py (vacuum valence model, prescribed Hueckel pi current in B0 = 10 T,
k rule with kappa for L0 and kappa_2 for L1--L3 and L2'), field by point-limit curl.
Observables, each for BS, L0, L1, L2, L2' and L3:
  NICS(z) = -B_z(0,0,z)/B0 * 1e6 ppm at z = 0 and 1 A, and the in-plane value at the H site;
  Ampere circulation along the full ring axis closed at infinity, as I_eff / I (exactly 1 for BS);
  sign changes of B_z along the ring axis and along the in-plane C-H direction out to 100 A;
  the ring-current region used by empirical shift models: points of the plane through the axis and
    a C atom at 3-8 A from the ring centre and at least 1 A from every model particle; fraction with
    the BS sign and median B_z/B_BS; mean B_z over a ring of radius R stacked at 3.4 A (pi stacking);
  the jump of the field coefficient c(s) at the 10 nm edge of the L2 multiplier.
Output: results/cmh_ml_v1/l2_vs_bs_consequences.json
"""
import json

import numpy as np

from cmh_field_kernel import HOME, cm, mb, coeff_fn, point_field
import plasma_kernel as pk

pk.RUNS["L2'"] = "targets_macro"


def kernels():
    kw = pk.KAPPA_WIRE_PM * 1e-12
    out = {"CMH-ML": (lambda s: kw / (s + kw), kw, None)}
    for key in ("L1", "L2", "L2'"):
        kn, k1, k2, lam = pk.load_net(key)
        out[key] = ((lambda s, kn=kn: kn.b(s)), k2 * 1e-12, (k1 * 1e-12, k2 * 1e-12, lam))
    kn, k1, k2, lam = pk.load_l3()
    out["L3"] = ((lambda s, kn=kn: kn.b(s)), k2 * 1e-12, (k1 * 1e-12, k2 * 1e-12, lam))
    kn, k1, k2, lam = pk.load_l4()
    out["L4"] = ((lambda s, kn=kn: kn.b(s)), k2 * 1e-12, (k1 * 1e-12, k2 * 1e-12, lam))
    return out


def region(m):
    """Plane y = 0, 3-8 A from the centre, at least 1 A from every model particle."""
    g = np.linspace(-8e-10, 8e-10, 161)
    X, Z = np.meshgrid(g, g, indexing="ij")
    pts = np.stack([X, np.zeros_like(X), Z], -1).reshape(-1, 3)
    r = np.linalg.norm(pts, axis=1)
    parts = np.concatenate([m["car"], m["spos"]])
    dmin = np.min(np.linalg.norm(pts[:, None] - parts[None], axis=2), axis=1)
    return pts[(r >= 3e-10) & (r <= 8e-10) & (dmin >= 1e-10)]


def stacked_ring(n=72, h=3.4e-10):
    a = 2 * np.pi * np.arange(n) / n
    return np.stack([mb.R_RING * np.cos(a), mb.R_RING * np.sin(a), np.full(n, h)], 1)


def edge_jump(b_fn, k1, k2, lam):
    """c(s) of the kernel over c(s) of its L1 form, just inside and just outside 10 nm."""
    s = np.array([0.9999e-8, 1.0001e-8])
    r = coeff_fn(b_fn)(s) / coeff_fn(lambda t: k1 * (t + lam * k2) / (t + k2) ** 2)(s)
    return [float(v) for v in r]


def zero_crossings(x, y):
    i = np.where(np.sign(y[:-1]) * np.sign(y[1:]) < 0)[0]
    return [float(x[j] - y[j] * (x[j + 1] - x[j]) / (y[j + 1] - y[j])) for j in i]


def main():
    I = mb.huckel_current(mb.B0)
    mu0I = cm.MU0 * I
    z = np.concatenate([np.linspace(0, 5e-10, 501)[:-1], np.geomspace(5e-10, 1e-7, 400)])
    axis = np.stack([np.zeros_like(z), np.zeros_like(z), z], 1)
    xr = np.geomspace(1.6e-10, 1e-7, 900)
    inplane = np.stack([xr, np.zeros_like(xr), np.zeros_like(xr)], 1)          # along C-H, outside the ring
    hsite = np.array([[mb.R_RING + mb.D_CH, 0.0, 0.0]])
    m = mb.build("valence", I)
    reg, stack = region(m), stacked_ring()

    jumps = {}

    def field_fns():
        yield "BS", lambda obs: cm.bs_loop(obs, I, mb.R_RING)
        for name, (b_fn, kk, l1) in kernels().items():
            pos, pot, w = mb.run_cmh2(m, None, kappa=kk)["src"]
            c_fn = coeff_fn(b_fn)
            if l1 is not None:
                jumps[name] = edge_jump(b_fn, *l1)
            yield name, lambda obs, pos=pos, pot=pot, w=w, c_fn=c_fn: point_field(obs, pos, pot, w, c_fn)

    out = dict(current_A=I, B0_T=mb.B0, R_ring_A=mb.R_RING * 1e10, H_site_A=float(hsite[0, 0] * 1e10),
               n_region=len(reg), kernels={})
    profiles = dict(z=z, x=xr, region=reg)
    bs_reg, bs_stack = cm.bs_loop(reg, I, mb.R_RING)[:, 2], cm.bs_loop(stack, I, mb.R_RING)[:, 2].mean()
    for name, F in field_fns():
        bz = F(axis)[:, 2]
        bx = F(inplane)[:, 2]
        # full axis closed at infinity: 2 int_0^Z B_z dz + dipole tail 2 * B_z(Z) Z / 2
        ax_int = 2 * (pk._trap(bz, z) + bz[-1] * z[-1] / 2) / mu0I
        rz = F(reg)[:, 2]
        r = dict(NICS0_ppm=float(-bz[0] / mb.B0 * 1e6),
                 NICS1_ppm=float(-np.interp(1e-10, z, bz) / mb.B0 * 1e6),
                 H_site_ppm=float(-F(hsite)[0, 2] / mb.B0 * 1e6),
                 axis_circulation=float(ax_int),
                 region_same_sign=float(np.mean(np.sign(rz) == np.sign(bs_reg))),
                 region_median_ratio=float(np.median(rz / bs_reg)),
                 stacked_ring_ratio=float(F(stack)[:, 2].mean() / bs_stack),
                 axis_zeros_A=[v * 1e10 for v in zero_crossings(z, bz)],
                 inplane_zeros_A=[v * 1e10 for v in zero_crossings(xr, bx)],
                 axis_far_slope=float(np.polyfit(np.log(z[-60:]), np.log(np.abs(bz[-60:])), 1)[0]),
                 c_edge_ratio=jumps.get(name))
        out["kernels"][name] = r
        if name == "BS":
            bs_ax, bs_in = bz, bx
        for tag, x0, y, ref in (("axis", z, bz, None), ("inplane", xr, bx, None)):
            ref = bs_ax if tag == "axis" else bs_in
            r[tag + "_ratio_at_A"] = {f"{a:g}": float(np.interp(a * 1e-10, x0, y / np.where(ref == 0, np.nan, ref)))
                                     for a in (1, 2, 3, 5, 10, 20, 50, 200, 1000) if a * 1e-10 >= x0[0]}
        profiles[name + "_axis"], profiles[name + "_inplane"] = bz, bx
        profiles[name + "_region"] = rz
        print(name, json.dumps({k: (np.round(v, 4).tolist() if isinstance(v, (list, float)) else v)
                                for k, v in r.items()}), flush=True)
    res = HOME / "results" / "cmh_ml_v1"
    (res / "l2_vs_bs_consequences.json").write_text(json.dumps(out, indent=2) + "\n")
    np.savez_compressed(res / "l2_vs_bs_consequences.npz", **profiles)
    print("wrote", res / "l2_vs_bs_consequences.json")


if __name__ == "__main__":
    main()
