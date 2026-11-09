"""Weibel-plasma field snapshot at saturation, B_y branch: L2 map (CMH-ML, L1 and BS differences printed).

Hot direction z (Tz = 150 eV), cold x (Tx = 80 eV), n_e = 1e24 m^-3.  The unstable modes have
k near x; the Biot-Savart field is a random-phase sum over the unstable band, with the wave
vector direction spread by a Gaussian of 15 deg about x (assumed, to break the sheets up),  a(k) = exp[(gamma(k) - gamma_*) t_sat]  (flat seed),
scaled so that sqrt(2) B_rms = B_sat.  Each kernel multiplies every mode by its own response
ratio r(k), from the numerical transform of the full kernel (plasma_kernel.py).
Field lines are contours of A_z (B = grad A_z x z).
"""
import _setup  # noqa: F401  (puts model/ on the path)
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import paperstyle

HOME = Path(__file__).resolve().parent
from plasma_kernel import load_net, transverse_FT, ratio, KAPPA_WIRE_PM  # noqa: E402
from zhang_weibel_predictive import branch_prediction, growth_spectrum  # noqa: E402

from paths import IMAGES
GREEN, GREY = "#1b9e77", "#888888"
NE, TH, TC = 1.0e24, 150.0, 80.0

br = branch_prediction("By", NE, TH, TC, 1400, 1e-4, 0.999)
kstar, lam, bsat = br["k_star_m1"], br["lambda_star_m"], br["b_sat_trapping_t"]
tsat = br["estimated_t_sat_ps"] * 1e-12
sp = growth_spectrum(NE, TH, TC, 1400, 1e-4, 0.999)
amp_all = np.exp((sp["gamma_s1"] - sp["gamma_star_s1"]) * tsat)
keep = amp_all > 1e-3
ks, amp = sp["k_m1"][keep], amp_all[keep]
rng = np.random.default_rng(7)
phi = rng.uniform(0, 2 * np.pi, ks.size)

# kernel response per mode (coarse grid, interpolated)
kinds = {}
kn2, a1, a2, al = load_net("L2"); kinds["L2"] = (lambda s, kn=kn2: kn.b(s), a1, a2, al, a2)
kn1, b1, b2, bl = load_net("L1"); kinds["L1"] = (lambda s, kn=kn1: kn.b(s), b1, b2, bl, b2)
kw = KAPPA_WIRE_PM
kinds["CMH-ML"] = (lambda s: kw * 1e-12 / (s + kw * 1e-12), kw, kw, 1.0, kw)
kc = np.linspace(ks.min(), ks.max(), 25)
resp = {"BS": np.ones_like(ks)}
for k, (bf, k1, k2, lm, kk) in kinds.items():
    rc = [ratio(transverse_FT(bf, k1 * 1e-12, k2 * 1e-12, lm, q)[0], kk * 1e-12, 2 * NE, q)[0] for q in kc]
    resp[k] = np.interp(ks, kc, rc)

L = 300e-6
NG = 301
g = np.linspace(0, L, NG)
X, Y = np.meshgrid(g, g)
sub = slice(None, None, max(1, ks.size // 70))
kk_, aa_ = ks[sub], amp[sub]
rr_ = {k: r[sub] for k, r in resp.items()}
TH_SIG = np.deg2rad(15.0)
th = np.deg2rad(np.linspace(-35, 35, 15))
wth = np.exp(-0.5 * (th / TH_SIG) ** 2)
A = {k: np.zeros_like(X) for k in resp}
Bx = {k: np.zeros_like(X) for k in resp}
By = {k: np.zeros_like(X) for k in resp}
for i, kmag in enumerate(kk_):
    for t, w in zip(th, wth):
        kx, ky = kmag * np.cos(t), kmag * np.sin(t)
        ph = kx * X + ky * Y + rng.uniform(0, 2 * np.pi)
        s, c = np.sin(ph), np.cos(ph)
        for k in resp:
            a = aa_[i] * w * rr_[k][i]
            A[k] += a / kmag * s
            Bx[k] += a * (ky / kmag) * c
            By[k] -= a * (kx / kmag) * c
norm = bsat / (np.sqrt(2) * By["BS"].std())
for k in resp:
    A[k] *= norm; Bx[k] *= norm; By[k] *= norm
Bm = {k: np.hypot(Bx[k], By[k]) for k in resp}
gu = g * 1e6
iy = NG // 2

paperstyle.apply()
fig = plt.figure(figsize=(3.4, 2.9), layout="constrained")
gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 0.05])
vmax = np.ceil(Bm["L2"].max() * 10) / 10
alev = np.linspace(A["L2"].min(), A["L2"].max(), 11)[1:-1]
ax = fig.add_subplot(gs[0, 0])
im = ax.pcolormesh(gu, gu, Bm["L2"], cmap="Oranges", vmin=0, vmax=vmax, shading="auto", rasterized=True)
ax.contour(gu, gu, A["L2"], levels=alev, colors="0.15", linewidths=0.4, linestyles="solid")
ax.set_xlim(0, 300); ax.set_ylim(0, 300); ax.set_aspect("equal")
ax.set(xlabel="$x$ (µm)", ylabel="$y$ (µm)"); ax.grid(False)
cb = fig.colorbar(im, cax=fig.add_subplot(gs[0, 1]))
cb.set_label(r"$|\mathbf{B}|$ (T)")
for ext in ("png", "pdf"):
    fig.savefig(IMAGES / f"fig_cmhml_plasma_heatmap.{ext}", bbox_inches="tight", dpi=300)
print("wrote; modes", kk_.size * th.size, "band um", 2*np.pi/ks.max()*1e6, 2*np.pi/ks.min()*1e6,
      "peak |B|", {k: round(float(v.max()), 4) for k, v in Bm.items()},
      "sqrt2 rms By", {k: round(float(np.sqrt(2)*By[k].std()), 4) for k in resp},
      "rms |B|", {k: round(float(np.sqrt((v**2).mean())), 4) for k, v in Bm.items()},
      "max diff mT", {k: round(float(1e3*abs(Bm[k]-Bm['BS']).max()), 2) for k in kinds})
