"""CMH-ML v1 figures: Cu wire field profiles + dilute-plasma response.

Panel A: CMH-ML lattice-wire transverse field |B|(x) along the infinite-wire
observation line (same protocol as fit_correlation_kappa.py, R=200 Nk=512),
at the production kappa, the learnt macro corner (v2 fit), the failed joint
minimum, and the benzene corner — drawn with the Oseen calibration profile of
the same protocol (fit comparator; not a theory term).

Panel B: homogeneous k-rule response in the selected dilute-plasma regime
(eqn eq:W, cmh_ml_learn.plasma_response) relative to Biot--Savart. This is the
dimensionless non-suppression diagnostic.

Outputs: results/cmh_ml_v1/plots/cmh_ml_v1_macro.png/.pdf + .json curves.
"""
import json
import sys
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

DIVERGENCE_FREE = Path(__file__).resolve().parents[1] / "cmh2_v1_divergence-free"
sys.path.insert(0, str(DIVERGENCE_FREE))

import wire_lattice as wire  # noqa: E402
from fit_correlation_kappa import WireProfile  # noqa: E402
sys.path.insert(0, str(Path(__file__).resolve().parent))
from cmh_ml_learn import plasma_response  # noqa: E402  eqn eq:W

HOME = Path(__file__).resolve().parent
OUTDIR = HOME / "results" / "cmh_ml_v1" / "plots"

K_CU = 1.4357027503708346  # pm, production adopted value
CORNERS = dict(
    production=(K_CU, r"production $\kappa_{\rm CU}=1.4357$ pm"),
    macro=(1.52, r"macro corner $\kappa_1{=}\kappa_2\approx1.52$ pm"),
    joint=(3.35, r"joint minimum (failed) $\kappa_1\approx3.35$ pm"),
    benzene=(48.7, r"benzene corner $\kappa_1\approx48.7,\ \lambda{\approx}2.0$"),
)
def main():
    OUTDIR.mkdir(parents=True, exist_ok=True)
    print("building wire tables (R=200, Nk=512)...", flush=True)
    t0 = time.perf_counter()
    table = wire.prepare_tables(200, 512, include_sampled=False)
    table["logP"] = np.log(table["P"])
    prof = WireProfile(table)
    print(f"tables ready in {time.perf_counter()-t0:.0f}s", flush=True)

    x_nm = prof.x * 1e9
    bs = np.linalg.norm(prof.bs, axis=1)
    curves = {}
    for tag, (k_pm, _) in CORNERS.items():
        field = prof.field(k_pm * 1e-12)
        m = prof.metrics(field)
        curves[tag] = dict(x_nm=x_nm.tolist(),
                           B_T=np.linalg.norm(field, axis=1).tolist(),
                           relative_rms_error=m["relative_rms_error"],
                           correlation=m["correlation"])
        print(f"{tag:>10}: rel_rms={np.sqrt(m['relative_rms_error']):.6g}"
              f" corr={m['correlation']:.8f} ampf={m['amplitude']:.6g}", flush=True)
    oseen = dict(x_nm=x_nm.tolist(), B_T=bs.tolist())

    fig, (ax1, ax1b, ax2) = plt.subplots(
        1, 3, figsize=(19.5, 5.4),
        gridspec_kw=dict(width_ratios=[1.0, 1.0, 1.15]))

    styles = dict(
        production=dict(color="k", lw=2.6, ls="-"),
        macro=dict(color="tab:green", lw=2.0, ls="--"),
        joint=dict(color="tab:orange", lw=2.0, ls="-."),
        benzene=dict(color="tab:red", lw=2.0, ls=":"),
    )
    ax1.plot(oseen["x_nm"], oseen["B_T"], color="0.55", lw=1.6, alpha=0.9,
             label="Oseen calibration profile (fit protocol)")
    for tag, (_, label) in CORNERS.items():
        c = curves[tag]
        ax1.plot(c["x_nm"], c["B_T"], **styles[tag],
                 label=f"{label}  (rel.rms {np.sqrt(c['relative_rms_error']):.0e})")
    ax1.set_xlabel("observation coordinate $x$  [nm]")
    ax1.set_ylabel("$|B|$  [T]")
    ax1.set_title("Cu wire: CMH-ML lattice-wire field along the protocol line\n"
                  r"(profiles coincide: correlation $\geq0.99998$ — "
                  "information is amplitude, not shape)")
    ax1.legend(fontsize=8.0, loc="upper left")
    ax1.grid(alpha=0.25)

    for tag, (_, label) in CORNERS.items():
        ratio = np.array(curves[tag]["B_T"]) / np.array(oseen["B_T"])
        ax1b.plot(oseen["x_nm"], ratio, **styles[tag],
                  label=label.replace(r"\kappa", r"\kappa"))
    ax1b.axhline(1.0, color="0.55", lw=1.0, ls="-")
    ax1b.set_yscale("log")
    ax1b.set_xlabel("observation coordinate $x$  [nm]")
    ax1b.set_ylabel(r"$B_{\rm CMH-ML}(x)\,/\,B_{\rm Oseen}(x)$")
    ax1b.set_title("Cu wire: ratio to the calibration profile\n"
                   "(flat arm = amplitude fit; end risings = near-surface "
                   "local divergence)")
    ax1b.legend(fontsize=8.0)
    ax1b.grid(alpha=0.25, which="both")

    k1 = np.logspace(np.log10(0.2), np.log10(100.0), 400)
    ratio = plasma_response(k1)
    ax2.axhline(1.0, color="tab:blue", lw=1.2, ls="--", alpha=0.8,
                label="Biot--Savart")
    ax2.plot(k1, ratio, "k-", lw=2.2,
             label=r"k rule, $B/B_{\rm BS}=W(k_*\ell)$")
    marks = [(K_CU, "prod.\n1.4357 pm"), (1.52, "macro\n1.52 pm"),
             (3.35, "joint fail\n3.35 pm"), (48.7, "benzene\n48.7 pm")]
    for xv, lab in marks:
        ax2.axvline(xv, color="0.4", ls=":", lw=1.0, alpha=0.8)
        ha = "right" if xv > 20 else "center"
        ax2.annotate(lab, (xv, plasma_response(xv)), fontsize=8, ha=ha,
                     xytext=(0, 6), textcoords="offset points")
    ax2.set_xscale("log")
    ax2.set_xlim(0.2, 100)
    ax2.set_ylim(0.97, 1.01)
    ax2.set_xlabel(r"$\kappa$ (k-rule scale)  [pm]")
    ax2.set_ylabel(r"$B_{\rm CMH}/B_{\rm BS}$")
    ax2.set_title("Dilute-plasma response")
    ax2.legend(fontsize=8.5, loc="lower right")
    ax2.grid(alpha=0.25, which="both")
    fig.tight_layout()

    stem = OUTDIR / "cmh_ml_v1_macro"
    fig.savefig(stem.with_suffix(".png"), dpi=180)
    fig.savefig(stem.with_suffix(".pdf"))
    (stem.with_suffix(".json")).write_text(json.dumps(dict(
        wire_protocol=dict(R=200, Nk=512, channel="CMH-ML field; Oseen comparator"
                           " is the fit protocol reference, not a theory term"),
        corners={k: dict(kappa1_pm=v[0], label=v[1]) for k, v in CORNERS.items()},
        wire_profiles=curves, oseen_profile=oseen,
        plasma=dict(model="B/B_BS = W(k* ell), eqn eq:W (post-fit diagnostic)",
                    reference="Biot-Savart response = 1 in the selected dilute-plasma regime"),
    ), indent=1))
    print("wrote", stem.with_suffix(".png"))
    print("wrote", stem.with_suffix(".pdf"))
    print("wrote", stem.with_suffix(".json"))


if __name__ == "__main__":
    main()
