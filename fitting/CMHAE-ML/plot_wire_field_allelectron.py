"""Wire-field figure for the all-electron L2 refit, in the style of plot_cmh_ml_macro_channels.py.

Panels (same protocol line as the original figure: infinite-wire/Oseen comparator, R=200, NK=512):
  A  |B|(x) along the protocol line: Oseen/Biot-Savart comparator, the preprint L2 wire (Z_eff Cu table at the
     preprint-fit k1,k2), the all-electron Cu wire at the all-electron-fit k1,k2, and the all-electron table
     at the PREPRINT k1,k2 (dotted: what the old calibration would give, the ~0.5 deficit).
  B  ratio to the Oseen profile (flat arm = amplitude; end risings = near-surface local divergence).
  C  B_CMH / B_BS at equal current for Cu (Z_eff convention at the preprint fit),
     and for all-electron Cu and Al at the all-electron fit.

The wire channel reads only the tail amplitude k1 and the receiver root 3/k2, so the learned MLP
multiplier does not enter (multiplier-immune), and (k1,k2) are taken from the trained KernelNet results.

Usage (after the L2 runs finish):
  python3 plot_wire_field_allelectron.py            # reads the saved preprint and CMHAE-ML fits
  python3 plot_wire_field_allelectron.py --base 2.70,2.68 --ae 4.5,2.7     # explicit k1,k2 [pm]
  python3 plot_wire_field_allelectron.py --quick --base 2.7,2.7 --ae 4.5,2.7   # R=24, NK=96 smoke test
"""
import argparse
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

PROJECT = Path(__file__).resolve().parent
SHARED = PROJECT.parent / "CMH-ML" / "de-occamisation"
sys.path.insert(0, str(PROJECT / "validation" / "al_wire"))
import al_wire_allelectron as ae  # noqa: E402
import wire_lattice as wire  # noqa: E402

RES = PROJECT / "results"
PREPRINT_FIT = SHARED / "results" / "cmh_ml_v1" / "ml" / "kernel_net_joint_joint.json"
CASES = {  # name: (W, Qn, m, nu)
    "Cu_Zeff": (5.842, 5.842, 1, 1),
    "Cu_AE": (57.0, 1.0, 29, 1),
    "Al_AE": (23.0, 3.0, 11, 3),
}


def kpair(arg, fit):
    if arg:
        k1, k2 = (float(v) for v in arg.split(","))
        return k1, k2
    d = json.loads(fit.read_text())["best"]["diag"]
    return d["k1_pm"], d["k2_pm"]


def field(prof, table, k1_pm, k2_pm):
    prep = wire.evaluate_tables(table, k2_pm * 1e-12)
    py = prep["potentials_T_m"][:, 1] * prof.wt
    return k1_pm * 1e-12 * np.stack([prof.mx @ py, prof.mz @ py], 1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base"); ap.add_argument("--ae"); ap.add_argument("--aefix")
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--note", default="")
    ap.add_argument("--stem", default="")
    ap.add_argument("--out", default=str(RES / "plots"))
    a = ap.parse_args()
    R, NK = (24, 96) if a.quick else (200, 512)
    ae_fit = RES / "ml_ae" / "kernel_net_joint_joint.json"
    fixed_fit = RES / "ml_aefix" / "kernel_net_joint_joint.json"
    kb, kae = kpair(a.base, PREPRINT_FIT), kpair(a.ae, ae_fit)
    kfix = kpair(a.aefix, fixed_fit) if a.aefix or fixed_fit.exists() else None
    print("preprint L2 (k1,k2) =", kb, " all-electron L2 =", kae, " fixed-ref =", kfix, flush=True)

    prof, tab = {}, {}
    for name, (W, Qn, m, nu) in CASES.items():   # tables built one at a time and kept (about 2 GB each at R=200)
        tab[name] = ae.prepare_tables_general(R, NK, W, Qn, nu)
        prof[name] = ae.ClusterProfile(tab[name], m)
    x_nm = prof["Cu_Zeff"].x * 1e9
    bs = np.linalg.norm(prof["Cu_Zeff"].bs, axis=1)

    curves = {
        "preprint L2 on Cu (Z_eff table)": (np.linalg.norm(field(prof["Cu_Zeff"], tab["Cu_Zeff"], *kb), axis=1), "k", "-", 2.6),
        "all-electron L2 on Cu": (np.linalg.norm(field(prof["Cu_AE"], tab["Cu_AE"], *kae), axis=1), "tab:green", "--", 2.0),
        "all-electron table at preprint (k1,k2)": (np.linalg.norm(field(prof["Cu_AE"], tab["Cu_AE"], *kb), axis=1), "tab:red", ":", 2.0),
    }
    if kfix:
        curves["all-electron L2, fixed cost_ref"] = (np.linalg.norm(field(prof["Cu_AE"], tab["Cu_AE"], *kfix), axis=1), "tab:orange", "-.", 2.0)

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(19.5, 5.4))
    ax1.plot(x_nm, bs, color="0.55", lw=1.6, label="Oseen calibration profile (fit protocol)")
    for lab, (b, col, ls, lw) in curves.items():
        ax1.plot(x_nm, b, color=col, ls=ls, lw=lw, label=lab)
        ax2.plot(x_nm, b / bs, color=col, ls=ls, lw=lw, label=lab)
    ax1.set_xlabel("observation coordinate $x$  [nm]"); ax1.set_ylabel("$|B|$  [T]")
    ax1.set_title("Cu wire: CMH-ML lattice-wire field along the protocol line")
    ax1.legend(fontsize=8, loc="upper left"); ax1.grid(alpha=0.25)
    ax2.axhline(1.0, color="0.55", lw=1.0)
    ax2.set_yscale("log"); ax2.set_xlabel("observation coordinate $x$  [nm]")
    ax2.set_ylabel(r"$B_{\rm CMH-ML}(x)\,/\,B_{\rm Oseen}(x)$")
    ax2.set_title("Cu wire: ratio to the calibration profile"); ax2.legend(fontsize=8); ax2.grid(alpha=0.25, which="both")

    summary = {}
    for name, col, ls in (("Cu_Zeff", "k", "-"), ("Cu_AE", "tab:green", "--"), ("Al_AE", "tab:blue", "-.")):
        k = kb if name == "Cu_Zeff" else kae
        f = field(prof[name], tab[name], *k)
        b = prof[name].bs
        ratio = np.linalg.norm(f, axis=1) / np.linalg.norm(b, axis=1)
        far = ratio[:20].mean()
        summary[name] = dict(k1_pm=k[0], k2_pm=k[1], far_ratio=float(far),
                             ls_scale=float(f.ravel() @ b.ravel() / (b.ravel() @ b.ravel())))
        ax3.plot(x_nm, ratio, color=col, ls=ls, lw=2.0,
                 label=f"{name.replace('_', ' ')}  (far {far:.3f}; $k_1,k_2$={k[0]:.2f},{k[1]:.2f} pm)")
    ax3.axhline(1.0, color="0.55", lw=1.0)
    ax3.set_ylim(0.9, 1.1)   # near-surface local divergence spikes are clipped; the far arm carries the amplitude
    ax3.set_xlabel("observation coordinate $x$  [nm]")
    ax3.set_ylabel(r"$B_{\rm CMH-ML}\,/\,B_{\rm BS}$ at equal current")
    ax3.set_title("Field per ampere: Cu vs Al (all-electron L2 constants)")
    ax3.legend(fontsize=8); ax3.grid(alpha=0.25)
    if a.note:
        fig.suptitle(a.note, fontsize=10, color="tab:red")
    fig.tight_layout()

    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    stem = out / (a.stem or ("wire_field_allelectron_quick" if a.quick else "wire_field_allelectron"))
    fig.savefig(stem.with_suffix(".png"), dpi=180); fig.savefig(stem.with_suffix(".pdf"))
    stem.with_suffix(".json").write_text(json.dumps(dict(
        R=R, NK=NK, k_preprint_pm=kb, k_allelectron_pm=kae, k_fixedref_pm=kfix, per_current=summary,
        x_nm=x_nm.tolist(), oseen_B_T=bs.tolist(),
        curves={k: v[0].tolist() for k, v in curves.items()}), indent=1))
    print(json.dumps(summary, indent=1)); print("wrote", stem.with_suffix(".png"))


if __name__ == "__main__":
    main()
