"""Level-5 CMH-ML results figure. Aggregates the 6-panel summary
(kernel multiplier, rule curves, z-anatomy, level floors, b(s), loss
budget) from the level-5 campaign JSONs and the level-2/3b/4 reports."""

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import torch

import paperstyle

HOME = Path(__file__).resolve().parents[0]          # CMH-ML/
ML = HOME / "ml"
sys.path.insert(0, str(ML))
from kernel_net import DEVICE, F64, KernelNet       # noqa: E402

RES = HOME / "results" / "cmh_ml_v1"
PLOTS = RES / "plots"
PLOTS.mkdir(parents=True, exist_ok=True)

MODES = dict(joint_55="joint s55", joint_57="joint s57",
             molecular_61="molecular", macro_63="macro")


def load(tag):
    return json.loads((RES / "ml" / f"functional_l5_exact_{tag}.json")
                      .read_text())


L5 = {m: load(m) for m in MODES}
L4REF = json.loads((RES / "ml"
                    / "functional_exact_joint_refine_l4.json").read_text())
L3B = json.loads((RES / "ml"
                  / "functional_exact_joint_refine_3b_xr2.json").read_text())


def multiplier_curve(best):
    kn = KernelNet(anchor=(np.log(best["k1_pm"]), np.log(best["k2_pm"]),
                           best["lam"]), width=48, depth=2)
    kn.load_state_dict({k: torch.tensor(v, dtype=F64, device=DEVICE)
                        for k, v in best["kernel_state"].items()})
    s = torch.logspace(np.log10(5e-13), np.log10(1e-8), 400,
                       dtype=F64, device=DEVICE)
    with torch.no_grad():
        m = kn.multiplier(s)
        b = kn.b(s)
    return s.cpu().numpy() * 1e12, m.cpu().numpy(), b.cpu().numpy()


CHANNELS = ["d1H", "d13C", "dChi_benzene", "wire"]
CLBL = dict(d1H="δ¹H", d13C="δ¹³C", dChi_benzene="Δχ",
            wire="wire")

paperstyle.apply()
fig, (ax_floor, ax_z) = plt.subplots(1, 2, figsize=(paperstyle.FULL_WIDTH_IN, 2.7),
                                     gridspec_kw=dict(width_ratios=[1, 1.15]))
figS, (ax_mult, ax_rule, ax_b) = plt.subplots(1, 3, figsize=(paperstyle.FULL_WIDTH_IN, 2.6))

# --- A: joint floor by level ------------------------------------------------
levels = ["L1", "L2", "L3", "L3b", "L4", "L5"]
floors = [748.6, 406.0020, 479.45, 479.45, 728.0, 406.0024]
labels = ["κ only", "kernel bump", "5 scalars, η→0", "+ exponent, η→0",
          "rule, η=1", "kernel + rule, η=1"]
cols = ["#888", "#1b9e77", "#d95f02", "#d95f02", "#7570b3", "#1b9e77"]
bars = ax_floor.bar(levels, floors, color=cols, edgecolor="k", lw=0.5)
for bar, lab in zip(bars, labels):
    ax_floor.text(bar.get_x() + bar.get_width() / 2, 20, lab, ha="center",
                  va="bottom", fontsize=6.3, rotation=90, color="w")
ax_floor.axhline(406.002, color="#1b9e77", ls="--", lw=0.8)
ax_floor.set_ylim(0, 830)
ax_floor.set_title("(a) joint floor by level")
ax_floor.set_ylabel("joint floor  L = Σ z²")

# --- B: z anatomy at the joint floors ---------------------------------------
zL5 = L5["joint_55"]["z"]
zL4 = L4REF["best"]["z"]
z3b = L3B["best"]["z"]  # unavailable?
x = np.arange(len(CHANNELS))
for (series, lab, c, o) in ((z3b, "L3b, 479 (η→0)", "#d95f02", -0.27),
                            (zL4, "L4, 728 (η=1)", "#7570b3", 0.0),
                            (zL5, "L5, 406 (η=1)", "#1b9e77", 0.27)):
    w = 0.25
    vals = [series.get(ch, 0.0) for ch in CHANNELS]
    ax_z.bar(x + o, vals, w, label=lab, color=c, alpha=0.85, edgecolor="k",
             lw=0.4)
for pct, c in ((2, "0.6"),):
    ax_z.axhspan(-2, 2, color="g", alpha=0.08)
ax_z.axhline(0, color="k", lw=0.6)
ax_z.set_xticks(x)
ax_z.set_xticklabels([CLBL[c] for c in CHANNELS])
ax_z.set_ylabel("z = (pred − meas)/σ")
ax_z.set_title("(b) residual of each channel")
ax_z.legend(loc="lower left")

# --- C: kernel multiplier curves --------------------------------------------
for m, c, ls in (("joint_55", "#1b9e77", "-"), ("joint_57", "#66c2a5", "-"),
                 ("molecular_61", "#e7298a", "-"), ("macro_63", "#8c510a", ":")):
    s_pm, mcurve, _ = multiplier_curve(L5[m])
    ax_mult.plot(s_pm, mcurve, ls, color=c, lw=1.7, label=MODES[m])
ax_mult.axhline(1.0, color="k", lw=0.8, ls=":")
ax_mult.set_xscale("log")
ax_mult.set_xlim(0.5, 1e4)
ax_mult.set_xlabel("s (pm)")
ax_mult.set_ylabel("multiplier  B(s) = b/b₀")
ax_mult.set_title("(a) kernel multiplier")
ax_mult.axvspan(1e4, 1e7, color="grey", alpha=0.15)
ax_mult.legend(loc="upper right")

# --- D: rule curves ---------------------------------------------------------
for m, c, ls in (("joint_55", "#1b9e77", "-"), ("joint_57", "#66c2a5", "-"),
                 ("molecular_61", "#e7298a", "-"), ("macro_63", "#8c510a", ":")):
    rc = L5[m]["rule_curve"]
    ax_rule.plot(rc["k2_pm"], rc["c_eq"], ls, color=c, lw=1.7,
                 label=MODES[m])
ax_rule.axhline(3.0, color="k", lw=0.8, ls=":", label="production c = 3")
ax_rule.set_xscale("log")
ax_rule.set_xlabel("κ₂ (pm)")
ax_rule.set_ylabel("c_eq = κ₂ · k")
ax_rule.axhspan(2, 6, color="grey", alpha=0.08)
ax_rule.set_title("(b) screening rule")
ax_rule.set_ylim(2, 6.5)
ax_rule.legend(loc="upper left", ncol=2, columnspacing=0.8)

# --- E: b(s) absolute -------------------------------------------------------
s_pm, mcurve55, b55 = multiplier_curve(L5["joint_55"])
k1, k2, lam = (L5["joint_55"]["k1_pm"] * 1e-12,
               L5["joint_55"]["k2_pm"] * 1e-12, L5["joint_55"]["lam"])
s = s_pm * 1e-12
b0 = k1 * (s + lam * k2) / (s + k2) ** 2
ax_b.loglog(s_pm, np.abs(b0), "k--", lw=1.4, label="b₀ anchor")
ax_b.loglog(s_pm, np.abs(b55), color="#1b9e77", lw=1.8,
            label="b = b₀B (joint)")
ax_b.loglog(s_pm, np.abs(mcurve55 * 0 + k1 / s), "0.6", lw=0.8,
            label="tail κ₁/s")
ax_b.set_xlim(0.5, 1e4)
ax_b.set_xlabel("s (pm)")
ax_b.set_ylabel("|b(s)| (m)")
ax_b.set_title("(c) deformed kernel")
ax_b.legend(loc="lower left")

fig.tight_layout(pad=0.5, w_pad=0.8)
figS.tight_layout(pad=0.5, w_pad=0.8)
for ext in ("png", "pdf"):
    fig.savefig(PLOTS / f"level5_results.{ext}", bbox_inches="tight")
    figS.savefig(PLOTS / f"level5_details.{ext}", bbox_inches="tight")
print("wrote", PLOTS / "level5_results.png", "and level5_details")
