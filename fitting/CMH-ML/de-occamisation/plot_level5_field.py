"""Level-5 'predicted B_CMH' figure (2026-10-26).

Four theory-native field quantities at the fitted level-5 corners
(everything evaluated from the saved kernel/rule states — nothing
invented):

A · dimensionless tensor field kernel: s·b(s)/κ₁ and s²(−b′(s))/κ₁,
    bumped vs anchor (far values → 1 exactly by construction)
B · homogeneous transfer W(qℓ) = 3(t − atan t)/t³ (theory.tex eq:W),
    the theory's central macroscopic field prediction, with fitted ℓ
C · local-rule screening weight w(r) = e^{−kr}/r (theory eq:rule)
D · cumulative enclosed screening F(r) = 1 − e^{−kr}(1 + kr) at the
    joint and molecular fitted screening rates k = c_eq/κ₂
"""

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

paperstyle.apply()


def load(tag):
    return json.loads((RES / "ml" / f"functional_l5_exact_{tag}.json")
                      .read_text())


def kernel_at(best):
    kn = KernelNet(anchor=(np.log(best["k1_pm"]), np.log(best["k2_pm"]),
                           best["lam"]), width=48, depth=2)
    kn.load_state_dict({k: torch.tensor(v, dtype=F64, device=DEVICE)
                        for k, v in best["kernel_state"].items()})
    return kn


j55 = load("joint_55")
mol = load("molecular_61")

# ---------------- panel A: tensor field kernel ---------------------------
knj = kernel_at(j55)
k1_pm = j55["k1_pm"]
k2_pm = j55["k2_pm"]
lam = j55["lam"]

s_pm = np.logspace(np.log10(0.5), np.log10(1.0e4), 500)
s = torch.tensor(s_pm * 1e-12, dtype=F64, device=DEVICE)

with torch.no_grad():
    b_bump = knj.b(s).cpu().numpy()
    nb_bump = s_pm * 1e-12 * b_bump / (k1_pm * 1e-12)      # s·b/κ₁
# field kernel −b′(s) via autograd on the fitted kernel + anchor formula
fb = knj.field_kernel(s).detach().cpu().numpy()
nfb_bump = s_pm ** 2 * 1e-24 * fb / (k1_pm * 1e-12)         # s²(−b′)/κ₁
# anchor (bump switched off): b0 and its derivative — formula
b0 = k1_pm * (s_pm + lam * k2_pm) / (s_pm + k2_pm) ** 2      # pm
db0 = k1_pm * ((s_pm + k2_pm) - 2 * (s_pm + lam * k2_pm)) \
    / (s_pm + k2_pm) ** 3                                     # d b0/d s, per pm
nb_anchor = s_pm * b0 / k1_pm
nfb_anchor = s_pm ** 2 * (-db0) / k1_pm

fig, (axA, axB) = plt.subplots(1, 2, figsize=(paperstyle.FULL_WIDTH_IN, 2.7))
figS, (axC, axD) = plt.subplots(1, 2, figsize=(paperstyle.FULL_WIDTH_IN, 2.7))

axA.loglog(s_pm, nb_bump, color="#1b9e77", lw=1.8,
           label="s b/κ₁ (joint fit)")
axA.loglog(s_pm, nfb_bump, color="#7570b3", lw=1.8,
           label="s²(−b′)/κ₁ (joint fit)")
axA.loglog(s_pm, nb_anchor, "k--", lw=1.1, label="s b₀/κ₁ (anchor)")
axA.loglog(s_pm, nfb_anchor, "k:", lw=1.1, label="s²(−b₀′)/κ₁ (anchor)")
axA.axhline(1.0, color="grey", lw=0.7)
axA.set_xlabel("s (pm)")
axA.set_ylabel("dimensionless")
axA.set_title("(a) tensor field kernel")
axA.legend(loc="lower right")
axA.set_ylim(3e-2, 6)

# ---------------- panel B: homogeneous transfer W(qℓ) -------------------
t = np.logspace(-2, 3, 500)
W = 3.0 * (t - np.arctan(t)) / t ** 3
ell_joint_pm = j55["k2_pm"] / j55["c_eq"]       # ℓ = κ₂/c_eq (uniform rule)
axB.loglog(t, W, color="#1b9e77", lw=2.0, label="W(t) = 3(t − atan t)/t³")
axB.loglog(t[t < 0.3], np.ones_like(t[t < 0.3]), "k--", lw=1.0,
           label="1  (qℓ ≪ 1)")
axB.loglog(t[t > 3], 3.0 / t[t > 3] ** 2, "k:", lw=1.0,
           label="3/t²  (qℓ ≫ 1)")
axB.set_xlabel("t = qℓ")
axB.set_ylabel("W = B_CMH/B_BS")
axB.set_title("(b) homogeneous transfer")
axB.text(3e-2, 0.12,
         f"joint fit: ℓ = {ell_joint_pm:.2f} pm",
         fontsize=6.8, color="#c51b7d")
axB.legend(loc="lower left")

# ---------------- panel C: screening weight w(r) ------------------------
r_pm = np.logspace(-1, 2.2, 400)
for best, col, lab in ((j55, "#1b9e77", "joint"), (mol, "#e7298a", "molecular")):
    k = best["c_eq"] / best["k2_pm"]            # per pm
    axC.loglog(r_pm, k * np.exp(-k * r_pm) / (k * r_pm), color=col, lw=1.8,
               label=f"{lab}, k = {k:.2f} pm⁻¹")
axC.set_xlabel("r (pm)")
axC.set_ylabel("w(r) = e⁻ᵏʳ/r (pm⁻¹)")
axC.set_ylim(1e-4, 20)
axC.set_xlim(0.1, 100)
axC.set_title("(a) partner-screening weight")
axC.legend(loc="lower left")

# ---------------- panel D: cumulative enclosed screening ----------------
kr = np.logspace(-2, 2, 400)
F = 1.0 - np.exp(-kr) * (1.0 + kr)
axD.loglog(kr, F, color="#1b9e77", lw=2.0)
axD.axvline(1.0, color="k", lw=0.8, ls=":")
axD.text(1.1, 0.02, "r = ℓ", rotation=90, fontsize=6.8)
axD.set_xlabel("kr = r/ℓ")
axD.set_ylabel("F(r) = 1 − e⁻ᵏʳ(1 + kr)")
axD.set_title("(b) enclosed screening fraction")
lst = []
for best, lab in ((j55, "joint"), (mol, "molecular")):
    ell_pm = best["k2_pm"] / best["c_eq"]
    lst.append(f"{lab}: ℓ = {ell_pm:.2f} pm")
axD.text(1.2e-2, 0.25, "\n".join(lst), fontsize=6.8)

fig.tight_layout(pad=0.5, w_pad=0.8)
figS.tight_layout(pad=0.5, w_pad=0.8)
for ext in ("png", "pdf"):
    fig.savefig(PLOTS / f"level5_bcmh_field.{ext}", bbox_inches="tight")
    figS.savefig(PLOTS / f"level5_screening.{ext}", bbox_inches="tight")
print("wrote level5_bcmh_field and level5_screening")
