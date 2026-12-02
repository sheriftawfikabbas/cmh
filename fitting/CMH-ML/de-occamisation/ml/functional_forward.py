"""Level-3 functional CMH-ML: the theory as a trainable function.

CMH-ML as a trainable function of a small physical parameter vector
(user directive 2026-10-24). Canonical theory source:
CMH-ML/papers/paper_1_NewKernel/sections/theory.tex. One scalar trainable
group per named factor of the CMH field:

    b(s)  = B_rad  : (log k1, log k2, lam) — the tensor kernel family
                     b0(s) = k1 (s + lam k2) / (s + k2)^2
                     [theory eq:tensor; b(s) = kappa/(s+kappa) diagonal]
    local rule B_d : (log c, p)            — the k-determining receiver
                     rule generalised as a two-parameter family
                     target = c/k2^p  (k0 = 1 pm), production p = 1, c = 3
                     [theory eq:rule]. Level-3b (user directive
                     2026-10-24: "trainable parameters in the local rule
                     that determines k"): the k exponent is trainable.
    SOI factor     : (log eta)             — amplitude of the velocity
                     coupling in the source/potential assembly,
                     q_j (v_j - v_i) inside C_i and P_i
                     [theory eq:source / eq:potential; canonical theory
                     eta == 1]. Named B_SOI in the Meissner-factorised
                     notation (B_cmh = B_SOI . B_d . B_rad).

Level-3b parameter count: 6 trainable scalars, 5 benchmark channels +
1 holdout.

Implementation of the generalised local rule: it factorises exactly as an
effective rule constant  c_eq = c * (k2/1pm)^(1-p)  — every existing
c-aware evaluator (nmr_c, chi_pred_c, wire_z2_c, the exact screening lerp)
is driven at c_eq. Plasma: p never enters (homogeneous-limit plateau).

How eta enters the observables (source-coupling amplitude, response-linear):
  NMR sigma  : exact GPU port of kernel_forward; sigma scales linearly with
               eta, applied to the probe means (the /(1 - sigma*1e-6)
               reference denominator uses the scaled values);
  chi        : chi_pred_c (chi_k2c grids) * eta — tables are canonical eta=1;
  wire       : cost(eta*k1 [m], 3*k2/c) — exact quadratic rescale of the
               frozen-table amplitude;
  plasma     : not a channel (unfitted order-of-magnitude check).

Known structure (for the report): eta and k1 are exactly degenerate in
wire and chi (response ~ eta*k1); NMR carries the only separating
leverage via the k1^2 part of (1+b)(-b'). Whether the joint learner
exploits that leverage or hits a flat eta*k1 valley is the level-3
empirical question.

Gradient architecture identical to kernel_forward.KernelForward (phases
1-3b, chunk-freeing); log c arrives through the weight path, log eta via
ordinary backprop through the NMR means, lam/log_k through the coefficient
path.

Validation gates in train_functional.py --stage validate:
  G1  fast-path parity vs TorchForwardC at eta = 1;
  G2  GPU parity vs KernelForward (KernelNet zero-init) at c = 3, eta = 1;
  G3  FD gradients on (log c, log eta) vs autograd.
"""
import sys
from pathlib import Path

import numpy as np
import torch
import torch.nn as nn

HOME = Path(__file__).resolve().parents[1]
GIMIC = Path(__file__).resolve().parents[2] / "cmh2_v1_divergence-free" / "gimic_kappa"
sys.path.insert(0, str(HOME))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from cmh_ml_learn import EXP_CHI, SIG_SYS, TARGETS  # noqa: E402
from kernel_forward import KernelForward  # noqa: E402
from kernel_net import F64  # noqa: E402
from torch_forward import DEVICE, TorchForwardC  # noqa: E402


class FunctionalKernel(nn.Module):
    """b(s) = k1 (s + lam k2) / (s + k2)^2 — B_rad, 3 trainable scalars."""

    def __init__(self, anchor=(np.log(45.8), np.log(23.2), 1.81)):
        super().__init__()
        self.log_k1 = nn.Parameter(torch.tensor(anchor[0], dtype=F64, device=DEVICE))
        self.log_k2 = nn.Parameter(torch.tensor(anchor[1], dtype=F64, device=DEVICE))
        self.lam = nn.Parameter(torch.tensor(anchor[2], dtype=F64, device=DEVICE))

    def b0(self, s_m):
        k1 = torch.exp(self.log_k1) * 1e-12
        k2 = torch.exp(self.log_k2) * 1e-12
        return k1 * (s_m + self.lam * k2) / (s_m + k2) ** 2

    def b(self, s_m):
        return self.b0(s_m)


class FastFunctionalForward(TorchForwardC):
    """Table-interp joint forward, trainable (lam, k2, k1, c, eta, p)."""

    def z_all_functional(self, lam, log_k2, log_k1, log_c, log_eta, p_rule,
                       sig=None):
        sig = SIG_SYS if sig is None else sig
        eta = torch.exp(log_eta)
        # generalised local rule -> effective rule constant (pm k0 = 1)
        log_ceq = log_c + (1.0 - p_rule) * log_k2
        dH, dC = self.nmr_c(lam, log_ceq, log_k2, log_k1)
        z = {"d1H": (eta * dH - TARGETS["1H"]) / sig["1H"],
             "d13C": (eta * dC - TARGETS["13C"]) / sig["13C"]}
        cb = eta * self.chi_pred_c("benzene", log_ceq, log_k2, log_k1)
        cf = eta * self.chi_pred_c("c6f6", log_ceq, log_k2, log_k1)
        z["dChi_benzene"] = (cb - EXP_CHI["benzene"][0]) / EXP_CHI["benzene"][1]
        c_val = torch.exp(log_ceq)
        z["wire"] = torch.sqrt(torch.clamp(
            self.wire_z2_c(c_val, log_k2, log_k1 + log_eta), min=0.0))
        return z, (cf - EXP_CHI["c6f6"][0]) / EXP_CHI["c6f6"][1]


class FunctionalForward(KernelForward):
    """Exact GPU forward; (c, p) local rule and eta (SOI) trainable."""

    def __init__(self, kernel=None, c0=3.0, eta0=1.0, p0=1.0):
        super().__init__(kernel=kernel if kernel is not None
                         else FunctionalKernel())
        self.log_c = nn.Parameter(torch.tensor(np.log(c0), dtype=F64, device=DEVICE))
        self.log_eta = nn.Parameter(torch.tensor(np.log(eta0), dtype=F64,
                                                 device=DEVICE))
        self.p_raw = nn.Parameter(torch.tensor(p0, dtype=F64, device=DEVICE))
        # c-aware chi grids (axes c = 2..6) replace the c=3-only chi tables
        self.tfwd = TorchForwardC()

    def trainable_params(self):
        k = self.kernel
        return [k.log_k1, k.log_k2, k.lam, self.log_c, self.log_eta,
                self.p_raw]

    def _log_ceq(self):
        """log of the effective rule constant c_eq = c * (k2/1pm)^(1-p)."""
        return self.log_c + (1.0 - self.p_raw) * self.kernel.log_k2

    def _molecule_eval(self, mol):
        k2_m = torch.exp(self.kernel.log_k2) * 1e-12
        target = torch.exp(self._log_ceq()) / k2_m
        weighted = mol.screening_weights(target)
        wdot = (weighted.detach()[None] * mol.direction).sum(-1)
        sigma, coeff = mol.sigma_coeff_values(self.kernel, wdot)
        aux = (mol, weighted, wdot, coeff)
        return weighted, sigma, aux

    def nmr_shifts(self, with_eta=True):
        """Detached (dH, dC); eta applied to the means when with_eta."""
        eta = torch.exp(self.log_eta).detach() if with_eta else 1.0
        k2_m = (torch.exp(self.kernel.log_k2) * 1e-12).detach()
        target = (torch.exp(self._log_ceq()) / k2_m).detach()
        means = {}
        for mol, name in ((self.benzene, "b"), (self.tms, "t")):
            wdot = (mol.screening_weights(target).detach()[None]
                    * mol.direction).sum(-1)
            sigma, _ = mol.sigma_coeff_values(self.kernel, wdot)
            means[name + "H"], means[name + "C"] = self._means_of(sigma, mol)
        tH, tC = eta * means["tH"], eta * means["tC"]
        bH, bC = eta * means["bH"], eta * means["bC"]
        dH = (tH - bH) / (1.0 - tH * 1e-6)
        dC = (tC - bC) / (1.0 - tC * 1e-6)
        return dH, dC

    def loss_terms(self, channels, sig=None):
        sig = SIG_SYS if sig is None else sig
        k = self.kernel
        eta = torch.exp(self.log_eta)
        aux, leaves, weighted = {}, {}, {}
        for mol, name in ((self.benzene, "b"), (self.tms, "t")):
            weighted[name], sigma, aux[name] = self._molecule_eval(mol)
            leaves[name] = sigma.requires_grad_(True)
        bH, bC = self._means_of(leaves["b"], self.benzene)
        tH, tC = self._means_of(leaves["t"], self.tms)
        tH, tC, bH, bC = eta * tH, eta * tC, eta * bH, eta * bC
        dH = (tH - bH) / (1.0 - tH * 1e-6)
        dC = (tC - bC) / (1.0 - tC * 1e-6)
        z = {"d1H": (dH - TARGETS["1H"]) / sig["1H"],
             "d13C": (dC - TARGETS["13C"]) / sig["13C"]}
        log_ceq = self._log_ceq()
        cb = eta * self.tfwd.chi_pred_c("benzene", log_ceq,
                                        k.log_k2, k.log_k1)
        z["dChi_benzene"] = (cb - EXP_CHI["benzene"][0]) / EXP_CHI["benzene"][1]
        c_val = torch.exp(log_ceq)
        z["wire"] = torch.sqrt(torch.clamp(
            self.tfwd.wire_z2_c(c_val, k.log_k2, k.log_k1 + self.log_eta),
            min=0.0))
        cf = eta * self.tfwd.chi_pred_c("c6f6", log_ceq,
                                        k.log_k2, k.log_k1)
        hold = (cf - EXP_CHI["c6f6"][0]) / EXP_CHI["c6f6"][1]
        total = 0.0
        for ch in channels:
            total = total + (z[ch] if ch in z else hold) ** 2
        return total, z, hold, (leaves, weighted, aux)


# ------------------------------------------------------------------ level 4
# Level-4 (user directive 2026-10-25): eta FIXED = 1 (canonical), and the
# determination of k (the local receiver rule) made COMPLETELY by ML:
# the parametric (c, p) rule is replaced by a learned curve
#     c_eq(k2_pm) = exp(log_c_anchor + h_theta(u))   h_zero-init -> c = 3.
# Trainable vector: (log k1, log k2, lam) [b(s)] + (log c_anchor, MLP)
# [local rule]. 5 benchmark channels + 1 holdout. Structural note for the
# report: c_eq is a scalar at each evaluation, so the curve's freedom acts
# ALONG the optimisation path (kappa_2-dependence), not across channels.

RULE_U_LO, RULE_U_HI = np.log(0.3), np.log(190.0)  # pm, matches k2 wall span


class RuleNet(nn.Module):
    """Learned k-determination: log c_eq = log c_anchor + MLP(u(log k2))."""

    def __init__(self, c0=3.0, width=48, depth=2):
        super().__init__()
        self.log_c0 = nn.Parameter(torch.tensor(np.log(c0), dtype=F64,
                                                device=DEVICE))
        self.inp = nn.Linear(6, width, dtype=F64, device=DEVICE)
        self.hidden = nn.ModuleList(
            [nn.Linear(width, width, dtype=F64, device=DEVICE)
             for _ in range(depth - 1)])
        self.out = nn.Linear(width, 1, dtype=F64, device=DEVICE)
        with torch.no_grad():
            self.out.weight.zero_()
            self.out.bias.zero_()

    @staticmethod
    def _u(x_pm_log):
        return (x_pm_log - RULE_U_LO) / (RULE_U_HI - RULE_U_LO)

    def log_ceq(self, log_k2_pm):
        u = self._u(log_k2_pm)
        u_hi = u + 0.5
        parts = ([torch.sin(2.0 ** i * u_hi) for i in range(3)] +
                 [torch.cos(2.0 ** i * u_hi) for i in range(3)])
        feats = torch.stack(parts, dim=-1)   # scalar -> [6], batch -> [N,6]
        h = self.inp(feats)
        for layer in self.hidden:
            h = torch.sigmoid(h) * (1.0 + layer(h))
        return self.log_c0 + self.out(torch.sigmoid(h)).squeeze(-1)


class FastFunctionalForwardL4(TorchForwardC):
    """Level-4 table-interp joint forward: eta = 1, rule by RuleNet."""

    def z_all_l4(self, lam, log_k2, log_k1, rule, sig=None):
        sig = SIG_SYS if sig is None else sig
        log_ceq = rule.log_ceq(log_k2)
        dH, dC = self.nmr_c(lam, log_ceq, log_k2, log_k1)
        z = {"d1H": (dH - TARGETS["1H"]) / sig["1H"],
             "d13C": (dC - TARGETS["13C"]) / sig["13C"]}
        cb = self.chi_pred_c("benzene", log_ceq, log_k2, log_k1)
        cf = self.chi_pred_c("c6f6", log_ceq, log_k2, log_k1)
        z["dChi_benzene"] = (cb - EXP_CHI["benzene"][0]) / EXP_CHI["benzene"][1]
        c_val = torch.exp(log_ceq)
        z["wire"] = torch.sqrt(torch.clamp(
            self.wire_z2_c(c_val, log_k2, log_k1), min=0.0))
        return z, (cf - EXP_CHI["c6f6"][0]) / EXP_CHI["c6f6"][1]


class FunctionalForwardL4(FunctionalForward):
    """Level-4 exact GPU forward: eta = 1, k-rule fully learned (RuleNet)."""

    def __init__(self, kernel=None, c0_rule=3.0):
        super().__init__(kernel=kernel if kernel is not None
                         else FunctionalKernel(), c0=3.0, eta0=1.0, p0=1.0)
        self.rule = RuleNet(c0=c0_rule)

    def _log_ceq(self):
        return self.rule.log_ceq(self.kernel.log_k2)

    def trainable_params(self):
        k = self.kernel
        return [k.log_k1, k.log_k2, k.lam] + list(self.rule.parameters())
    # eta fixed: self.log_eta stays registered at exp(0) = 1.0, removed from
    # trainable params; parent loss_terms uses exp(log_eta) = 1.0 exactly.
    # p_raw similarly inert (level-4 _log_ceq overrides the (c,p) rule).


# ------------------------------------------------------------------ level 5
# Level-5 (user directive 2026-10-25): "b(s) and local rule are both ML".
#   b(s)  : KernelNet — b0 anchor (k1, k2, lam) + zero-init MLP multiplier
#           with compact support in log s (level-2 machinery); the far tail
#           is EXACTLY the anchor tail ~ k1/s, so chi/wire (tail-only
#           observables) stay analytic in (k1, k2, c_eq) while the molecular
#           interior is deformed through the exact NMR sigma-response.
#   rule  : RuleNet c_eq(k2) — level-4 machinery (ML-determined k).
#   eta   : fixed identically 1 (level-4 decision retained).
# Trainable vector: kernel anchor scalars + kernel-MLP + rule anchor +
# rule-MLP (~5.5k dof). There is intentionally NO table-interp fast stage:
# the fast tables are indexed by the parametric (k1,k2,lam,c_eq) family and
# cannot see an MLP-deformed b(s); level-5 trains on the exact forward only.


class FunctionalForwardL5(FunctionalForwardL4):
    """Level-5 exact GPU forward: KernelNet b(s) + RuleNet k-rule, eta = 1."""

    def __init__(self, anchor=(np.log(45.8), np.log(23.2), 1.81),
                 c0_rule=3.0):
        from kernel_net import KernelNet
        super().__init__(kernel=KernelNet(anchor=anchor), c0_rule=c0_rule)

    def trainable_params(self):
        return (list(self.kernel.parameters())
                + list(self.rule.parameters()))
