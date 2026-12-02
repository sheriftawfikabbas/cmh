"""CMH-ML level-3 functional training — trainable theory components.

Parameter vector theta = (log k1, log k2, lam, log c, log eta); the named
groups are the factors of B_cmh = B_SOI . B_d . B_rad:
  b(s)        -> (k1, k2, lam)
  local rule  -> c          (screening target c/k2)
  SOI factor  -> eta        (coupling amplitude; canonical theory eta == 1)

Stages:
  validate      G1 fast parity (eta=1 vs TorchForwardC),
                G2 GPU parity (c=3, eta=1 vs KernelForward/KernelNet),
                G3 FD gradients on (log c, log eta)
  fast          multistart Adam on the table forward
                (FastFunctionalForward), modes joint/molecular/macro
  exact-eval    detached exact-GPU z-profile at a given point
  exact-refine  Adam refinement of a given point with the exact GPU forward

Level-5 (--level5): b(s) itself is ML (KernelNet multiplier) AND the local
rule is ML (RuleNet); eta fixed identically 1. No table fast stage exists
(the (k1,k2,lam,c_eq) tables cannot see an MLP-deformed kernel) — the
'fast' dispatcher entry runs stage_exact_l5: exact-forward multistart
training on the 5.5k-param combined vector.
"""
import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import torch

HOME = Path(__file__).resolve().parents[1]
ML_OUT = HOME / "results" / "cmh_ml_v1" / "ml"
sys.path.insert(0, str(HOME))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from cmh_ml_learn import SIG_SYS  # noqa: E402
from functional_forward import (FastFunctionalForward, FunctionalForward,  # noqa: E402
                                FastFunctionalForwardL4, FunctionalForwardL4,
                                FunctionalForwardL5, FunctionalKernel,
                                RuleNet)
from kernel_forward import KernelForward  # noqa: E402
from kernel_net import F64  # noqa: E402
from torch_forward import DEVICE, TorchForwardC  # noqa: E402

_LEVEL4 = False  # set by --level4 in main()
_LEVEL5 = False  # set by --level5 in main()

CHANNELS = {
    "joint": ("d1H", "d13C", "dChi_benzene", "wire"),
    "molecular": ("d1H", "d13C", "dChi_benzene"),
    "macro": ("wire",),
}
# level-2a molecular-c optimum (clamped-lam report; effective plane ~2.5)
L2A_POINT = dict(lam=2.5, k1_pm=35.3, k2_pm=31.5, c=5.04, eta=1.0, p_rule=1.0)

WALLS = dict(lam=(0.0, 4.0), log_k1=(np.log(0.3), np.log(350.0)),
             log_k2=(np.log(0.3), np.log(190.0)),
             log_c=(np.log(0.5), np.log(24.0)),
             log_ceq=(np.log(2.0), np.log(6.0)),   # table support
             p_rule=(0.5, 1.5),
             log_eta=(np.log(1e-2), np.log(1e2)))

# relaxed variant for open-ended refine: the level-3b exact refine drove
# eta -> 0.01 and k1 -> 350 pm (both artificial walls of WALLS above);
# --loose-walls releases eta and k1 so the runaway direction can be
# studied to its own floor (c_eq and table-derivative walls unchanged).
WALLS_LOOSE = dict(WALLS)
WALLS_LOOSE["log_k1"] = (np.log(0.3), np.log(2000.0))
WALLS_LOOSE["log_eta"] = (np.log(1e-4), np.log(1e2))
_CURRENT_WALLS = WALLS


def functional_walls(lam, log_k1, log_k2, log_c, log_eta, p_rule):
    W = _CURRENT_WALLS
    w = 0.0
    log_ceq = log_c + (1.0 - p_rule) * log_k2
    for v, (lo, hi) in ((lam, W["lam"]), (log_k1, W["log_k1"]),
                        (log_k2, W["log_k2"]), (log_c, W["log_c"]),
                        (log_ceq, W["log_ceq"]),
                        (p_rule, W["p_rule"]),
                        (log_eta, W["log_eta"])):
        w = w + torch.relu(v - hi) ** 2 + torch.relu(lo - v) ** 2
    return w * 1e6


# level-4 walls: kernel family walls + rule-curve support wall.
# c_eq(k2) must stay inside chi/NMR table support [2,6] over the WHOLE
# k2 wall span (the curve is only evaluated at the current k2, but if it
# climbs out of support in a region k2 drifts through, later evaluations
# would silently ride a clamped slab).
L4_C0_BOUNDS = (np.log(1.0), np.log(12.0))
L4_N_GRID = 16


def l4_walls(lam, log_k1, log_k2, rule):
    W = _CURRENT_WALLS
    w = 0.0
    for v, (lo, hi) in ((lam, W["lam"]), (log_k1, W["log_k1"]),
                        (log_k2, W["log_k2"]), (rule.log_c0, L4_C0_BOUNDS)):
        w = w + torch.relu(v - hi) ** 2 + torch.relu(lo - v) ** 2
    grid = torch.linspace(np.log(0.3), np.log(190.0), L4_N_GRID,
                          dtype=F64, device=DEVICE)
    curve = rule.log_ceq(grid)
    lo, hi = W["log_ceq"]
    w = w + (torch.relu(curve - hi) ** 2 + torch.relu(lo - curve) ** 2).sum()
    return w * 1e6


# ---------------------------------------------------------------- validate
def stage_validate():
    print("G1: fast parity vs TorchForwardC at eta = 1, p = 1 ...", flush=True)
    fz = FastFunctionalForward()
    ref = TorchForwardC()
    lam = torch.tensor(1.81, dtype=F64, device=DEVICE)
    lk1 = torch.tensor(np.log(45.8), dtype=F64, device=DEVICE)
    lk2 = torch.tensor(np.log(23.2), dtype=F64, device=DEVICE)
    lc = torch.tensor(np.log(4.2), dtype=F64, device=DEVICE)
    lo0 = torch.tensor(0.0, dtype=F64, device=DEVICE)
    p1 = torch.tensor(1.0, dtype=F64, device=DEVICE)
    z1, h1 = ref.z_all_c(lam, lk2, lk1, lc, SIG_SYS)
    z2, h2 = fz.z_all_functional(lam, lk2, lk1, lc, lo0, p1, SIG_SYS)
    diffs = [float(abs(z1[k] - z2[k])) for k in z1] + [float(abs(h1 - h2))]
    g1 = max(diffs)
    print(f"  max |dz| = {g1:.3e}")
    assert g1 < 1e-10, f"G1 FAIL {g1}"
    print("  G1 PASS")

    print("G2: GPU parity vs KernelForward at c = 3, eta = 1, p = 1 ...",
          flush=True)
    fwd = FunctionalForward(FunctionalKernel(anchor=(np.log(45.8),
                                                     np.log(23.2), 1.81)),
                            c0=3.0, eta0=1.0, p0=1.0)
    dH_f, dC_f = fwd.nmr_shifts()
    kref = KernelForward()
    # KernelForward KernelNet anchor (log 45.8, log 23.2, 1.81), c = 3
    dH_r, dC_r = kref.nmr_shifts()
    g2 = max(abs(float(dH_f) / float(dH_r) - 1), abs(float(dC_f) / float(dC_r) - 1))
    print(f"  dH {float(dH_f):.10f} vs {float(dH_r):.10f};"
          f" dC {float(dC_f):.10f} vs {float(dC_r):.10f}; rel dev {g2:.3e}")
    assert g2 < 1e-6, f"G2 FAIL {g2}"
    print("  G2 PASS")

    print("G3: FD gradients on (log c, log eta, p) ...", flush=True)
    for name, p, c0, e0, p0 in (("mol-site", (1.81, 45.8, 23.2), 4.0, 0.9, 1.1),):
        lam_, k1_, k2_ = p
        fw = FunctionalForward(FunctionalKernel(anchor=(np.log(k1_),
                                                        np.log(k2_), lam_)),
                               c0=c0, eta0=e0, p0=p0)
        for q in fw.trainable_params():
            q.grad = None
        tot, z, hold, aux = fw.loss_terms(CHANNELS["joint"], SIG_SYS)
        tot.backward()
        fw.accumulate_nmr_grads(aux)
        auto = {par: float(par.grad) for par in fw.trainable_params()}
        base = float(tot)
        print(f"  site {name}: L0 = {base:.6f}")
        for label, par in (("log_c", fw.log_c), ("log_eta", fw.log_eta),
                           ("p_rule", fw.p_raw)):
            h = 1e-4
            with torch.no_grad():
                par += h
            tp, *_ = fw.loss_terms(CHANNELS["joint"], SIG_SYS)
            with torch.no_grad():
                par -= 2 * h
            tm, *_ = fw.loss_terms(CHANNELS["joint"], SIG_SYS)
            with torch.no_grad():
                par += h
            fd = (float(tp) - float(tm)) / (2 * h)
            rel = abs(fd / auto[par] - 1) if auto[par] else abs(fd)
            print(f"    d/d{label}: autograd {auto[par]: .8e} fd {fd: .8e}"
                  f" rel {rel:.2e}")
            assert rel < 5e-3, f"G3 FAIL {label} {rel}"
    print("  G3 PASS")

    print("G4: level-4 parity (eta = 1, zero-init rule) + FD rule grads ...",
          flush=True)
    fw = FunctionalForwardL4(
        FunctionalKernel(anchor=(np.log(45.8), np.log(23.2), 1.81)),
        c0_rule=3.0)
    assert fw.log_eta.item() == 0.0  # eta fixed at canonical 1.0
    assert fw.trainable_params() is not None
    dH_f, dC_f = fw.nmr_shifts()
    g4 = max(abs(float(dH_f) / float(dH_r) - 1), abs(float(dC_f) / float(dC_r) - 1))
    print(f"  d1H rel dev {g4:.3e}")
    assert g4 < 1e-6, f"G4 parity FAIL {g4}"
    # FD gradients through the rule path (log_c0 and an MLP weight after a
    # known perturbation of the zero-init output layer)
    with torch.no_grad():
        fw.rule.out.weight += 0.05
    for q in fw.trainable_params():
        q.grad = None
    tot, z_, hold_, aux_ = fw.loss_terms(CHANNELS["joint"], SIG_SYS)
    tot.backward()
    fw.accumulate_nmr_grads(aux_)
    auto_c0 = float(fw.rule.log_c0.grad)
    auto_w = float(fw.rule.inp.weight.grad[0, 0])
    for label, par, gval in (("rule.log_c0", fw.rule.log_c0, auto_c0),
                             ("rule.inp.weight[0,0]",
                              fw.rule.inp.weight[0, 0], auto_w)):
        h = 1e-4
        with torch.no_grad():
            par += h
        tp, *_ = fw.loss_terms(CHANNELS["joint"], SIG_SYS)
        with torch.no_grad():
            par -= 2 * h
        tm, *_ = fw.loss_terms(CHANNELS["joint"], SIG_SYS)
        with torch.no_grad():
            par += h
        fd = (float(tp) - float(tm)) / (2 * h)
        rel = abs(fd / gval - 1) if gval else abs(fd)
        print(f"    d/d{label}: autograd {gval: .8e} fd {fd: .8e}"
              f" rel {rel:.2e}")
        assert rel < 5e-3, f"G4 FD FAIL {label} {rel}"
    print("  G4 PASS")

    if _LEVEL5:
        print("G5: level-5 parity (KernelNet zero-init == anchor b0) + "
              "FD kernel-MLP grads ...", flush=True)
        fw5 = FunctionalForwardL5(anchor=(np.log(45.8), np.log(23.2), 1.81),
                                  c0_rule=3.0)
        dH_5, dC_5 = fw5.nmr_shifts()
        g5 = max(abs(float(dH_5) / float(dH_r) - 1),
                 abs(float(dC_5) / float(dC_r) - 1))
        print(f"  d1H/d13C rel dev vs production anchor {g5:.3e}")
        assert g5 < 1e-6, f"G5 parity FAIL {g5}"
        assert any(p.ndim > 0 and p.numel() > 100
                   for p in fw5.trainable_params())  # MLPs are trainable
        # FD gradients into the kernel MLP (perturb zero-init output layer
        # first so hidden-path grads are non-zero)
        with torch.no_grad():
            fw5.kernel.out.weight += 0.05
            fw5.rule.out.weight += 0.05
        for q in fw5.trainable_params():
            q.grad = None
        tot, z_, hold_, aux_ = fw5.loss_terms(CHANNELS["joint"], SIG_SYS)
        tot.backward()
        fw5.accumulate_nmr_grads(aux_)
        auto_k = float(fw5.kernel.inp.weight.grad[0, 0])
        auto_klam = float(fw5.kernel.lam.grad)
        for label, par, gval in (("kernel.inp.weight[0,0]",
                                  fw5.kernel.inp.weight[0, 0], auto_k),
                                 ("kernel.lam", fw5.kernel.lam, auto_klam)):
            h = 1e-4
            with torch.no_grad():
                par += h
            tp, *_ = fw5.loss_terms(CHANNELS["joint"], SIG_SYS)
            with torch.no_grad():
                par -= 2 * h
            tm, *_ = fw5.loss_terms(CHANNELS["joint"], SIG_SYS)
            with torch.no_grad():
                par += h
            fd = (float(tp) - float(tm)) / (2 * h)
            rel = abs(fd / gval - 1) if gval else abs(fd)
            print(f"    d/d{label}: autograd {gval: .8e} fd {fd: .8e}"
                  f" rel {rel:.2e}")
            assert rel < 5e-3, f"G5 FD FAIL {label} {rel}"
        print("  G5 PASS")
    print("ALL GATES PASS")


# -------------------------------------------------------------------- fast
def stage_fast(mode, starts, steps, lr, seed):
    started = time.time()
    fwd = FastFunctionalForward()
    rng = np.random.default_rng(seed)
    best = None
    for s in range(starts):
        torch.manual_seed(seed * 100000 + s)
        if s == 0 and mode == "joint":
            init = (L2A_POINT["lam"], L2A_POINT["k1_pm"], L2A_POINT["k2_pm"],
                    L2A_POINT["c"], L2A_POINT["eta"], 1.0)
        elif s == 1 and mode == "joint":
            init = (2.956, 3.351, 3.322, 3.0, 1.0, 1.0)  # failed level-1 joint
        elif s == 2 and mode == "joint":
            init = (4.0, 1.722, 6.593, 6.0, 1.932, 1.0)  # level-3 joint floor
        else:
            init = (rng.uniform(0.05, 3.95),
                    float(np.exp(rng.uniform(np.log(0.4), np.log(300)))),
                    float(np.exp(rng.uniform(np.log(0.4), np.log(150)))),
                    float(np.exp(rng.uniform(np.log(0.8), np.log(18.0)))),
                    float(np.exp(rng.uniform(np.log(0.05), np.log(20.0)))),
                    rng.uniform(0.6, 1.4))
        lam = torch.tensor(init[0], dtype=F64, device=DEVICE, requires_grad=True)
        lk1 = torch.tensor(np.log(init[1]), dtype=F64, device=DEVICE,
                           requires_grad=True)
        lk2 = torch.tensor(np.log(init[2]), dtype=F64, device=DEVICE,
                           requires_grad=True)
        lc = torch.tensor(np.log(init[3]), dtype=F64, device=DEVICE,
                          requires_grad=True)
        le = torch.tensor(np.log(init[4]), dtype=F64, device=DEVICE,
                          requires_grad=True)
        pr = torch.tensor(init[5], dtype=F64, device=DEVICE, requires_grad=True)
        params = [lam, lk1, lk2, lc, le, pr]
        opt = torch.optim.Adam(params, lr=lr, foreach=False)
        sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=steps)
        chs = CHANNELS[mode]
        run_best = None
        for step in range(steps):
            z, hold = fwd.z_all_functional(lam, lk2, lk1, lc, le, pr, SIG_SYS)
            tot = 0.0
            for ch in chs:
                tot = tot + (z[ch] if ch in z else hold) ** 2
            wall = functional_walls(lam, lk1, lk2, lc, le, pr)
            (tot + wall).backward()
            opt.step(); sched.step(); opt.zero_grad()
            lv = float(tot)
            if run_best is None or lv < run_best["loss"]:
                run_best = dict(step=step, loss=lv,
                                lam=float(lam), k1_pm=float(torch.exp(lk1)),
                                k2_pm=float(torch.exp(lk2)),
                                c=float(torch.exp(lc)),
                                eta=float(torch.exp(le)),
                                p_rule=float(pr),
                                c_eq=float(torch.exp(
                                    lc + (1.0 - pr) * lk2)),
                                z={k: float(v) for k, v in z.items()},
                                holdout_c6f6_z=float(hold))
        print(f"start {s:3d}: loss {run_best['loss']:12.4f} lam "
              f"{run_best['lam']:6.3f} k1 {run_best['k1_pm']:9.4f} k2 "
              f"{run_best['k2_pm']:9.4f} c {run_best['c']:5.3f} p "
              f"{run_best['p_rule']:5.3f} c_eq {run_best['c_eq']:5.3f} eta "
              f"{run_best['eta']:9.4f}", flush=True)
        if best is None or run_best["loss"] < best["loss"]:
            best = run_best
            best["init"] = [float(v) for v in init]
    best.update(mode=mode, starts=starts, steps=steps, seed=seed,
                elapsed_s=time.time() - started)
    best["eta_k1_pm"] = best["eta"] * best["k1_pm"]
    out = ML_OUT / f"functional_fast_{mode}_{seed}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(best, indent=1))
    print(json.dumps(best, indent=1))
    print("wrote", out)


# ------------------------------------------------------------------- exact
def stage_fast_l4(mode, starts, steps, lr, seed):
    """Level-4 fast stage: trainable (lam, k1, k2) + RuleNet k-rule; eta = 1."""
    started = time.time()
    fwd = FastFunctionalForwardL4()
    rng = np.random.default_rng(seed)
    best = None
    anchor_inits = [None, None, None]
    if mode == "joint":
        anchor_inits = [(0.36, 46.72, 3.32),   # level-3b basin B kernel
                        (4.0, 1.722, 6.593),   # level-3 floor kernel
                        (2.5, 35.3, 31.5)]     # level-2a molecular kernel
    for s in range(starts):
        torch.manual_seed(seed * 100000 + s)
        if mode == "joint" and s < len(anchor_inits):
            lam0, k10, k20 = anchor_inits[s]
            c0 = 3.0
        else:
            lam0 = rng.uniform(0.05, 3.95)
            k10 = float(np.exp(rng.uniform(np.log(0.4), np.log(300))))
            k20 = float(np.exp(rng.uniform(np.log(0.4), np.log(150))))
            c0 = float(np.exp(rng.uniform(np.log(2.0), np.log(6.0))))
        lam = torch.tensor(lam0, dtype=F64, device=DEVICE, requires_grad=True)
        lk1 = torch.tensor(np.log(k10), dtype=F64, device=DEVICE,
                           requires_grad=True)
        lk2 = torch.tensor(np.log(k20), dtype=F64, device=DEVICE,
                           requires_grad=True)
        rule = RuleNet(c0=c0)
        params = [lam, lk1, lk2] + list(rule.parameters())
        opt = torch.optim.Adam(params, lr=lr, foreach=False)
        sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=steps)
        chs = CHANNELS[mode]
        run_best = None
        for step in range(steps):
            z, hold = fwd.z_all_l4(lam, lk2, lk1, rule, SIG_SYS)
            tot = 0.0
            for ch in chs:
                tot = tot + (z[ch] if ch in z else hold) ** 2
            wall = l4_walls(lam, lk1, lk2, rule)
            (tot + wall).backward()
            opt.step(); sched.step(); opt.zero_grad()
            lv = float(tot)
            if run_best is None or lv < run_best["loss"]:
                run_best = dict(step=step, loss=lv,
                                lam=float(lam), k1_pm=float(torch.exp(lk1)),
                                k2_pm=float(torch.exp(lk2)),
                                c_eq=float(torch.exp(
                                    rule.log_ceq(lk2).detach())),
                                c_anchor=float(torch.exp(rule.log_c0)),
                                z={k: float(v) for k, v in z.items()},
                                holdout_c6f6_z=float(hold))
        print(f"start {s:3d}: loss {run_best['loss']:12.4f} lam "
              f"{run_best['lam']:6.3f} k1 {run_best['k1_pm']:9.4f} k2 "
              f"{run_best['k2_pm']:9.4f} c_eq {run_best['c_eq']:5.3f} "
              f"c0 {run_best['c_anchor']:5.3f}", flush=True)
        if best is None or run_best["loss"] < best["loss"]:
            best = run_best
            best["rule_state"] = {k: v.cpu().tolist() for k, v in
                                  rule.state_dict().items()}
            best["init"] = [float(v) for v in (lam0, k10, k20, c0)]
    best.update(mode=mode, starts=starts, steps=steps, seed=seed,
                elapsed_s=time.time() - started)
    grid = np.linspace(np.log(0.3), np.log(190.0), 24)
    best["rule_curve"] = dict(
        k2_pm=[float(np.exp(x)) for x in grid],
        c_eq=[float(np.exp(RuleNet_state_to_curve(best['rule_state'], x)))
              for x in grid])
    out = ML_OUT / f"functional_l4_fast_{mode}_{seed}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(best, indent=1))
    print(json.dumps(best, indent=1))
    print("wrote", out)


def RuleNet_state_to_curve(state, log_k2):
    """c_eq(state, log k2) helper: rebuild a RuleNet on CPU at its state."""
    net = RuleNet()
    net.load_state_dict({k: torch.tensor(v, dtype=F64, device=DEVICE)
                         for k, v in state.items()})
    with torch.no_grad():
        return net.log_ceq(torch.tensor(log_k2, dtype=F64, device=DEVICE)).cpu().item()


# ------------------------------------------------------------------ level 5
def stage_exact_l5(mode, starts, steps, lr, seed):
    """Level-5 campaign stage: exact-forward multistart, KernelNet + RuleNet.

    There is no table forward for an MLP-deformed b(s), so what was the
    'fast' dispatcher entry is an exact-GPU multistart here (level-2
    KernelNet cadence: ~2.5 s/step on an idle V100, 2000 steps ~ 85 min).
    """
    started = time.time()
    rng = np.random.default_rng(seed)
    chs = CHANNELS[mode]
    anchor_inits = []
    if mode == "joint":
        anchor_inits = [(0.36, 46.72, 3.32),    # level-3b basin B kernel
                        (4.0, 1.722, 6.593),    # level-3 floor kernel
                        (2.5, 35.3, 31.5)]      # level-2a molecular kernel
    elif mode == "molecular":
        anchor_inits = [(2.041, 47.371, 26.578)]  # level-4 molecular corner
    elif mode == "macro":
        anchor_inits = [(0.459, 2.025, 2.634)]    # level-4 macro corner
    best = None
    for s in range(starts):
        torch.manual_seed(seed * 100000 + s)
        if s < len(anchor_inits):
            lam0, k10, k20 = anchor_inits[s]
            c0 = 3.0
        else:
            lam0 = rng.uniform(0.05, 3.95)
            k10 = float(np.exp(rng.uniform(np.log(0.4), np.log(300))))
            k20 = float(np.exp(rng.uniform(np.log(0.4), np.log(150))))
            c0 = float(np.exp(rng.uniform(np.log(2.0), np.log(6.0))))
        fwd = FunctionalForwardL5(anchor=(np.log(k10), np.log(k20), lam0),
                                  c0_rule=c0)
        params = fwd.trainable_params()
        opt = torch.optim.Adam(params, lr=lr, foreach=False)
        sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=steps)
        run_best = None
        for step in range(steps):
            for q in params:
                q.grad = None
            tot, z, hold, aux = fwd.loss_terms(chs, SIG_SYS)
            k = fwd.kernel
            wall = l4_walls(k.lam, k.log_k1, k.log_k2, fwd.rule)
            (tot + wall).backward()
            fwd.accumulate_nmr_grads(aux)
            opt.step(); sched.step()
            lv = float(tot)
            if run_best is None or lv < run_best["loss"]:
                run_best = dict(step=step, loss=lv,
                                lam=float(k.lam),
                                k1_pm=float(torch.exp(k.log_k1)),
                                k2_pm=float(torch.exp(k.log_k2)),
                                c_eq=float(torch.exp(fwd._log_ceq())),
                                c_anchor=float(torch.exp(fwd.rule.log_c0)),
                                z={ch: float(z[ch]) for ch in z},
                                holdout_c6f6_z=float(hold))
            if step % max(1, steps // 25) == 0:
                print(f"  start {s} step {step:5d} loss {run_best['loss']:13.4f}"
                      f" lam {run_best['lam']:.3f} k1 {run_best['k1_pm']:.4f}"
                      f" k2 {run_best['k2_pm']:.4f} c_eq "
                      f"{run_best['c_eq']:.3f}", flush=True)
        print(f"start {s:3d}: loss {run_best['loss']:12.4f} lam "
              f"{run_best['lam']:6.3f} k1 {run_best['k1_pm']:9.4f} k2 "
              f"{run_best['k2_pm']:9.4f} c_eq {run_best['c_eq']:5.3f} "
              f"c0 {run_best['c_anchor']:5.3f}", flush=True)
        if best is None or run_best["loss"] < best["loss"]:
            best = run_best
            best["rule_state"] = {k_: v.cpu().tolist() for k_, v in
                                  fwd.rule.state_dict().items()}
            best["kernel_state"] = {k_: v.cpu().tolist() for k_, v in
                                    fwd.kernel.state_dict().items()}
            best["init"] = [float(v) for v in (lam0, k10, k20, c0)]
    best.update(mode=mode, starts=starts, steps=steps, seed=seed,
                elapsed_s=time.time() - started)
    best["eta_k1_pm"] = 1.0 * best["k1_pm"]
    # diagnostics: kernel multiplier range over the bump support, rule curve
    sgrid = torch.logspace(np.log10(1e-12), np.log10(5e-9), 200,
                           dtype=F64, device=DEVICE)
    kn = fwd.kernel.__class__(anchor=(1.0, 1.0, 1.0))
    kn.load_state_dict({k: torch.tensor(v, dtype=F64, device=DEVICE)
                        for k, v in best["kernel_state"].items()})
    with torch.no_grad():
        m = kn.multiplier(sgrid)
        best["kernel_multiplier"] = dict(min=float(m.min()),
                                         max=float(m.max()),
                                         argmin_pm=float(sgrid[m.argmin()]
                                                         * 1e12),
                                         argmax_pm=float(sgrid[m.argmax()]
                                                         * 1e12))
    grid = np.linspace(np.log(0.3), np.log(190.0), 24)
    best["rule_curve"] = dict(
        k2_pm=[float(np.exp(x)) for x in grid],
        c_eq=[float(np.exp(RuleNet_state_to_curve(best['rule_state'], x)))
              for x in grid])
    out = ML_OUT / f"functional_l5_exact_{mode}_{seed}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(best, indent=1))
    print(json.dumps(best, indent=1))
    print("wrote", out)


# ------------------------------------------------------------------- exact
def _load_point(path):
    p = json.loads(Path(path).read_text())
    return p


def _build_at(point):
    if _LEVEL5:
        fwd = FunctionalForwardL5(anchor=(np.log(point["k1_pm"]),
                                          np.log(point["k2_pm"]),
                                          point["lam"]),
                                  c0_rule=point.get("c_rule0",
                                                    point.get("c_anchor", 3.0)))
        if "rule_state" in point:
            fwd.rule.load_state_dict(
                {k: torch.tensor(v, dtype=F64, device=DEVICE)
                 for k, v in point["rule_state"].items()})
        if "kernel_state" in point:
            fwd.kernel.load_state_dict(
                {k: torch.tensor(v, dtype=F64, device=DEVICE)
                 for k, v in point["kernel_state"].items()})
        return fwd
    if _LEVEL4:
        fwd = FunctionalForwardL4(
            FunctionalKernel(anchor=(np.log(point["k1_pm"]),
                                     np.log(point["k2_pm"]), point["lam"])),
            c0_rule=point.get("c_rule0", 3.0))
        if "rule_state" in point:
            fwd.rule.load_state_dict(
                {k: torch.tensor(v, dtype=F64, device=DEVICE)
                 for k, v in point["rule_state"].items()})
        return fwd
    fwd = FunctionalForward(
        FunctionalKernel(anchor=(np.log(point["k1_pm"]),
                                 np.log(point["k2_pm"]), point["lam"])),
        c0=point["c"], eta0=point["eta"],
        p0=point.get("p_rule", 1.0))
    return fwd


def stage_exact_eval(point_path, out_path):
    p = _load_point(point_path)
    fwd = _build_at(p)
    tot, z, hold, _ = fwd.loss_terms(CHANNELS["joint"], SIG_SYS)
    dH, dC = fwd.nmr_shifts()
    res = dict(point=p, loss=float(tot), exact_d1H=float(dH),
               exact_d13C=float(dC),
               z={k: float(v) for k, v in z.items()},
               holdout_c6f6_z=float(hold),
               eta_k1_pm=(1.0 if (_LEVEL4 or _LEVEL5) else p["eta"])
               * p["k1_pm"])
    out = Path(out_path) if out_path else (ML_OUT / "functional_exact_eval.json")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))
    print("wrote", out)


def stage_exact_refine(point_path, steps, lr, out_path):
    started = time.time()
    p = _load_point(point_path)
    fwd = _build_at(p)
    params = fwd.trainable_params()
    opt = torch.optim.Adam(params, lr=lr, foreach=False)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=steps)
    k = fwd.kernel
    hist = []
    best = None
    initial = None
    for step in range(steps):
        for q in params:
            q.grad = None
        tot, z, hold, aux = fwd.loss_terms(CHANNELS["joint"], SIG_SYS)
        if initial is None:
            initial = dict(loss=float(tot),
                           z={kk: float(v) for kk, v in z.items()},
                           holdout=float(hold))
        wall = (l4_walls(k.lam, k.log_k1, k.log_k2, fwd.rule)
                if (_LEVEL4 or _LEVEL5)
                else functional_walls(k.lam, k.log_k1, k.log_k2, fwd.log_c,
                                      fwd.log_eta, fwd.p_raw))
        (tot + wall).backward()
        fwd.accumulate_nmr_grads(aux)
        opt.step(); sched.step()
        lv = float(tot)
        if best is None or lv < best["loss"]:
            best = dict(step=step, loss=lv,
                        lam=float(k.lam), k1_pm=float(torch.exp(k.log_k1)),
                        k2_pm=float(torch.exp(k.log_k2)),
                        c_eq=float(torch.exp(fwd._log_ceq().detach())),
                        z={kk: float(v) for kk, v in z.items()},
                        holdout_c6f6_z=float(hold))
            if not (_LEVEL4 or _LEVEL5):
                best.update(
                    c=float(torch.exp(fwd.log_c)),
                    eta=float(torch.exp(fwd.log_eta)),
                    p_rule=float(fwd.p_raw))
            else:
                best["rule_state"] = {
                    kk: v.cpu().tolist() for kk, v in
                    fwd.rule.state_dict().items()}
                if _LEVEL5:
                    best["kernel_state"] = {
                        kk: v.cpu().tolist() for kk, v in
                        fwd.kernel.state_dict().items()}
        if step % max(1, steps // 20) == 0 or step == steps - 1:
            dH, dC = fwd.nmr_shifts()
            hist.append(dict(step=step, loss=lv))
            ceq_pr = float(torch.exp(fwd._log_ceq().detach()))
            print(f"step {step:5d} loss {lv:12.4f} lam {float(k.lam):6.3f}"
                  f" k1 {float(torch.exp(k.log_k1)):9.4f} k2 "
                  f"{float(torch.exp(k.log_k2)):9.4f} c_eq {ceq_pr:5.3f}"
                  f" d1H {float(dH):6.3f} d13C {float(dC):7.2f}", flush=True)
    result = dict(point0=p, steps=steps, lr=lr, initial=initial, best=best,
                  history=hist, elapsed_s=time.time() - started,
                  eta_k1_pm=(1.0 if (_LEVEL4 or _LEVEL5) else best["eta"])
                  * best["k1_pm"])
    out = out_path or (ML_OUT / "functional_exact_refine.json")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=1))
    print(json.dumps({k: v for k, v in result.items() if k != "history"},
                     indent=1))
    print("wrote", out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", required=True,
                    choices=("validate", "fast", "exact-eval", "exact-refine"))
    ap.add_argument("--mode", choices=list(CHANNELS), default="joint")
    ap.add_argument("--starts", type=int, default=40)
    ap.add_argument("--steps", type=int, default=3000)
    ap.add_argument("--lr", type=float, default=3e-2)
    ap.add_argument("--seed", type=int, default=3)
    ap.add_argument("--point", type=str, default=None,
                    help="JSON point for exact stages")
    ap.add_argument("--out", type=str, default=None)
    ap.add_argument("--loose-walls", action="store_true",
                    help="relax eta/k1 artificial walls (WALLS_LOOSE)")
    ap.add_argument("--level4", action="store_true",
                    help="level-4: eta fixed = 1, k-rule by RuleNet")
    ap.add_argument("--level5", action="store_true",
                    help="level-5: eta fixed = 1, b(s) by KernelNet AND "
                         "k-rule by RuleNet; exact-forward training only")
    args = ap.parse_args()
    if args.loose_walls:
        global _CURRENT_WALLS
        _CURRENT_WALLS = WALLS_LOOSE
    if args.level4:
        global _LEVEL4
        _LEVEL4 = True
    if args.level5:
        global _LEVEL5
        _LEVEL5 = True
    if args.stage == "validate":
        stage_validate()
    elif args.stage == "fast":
        if _LEVEL5:
            stage_exact_l5(args.mode, args.starts, args.steps, args.lr,
                           args.seed)
        elif _LEVEL4:
            stage_fast_l4(args.mode, args.starts, args.steps, args.lr,
                          args.seed)
        else:
            stage_fast(args.mode, args.starts, args.steps, args.lr,
                       args.seed)
    elif args.stage == "exact-eval":
        stage_exact_eval(args.point, args.out)
    elif args.stage == "exact-refine":
        out = Path(args.out) if args.out else None
        stage_exact_refine(args.point, args.steps, args.lr, out)


if __name__ == "__main__":
    main()
