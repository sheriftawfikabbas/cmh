"""Level-2 (KernelNet) results digest.

Reads results/cmh_ml_v1/ml/kernel_net_{joint,benzene}_{anchor}.json (+ .pt)
and produces:
  * the level-2 comparison table (loss and per-channel z vs the b-family
    references: joint 748.6 / molecular 5.23 / macro 0.064);
  * the multiplier profile m(s) over s in [0.5 pm, 10 nm] per run
    (saved as JSON curves) — where in s the learned deformation lives;
  * a compact summary JSON for the level-2 report.

Usage: python3 report_kernel_net.py
"""
import json
import sys
from pathlib import Path

import numpy as np
import torch

HOME = Path(__file__).resolve().parents[1]
ML_OUT = HOME / "results" / "cmh_ml_v1" / "ml"
sys.path.insert(0, str(Path(__file__).resolve().parent))
from kernel_net import KernelNet  # noqa: E402

FAMILY_REF = dict(joint=748.6, molecular=5.23, macro=0.064)
CH_ORDER = ("d1H", "d13C", "dChi_benzene", "wire")


def multiplier_curve(pt_path, anchor, n=400):
    kernel = KernelNet(anchor=anchor)
    kernel.load_state_dict(
        torch.load(pt_path, map_location="cpu", weights_only=True))
    kernel.eval()
    with torch.no_grad():
        s = torch.logspace(-13, -8, n, dtype=torch.float64)
        m = kernel.multiplier(s.cuda() if torch.cuda.is_available() else s)
        s_eval = s.cuda() if torch.cuda.is_available() else s
        b = kernel.b(s_eval)
        # anchor b0 for comparison
        b0 = kernel.b0(s_eval)
    return dict(s_m=s.tolist(),
                multiplier=[float(v) for v in m.cpu()],
                b_pm=[float(v) for v in (b * 1e12).cpu()],
                b0_pm=[float(v) for v in (b0 * 1e12).cpu()])


def main():
    anchors = {"joint": (np.log(3.351), np.log(3.322), 2.956),
               "benzene": (np.log(48.708), np.log(25.890), 1.996),
               "macro": (np.log(1.52), np.log(1.52), 2.956)}
    summary = {}
    curves = {}
    print(f"{'run':28s} {'loss_init':>10s} {'loss_final':>10s} "
          f"{'loss_best':>10s} {'best@':>6s} "
          + " ".join(f"{c:>13s}" for c in CH_ORDER) + "   mult_range")
    run_jsons = list(ML_OUT.glob("kernel_net_joint_*.json"))
    run_jsons += list(ML_OUT.glob("kernel_net_benzene_*.json"))
    for path in sorted(run_jsons):
        d = json.loads(path.read_text())
        if d.get("steps", 0) < 2000:
            print(f"skipping stale/partial run {path.name} (steps={d.get('steps')})")
            continue
        tag = path.stem
        best = d.get("best", {})
        bz = best.get("z") or d.get("z_final", {})
        row = [f"{d['final_loss']:10.3f}", f"{best.get('loss', float('nan')):10.3f}",
               f"{best.get('step', -1):6d}"]
        print(f"{tag:28s} {d['initial']['loss']:10.3f} " + " ".join(row)
              + " " + " ".join(f"{bz.get(c, float('nan')):+13.3f}" for c in CH_ORDER)
              + f"   [{d['mult_min']:.3f},{d['mult_max']:.3f}]")
        key = (d["mode"], d["anchor"])
        summary[tag] = dict(mode=d["mode"], anchor=d["anchor"],
                            loss_initial=d["initial"]["loss"],
                            z_initial=d["initial"]["z"],
                            holdout_initial=d["initial"]["holdout"],
                            loss_final=d["final_loss"],
                            z_final=d["z_final"],
                            holdout_final=d["holdout_c6f6_z"],
                            best=best, lam=d["lam"], k1_pm=d["k1_pm"],
                            k2_pm=d["k2_pm"],
                            mult_min=d["mult_min"], mult_max=d["mult_max"],
                            elapsed_s=d["elapsed_s"])
        pt = path.with_suffix(".pt")
        if pt.exists():
            anchor = anchors.get(d["anchor"])
            if anchor:
                curves[tag] = multiplier_curve(pt, anchor)
    out = ML_OUT / "kernel_net_v2_summary.json"
    out.write_text(json.dumps(dict(runs=summary, family_reference=FAMILY_REF,
                                   note="level-2 KernelNet runs; chi/wire "
                                   "are multiplier-immune by "
                                   "construction"), indent=1))
    print("wrote", out)
    if curves:
        cpath = ML_OUT / "kernel_net_multiplier_curves.json"
        cpath.write_text(json.dumps(curves))
        print("wrote", cpath)


if __name__ == "__main__":
    main()
