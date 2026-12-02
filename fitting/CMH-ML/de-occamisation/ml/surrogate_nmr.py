"""Differentiable NN surrogate for the benzene/TMS NMR channel.

Emulates (lam, k2, k1) -> (log d1H, log d13C) from the saved p1_l3_s0k38
slice families (13 lambda slices). Physics-informed use: the surrogate is
the differentiable forward inside CMH-ML gradient training; it is only ever
evaluated INSIDE the training-support box (lam in [0,4], k2 in [0.2,200] pm,
k1 in [0.2,400] pm).

Train:  python3 surrogate_nmr.py --train
Query:  python3 surrogate_nmr.py --eval 1.81 23.2 45.8
"""
import argparse
import json
from pathlib import Path

import numpy as np
import torch
import torch.nn as nn

HOME = Path(__file__).resolve().parents[1]
GIMIC = Path(__file__).resolve().parents[2] / "cmh2_v1_divergence-free" / "gimic_kappa"
NMR = GIMIC / "results" / "nmr_reference_v1"
ML_OUT = HOME / "results" / "cmh_ml_v1" / "ml"
DEVICE = "cuda" if torch.cuda.is_available() else "cpu"


def assemble():
    """Return X [N,3] = (lam, log k2_pm, log k1_pm), Y [N,2] = (log dH, log dC)."""
    xs, ys = [], []
    d = json.loads((NMR / "k1k2_shape_scan_p1_l3_s0k38.json").read_text())
    k2s = np.array(d["k2_grid_pm"]); k1s = np.array(d["k1_grid_pm"])

    def add(lam, per):
        dH = np.array([r["delta_ppm"] for r in per["1H"]])
        dC = np.array([r["delta_ppm"] for r in per["13C"]])
        kk2 = np.array(d["k2_grid_pm"], dtype=float)
        kk1 = np.array(d["k1_grid_pm"], dtype=float)
        if dH.shape != (len(kk2), len(kk1)):
            kk2 = k2s; kk1 = k1s
        for i, k2v in enumerate(kk2):
            for j, k1v in enumerate(kk1):
                xs.append((lam, np.log(k2v), np.log(k1v)))
                ys.append((np.log(max(dH[i, j], 1e-30)),
                           np.log(max(dC[i, j], 1e-30))))

    for lam_s, per in d["grids"].items():
        add(float(lam_s), per)
    extras = ["k1k2_lam0_fast_p1_l3_s0k38.json"] + [
        f"k1k2_lam{l}_fast_p1_l3_s0k38.json"
        for l in ("1.7", "1.8", "1.9", "2.1", "2.25", "2.5")]
    for name in extras:
        p = NMR / name
        if not p.exists():
            continue
        dd = json.loads(p.read_text())
        kk2 = np.array(dd["k2_grid_pm"]); kk1 = np.array(dd["k1_grid_pm"])
        for lam_s, per in dd["grids"].items():
            lam = float(lam_s)
            dH = np.array([r["delta_ppm"] for r in per["1H"]])
            dC = np.array([r["delta_ppm"] for r in per["13C"]])
            for i, k2v in enumerate(kk2):
                for j, k1v in enumerate(kk1):
                    xs.append((lam, np.log(k2v), np.log(k1v)))
                    ys.append((np.log(max(dH[i, j], 1e-30)),
                               np.log(max(dC[i, j], 1e-30))))
    return np.array(xs), np.array(ys)


class Surrogate(nn.Module):
    def __init__(self, width=256, depth=3):
        super().__init__()
        layers = [nn.Linear(3, width), nn.SiLU()]
        for _ in range(depth - 1):
            layers += [nn.Linear(width, width), nn.SiLU()]
        layers += [nn.Linear(width, 2)]
        self.net = nn.Sequential(*layers)

    def forward(self, x):
        return self.net(x)


class SurrogateModel:
    """Normalising wrapper; predict returns (dH_ppm, dC_ppm) tensors."""

    def __init__(self, path=None):
        self.model = Surrogate().to(DEVICE)
        if path is None:
            path = ML_OUT / "surrogate_nmr.pt"
        blob = torch.load(path, map_location=DEVICE)
        self.model.load_state_dict(blob["state_dict"])
        self.xm = torch.tensor(blob["xm"], device=DEVICE)
        self.xs = torch.tensor(blob["xs"], device=DEVICE)
        self.ym = torch.tensor(blob["ym"], device=DEVICE)
        self.ys = torch.tensor(blob["ys"], device=DEVICE)
        self.model.eval()

    def predict_log(self, lam, log_k2, log_k1):
        x = torch.stack([lam, log_k2, log_k1], dim=-1)
        z = (x - self.xm) / self.xs
        return self.model(z) * self.ys + self.ym

    def predict(self, lam, log_k2, log_k1):
        return torch.exp(self.predict_log(lam, log_k2, log_k1))


def train():
    ML_OUT.mkdir(parents=True, exist_ok=True)
    X, Y = assemble()
    print(f"dataset: {X.shape[0]} points from {len(set(X[:,0].tolist()))} lambda slices")
    xt = torch.tensor(X, dtype=torch.float32, device=DEVICE)
    yt = torch.tensor(Y, dtype=torch.float32, device=DEVICE)
    xm, xs = xt.mean(0), xt.std(0)
    ym, ys = yt.mean(0), yt.std(0)
    rng = np.random.default_rng(11)
    lams = np.array(sorted(set(X[:, 0].tolist())))
    metrics = {}
    # main model on all data + leave-one-lambda-out validation
    zx, zy = (xt - xm) / xs, (yt - ym) / ys
    model = Surrogate().to(DEVICE)
    opt = torch.optim.AdamW(model.parameters(), lr=3e-4, weight_decay=1e-5)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=4000)
    n = len(zx)
    for step in range(4000):
        idx = torch.randint(0, n, (16384,), device=DEVICE)
        loss = ((model(zx[idx]) - zy[idx]) ** 2).mean()
        opt.zero_grad(); loss.backward(); opt.step(); sched.step()
        if step % 800 == 799:
            with torch.no_grad():
                pred = model(zx) * ys + ym
                rel = (torch.exp(pred) - torch.exp(yt)).abs() / torch.exp(yt)
                print(f"step {step + 1}: mse {loss.item():.3e} "
                      f"rel err med {rel.median().item():.3e} "
                      f"max {rel.max().item():.3e}", flush=True)
    # leave-one-lambda-out generalisation (retrain-lite on 11 lams shortest)
    lolo = {}
    for hold in (1.9, 2.25):
        mask_tr = torch.tensor(X[:, 0] != hold, device=DEVICE)
        mask_te = ~mask_tr
        m2 = Surrogate().to(DEVICE)
        o2 = torch.optim.AdamW(m2.parameters(), lr=5e-4, weight_decay=1e-5)
        s2 = torch.optim.lr_scheduler.CosineAnnealingLR(o2, T_max=1500)
        zxs, zys = zx[mask_tr], zy[mask_tr]
        for step in range(1500):
            idx = torch.randint(0, len(zxs), (16384,), device=DEVICE)
            loss = ((m2(zxs[idx]) - zys[idx]) ** 2).mean()
            o2.zero_grad(); loss.backward(); o2.step(); s2.step()
        with torch.no_grad():
            pred = m2(zx[mask_te]) * ys + ym
            rel = ((torch.exp(pred) - torch.exp(yt[mask_te])).abs()
                   / torch.exp(yt[mask_te]))
            lolo[hold] = dict(median=float(rel.median()), p99=float(
                torch.quantile(rel.float(), 0.99)))
        print(f"leave-lam-{hold}-out: rel err median {lolo[hold]['median']:.3e}"
              f" p99 {lolo[hold]['p99']:.3e}", flush=True)
        metrics[f"lolo_{hold}"] = lolo[hold]
    torch.save(dict(state_dict=model.state_dict(),
                    xm=xm.cpu().numpy().tolist(), xs=xs.cpu().numpy().tolist(),
                    ym=ym.cpu().numpy().tolist(), ys=ys.cpu().numpy().tolist(),
                    metrics=metrics),
               ML_OUT / "surrogate_nmr.pt")
    (ML_OUT / "surrogate_nmr_metrics.json").write_text(json.dumps(metrics, indent=1))
    print("wrote", ML_OUT / "surrogate_nmr.pt")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--train", action="store_true")
    ap.add_argument("--eval", nargs=3, type=float, metavar=("LAM", "K2", "K1"))
    args = ap.parse_args()
    if args.train:
        train()
    elif args.eval:
        lam, k2, k1 = args.eval
        sm = SurrogateModel()
        t = torch.tensor
        dH, dC = sm.predict(t([lam], device=DEVICE), t([np.log(k2)], device=DEVICE),
                            t([np.log(k1)], device=DEVICE))
        print(f"lam={lam} k2={k2} k1={k1}: dH={dH.item():.4f} ppm dC={dC.item():.4f} ppm")


if __name__ == "__main__":
    main()
