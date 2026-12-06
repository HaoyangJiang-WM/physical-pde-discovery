"""Does the variation of the residual covariance S over the range predict our gain over space filling?

On a rich library a D-optimal design spreads over the range much as space filling does; what our score adds
is the weighting by S(x).  Prediction: the gain over space filling grows with how much S varies over the
candidates.  For each configuration, with the true coefficients and 2000 states drawn like the candidates (seed 0):

    het   = sd over candidates of log tr S(x)                     (how much the noise level varies)
    shape = sd over candidates of log(lambda_min / lambda_max) of S (how much its orientation/shape varies)

against ours minus space filling (joint model, 128 seeds, exact recovery after 11 experiments).

    python src/s_variation.py      ->  results/s_variation.json
"""
import json

import numpy as np
from scipy.stats import spearmanr

import exact_noise as xn
import experiments as ex
import kdd_table as kt
import small_budget as sb


def variation(p, s, nz):
    prob = ex.PROTOCOLS[p](np.random.default_rng([0, 0]), s, nz)
    box = (getattr(prob, "wlo", prob.lo), getattr(prob, "whi", prob.hi))
    prob.X = prob._states(2000)                                   # dense sample of the candidate distribution
    _, cov = xn.moments(prob.lib, prob.X, prob.sigma, box)
    S = np.einsum("pc,npq,qk->nck", prob.C, cov, prob.C)
    ev = np.linalg.eigvalsh(S)
    tr = np.clip(ev.sum(-1), 1e-300, None)
    ratio = np.clip(ev[:, 0], 1e-12 * tr, None) / tr
    return float(np.std(np.log(tr))), float(np.std(np.log(ratio)))


if __name__ == "__main__":
    runs = {}
    for f in ["joint", "joint_b", "joint_c", "joint_wide"]:
        runs.update(kt.load(f))
    cfg = kt.by_config(runs)
    out = []
    for c, R in sorted(cfg.items()):
        seeds = sorted(set(R["qr"]) & set(R["maxmin"]))
        gap = 100 * np.mean([R["qr"][k][-1] - R["maxmin"][k][-1] for k in seeds])
        het, shape = variation(*c)
        out.append(dict(protocol=c[0], system=c[1], noise=c[2], gap=gap, het=het, shape=shape,
                        ours=100 * np.mean([R["qr"][k][-1] for k in seeds])))
        print(c, f"gap {gap:+.1f}  het {het:.2f}  shape {shape:.2f}", flush=True)
    json.dump(out, open("results/s_variation.json", "w"), indent=1)
    for key in ["het", "shape"]:
        for name, sel in [("all", out), ("small", [o for o in out if o["protocol"] == "small"]),
                          ("smallwide", [o for o in out if o["protocol"] == "smallwide"])]:
            r = spearmanr([o[key] for o in sel], [o["gap"] for o in sel])
            print(f"{key:5s} {name:9s} n={len(sel)}  Spearman {r.statistic:+.2f}  p={r.pvalue:.3g}")
