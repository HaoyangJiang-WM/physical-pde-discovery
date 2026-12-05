"""Why does our rule lose to space filling on Arrhenius, Michaelis-Menten, toggle switch and Brusselator at 5% noise?

For each run, records the chosen points and reports
  - the error type at the end (extra / missing terms),
  - the slope percentile of the chosen points: where the true |grad f| at the point ranks among uniform points
    of the box (0 = flattest, 1 = steepest),
  - the spread of all 21 points: mean distance to the nearest other point, relative to the box,
  - the smallest singular value of the true-support columns of the library at the 21 points, standardised
    (how well the data separate the true terms from each other).

    python src/saturation_diag.py [seeds]      ->  results/saturation_diag.json
"""
import json
import os
import sys
from multiprocessing import Pool

import numpy as np

import domains as dm
import experiments as ex
import small_budget as sb

CFGS = [("arrhenius", 0.05), ("mm", 0.05), ("toggle", 0.05), ("brusselator", 0.05), ("arrhenius", 0.1), ("mm", 0.1)]
RULES = ["qr", "maxmin", "variance", "random"]
LAST = {}


class Rec(sb.small(dm.DomainPoints)):
    def __init__(self, env, s, nz):
        super().__init__(env, s, nz)
        self.picked = []
        LAST["p"] = self

    def measure(self, i):
        self.picked.append(self.X[i].copy())
        return super().measure(i)


ex.PROTOCOLS["satdiag"] = Rec


def slope(p, X):
    return np.sqrt((np.einsum("npd,pc->ncd", p.lib.grad(X), p.C) ** 2).sum((1, 2)))


def run(job):
    s, nz, rule, seed = job
    r = ex.run_trial(("satdiag", s, nz, f"esindy_wtu+{rule}", seed))
    p = LAST["p"]
    P = np.array(p.picked)
    U = p.lo + (p.hi - p.lo) * np.random.default_rng(7).random((5000, p.lib.d))
    ref = np.sort(slope(p, U))
    pct = np.searchsorted(ref, slope(p, P)) / len(ref)
    X = np.concatenate([np.concatenate(p.Xn)[:p.n_init] * 0 + np.concatenate(p.Xn)[:p.n_init], P])   # measured initial + chosen true states
    D = np.sqrt((((X[:, None] - X[None]) / (p.hi - p.lo)) ** 2).sum(-1)); np.fill_diagonal(D, np.inf)
    A = p.lib(X)
    sv = []
    for c in range(p.C.shape[1]):
        S = np.flatnonzero(p.truth[:, c])
        if len(S) > 1:
            As = A[:, S] / np.linalg.norm(A[:, S], axis=0)
            sv.append(np.linalg.svd(As, compute_uv=False)[-1])
    l = r["log"][-1]
    return dict(system=s, noise=nz, rule=rule, seed=seed, exact=l["exact"], extra=l["extra"], missing=l["missing"],
                slope_pct=float(pct.mean()), spread=float(D.min(1).mean()), sv=float(min(sv)) if sv else None,
                picked=P.tolist())


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 32
    jobs = [(s, nz, r, sd) for s, nz in CFGS for r in RULES for sd in range(n)]
    with Pool(int(os.environ.get("NPROC", "0")) or None) as pool:
        R = pool.map(run, jobs, chunksize=1)
    json.dump(R, open("results/saturation_diag.json", "w"))
    import collections
    g = collections.defaultdict(list)
    for t in R:
        g[(t["system"], t["noise"], t["rule"])].append([t["exact"], t["extra"], t["missing"], t["slope_pct"], t["spread"], t["sv"] or np.nan])
    print("system noise rule | exact extra missing slope_pct spread sv_min")
    for k, v in sorted(g.items()):
        print(k, np.round(np.nanmean(np.array(v, float), 0), 3))
