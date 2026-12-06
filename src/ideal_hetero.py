"""Diagnostic: the selection rule in the model it was derived for.

The derivation of v/s^2 assumes a linear model with exact regressors and heteroscedastic Gaussian noise.
SINDy with a noisy state is an errors-in-variables model instead.  Here the library is evaluated at the
true state and the noise is put on the target with the variance the state noise would cause,
    b = Theta(x) xi + r,   r ~ N(0, sigma^2 |grad f(x)|^2),
so v/s^2 is exactly the information gain.  If our rule then beats space filling on the models where it
loses in the real protocol, the loss comes from the errors-in-variables part, not from the selection
principle.  Identifier: first-order whitening with the current estimate + t-test (esindy_wt), same for all rules.

    python src/ideal_hetero.py [seeds]      ->  results/ideal_hetero.json
"""
import json
import os
import sys
from multiprocessing import Pool

import numpy as np

import domains as dm
import experiments as ex
import small_budget as sb

CFGS = [("arrhenius", 0.05), ("mm", 0.05), ("toggle", 0.05), ("brusselator", 0.05), ("selkov", 0.05), ("lorenz", 0.05), ("hopf", 0.05)]
LAST = {}
RULES = ["qr", "maxmin", "variance", "random"]


def ideal(base):
    class Ideal(sb.small(base)):
        def measure(self, i):
            LAST["p"] = self
            self.picked = getattr(self, "picked", []) + [self.X[i].tolist()]
            return super().measure(i)

        def _measure(self, X):
            g = np.einsum("npd,pc->ncd", self.lib.grad(X), self.C)               # true slope, [n, c, d]
            sd = self.sigma * np.sqrt((g ** 2).sum(-1))                          # [n, c]
            self.Xn = getattr(self, "Xn", []) + [X]
            return self.lib(X), self.lib(X) @ self.C + sd * self.env.standard_normal(sd.shape), self.lib.grad(X), None
    return Ideal


ex.PROTOCOLS["ideal"] = lambda env, s, nz: ideal(dm.DomainPoints if s in dm.MODELS else ex.Points)(env, s, nz)


def run(job):
    s, nz, rule, seed = job
    r = ex.safe_trial(("ideal", s, nz, f"esindy_wt+{rule}", seed))
    if "error" in r:
        return dict(system=s, noise=nz, rule=rule, seed=seed, error=r["error"])
    return dict(system=s, noise=nz, rule=rule, seed=seed, log=r["log"], picked=getattr(LAST.get("p"), "picked", []))


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 64
    cfgs = [c for c in CFGS if c[0] in sys.argv[2].split(",")] if len(sys.argv) > 2 else CFGS
    cfgs = cfgs + [(c[0], 0.1) for c in cfgs] if len(sys.argv) > 3 else cfgs
    jobs = [(s, nz, r, sd) for s, nz in cfgs for r in RULES for sd in range(n)]
    with Pool(int(os.environ.get("NPROC", "0")) or None) as pool:
        R = pool.map(run, jobs, chunksize=1)
    json.dump(R, open(sys.argv[4] if len(sys.argv) > 4 else "results/ideal_hetero.json", "w"))
    import collections
    g = collections.defaultdict(list)
    for t in R:
        if "error" not in t:
            g[(t["system"], t["rule"])].append([t["log"][k]["exact"] for k in (3, 7, 11)] + [t["log"][-1]["extra"], t["log"][-1]["missing"]])
    print(f"{sum('error' in t for t in R)} errors\nsystem rule | exact after 3, 7, 11 | extra missing")
    for k, v in sorted(g.items()):
        print(k, np.round(np.mean(v, 0), 3))
