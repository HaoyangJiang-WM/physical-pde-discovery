"""Why does active selection lose to random sampling on some domain models?

Two diagnostics on the point protocol of domains.py, identifier fixed (ours):

  lin   the same experiment with noise that follows the first-order model exactly: features
        from the true state, target = f(x) + sigma * grad f(x) . e.  If active selection wins
        here and loses with real state noise, the loss comes from what the first-order model
        leaves out (second-order bias of noisy features), not from the selection geometry.
  where for the real protocol: the local noise |grad f| of the chosen points relative to the
        candidate pool, and how many distinct regions the choices cover.

    python src/selection_diagnosis.py [n_seeds] [out.json]
"""
import json
import sys
import time
from multiprocessing import Pool

import numpy as np

import domains as dm
import experiments as ex

CONFIGS = [("toggle", 0.05), ("toggle", 0.1), ("allencahn", 0.05), ("allencahn", 0.1), ("selkov", 0.1), ("mm", 0.1),
           ("selkov", 0.05), ("brusselator", 0.05)]
ARMS = ["esindy_wt+random", "esindy_wt+iopt"]
LAST = {}


class Linear(dm.DomainPoints):
    """State noise replaced by its first-order effect on the residual."""

    def _measure(self, X):
        e = self.sigma * self.env.standard_normal(X.shape)
        G = np.einsum("npk,pc->nck", self.lib.grad(X), self.C)             # d f_c / d x_k
        return self.lib(X), self.lib(X) @ self.C - np.einsum("nck,nk->nc", G, e), self.lib.grad(X), None


class Where(dm.DomainPoints):
    """Real protocol; records the true local noise of each chosen point and of its candidate pool."""

    def __init__(self, env, system, noise):
        super().__init__(env, system, noise)
        self.picked, self.pool, self.pos = [], [], []
        LAST["p"] = self

    def _noise(self, X):
        return np.sqrt((np.einsum("npk,pc->nck", self.lib.grad(X), self.C) ** 2).sum((1, 2)))

    def measure(self, i):
        self.picked.append(float(self._noise(self.X[i:i + 1])[0]))
        self.pool.append(float(np.mean(self._noise(self.X))))
        self.pos.append(((self.X[i] - self.lo) / (self.hi - self.lo)).tolist())
        return super().measure(i)


ex.PROTOCOLS["domain_lin"] = Linear
ex.PROTOCOLS["domain_where"] = Where


def run(job):
    r = ex.run_trial(job)
    if job[0] == "domain_where":
        p = LAST["p"]
        pos = np.array(p.pos)
        r["noise_ratio"] = float(np.mean(p.picked) / np.mean(p.pool))
        r["edge"] = float(np.mean((np.minimum(pos, 1 - pos) < 0.05).any(1)))
        r["cells"] = int(len({tuple(c) for c in np.floor(pos * 5).clip(0, 4).astype(int).tolist()}))   # of 5^d cells
    return r


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 32
    out = sys.argv[2] if len(sys.argv) > 2 else "results/selection_diagnosis.json"
    jobs = [(pr, s, nz, a, sd) for pr in ("domain_lin", "domain_where") for s, nz in CONFIGS for a in ARMS for sd in range(n)]
    t0 = time.time()
    with Pool() as pool:
        R = pool.map(run, jobs, chunksize=1)
    json.dump(R, open(out, "w"))
    print(f"{len(jobs)} trials in {time.time() - t0:.0f}s")
    print("\nmean recovery (%), random / ours;  real noise, then first-order noise;  ours: local noise of picks / pool, share at edge, cells visited (random)")
    for s, nz in CONFIGS:
        def m(pr, a, key=None):
            T = [t for t in R if (t["protocol"], t["system"], t["noise"], t["arm"]) == (pr, s, nz, a)]
            return np.mean([t[key] for t in T]) if key else 100 * np.mean([[r["exact"] for r in t["log"]] for t in T])
        print(f"{s:12s} {100 * nz:3.0f}%   real {m('domain_where', ARMS[0]):5.1f} / {m('domain_where', ARMS[1]):5.1f}"
              f"   first-order {m('domain_lin', ARMS[0]):5.1f} / {m('domain_lin', ARMS[1]):5.1f}"
              f"   noise {m('domain_where', ARMS[1], 'noise_ratio'):.2f}  edge {m('domain_where', ARMS[1], 'edge'):.2f} ({m('domain_where', ARMS[0], 'edge'):.2f})"
              f"  cells {m('domain_where', ARMS[1], 'cells'):.1f} ({m('domain_where', ARMS[0], 'cells'):.1f})")
