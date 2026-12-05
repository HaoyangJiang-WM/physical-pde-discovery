"""Diagnostic: is the loss on Arrhenius / Michaelis-Menten / toggle at 5% noise caused by the plug-in noise model?

Three versions of the same identifier and rule:
  plug   s^2 = xi_hat^T C xi_hat with sigma^2 estimated (the method)
  sig    the true sigma^2, xi_hat still estimated  (identifier flag U)
  xi     the true xi and true sigma^2 inside the noise model, for identification and selection (oracle)
  xi1    as xi, and the identifier is one thresholded least-squares fit with the t-test instead of the E-SINDy
         bagging (does the loss come from bootstrap resampling of a few heavily weighted rows?)

    python src/oracle_noise.py [seeds]     ->  results/oracle_noise.json
"""
import json
import os
import sys
from multiprocessing import Pool

import numpy as np

import domains as dm
import exact_noise as xn
import noise_aware as na
import experiments as ex
import small_budget as sb

CFGS = [("arrhenius", 0.05), ("mm", 0.05), ("toggle", 0.05), ("brusselator", 0.05), ("lorenz", 0.05), ("hopf", 0.05)]
LAST = {}
_weights = xn._weights
_esindy = na.esindy


def single_fit(A, b, rng, lam, test, **kw):
    xi = na.stlsq(A, b, lam, test)
    S = np.nonzero(xi)[0]
    return S, xi[S], np.tile(xi, (2, 1))


def oracle_weights(cov, e):
    p = LAST["p"]
    xi = p.C[:, e["c"]]
    v = np.einsum("p,npq,q->n", xi, cov, xi)
    return 1.0 / np.sqrt(np.maximum(v, 1e-3 * np.mean(v)))


def protocol(env, s, nz):
    base = sb.small(dm.DomainPoints if s in dm.MODELS else ex.Points)
    class Rec(base):
        def measure(self, i):
            self.picked = getattr(self, "picked", []) + [self.X[i].tolist()]
            return super().measure(i)
    p = Rec(env, s, nz)
    LAST["p"] = p
    return p


ex.PROTOCOLS["oracle"] = protocol


def run(job):
    s, nz, version, rule, seed = job
    xn._weights = oracle_weights if version in ("xi", "xi1") else _weights
    na.esindy = single_fit if version == "xi1" else _esindy
    ident = "esindy_wtu" if version == "plug" else "esindy_wtU"
    r = ex.safe_trial(("oracle", s, nz, f"{ident}+{rule}", seed))
    if "error" in r:
        return dict(system=s, noise=nz, version=version, rule=rule, seed=seed, error=r["error"])
    l = r["log"][-1]
    return dict(system=s, noise=nz, version=version, rule=rule, seed=seed, exact=l["exact"], extra=l["extra"], missing=l["missing"],
                picked=getattr(LAST["p"], "picked", []))


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 32
    versions = sys.argv[2].split(",") if len(sys.argv) > 2 else ["plug", "sig", "xi"]
    out = sys.argv[3] if len(sys.argv) > 3 else "results/oracle_noise.json"
    jobs = [(s, nz, v, r, sd) for s, nz in CFGS for v in versions for r in ("qr", "maxmin") for sd in range(n)]
    with Pool(int(os.environ.get("NPROC", "0")) or None) as pool:
        R = pool.map(run, jobs, chunksize=1)
    json.dump(R, open(out, "w"))
    import collections
    g = collections.defaultdict(list)
    for t in R:
        if "error" not in t:
            g[(t["system"], t["rule"], t["version"])].append([t["exact"], t["extra"], t["missing"]])
    print(f"{sum('error' in t for t in R)} errors\nsystem rule version | exact extra missing")
    for k, v in sorted(g.items()):
        print(k, np.round(np.mean(v, 0), 3))
