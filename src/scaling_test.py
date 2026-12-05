"""Test of the scaling argument for where each rule measures.

For a library of monomials up to degree d and true equations of degree d_f, far from the origin
    model variance  v(x)       ~ r^(2d)
    residual noise  s^2(x)     ~ r^(2(d_f - 1))
    our score       v / s^2    ~ r^(2(d - d_f + 1))
so the pull of the existing rules towards large |x| does not depend on the system, while ours is weaker
the closer d_f is to d.  Prediction: the chosen points of our rule lie closer to the origin
  A) for systems with d_f = 3 than for systems with d_f = 2 (library degree 3), and
  B) for the same system with a lower library degree d.
The existing rules should sit at large |x| throughout.

Measure: rho(x) = max_k |x_k| / max(|lo_k|, |hi_k|), the radius from the origin relative to the largest
in the box (1 = farthest point of the box), averaged over the 11 chosen experiments, and the share of
chosen points with rho > 0.9.  Same protocol as the final comparison: 10 random points, 11 chosen.

    python src/scaling_test.py A [seeds]      ->  results/scaling_A.json
    python src/scaling_test.py B [seeds]      ->  results/scaling_B.json
"""
import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

import experiments as ex
import noise_aware as na
import small_budget as sb

DEG = {"lorenz": 2, "chen": 2, "lotka": 2, "vanderpol": 3, "duffing": 3, "hopf": 3}     # degree of the true equations
RULES = ["esindy_wtu+qr", "esindy_wtu+variance", "esindy_wtu+dopt"]
LAST = {}


def make_system(name, noise, n_points=10, degree=3):
    """experiments.make_system with the library degree as a parameter."""
    terms, lo, hi, ref, dt, every = ex.SYSTEMS[name]
    lib = na.PolyLibrary(len(lo), degree, ["x", "y", "z"][: len(lo)])
    C = np.zeros((lib.p, lib.d))
    for (t, c), v in terms.items():
        C[lib.names.index(t), c] = v
    lo, hi = np.array(lo, float), np.array(hi, float)
    sim = dict(h=dt / every, n_steps=(n_points - 1) * every, every=every, lo=lo - 3 * (hi - lo), hi=hi + 3 * (hi - lo))
    refs = na.simulate(lib, C, np.array([ref], float), **{**sim, "n_steps": 2000 * every})
    return dict(lib=lib, C=C, lo=lo, hi=hi, dt=dt, sim=sim, sigma=noise * np.sqrt(np.mean(refs ** 2)))


def recorder():
    class Rec(sb.small(ex.Points)):
        def __init__(self, env, s, nz):
            super().__init__(env, s, nz)
            self.picked = []
            LAST["p"] = self

        def measure(self, i):
            self.picked.append(self.X[i].copy())
            return super().measure(i)
    return Rec


def run(job):
    system, noise, degree, rule, seed = job
    ex.make_system = lambda name, nz, n_points=10: make_system(name, nz, n_points, degree)
    ex.PROTOCOLS["rec"] = recorder()
    try:
        r = ex.run_trial(("rec", system, noise, rule, seed))
    except Exception as err:                                      # noqa: BLE001
        return dict(system=system, noise=noise, degree=degree, rule=rule, seed=seed, error=repr(err)[:200])
    p = LAST["p"]
    P = np.array(p.picked)
    rho = (np.abs(P) / np.maximum(np.abs(p.lo), np.abs(p.hi))).max(1)
    return dict(system=system, noise=noise, degree=degree, rule=rule, seed=seed,
                rho=float(rho.mean()), far=float((rho > 0.9).mean()), exact=bool(r["log"][-1]["exact"]))


if __name__ == "__main__":
    part = sys.argv[1]
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 32
    if part == "A":
        jobs = [(s, nz, 3, r, sd) for s in DEG for nz in (0.05, 0.1, 0.2) for r in RULES for sd in range(n)]
    else:
        jobs = [(s, 0.1, d, r, sd) for s in ("hopf", "duffing", "vanderpol") for d in (3, 4, 5) for r in RULES[:2] for sd in range(n)]
    t0 = time.time()
    with Pool(int(os.environ.get("NPROC", "0")) or None) as pool:
        R = pool.map(run, jobs, chunksize=1)
    json.dump(R, open(f"results/scaling_{part}.json", "w"))
    print(f"{len(jobs)} trials, {sum('error' in r for r in R)} errors, {time.time() - t0:.0f}s")
