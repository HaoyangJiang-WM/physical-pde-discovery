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


# ---- part C: test of a hypothesis formed after parts A and B ---------------------------------------
# Hypothesis (from the six systems of part A): our points stay inside the box when the residual noise
# rises with the distance from the origin as the model variance does, so that dividing cancels the pull
# to the edge.  Predictor, fixed before running and computed from the true equations only:
#     c = corr( ||grad f(x)||, rho(x) )   over uniform points in the box.
# Predictions, on configurations not used to form the hypothesis (the 11 domain models, and the six
# polynomial systems with the box shrunk, enlarged or shifted):
#     C1  across configurations, larger c -> smaller mean rho of our chosen points (Spearman < 0);
#     C2  the same within each polynomial system across its box variants;
#     C3  ensemble variance stays near the edge (rho > 0.9) whatever c is.
import domains as dm

BOXES = {"orig": (1.0, 0.0), "small": (0.5, 0.0), "large": (1.5, 0.0), "shift": (1.0, 0.5)}    # (scale, shift in widths)


def make_box_system(name, noise, n_points, variant):
    terms, lo, hi, ref, dt, every = ex.SYSTEMS[name]
    k, sh = BOXES[variant]
    lo, hi = np.array(lo, float), np.array(hi, float)
    mid, half = (lo + hi) / 2 + sh * (hi - lo), k * (hi - lo) / 2
    lo2, hi2 = mid - half, mid + half
    p = make_system(name, noise, n_points, 3)
    p["lo"], p["hi"] = lo2, hi2
    return p


def slope_radius_corr(prob):
    X = prob.lo + (prob.hi - prob.lo) * np.random.default_rng(7).random((5000, prob.lib.d))
    S = np.sqrt((np.einsum("npd,pc->ncd", prob.lib.grad(X), prob.C) ** 2).sum((1, 2)))
    R = (np.abs(X) / np.maximum(np.abs(prob.lo), np.abs(prob.hi))).max(1)
    return float(np.corrcoef(S, R)[0, 1])


def recorder_of(base):
    class Rec(sb.small(base)):
        def __init__(self, env, s, nz):
            super().__init__(env, s, nz)
            self.picked = []
            LAST["p"] = self

        def measure(self, i):
            self.picked.append(self.X[i].copy())
            return super().measure(i)
    return Rec


def run_c(job):
    kind, system, variant, rule, seed = job
    if kind == "poly":
        ex.make_system = lambda name, nz, n_points=10: make_box_system(name, nz, n_points, variant)
        ex.PROTOCOLS["rec"] = recorder_of(ex.Points)
    else:
        ex.PROTOCOLS["rec"] = recorder_of(dm.DomainPoints)
    rec = dict(kind=kind, system=system, variant=variant, rule=rule, seed=seed)
    try:
        r = ex.run_trial(("rec", system, 0.1, rule, seed))
    except Exception as err:                                      # noqa: BLE001
        return {**rec, "error": repr(err)[:200]}
    p = LAST["p"]
    P = np.array(p.picked)
    rho = (np.abs(P) / np.maximum(np.abs(p.lo), np.abs(p.hi))).max(1)
    return {**rec, "c": slope_radius_corr(p), "rho": float(rho.mean()), "far": float((rho > 0.9).mean()),
            "exact": bool(r["log"][-1]["exact"])}


if __name__ == "__main__":
    part = sys.argv[1]
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 32
    if part == "C":
        jobs = ([("poly", s, v, r, sd) for s in DEG for v in BOXES for r in RULES[:2] for sd in range(n)] +
                [("domain", s, "orig", r, sd) for s in dm.MODELS for r in RULES[:2] for sd in range(n)])
        t0 = time.time()
        with Pool(int(os.environ.get("NPROC", "0")) or None) as pool:
            R = pool.map(run_c, jobs, chunksize=1)
        json.dump(R, open("results/scaling_C.json", "w"))
        print(f"{len(jobs)} trials, {sum('error' in r for r in R)} errors, {time.time() - t0:.0f}s")
        sys.exit()
    if part == "A":
        jobs = [(s, nz, 3, r, sd) for s in DEG for nz in (0.05, 0.1, 0.2) for r in RULES for sd in range(n)]
    else:
        jobs = [(s, 0.1, d, r, sd) for s in ("hopf", "duffing", "vanderpol") for d in (3, 4, 5) for r in RULES[:2] for sd in range(n)]
    t0 = time.time()
    with Pool(int(os.environ.get("NPROC", "0")) or None) as pool:
        R = pool.map(run, jobs, chunksize=1)
    json.dump(R, open(f"results/scaling_{part}.json", "w"))
    print(f"{len(jobs)} trials, {sum('error' in r for r in R)} errors, {time.time() - t0:.0f}s")
