"""Point experiments on systems of dimension 4 to 6: does the gain over space filling grow with d?

With 21 points in a d-dimensional box, distance-based coverage loses its meaning as d grows (all
pairwise distances become alike), while the information about the coefficients does not depend on
the volume of the box.  And the d x d residual covariance S has more cross-equation structure.

Systems (same small-budget protocol as section 17: 10 random initial points, 11 chosen from 200):
    lorenz96_4, _5, _6   Lorenz-96 type, x_i' = (x_{i+1} - x_{i-2}) x_{i-1} - 1.5 x_i + 8 on [-2, 4]^d, monomials <= 2
                         (damping 1.5 and the box chosen so every normalised true coefficient is >= 0.3)
    seir                 SEIR epidemic (a conservation law: S has rank 3), monomials <= 2
    network              mass-action reaction network A + B -> C -> D -> A, inflow of B, monomials <= 2
    duffing2             two coupled Duffing oscillators, monomials <= 3

    python src/highdim.py check
    IDENT=esindy_wtuJ python src/highdim.py run [n_seeds] [first_seed]  ->  results/highdim_<first>.json
"""
import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

import domains as dm
import experiments as ex
import small_budget as sb


def _l96(d, F=8.0, a=1.5):
    n = [f"x{i + 1}" for i in range(d)]
    mono = lambda i, j: "*".join(n[k] for k in sorted((i % d, j % d)))
    terms = {}
    for i in range(d):
        for key, v in ((mono(i + 1, i - 1), 1.0), (mono(i - 2, i - 1), -1.0), (n[i], -a), ("1", F)):
            terms[(key, i)] = terms.get((key, i), 0.0) + v
    return ("physics", f"Lorenz-96 (d={d})", n, [-2.0] * d, [4.0] * d, lambda nm: dm.poly(nm, 2, True), terms)


HD = {
    "lorenz96_4": _l96(4),
    "lorenz96_5": _l96(5),
    "lorenz96_6": _l96(6),
    "seir": ("biology", "SEIR epidemic", ["S", "E", "I", "R"], [0, 0, 0, 0], [1, 1, 1, 1], lambda n: dm.poly(n, 2, True),
             {("S*I", 0): -1.0, ("S*I", 1): 1.0, ("E", 1): -0.5, ("E", 2): 0.5, ("I", 2): -0.4, ("I", 3): 0.4}),
    "network": ("chemistry", "reaction network A+B->C->D->A", ["A", "B", "C", "D"], [0, 0, 0, 0], [2, 2, 2, 2],
                lambda n: dm.poly(n, 2, True),
                {("A*B", 0): -1.0, ("D", 0): 0.6, ("A*B", 1): -1.0, ("1", 1): 1.0,
                 ("A*B", 2): 1.0, ("C", 2): -0.8, ("C", 3): 0.8, ("D", 3): -0.6}),
    "duffing2": ("physics", "two coupled Duffing oscillators", ["x", "y", "u", "v"], [-2, -2, -2, -2], [2, 2, 2, 2],
                 lambda n: dm.poly(n, 3, False),
                 {("y", 0): 1.0, ("x", 1): -1.5, ("x*x*x", 1): -1.0, ("y", 1): -1.5, ("u", 1): 1.5,
                  ("v", 2): 1.0, ("u", 3): -1.5, ("u*u*u", 3): -1.0, ("v", 3): -1.5, ("x", 3): 1.5}),
}
dm.MODELS.update(HD)
ex.PROTOCOLS["smallhd"] = lambda env, s, nz: sb.small(dm.DomainPoints)(env, s, nz)
RULES = ["random", "variance", "dopt", "maxmin", "qr"]
CONFIGS = [(s, nz) for s in HD for nz in (0.05, 0.1)]


def check():
    for key, m in HD.items():
        prob = dm.DomainPoints(np.random.default_rng(0), key, 0.0)
        small = np.abs(prob.C[prob.truth]).min()
        print(f"{key:12s} d={prob.lib.d} p={prob.lib.p:3d} true terms {int(prob.truth.sum()):3d}  "
              f"smallest |normalised true coef| {small:.3f}")


if __name__ == "__main__":
    if sys.argv[1] == "check":
        check()
        sys.exit()
    ident = os.environ.get("IDENT", "esindy_wtuJ")
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 64
    first = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    systems = sys.argv[4].split(",") if len(sys.argv) > 4 else list(HD)
    jobs = [("smallhd", s, nz, f"{ident}+{a}", sd) for s, nz in CONFIGS if s in systems
            for a in RULES for sd in range(first, first + n)]
    t0 = time.time()
    with Pool(int(os.environ.get("NPROC", "0")) or None) as pool:
        R = pool.map(ex.safe_trial, jobs, chunksize=1)
    json.dump(R, open(f"results/highdim_{first}.json", "w"))
    print(f"{len(jobs)} trials, {sum('error' in r for r in R)} errors, {time.time() - t0:.0f}s", flush=True)
