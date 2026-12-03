"""Small-budget setting: every experiment is expensive.

The point protocols of experiments.py, domains.py and expand.py with half the initial data and
a budget of 11 chosen experiments: 10 random initial states, then 11 experiments (21 points in
all; the standard protocol has 20 + 80).  Everything else is unchanged: 200 fresh candidates
per step, the same libraries, noise and identifiers.  With 10 initial points several libraries
have more columns than data rows.  Recovery is recorded after every experiment and reported
after 3, 7 and 11.

    python src/small_budget.py small|smallwide|smallgraph|smallpde [n_seeds] [systems] [noise levels] [arms] [out.json]
    python src/small_budget.py show            # tables from results/small*.json
"""
import glob
import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

import domains as dm
import expand as xp
import experiments as ex
import graphs as gr

N_INIT, N_STEPS = 10, 11
BUDGETS = [3, 7, 11]
POLY = ["lorenz", "vanderpol", "hopf", "lotka", "chen", "duffing"]
IDENT = ["esindy", "esindy_wt"]
ACQ = ["random", "variance", "dopt", "iopt", "qr"]
OURS = "qr"
ARMS = [f"{i}+{a}" for i in IDENT for a in ACQ]
NAME = dict(random="Random", variance="Ensemble variance", dopt="D-optimal", iopt="I-optimal variant, whitened", qr="**Ours: pivoted QR, whitened**")


def small(cls):
    return type("Small" + cls.__name__, (cls,), dict(n_init=N_INIT, n_steps=N_STEPS, check_all=True))


ex.PROTOCOLS["small"] = lambda env, s, nz: small(dm.DomainPoints if s in dm.MODELS else ex.Points)(env, s, nz)


class SmallPDE(ex.PDEPoints):
    check_all = True

    def __init__(self, env, kind, noise):
        super().__init__(env, kind, noise)
        self.n_init, self.n_steps = 8, N_STEPS            # 14 library terms


ex.PROTOCOLS["smallgraph"] = type("SmallGraph", (gr.GraphSnapshots,), dict(n_init=1, n_steps=6, check_all=True))
ex.PROTOCOLS["smallpde"] = SmallPDE
ex.PROTOCOLS["smallwide"] = lambda env, s, nz: small(xp.WideDomain if s in dm.MODELS else xp.WideODE)(env, s, nz)


def configs(protocol):
    """The configurations of the standard runs: points + domain models, or the widened range."""
    if protocol == "smallgraph":
        return [(s, nz) for s in gr.SYSTEMS for nz in (0.05, 0.1, 0.2)]
    if protocol == "smallpde":
        return [(s, nz) for s in ("burgers", "ks") for nz in (0.5, 1.0)]
    if protocol == "small":
        return [(s, nz) for s in POLY for nz in (0.05, 0.1, 0.2)] + [(s, nz) for s in dm.MODELS for nz in (0.05, 0.1)]
    return [(s, nz) for s in dm.MODELS for nz in (0.05, 0.1)] + [(s, nz) for s in POLY for nz in (0.1, 0.2)]


def tally(o, b):
    d = np.array([o[k] - b[k] for k in sorted(set(o) & set(b))])
    se = d.std() / np.sqrt(len(d))
    return 0 if d.mean() > 2 * se and d.mean() > 0 else 2 if d.mean() < -2 * se and d.mean() < 0 else 1


def show():
    R_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
    R = [t for f in sorted(glob.glob(os.path.join(R_DIR, "small*.json"))) for t in json.load(open(f))
         if t["arm"].split("+")[0] in ("esindy", "esindy_wt", "esindy_t")]          # literature identifiers are reported separately
    groups = {"points, polynomial systems": lambda t: t["protocol"] == "small" and t["system"] in POLY,
              "points, domain models": lambda t: t["protocol"] == "small" and t["system"] in dm.MODELS,
              "experiments may leave the range": lambda t: t["protocol"] == "smallwide",
              "all point-type settings": lambda t: t["protocol"] in ("small", "smallwide"),
              "network dynamics (1 initial snapshot)": lambda t: t["protocol"] == "smallgraph",
              "PDE (8 initial points)": lambda t: t["protocol"] == "smallpde"}
    own = lambda t: t["arm"].split("+")[0] in ("esindy_wt", "esindy_t")
    for ident in IDENT[::-1]:
        print(f"\n### {'Our identifier' if ident == 'esindy_wt' else 'Original E-SINDy identifier'}: "
              "recovery (%) after k chosen experiments, and ours better / tie / worse against each\n")
        print("| setting | configs | k | " + " | ".join(NAME[a] for a in ACQ) + " |")
        print("|---|---|---|" + "---|" * len(ACQ))
        for g, keep in groups.items():
            T = [dict(t, arm=ident + "+" + t["arm"].split("+")[1]) for t in R if keep(t) and own(t) == (ident == "esindy_wt")]
            if not T:
                continue
            cfgs = sorted({(t["protocol"], t["system"], t["noise"]) for t in T})
            for k in ([2, 4, 6] if "network" in g else BUDGETS):
                score = {}
                for t in T:
                    score.setdefault((t["protocol"], t["system"], t["noise"], t["arm"]), {})[t["seed"]] = float(t["log"][k]["exact"])
                cells = []
                for a in ACQ:
                    m = np.mean([100 * np.mean(list(score[c + (f"{ident}+{a}",)].values())) for c in cfgs])
                    if a == OURS:
                        cells.append(f"{m:.1f}"); continue
                    n = [0, 0, 0]
                    for c in cfgs:
                        n[tally(score[c + (f"{ident}+{OURS}",)], score[c + (f"{ident}+{a}",)])] += 1
                    cells.append(f"{m:.1f} ({'/'.join(map(str, n))})")
                print(f"| {g} | {len(cfgs)} | {k} | " + " | ".join(cells) + " |")
        print(f"\nRecovery (%) after each experiment, {'our' if ident == 'esindy_wt' else 'E-SINDy'} identifier, mean over the 74 point-type configurations\n")
        T0 = [t for t in R if t["arm"].startswith(ident + "+") and t["protocol"] in ("small", "smallwide")]
        print("| acquisition | " + " | ".join(str(k) for k in range(N_STEPS + 1)) + " |")
        print("|---|" + "---|" * (N_STEPS + 1))
        for a in ACQ:
            curve = np.mean([[r["exact"] for r in t["log"]] for t in T0 if t["arm"] == f"{ident}+{a}"], 0)
            print(f"| {NAME[a]} | " + " | ".join(f"{100 * v:.1f}" for v in curve) + " |")


if __name__ == "__main__":
    if sys.argv[1] == "show":
        show()
        sys.exit()
    protocol = sys.argv[1]
    arg = lambda i: sys.argv[i] if len(sys.argv) > i and sys.argv[i] != "-" else None
    seed_arg = arg(2) or "32"                                      # "32" or a range "32:64"
    seeds = range(*map(int, seed_arg.split(":"))) if ":" in seed_arg else range(int(seed_arg))
    cfgs = configs(protocol)
    if arg(3):
        cfgs = [c for c in cfgs if c[0] in arg(3).split(",")]
    if arg(4):
        cfgs = [c for c in cfgs if c[1] in [float(v) for v in arg(4).split(",")]]
    arms = arg(5).split(",") if arg(5) else [a.replace("esindy_wt", "esindy_t") for a in ARMS] if protocol == "smallpde" else ARMS
    out = arg(6) or f"results/{protocol}.json"
    jobs = [(protocol, s, nz, a, sd) for s, nz in cfgs for a in arms for sd in seeds]
    t0 = time.time()
    with Pool(int(os.environ.get("NPROC", "0")) or None) as pool:      # NPROC: cores granted to a cluster job
        R = ex.keep_ok(pool.map(ex.safe_trial, jobs, chunksize=1))
    json.dump(R, open(out, "w"))
    print(f"{len(jobs)} trials in {time.time() - t0:.0f}s")
