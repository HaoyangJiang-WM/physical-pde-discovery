"""Small-budget comparison of the selection rules with the quadrature-noise identifier (esindy_wtu).

Reads every result file of the small-budget point-type runs (local and cluster), merges by
(protocol, system, noise, rule, seed) and prints the tables.

    python src/small_table.py
"""
import glob
import json
import os

import numpy as np

import domains as dm
import small_budget as sb

R_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
FILES = ["exact_small*.json", "ecov_small.json", "ecov_smallwide.json", "des_small*.json", "q_small_s2.json", "q_smallwide_s2.json",
         os.path.join("k8s", "k_small*.json")]
RULES = ["random", "variance", "dopt", "qr", "liopt", "ecov", "eiopt", "evar"]
NAME = dict(random="Random", variance="Ensemble variance", dopt="D-optimal", qr="**Ours: least squares + QR**", liopt="Least squares + I-optimal",
            ecov="Ensemble + QR", eiopt="Ensemble + I-optimal", evar="Ensemble only")
IDENT = "esindy_wtu"


def load():
    runs = {}
    for pat in FILES:
        for f in sorted(glob.glob(os.path.join(R_DIR, pat))):
            for t in json.load(open(f)):
                ident, rule = t["arm"].split("+")
                if ident == IDENT and rule in RULES and t["protocol"] in ("small", "smallwide"):
                    runs[(t["protocol"], t["system"], t["noise"], rule, t["seed"])] = [float(r["exact"]) for r in t["log"]]
    return runs


def scores(runs, rule, k, keep):
    d = {}
    for (p, s, nz, r, seed), log in runs.items():
        if r == rule and keep(p, s):
            d.setdefault((p, s, nz), {})[seed] = log[k]
    return d


if __name__ == "__main__":
    runs = load()
    n_seeds = {r: len({k[4] for k in runs if k[3] == r}) for r in RULES}
    print("seeds per rule:", n_seeds, " runs:", len(runs))
    groups = {"polynomial systems (18)": lambda p, s: p == "small" and s in sb.POLY,
              "domain models (22)": lambda p, s: p == "small" and s in dm.MODELS,
              "wider range (34)": lambda p, s: p == "smallwide",
              "all (74)": lambda p, s: True}
    for g, keep in groups.items():
        print(f"\n### {g}: exact recovery (%), and ours better / tie / worse against each\n")
        print("| k | " + " | ".join(NAME[r] for r in RULES) + " |")
        print("|---|" + "---|" * len(RULES))
        for k in ((3, 7, 11) if g.startswith("all") else (11,)):
            S = {r: scores(runs, r, k, keep) for r in RULES}
            cells = []
            for r in RULES:
                m = 100 * np.mean([np.mean(list(v.values())) for v in S[r].values()])
                if r == "qr":
                    cells.append(f"{m:.1f}"); continue
                n = [0, 0, 0]
                for c in S["qr"]:
                    n[sb.tally(S["qr"][c], S[r][c])] += 1
                cells.append(f"{m:.1f} ({'/'.join(map(str, n))})")
            print(f"| {k} | " + " | ".join(cells) + " |")
    print("\nRecovery (%) after each chosen experiment, mean over the 74 configurations\n")
    print("| rule | " + " | ".join(map(str, range(12))) + " |")
    print("|---|" + "---|" * 12)
    for r in RULES:
        S = [scores(runs, r, k, lambda p, s: True) for k in range(12)]
        print(f"| {NAME[r]} | " + " | ".join(f"{100 * np.mean([np.mean(list(v.values())) for v in Sk.values()]):.1f}" for Sk in S) + " |")
    # standard error of the overall mean at k = 11, by bootstrap over configurations and seeds is overkill: report the paired
    # difference of each rule to ours with its standard error over configurations
    print("\nDifference to ours at k = 11 (points), mean over configurations +- s.e. over configurations\n")
    S = {r: scores(runs, r, 11, lambda p, s: True) for r in RULES}
    for r in RULES:
        if r == "qr":
            continue
        d = np.array([100 * (np.mean(list(S[r][c].values())) - np.mean(list(S["qr"][c].values()))) for c in S["qr"]])
        print(f"  {NAME[r]:32s} {d.mean():+5.1f} +- {d.std() / np.sqrt(len(d)):.1f}")
