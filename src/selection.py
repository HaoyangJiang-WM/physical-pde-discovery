"""Selection only: the identifier is fixed and only the acquisition changes.

    python src/selection.py            # summary of every setting
    python src/selection.py points     # per-configuration tables of one setting

Two groups: the original E-SINDy identifier, and ours (whitening + significance test).
Five acquisitions: random, ensemble variance, D-optimal, the whitened I-optimal variant, and whitened pivoted QR (ours).
Metric and the better / tie / worse rule are those of report.py.
"""
import glob
import json
import os
import sys

import numpy as np

R_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
FILES = {k: [k] + [f"sel{g}_{k}{x}" for g in "EWQ" for x in ("", "_poly")]
         for k in ("points", "domains", "wide", "graph", "traj", "pde")}
OURS = "qr"
ACQ = ["random", "variance", "dopt", "iopt", "qr"]
NAME = dict(random="random", variance="ensemble variance", dopt="D-optimal", iopt="I-optimal variant, whitened", qr="**ours: pivoted QR, whitened**")


def load(setting):
    score, cfgs = {}, []
    for f in FILES[setting]:
        p = os.path.join(R_DIR, f + ".json")
        if not os.path.exists(p):
            continue
        for r in json.load(open(p)):
            score.setdefault((r["system"], r["noise"], r["arm"]), {})[r["seed"]] = np.mean([s["exact"] for s in r["log"]])
            if (r["system"], r["noise"]) not in cfgs:
                cfgs.append((r["system"], r["noise"]))
    return cfgs, score


def compare(a, b):
    k = sorted(set(a) & set(b))
    d = np.array([a[i] - b[i] for i in k])
    se = d.std() / np.sqrt(len(d))
    return 0 if d.mean() > 2 * se and d.mean() > 0 else 2 if d.mean() < -2 * se and d.mean() < 0 else 1


def summary(setting, ident, detail=False):
    cfgs, score = load(setting)
    acq = [a for a in ACQ if all((s, n, f"{ident}+{a}") in score for s, n in cfgs)]
    mean = {a: [100 * np.mean(list(score[(s, n, f"{ident}+{a}")].values())) for s, n in cfgs] for a in acq}
    tally = {a: [0, 0, 0] for a in acq if a != OURS}
    if OURS in acq:
        for s, n in cfgs:
            for a in tally:
                tally[a][compare(score[(s, n, f"{ident}+{OURS}")], score[(s, n, f"{ident}+{a}")])] += 1
    if detail:
        print("| system | noise | " + " | ".join(NAME[a] for a in acq) + " |\n|---|---|" + "---|" * len(acq))
        for i, (s, n) in enumerate(cfgs):
            best = max(mean[a][i] for a in acq)
            print(f"| {s} | {100 * n:g}% | " + " | ".join(
                f"**{mean[a][i]:.1f}**" if mean[a][i] >= best - 1e-9 else f"{mean[a][i]:.1f}" for a in acq) + " |")
        print("| **mean** | | " + " | ".join(f"{np.mean(mean[a]):.1f}" for a in acq) + " |")
        print("| ours: better / tie / worse | | " + " | ".join("/".join(map(str, tally[a])) if a in tally else "" for a in acq) + " |")
    return len(cfgs), {a: np.mean(mean[a]) for a in acq}, tally


if __name__ == "__main__":
    if sys.argv[1:]:
        for ident, label in (("esindy", "original E-SINDy identifier"), ("esindy_t" if sys.argv[1] == "pde" else "esindy_wt", "our identifier")):
            print(f"\n### {sys.argv[1]}, {label}\n")
            summary(sys.argv[1], ident, True)
        sys.exit()
    for label, wt in (("Original E-SINDy identifier", False), ("Our identifier", True)):
        print(f"\n### {label}: mean recovery (%), and ours better / tie / worse against each\n")
        print("| setting | configs | " + " | ".join(NAME[a] for a in ACQ) + " |")
        print("|---|---|" + "---|" * len(ACQ))
        total = {a: np.zeros(3, int) for a in ACQ if a != OURS}
        for s in FILES:
            ident = "esindy" if not wt else "esindy_t" if s == "pde" else "esindy_wt"
            n, m, t = summary(s, ident)
            for a in t:
                total[a] += t[a]
            print(f"| {s} | {n} | " + " | ".join(
                "–" if a not in m else f"{m[a]:.1f}" + (f" ({'/'.join(map(str, t[a]))})" if a in t and OURS in m else "") for a in ACQ) + " |")
        print("| **all** | 95 | " + " | ".join("/".join(map(str, total[a])) if a in total else "" for a in ACQ) + " |")
