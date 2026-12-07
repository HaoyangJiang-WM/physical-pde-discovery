"""Tables for the runs of kdd.py.

Exact recovery (%) after the last chosen experiment, mean over configurations; in brackets ours against
that rule (better / tie / worse configurations, small_budget.tally); then the mean paired difference
(ours minus rule) with its standard error over configurations.  The baselines are compared with the
section-17 runs of the other rules at the same seeds.

    python src/kdd_table.py
"""
import json
import os
from collections import defaultdict

import numpy as np

import small_budget as sb
import small_table as st

R_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")


def by_config(runs):
    """{(protocol, system, noise): {rule: {seed: [exact after each step]}}}"""
    out = defaultdict(lambda: defaultdict(dict))
    for (p, s, nz, rule, seed), log in runs.items():
        out[(p, s, nz)][rule][seed] = log
    return out


def table(cfg, rules, k=-1, title=""):
    print(f"\n{title}\n\n| rule | exact (%) | ours − rule |\n|---|---|---|")
    keys = [c for c in cfg if all(r in cfg[c] for r in rules)]
    for r in rules:
        val = [100 * np.mean([v[k] for v in cfg[c][r].values()]) for c in keys]
        if r == "qr":
            print(f"| **ours** | {np.mean(val):.1f} | |"); continue
        n = [0, 0, 0]
        d = []
        for c in keys:
            seeds = sorted(set(cfg[c]["qr"]) & set(cfg[c][r]))
            o = {s: 100 * cfg[c]["qr"][s][k] for s in seeds}
            b = {s: 100 * cfg[c][r][s][k] for s in seeds}
            n[sb.tally(o, b)] += 1
            d.append(np.mean([o[s] - b[s] for s in seeds]))
        d = np.array(d)
        print(f"| {r} | {np.mean(val):.1f} ({'/'.join(map(str, n))}) | {d.mean():+.1f} ± {d.std(ddof=1) / np.sqrt(len(d)):.1f} |")
    print(f"\n{len(keys)} configurations")


def load(name):
    f = os.path.join(R_DIR, f"kdd_{name}.json")
    if not os.path.exists(f):
        return None
    runs = {}
    for t in json.load(open(f)):
        if "error" not in t:
            runs[(t["protocol"], t["system"], t["noise"], t["arm"].split("+")[1], t["seed"])] = [float(r["exact"]) for r in t["log"]]
    return runs


def joint():
    """Section 22: the joint noise model (identifier esindy_wtuJ in every arm)."""
    runs = {}
    for f in ["joint", "joint_b", "joint_c"]:
        runs.update(load(f) or {})
    rules = ["random", "variance", "dopt", "maxmin", "qr"]
    if runs:
        table(by_config(runs), rules, title="Joint noise model, 40 configurations, seeds 0-127, after 11 experiments")
        both = {k: v for k, v in runs.items() if k[3] == "qr"}
        both.update({k[:3] + ("per-equation",) + k[4:]: v for k, v in st.load().items() if k[4] < 128 and k[3] == "qr"})
        table(by_config(both), ["per-equation", "qr"], title="Ours, joint against per-equation noise model (each with its own identifier)")
    diag = load("joint_diag")
    if diag:
        both = {k: v for k, v in runs.items() if k[3] == "qr" and k[4] < 64}
        both.update({k[:3] + ("diagonal",) + k[4:]: v for k, v in diag.items() if k[3] == "qr"})
        table(by_config(both), ["diagonal", "qr"], title="Ablation: off-diagonal of S removed (identifier and score)")
    wide = load("joint_wide")
    if wide:
        table(by_config(wide), rules, title="Joint noise model, widened range, 34 configurations, seeds 0-127")
    blade = load("baselines_J_blade")
    if blade and wide:
        both = {k: v for k, v in list(runs.items()) + list(wide.items()) if k[3] in ("maxmin", "qr")}
        both.update(blade)
        table(by_config(both), ["maxmin", "blade", "qr"], title="BLADE-style hybrid, joint noise model, 74 configurations, seeds 0-127")
    for g in ["t3", "aniso", "dnoise", "c50", "c1000", "i5", "i20", "long"]:
        r = load(g + "_J")
        if r:
            table(by_config(r), rules, title=f"{g}, joint noise model, after the last chosen experiment")


if __name__ == "__main__":
    import sys
    if "joint" in sys.argv:
        joint()
        sys.exit()
    base = load("baselines")
    if base:
        runs = {k: v for k, v in st.load().items() if k[4] < 64}
        runs.update(base)
        table(by_config(runs), ["random", "variance", "dopt", "maxmin", "blade", "qr"], title="Baselines, 74 configurations, seeds 0-63, after 11 experiments")
    for g in ["t3", "aniso", "c50", "c1000", "i5", "i20", "long"]:
        r = load(g)
        if r:
            table(by_config(r), ["random", "variance", "dopt", "qr"], title=f"{g}, after the last chosen experiment")
            if g == "long":
                table(by_config(r), ["random", "variance", "dopt", "qr"], k=11, title="long, after 11 experiments")
