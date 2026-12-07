"""Experiments added for the paper: further baselines, robustness to the noise model, sensitivity.

All on the small-budget point protocol of section 17 (10 random initial points, 11 chosen from 200
candidates, identifier esindy_wtu in every arm), 64 seeds (0 to 63).

    baselines    space filling (maximin distance) and a BLADE-style hybrid (ranks of ensemble variance + distance),
                 on the 74 configurations; the other rules at seeds 0-63 come from the section-17 files
    t3, aniso    sensor noise heavy-tailed (Student t, 3 dof) or with a different sd per coordinate (0.5 to 1.5);
    dnoise       the derivatives noisy too, Gaussian with the same fraction of their RMS over the box;
                 the identifier and the rule still assume equal Gaussian noise
    c50, c1000   50 or 1000 candidates per step instead of 200
    i5, i20      5 or 20 initial points instead of 10
    long         30 chosen experiments instead of 11

    python src/kdd.py <group>[,<group>...] [n_seeds]      ->  results/kdd_<group>.json
    IDENT=esindy_wtuJ python src/kdd.py ...                 ->  joint noise model, adds space filling,
                                                                results/kdd_<group>_J.json
"""
import json
import os
import sys
import time
from multiprocessing import Pool

import domains as dm
import experiments as ex
import expand as xp
import small_budget as sb

IDENT = os.environ.get("IDENT", "esindy_wtu")
RULES = ["random", "variance", "dopt", "qr"] + (["maxmin"] if IDENT != "esindy_wtu" else [])
SUFFIX = "" if IDENT == "esindy_wtu" else "_" + IDENT.removeprefix("esindy_wtu")
if os.environ.get("RULES"):                                   # e.g. RULES=qrE: only these rules, file kdd_<group><SUFFIX>_<rules>.json
    RULES = os.environ["RULES"].split(",")
    SUFFIX += "_" + "_".join(RULES)
VARIANTS = dict(t3=dict(noise_kind="t3"), aniso=dict(noise_kind="aniso"), dnoise=dict(noise_kind="dnoise"), c50=dict(n_cand=50), c1000=dict(n_cand=1000),
                i5=dict(n_init=5), i20=dict(n_init=20), long=dict(n_steps=30))

for name, attrs in VARIANTS.items():
    ex.PROTOCOLS["small_" + name] = (lambda a: lambda env, s, nz: type(
        "V", (sb.small(dm.DomainPoints if s in dm.MODELS else ex.Points),), a)(env, s, nz))(attrs)


def jobs(group, seeds):
    if group == "baselines":
        return [(p, s, nz, f"{IDENT}+{a}", sd) for p in ("small", "smallwide") for s, nz in sb.configs(p)
                for a in (os.environ["RULES"].split(",") if os.environ.get("RULES") else ("maxmin", "blade")) for sd in seeds]
    return [("small_" + group, s, nz, f"{IDENT}+{a}", sd) for s, nz in sb.configs("small") for a in RULES for sd in seeds]


if __name__ == "__main__":
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 64
    for group in sys.argv[1].split(","):
        J = jobs(group, range(n))
        t0 = time.time()
        with Pool(int(os.environ.get("NPROC", "0")) or None) as pool:
            R = pool.map(ex.safe_trial, J, chunksize=1)
        json.dump(R, open(f"results/kdd_{group}{SUFFIX}.json", "w"))
        print(f"{group}: {len(J)} trials, {sum('error' in r for r in R)} errors, {time.time() - t0:.0f}s", flush=True)
