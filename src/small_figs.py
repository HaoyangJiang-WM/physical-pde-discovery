"""Slide figures for the small-budget setting (10 initial points, 11 chosen experiments), from results/small*.json.

    python src/small_figs.py        ->  figs/small_*.png, and the numbers quoted on the slides
"""
import glob
import json
import os
import zlib
from multiprocessing import Pool

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import domains as dm
import experiments as ex
import noise_aware as na
import small_budget as sb

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
RES, OUT = os.path.join(ROOT, "results"), os.path.join(ROOT, "figs")
INK, MUTE, BG = "#14213D", "#5B6577", "#FBFBF8"
OURS, BASE, RAND, BAD, GRN, PUR = "#D9661F", "#2C6FBB", "#A9B0BA", "#B23A48", "#6C8EBF", "#9B7BB8"
plt.rcParams.update({"font.sans-serif": ["DejaVu Sans", "Arial"], "axes.unicode_minus": False, "font.size": 20,
                     "axes.edgecolor": MUTE, "axes.labelcolor": INK, "text.color": INK, "xtick.color": INK, "ytick.color": INK,
                     "axes.spines.top": False, "axes.spines.right": False, "figure.facecolor": BG, "axes.facecolor": BG,
                     "savefig.facecolor": BG, "legend.frameon": False})
K = 11
SEL = lambda ident: [(f"{ident}+random", "random", RAND), (f"{ident}+variance", "ensemble variance", BASE),
                     (f"{ident}+dopt", "D-optimal", GRN), (f"{ident}+qr", "ours", OURS)]


def save(fig, name):
    fig.tight_layout(); fig.savefig(os.path.join(OUT, f"small_{name}.png"), dpi=150); plt.close(fig)


def rec(R, proto, s, nz, arm, k):
    v = [t["log"][k]["exact"] for t in R if (t["protocol"], t["system"], t["noise"], t["arm"]) == (proto, s, nz, arm)]
    return 100 * np.mean(v)


def bars(R, proto, cfg, arms, name, k=K, size=(13, 6.2), fs=14):
    fig, ax = plt.subplots(figsize=size); x = np.arange(len(cfg)); w = 0.8 / len(arms)
    for j, (a, lab, c) in enumerate(arms):
        v = [rec(R, proto, s, nz, a, k) for _, s, nz in cfg]
        ax.bar(x + (j - (len(arms) - 1) / 2) * w, v, w, color=c, label=lab)
        for i, u in enumerate(v):
            ax.text(i + (j - (len(arms) - 1) / 2) * w, u + 1.5, f"{u:.0f}", ha="center", fontsize=fs)
    ax.set_xticks(x); ax.set_xticklabels([c[0] for c in cfg]); ax.set_ylabel("exact recovery (%)"); ax.set_ylim(0, 120)
    narrow = size[0] < 10
    ax.legend(loc="upper center", ncol=2 if narrow else len(arms), bbox_to_anchor=(0.5, 1.06 if narrow else 1.03), fontsize=13 if narrow else 16)
    save(fig, name)


def picks(args):
    """Where a selection rule samples in the small-budget point protocol (E-SINDy identifier for the published rule)."""
    arm, seed = args
    ident, acq = arm.split("+")
    env = np.random.default_rng([seed, 0]); rng = np.random.default_rng([seed, zlib.crc32(arm.encode())])
    prob = sb.small(ex.Points)(env, "lorenz", 0.1)
    rows = prob.initial(); out = []
    for _ in range(prob.n_steps):
        cand, idx = prob.candidates(None)
        if acq == "random":
            k = int(rng.integers(len(idx)))
        else:
            eqs = na.identify(rows, rng, prob.lam, ident == "esindy_wt", ident == "esindy_wt")
            k = int(np.argmax(np.nan_to_num(na.variance_score(eqs, cand) if acq == "variance" else na.qr_score(eqs, cand), nan=-np.inf)))
        out.append(prob.X[k]); rows = na.stack(rows, prob.measure(idx[k]))
    return arm, np.array(out)


if __name__ == "__main__":
    R = [t for f in glob.glob(os.path.join(RES, "small*.json")) for t in json.load(open(f, encoding="utf8"))]
    T = [t for n in ("traj", "selW_traj", "selQ_traj", "selM_traj") for t in json.load(open(os.path.join(RES, n + ".json")))]
    point = [t for t in R if t["protocol"] in ("small", "smallwide")]

    # recovery after each chosen experiment, mean over the 74 point-type configurations
    for ident, name, arms in (("esindy_wt", "curve", SEL("esindy_wt")), ("esindy", "published", SEL("esindy")[:3])):
        fig, ax = plt.subplots(figsize=(13, 6.2))
        for a, lab, c in arms:
            y = 100 * np.mean([[r["exact"] for r in t["log"]] for t in point if t["arm"] == a], 0)
            ax.plot(range(len(y)), y, "o-", color=c, lw=4 if "qr" in a else 3, ms=8, label=lab)
            ax.text(len(y) - 0.75, y[-1], f"{y[-1]:.0f}", va="center", fontsize=18, color=c)
            print(name, a, np.round(y, 1).tolist())
        ax.set_xlabel("chosen experiments (after 10 random initial points)"); ax.set_ylabel("exact recovery (%)")
        ax.set_xticks(range(K + 1)); ax.set_xlim(-0.3, K + 1); ax.set_ylim(0, 85 if ident == "esindy_wt" else 50)
        ax.legend(loc="lower right" if ident == "esindy_wt" else "upper left", fontsize=17); save(fig, name)

    bars(R, "small", [("Lorenz\n10%", "lorenz", .1), ("Lorenz\n20%", "lorenz", .2), ("Chen\n10%", "chen", .1), ("Chen\n20%", "chen", .2),
                      ("V. d. Pol\n20%", "vanderpol", .2), ("Duffing\n20%", "duffing", .2), ("Hopf\n20%", "hopf", .2), ("Lotka-V.\n20%", "lotka", .2)],
         SEL("esindy_wt"), "points")
    bars(R, "smallwide", [("Lorenz\n20%", "lorenz", .2), ("V. d. Pol\n20%", "vanderpol", .2), ("Selkov\n10%", "selkov", .1), ("Brussel.\n10%", "brusselator", .1),
                          ("Arrhenius\n5%", "arrhenius", .05), ("Allen–C.\n10%", "allencahn", .1), ("Landau\n10%", "landau", .1), ("toggle\n10%", "toggle", .1)],
         SEL("esindy_wt"), "wide")
    bars(R, "smallpde", [("Burgers\n50%", "burgers", .5), ("Burgers\n100%", "burgers", 1.0), ("KS\n50%", "ks", .5), ("KS\n100%", "ks", 1.0)],
         SEL("esindy_t"), "pde", size=(9, 5.6), fs=13)
    bars(R, "small", [("Lorenz\n10%", "lorenz", .1), ("Lorenz\n20%", "lorenz", .2), ("Van der Pol\n20%", "vanderpol", .2), ("Hopf\n20%", "hopf", .2)],
         [("esindy+random", "original", RAND), ("esindy_w+random", "whitening only", "#7FA8D6"),
          ("esindy_t+random", "test only", "#E9B48A"), ("esindy_wt+random", "whitening + test", OURS)], "ablation", fs=15)

    # trajectories: after 3 chosen trajectories (the protocol starts from 1)
    cfg = [("Lorenz\n5%", "lorenz", .05), ("Lorenz\n10%", "lorenz", .1), ("V. d. Pol\n5%", "vanderpol", .05), ("V. d. Pol\n10%", "vanderpol", .1),
           ("Hopf\n5%", "hopf", .05), ("Hopf\n10%", "hopf", .1), ("Lotka-V.\n5%", "lotka", .05), ("Lotka-V.\n10%", "lotka", .1)]
    for t in T:
        t["protocol"] = "traj"
    bars(T, "traj", cfg, SEL("esindy_wt"), "traj", k=3, size=(13, 5.6), fs=12)

    # two kinds of error after 11 chosen experiments, 20% noise
    cfg = [("Lorenz 20%", "lorenz"), ("Chen 20%", "chen"), ("Van der Pol 20%", "vanderpol"), ("Hopf 20%", "hopf")]
    arms = [("esindy_wt+random", "random"), ("esindy_wt+variance", "ensemble\nvariance"), ("esindy_wt+qr", "ours")]
    fig, axes = plt.subplots(1, 4, figsize=(13, 6.2), sharey=True)
    for ax, (name, s) in zip(axes, cfg):
        lg = lambda a: [t["log"][K] for t in R if (t["protocol"], t["system"], t["noise"], t["arm"]) == ("small", s, .2, a)]
        e_ = [100 * np.mean([r["extra"] > 0 for r in lg(a)]) for a, _ in arms]
        m_ = [100 * np.mean([r["missing"] > 0 for r in lg(a)]) for a, _ in arms]
        print("errors", s, np.round(e_), np.round(m_))
        xx = np.arange(3); ax.bar(xx - 0.2, e_, 0.4, color=BAD, label="extra terms"); ax.bar(xx + 0.2, m_, 0.4, color=INK, label="missing terms")
        for i in range(3):
            ax.text(i - 0.2, e_[i] + 2, f"{e_[i]:.0f}", ha="center", fontsize=15); ax.text(i + 0.2, m_[i] + 2, f"{m_[i]:.0f}", ha="center", fontsize=15)
        ax.set_title(name, fontsize=20); ax.set_xticks(xx); ax.set_xticklabels([l for _, l in arms], fontsize=13); ax.set_ylim(0, 112)
    axes[0].set_ylabel("runs with this error (%)"); axes[0].legend(loc="upper right", fontsize=15); save(fig, "errors")

    # domain models
    order = ["sir", "fhn", "selkov", "toggle", "mm", "brusselator", "binding", "arrhenius", "allencahn", "grain", "landau"]
    short = dict(sir="SIR", fhn="FitzHugh–\nNagumo", selkov="Selkov", toggle="toggle\n(Hill)", mm="Michaelis–\nMenten", brusselator="Brusselator",
                 binding="binding", arrhenius="Arrhenius", allencahn="Allen–\nCahn", grain="grain\ngrowth", landau="Landau")
    fig, axes = plt.subplots(2, 1, figsize=(17, 9.5), sharex=True)
    for ax, nz in zip(axes, (0.05, 0.1)):
        x = np.arange(len(order))
        for j, (a, lab, c) in enumerate(SEL("esindy_wt")):
            ax.bar(x + (j - 1.5) * 0.2, [rec(R, "small", s, nz, a, K) for s in order], 0.2, color=c, label=lab)
        ax.set_ylim(0, 108); ax.set_ylabel(f"exact recovery (%)\nnoise {int(nz * 100)}%")
        for i, s in enumerate(order):
            f = dm.MODELS[s][0]
            if i == 0 or dm.MODELS[order[i - 1]][0] != f:
                ax.axvline(i - 0.5, color=MUTE, lw=1, ls=":")
                if nz == 0.05:
                    ax.text(i - 0.4, 101, f, fontsize=18, color=MUTE)
    axes[1].set_xticks(np.arange(len(order))); axes[1].set_xticklabels([short[s] for s in order], fontsize=15)
    axes[0].legend(loc="upper center", ncol=4, bbox_to_anchor=(0.5, 1.22), fontsize=16)
    save(fig, "domains")

    # problem 1 at a small budget: errors of the published method
    cfg = [("points\nLorenz 5%", "small", "lorenz", 0.05), ("points\nLorenz 10%", "small", "lorenz", 0.1), ("points\nV. d. Pol 10%", "small", "vanderpol", 0.1),
           ("wider range\nSelkov 5%", "smallwide", "selkov", 0.05), ("graph\ncompetition 10%", "smallgraph", "competition", 0.1), ("PDE\nKS 50%", "smallpde", "ks", 0.5)]
    last = lambda p, s, nz: [t["log"][-1] for t in R if (t["protocol"], t["system"], t["noise"], t["arm"]) == (p, s, nz, "esindy+variance")]
    ext = [np.mean([r["extra"] for r in last(p, s, nz)]) for _, p, s, nz in cfg]
    mis = [np.mean([r["missing"] for r in last(p, s, nz)]) for _, p, s, nz in cfg]
    print("p1 extra", np.round(ext, 2), "missing", np.round(mis, 2))
    fig, ax = plt.subplots(figsize=(13, 6.2)); x = np.arange(len(cfg))
    ax.bar(x - 0.2, ext, 0.4, color=BAD, label="extra terms"); ax.bar(x + 0.2, mis, 0.4, color=RAND, label="missing terms")
    for i, (a, b) in enumerate(zip(ext, mis)):
        ax.text(i - 0.2, a + 0.08, f"{a:.1f}", ha="center"); ax.text(i + 0.2, b + 0.08, f"{b:.1f}", ha="center", color=MUTE)
    ax.set_xticks(x); ax.set_xticklabels([c[0] for c in cfg], fontsize=16); ax.set_ylabel("mean number of terms\nat the end of the budget")
    ax.legend(loc="upper right"); save(fig, "p1_extra")

    # problem 3 at a small budget: where the rules sample
    arms = ("esindy+random", "esindy+variance", "esindy_wt+qr")
    with Pool(16) as pool:
        res = pool.map(picks, [(a, s) for a in arms for s in range(64)])
    Pk = {a: np.concatenate([r for n, r in res if n == a]) for a in arms}
    lo, hi = np.array([-25, -25, 0.0]), np.array([25, 25, 50.0])
    noise = lambda X: np.sqrt((28 - X[:, 2]) ** 2 + 1 + X[:, 0] ** 2 + 2 * 100 + X[:, 1] ** 2 + X[:, 0] ** 2 + (8 / 3) ** 2)   # |grad f| over the 3 Lorenz equations
    for a in arms:
        u = (Pk[a] - lo) / (hi - lo)
        print("where", a, "edge share %.2f" % np.mean((np.minimum(u, 1 - u) < 0.05).any(1)), "noise ratio %.2f" % (noise(Pk[a]).mean() / noise(Pk["esindy+random"]).mean()))
    fig, axes = plt.subplots(1, 3, figsize=(15, 5.6), sharey=True)
    xx, zz = np.meshgrid(np.linspace(-25, 25, 200), np.linspace(0, 50, 200))
    for ax, a, title in zip(axes, arms, ("random sampling", "Active E-SINDy (ensemble variance)", "ours")):
        cs = ax.contourf(xx, zz, np.sqrt((28 - zz) ** 2 + 1 + xx ** 2), levels=12, cmap="OrRd", alpha=0.85)
        ax.scatter(Pk[a][:, 0], Pk[a][:, 2], s=14, color=INK, alpha=0.75, lw=0)
        ax.set_title(title, fontsize=19); ax.set_xlabel("x")
    axes[0].set_ylabel("z")
    fig.tight_layout(rect=(0, 0, 0.93, 1))
    cax = fig.add_axes([0.94, 0.17, 0.014, 0.68]); fig.colorbar(cs, cax=cax).set_label("slope of dy/dt (error amplification)", fontsize=15)
    fig.savefig(os.path.join(OUT, "small_p3_where.png"), dpi=150); plt.close(fig)

    # the same comparisons with exact noise propagation in the identifier (exact_noise.py), 32 seeds
    X = [t for f in glob.glob(os.path.join(RES, "exact_small*.json")) for t in json.load(open(f, encoding="utf8"))]
    fig, ax = plt.subplots(figsize=(13, 6.2))
    for a, lab, c in SEL("esindy_wtu"):
        y = 100 * np.mean([[r["exact"] for r in t["log"]] for t in X if t["arm"] == a], 0)
        ax.plot(range(len(y)), y, "o-", color=c, lw=4 if "qr" in a else 3, ms=8, label=lab)
        ax.text(len(y) - 0.75, y[-1] + (1.6 if "variance" in a else -1.6 if "dopt" in a else 0), f"{y[-1]:.0f}", va="center", fontsize=18, color=c)
    ax.set_xlabel("chosen experiments (after 10 random initial points)"); ax.set_ylabel("exact recovery (%)")
    ax.set_xticks(range(K + 1)); ax.set_xlim(-0.3, K + 1); ax.set_ylim(0, 85); ax.legend(loc="lower right", fontsize=17); save(fig, "exact_curve")
    bars(X, "small", [("Lorenz\n10%", "lorenz", .1), ("Lorenz\n20%", "lorenz", .2), ("Chen\n10%", "chen", .1), ("Chen\n20%", "chen", .2),
                      ("V. d. Pol\n20%", "vanderpol", .2), ("Duffing\n20%", "duffing", .2), ("Hopf\n20%", "hopf", .2), ("Lotka-V.\n20%", "lotka", .2)],
         SEL("esindy_wtu"), "exact_points")
    bars(X, "smallwide", [("Lorenz\n20%", "lorenz", .2), ("V. d. Pol\n20%", "vanderpol", .2), ("Selkov\n10%", "selkov", .1), ("Brussel.\n10%", "brusselator", .1),
                          ("Arrhenius\n5%", "arrhenius", .05), ("Allen–C.\n10%", "allencahn", .1), ("Landau\n10%", "landau", .1), ("toggle\n10%", "toggle", .1)],
         SEL("esindy_wtu"), "exact_wide")
    print("written", sorted(f for f in os.listdir(OUT) if f.startswith("small_")))
