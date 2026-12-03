"""The three comparison figures of the slides: point experiments, 10 initial points, 11 chosen one by one.

Same identifier in every curve and bar; four selection rules.  All seeds found in results/ are used.

    python src/final_figs.py     ->  figs/final_curve.png, final_points.png, final_wide.png
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import small_table as st

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figs")
INK, MUTE, BG = "#14213D", "#5B6577", "#FBFBF8"
SHOW = [("random", "random", "#A9B0BA"), ("variance", "ensemble variance", "#2C6FBB"), ("dopt", "D-optimal", "#6C8EBF"), ("qr", "ours", "#D9661F")]
plt.rcParams.update({"font.sans-serif": ["DejaVu Sans", "Arial"], "axes.unicode_minus": False, "font.size": 20,
                     "axes.edgecolor": MUTE, "axes.labelcolor": INK, "text.color": INK, "xtick.color": INK, "ytick.color": INK,
                     "axes.spines.top": False, "axes.spines.right": False, "figure.facecolor": BG, "axes.facecolor": BG,
                     "savefig.facecolor": BG, "legend.frameon": False})


def save(fig, name):
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "final_" + name + ".png"), dpi=150)
    plt.close(fig)


def rate(runs, proto, system, noise, rule, k=11):
    return 100 * np.mean([log[k] for (p, s, nz, r, _), log in runs.items() if (p, s, nz, r) == (proto, system, noise, rule)])


def bars(runs, proto, cfg, name):
    fig, ax = plt.subplots(figsize=(13, 6.2))
    x = np.arange(len(cfg))
    w = 0.2
    for j, (rule, lab, c) in enumerate(SHOW):
        v = [rate(runs, proto, s, nz, rule) for _, s, nz in cfg]
        ax.bar(x + (j - 1.5) * w, v, w, color=c, label=lab)
        for i, u in enumerate(v):
            ax.text(i + (j - 1.5) * w, u + 1.5, "%.0f" % u, ha="center", fontsize=14)
    ax.set_xticks(x)
    ax.set_xticklabels([c[0] for c in cfg])
    ax.set_ylabel("exact recovery (%)")
    ax.set_ylim(0, 120)
    ax.legend(loc="upper center", ncol=4, bbox_to_anchor=(0.5, 1.03), fontsize=16)
    save(fig, name)


if __name__ == "__main__":
    runs = st.load()
    seeds = len({k[4] for k in runs if k[3] == "qr"})
    shift = {"variance": 1.6, "dopt": -0.2, "random": -2.0}
    fig, ax = plt.subplots(figsize=(13, 6.2))
    for rule, lab, c in SHOW:
        y = [100 * np.mean([np.mean(list(v.values())) for v in st.scores(runs, rule, k, lambda p, s: True).values()]) for k in range(12)]
        ax.plot(range(12), y, "o-", color=c, lw=4 if rule == "qr" else 3, ms=8, label=lab)
        ax.text(11.25, y[-1] + shift.get(rule, 0), "%.0f" % y[-1], va="center", fontsize=18, color=c)
        print(rule, np.round(y, 1).tolist())
    ax.set_xlabel("chosen experiments (after 10 random initial points)")
    ax.set_ylabel("exact recovery (%)")
    ax.set_xticks(range(12))
    ax.set_xlim(-0.3, 12)
    ax.set_ylim(0, 85)
    ax.legend(loc="lower right", fontsize=17)
    save(fig, "curve")
    nl = chr(10)
    bars(runs, "small", [("Lorenz" + nl + "10%", "lorenz", .1), ("Lorenz" + nl + "20%", "lorenz", .2), ("Chen" + nl + "10%", "chen", .1),
                         ("Chen" + nl + "20%", "chen", .2), ("V. d. Pol" + nl + "20%", "vanderpol", .2), ("Duffing" + nl + "20%", "duffing", .2),
                         ("Hopf" + nl + "20%", "hopf", .2), ("Lotka-V." + nl + "20%", "lotka", .2)], "points")
    bars(runs, "smallwide", [("Lorenz" + nl + "20%", "lorenz", .2), ("V. d. Pol" + nl + "20%", "vanderpol", .2), ("Selkov" + nl + "10%", "selkov", .1),
                             ("Brussel." + nl + "10%", "brusselator", .1), ("Arrhenius" + nl + "5%", "arrhenius", .05),
                             ("Allen-C." + nl + "10%", "allencahn", .1), ("Landau" + nl + "10%", "landau", .1), ("toggle" + nl + "10%", "toggle", .1)], "wide")
    print("seeds:", seeds)
