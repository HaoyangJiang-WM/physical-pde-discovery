"""Figures and tables of the paper's experiments section (joint noise model in every arm).

    python src/paper_figs.py   ->  figs/paper_curve.png, figs/paper_gap.png, paper/tab_models.tex, paper/tab_wide.tex

Data: results/kdd_joint*.json (40 configurations, 128 seeds), kdd_joint_wide.json (34, 128 seeds),
results/s_variation.json (rank of S).
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import kdd_table as kt
import small_budget as sb

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
INK, MUTE = "#14213D", "#5B6577"
RULES = [("random", "random", "#A9B0BA"), ("variance", "ensemble variance", "#2C6FBB"),
         ("dopt", "D-optimal", "#7FA3D6"), ("maxmin", "space filling", "#2E8B57"), ("qr", "ours", "#D9661F")]
NAMES = dict(lorenz="Lorenz", chen="Chen", vanderpol="Van der Pol", duffing="Duffing", hopf="Hopf", lotka="Lotka--Volterra",
             sir="SIR", fhn="FitzHugh--Nagumo", selkov="Selkov", toggle="toggle switch", mm="Michaelis--Menten",
             brusselator="Brusselator", binding="reversible binding", arrhenius="Arrhenius", allencahn="Allen--Cahn",
             grain="grain growth", landau="Landau")
plt.rcParams.update({"font.sans-serif": ["DejaVu Sans", "Arial"], "axes.unicode_minus": False, "font.size": 11,
                     "axes.edgecolor": MUTE, "axes.labelcolor": INK, "text.color": INK, "xtick.color": INK,
                     "ytick.color": INK, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False})


def load(files):
    runs = {}
    for f in files:
        runs.update(kt.load(f))
    return kt.by_config(runs)


def mean_curve(cfg, keys, rule):
    return 100 * np.mean([np.mean([v for v in cfg[c][rule].values()], 0) for c in keys], 0)


def curve(cfg):
    groups = [("polynomial systems (18)", [c for c in cfg if c[1] in sb.POLY]),
              ("domain models (22)", [c for c in cfg if c[1] not in sb.POLY])]
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.6), sharey=False)
    for ax, (title, keys) in zip(axes, groups):
        for rule, lab, col in RULES:
            y = mean_curve(cfg, keys, rule)
            ax.plot(np.arange(len(y)), y, color=col, lw=2.4 if rule == "qr" else 1.5, label=lab, zorder=3 if rule == "qr" else 2)
        ax.set_title(title, fontsize=11)
        ax.set_xlabel("chosen experiments")
        ax.set_xticks([0, 3, 7, 11])
    axes[0].set_ylabel("exact recovery (%)")
    axes[1].legend(loc="lower right", fontsize=8.5)
    fig.tight_layout()
    fig.savefig(os.path.join(ROOT, "figs", "paper_curve.png"), dpi=300)
    plt.close(fig)


def gap():
    o = json.load(open(os.path.join(ROOT, "results", "s_variation.json")))
    o = sorted(o, key=lambda x: x["gap"])
    rank1 = [x["shape"] <= 1e-6 for x in o]
    fig, ax = plt.subplots(figsize=(3.4, 2.4))
    x = np.arange(len(o))
    ax.bar(x, [t["gap"] for t in o], color=["#A9B0BA" if r else "#D9661F" for r in rank1], width=0.85)
    ax.axhline(0, color=MUTE, lw=0.8)
    ax.set_xticks([])
    ax.set_xlabel("configurations, sorted")
    ax.set_ylabel("ours $-$ space filling")
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color="#D9661F", label="S full rank (58)"), Patch(color="#A9B0BA", label="S rank one (16)")],
              loc="upper left", fontsize=8.5)
    fig.tight_layout()
    fig.savefig(os.path.join(ROOT, "figs", "paper_gap.png"), dpi=300)
    plt.close(fig)


def _row(cfg, s):
    keys = [c for c in cfg if c[1] == s]
    vals = [round(100 * np.mean([np.mean([v[-1] for v in cfg[c][r].values()]) for c in keys]), 1) for r, _, _ in RULES]
    return [(r"\textbf{%.1f}" if v == max(vals) else "%.1f") % v for v in vals]


def models(main, wide):
    """One row per system: exact recovery after 11, averaged over its noise levels; original and widened range.
    Bold: the best rule in that range."""
    systems = sb.POLY + sorted({c[1] for c in main} - set(sb.POLY), key=lambda s: NAMES[s].lower())
    lines = []
    for s in systems:
        lines.append(f"{NAMES[s]} & " + " & ".join(_row(main, s)) + " & " + " & ".join(_row(wide, s)) + r"\\")
        if s == sb.POLY[-1]:
            lines.append(r"\midrule")
    return "\n".join(lines)


def table_rows(cfg):
    keys = list(cfg)
    rows = []
    for r, lab, _ in RULES:
        rows.append((lab, 100 * np.mean([np.mean([v[-1] for v in cfg[c][r].values()]) for c in keys])))
    return rows


if __name__ == "__main__":
    main = load(["joint", "joint_b", "joint_c"])
    curve(main)
    gap()
    wide = load(["joint_wide"])
    open(os.path.join(ROOT, "paper", "tab_models.tex"), "w").write(models(main, wide) + "\n")
    print("main", table_rows(main))
    print("wide", table_rows(wide))
    print(open(os.path.join(ROOT, "paper", "tab_models.tex")).read())
