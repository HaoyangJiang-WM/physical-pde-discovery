"""Where each selection rule measures: the 11 chosen points of many runs on a two-state system.

Same identifier for every rule (ours, quadrature noise model); 10 random initial points, 11 chosen.
The background is the slope of the true equations, i.e. how much a sensor error is amplified there.

    python src/where_fig.py [system] [noise] [n_seeds]     ->  figs/final_where.png
"""
import os
import sys
from multiprocessing import Pool

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import domains as dm
import experiments as ex
import small_budget as sb

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figs")
INK, MUTE, BG = "#14213D", "#5B6577", "#FBFBF8"
RULES = [("random", "random"), ("variance", "ensemble variance"), ("dopt", "D-optimal"), ("qr", "ours")]
LAST = {}
plt.rcParams.update({"font.sans-serif": ["DejaVu Sans", "Arial"], "axes.unicode_minus": False, "font.size": 18,
                     "axes.edgecolor": MUTE, "axes.labelcolor": INK, "text.color": INK, "xtick.color": INK, "ytick.color": INK,
                     "figure.facecolor": BG, "axes.facecolor": BG, "savefig.facecolor": BG})


def recorder(system):
    base = sb.small(dm.DomainPoints if system in dm.MODELS else ex.Points)

    class Rec(base):
        def __init__(self, env, s, nz):
            super().__init__(env, s, nz)
            self.picked = []
            LAST["p"] = self

        def measure(self, i):
            self.picked.append(self.X[i].copy())
            return super().measure(i)
    return Rec


def run(job):
    system, noise, rule, seed = job
    ex.PROTOCOLS["rec"] = recorder(system)
    r = ex.run_trial(("rec", system, noise, "esindy_wtu+" + rule, seed))
    return rule, np.array(LAST["p"].picked), float(r["log"][-1]["exact"])


def slope(prob, X):
    """Size of the gradient of the true right-hand sides at X: the amplification of a sensor error."""
    return np.sqrt((np.einsum("npd,pc->ncd", prob.lib.grad(X), prob.C) ** 2).sum((1, 2)))


if __name__ == "__main__":
    system = sys.argv[1] if len(sys.argv) > 1 else "hopf"
    noise = float(sys.argv[2]) if len(sys.argv) > 2 else 0.2
    n = int(sys.argv[3]) if len(sys.argv) > 3 else 64
    with Pool() as pool:
        res = pool.map(run, [(system, noise, r, s) for r, _ in RULES for s in range(n)])
    prob = sb.small(dm.DomainPoints if system in dm.MODELS else ex.Points)(np.random.default_rng(0), system, noise)
    lo, hi = prob.lo, prob.hi
    P = {r: np.concatenate([p for rr, p, _ in res if rr == r]) for r, _ in RULES}
    ok = {r: 100 * np.mean([e for rr, _, e in res if rr == r]) for r, _ in RULES}
    base = slope(prob, P["random"]).mean()
    xx, yy = np.meshgrid(np.linspace(lo[0], hi[0], 200), np.linspace(lo[1], hi[1], 200))
    S = slope(prob, np.stack([xx.ravel(), yy.ravel()], 1)).reshape(xx.shape)
    fig, axes = plt.subplots(1, 4, figsize=(19, 5.6), sharey=True)
    for ax, (r, lab) in zip(axes, RULES):
        cs = ax.contourf(xx, yy, S, levels=12, cmap="OrRd", alpha=0.85)
        ax.scatter(P[r][:, 0], P[r][:, 1], s=16, color=INK, alpha=0.75, lw=0)
        u = (P[r] - lo) / (hi - lo)
        edge = np.mean((np.minimum(u, 1 - u) < 0.05).any(1))
        ratio = slope(prob, P[r]).mean() / base
        print(f"{r:9s} edge share {edge:.2f}  noise ratio {ratio:.2f}  exact after 11: {ok[r]:.0f}%")
        ax.set_title(f"{lab}\nnoise ×{ratio:.2f}   recovery {ok[r]:.0f}%", fontsize=18, color="#D9661F" if r == "qr" else INK)
        ax.set_xlabel("x")
    axes[0].set_ylabel("y")
    fig.tight_layout(rect=(0, 0, 0.93, 1))
    cax = fig.add_axes([0.94, 0.17, 0.012, 0.66])
    fig.colorbar(cs, cax=cax).set_label("slope of the equations\n(error amplification)", fontsize=14)
    fig.savefig(os.path.join(OUT, "final_where.png"), dpi=150)
    plt.close(fig)
