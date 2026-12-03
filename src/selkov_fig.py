"""One run on the Selkov model: the 11 experiments each rule chooses, on the residual noise s(x).

10 random initial points (grey), 11 chosen one by one (light to dark).  Same identifier for the three
rules.  The background is the slope of the true equations, i.e. the residual noise per unit sensor noise.

    python src/selkov_fig.py [noise] [seed]     ->  figs/final_selkov.png
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

import process_fig as pf
import small_budget

pf.small_budget = small_budget
pf.SMALL = True
INK, MUTE, BG, BAD, OK = pf.INK, pf.MUTE, pf.BG, pf.BAD, pf.OK
RULES = [("esindy_wt+variance", "ensemble variance"), ("esindy_wt+dopt", "D-optimal"), ("esindy_wt+qr", "ours: variance ÷ noise")]
plt.rcParams.update({"font.size": 20})

if __name__ == "__main__":
    noise = float(sys.argv[1]) if len(sys.argv) > 1 else 0.05
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    R = {a: pf.run("selkov", noise, a, seed) for a, _ in RULES}
    prob = R[RULES[0][0]][0]
    lo, hi = prob.wlo - 0.04 * (prob.whi - prob.wlo), prob.whi + 0.04 * (prob.whi - prob.wlo)
    gx, gy = np.meshgrid(np.linspace(lo[0], hi[0], 200), np.linspace(lo[1], hi[1], 200))
    G = np.stack([gx.ravel(), gy.ravel()], 1)
    S = np.sqrt((np.einsum("npd,pc->ncd", prob.lib.grad(G), prob.C) ** 2).sum((1, 2))).reshape(gx.shape)
    fig, axes = plt.subplots(1, 3, figsize=(18, 5.9), sharey=True)
    for ax, (a, name) in zip(axes, RULES):
        _, X0, P, _, Cf = R[a]
        good = bool(((Cf != 0) == prob.truth).all())
        cs = ax.contourf(gx, gy, S, levels=12, cmap="OrRd", alpha=0.8)
        ax.add_patch(Rectangle(prob.lo, *(prob.hi - prob.lo), fill=False, ec=INK, lw=1.5, ls="--"))
        ax.scatter(X0[:, 0], X0[:, 1], s=45, color="white", edgecolor=MUTE, lw=1.2, zorder=3)
        ax.scatter(P[:, 0], P[:, 1], s=150, color=INK, edgecolor="white", lw=1.2, zorder=4, clip_on=False)
        ax.set_xlim(lo[0], hi[0]); ax.set_ylim(lo[1], hi[1]); ax.set_xlabel("x")
        ax.set_title(name + "\n" + ("✓ correct equations" if good else "✗ wrong equations"), fontsize=21, color=OK if good else BAD)
        print(a, "correct" if good else "wrong", "errors:", pf.errors(prob, Cf))
    axes[0].set_ylabel("y")
    fig.tight_layout(rect=(0, 0, 0.93, 1))
    cax = fig.add_axes([0.94, 0.2, 0.012, 0.6])
    fig.colorbar(cs, cax=cax).set_label("residual noise s(x) / σ", fontsize=16)
    fig.savefig("figs/final_selkov.png", dpi=150)
    plt.close(fig)
