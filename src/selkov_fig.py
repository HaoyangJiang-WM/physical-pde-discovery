"""One run on the Selkov model: the 11 experiments each rule chooses, on the residual noise s(x).

10 random initial points (grey), 11 chosen one by one (light to dark).  Same identifier (joint noise
model) for the four rules.  The background is the slope of the true equations, i.e. the residual noise per unit sensor noise.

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
ID = "esindy_wtuJ"                                                         # joint noise model, same for every rule
RULES = [(ID + "+variance", "ensemble variance"), (ID + "+dopt", "D-optimal"), (ID + "+maxmin", "space filling"), (ID + "+qr", "ours")]
plt.rcParams.update({"font.size": 20})

if __name__ == "__main__":
    noise = float(sys.argv[1]) if len(sys.argv) > 1 else 0.05
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    R = {a: pf.run("selkov", noise, a, seed) for a, _ in RULES}
    prob = R[RULES[0][0]][0]
    lo, hi = prob.wlo - 0.04 * (prob.whi - prob.wlo), prob.whi + 0.04 * (prob.whi - prob.wlo)
    fig, axes = plt.subplots(1, 4, figsize=(24, 6.3), sharey=True)
    for ax, (a, name) in zip(axes, RULES):
        _, X0, P, _, Cf = R[a]
        good = bool(((Cf != 0) == prob.truth).all())
        pf.background(ax, prob, lo, hi)                                   # flow of the true equations, both ranges
        ax.scatter(X0[:, 0], X0[:, 1], s=45, color=MUTE, zorder=3)
        ax.scatter(P[:, 0], P[:, 1], s=170, c=np.arange(len(P)), cmap="Oranges" if "+qr" in a else "Blues", vmin=-len(P) // 4,
                   vmax=len(P), zorder=4, edgecolor=INK, lw=0.6, clip_on=False)
        ax.set_title(name + ("  ✓" if good else "  ✗"), fontsize=24, color=OK if good else BAD)
        print(a, "correct" if good else "wrong", "errors:", pf.errors(prob, Cf))
        if ax is not axes[0]:
            ax.set_ylabel("")
    axes[0].set_ylabel("y")
    fig.tight_layout()
    fig.savefig("figs/final_selkov.png", dpi=150)
    plt.close(fig)
