"""The idea in one picture: the same sensor error gives very different errors in the equation.

Two states of the Lorenz system are each measured many times with the same sensor noise.  The measured
states are put into dy/dt = 28 x - y - x z and compared with the true value.  No formula is on any axis.

    python src/idea_fig.py     ->  figs/final_idea.png, and the numbers quoted on the slide
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figs")
INK, MUTE, BG = "#14213D", "#5B6577", "#FBFBF8"
CA, CB = "#2C6FBB", "#D9661F"
plt.rcParams.update({"font.sans-serif": ["DejaVu Sans", "Arial"], "axes.unicode_minus": False, "font.size": 19,
                     "axes.edgecolor": MUTE, "axes.labelcolor": INK, "text.color": INK, "xtick.color": INK, "ytick.color": INK,
                     "axes.spines.top": False, "axes.spines.right": False, "figure.facecolor": BG, "axes.facecolor": BG,
                     "savefig.facecolor": BG})

f = lambda X: 28 * X[..., 0] - X[..., 1] - X[..., 0] * X[..., 2]                 # dy/dt of the Lorenz system
slope = lambda X: np.sqrt((28 - X[..., 2]) ** 2 + 1 + X[..., 0] ** 2)             # |grad f|

if __name__ == "__main__":
    rng = np.random.default_rng(0)
    sigma, n = 0.8, 4000
    A, B = np.array([1.0, 1.0, 27.0]), np.array([20.0, 1.0, 2.0])
    MA, MB = A + sigma * rng.standard_normal((n, 3)), B + sigma * rng.standard_normal((n, 3))
    EA, EB = f(MA) - f(A), f(MB) - f(B)
    print("sensor sd %.2f" % sigma)
    print("A: slope %.2f  measured error sd %.2f  sigma*slope %.2f" % (slope(A), EA.std(), sigma * slope(A)))
    print("B: slope %.2f  measured error sd %.2f  sigma*slope %.2f" % (slope(B), EB.std(), sigma * slope(B)))
    print("ratio measured %.1f  formula %.1f" % (EB.std() / EA.std(), slope(B) / slope(A)))

    fig = plt.figure(figsize=(18, 5.0))
    ax = fig.add_axes([0.05, 0.17, 0.30, 0.68])
    ax.scatter(MA[:300, 0], MA[:300, 2], s=10, color=CA, alpha=0.6, lw=0)
    ax.scatter(MB[:300, 0], MB[:300, 2], s=10, color=CB, alpha=0.6, lw=0)
    ax.plot(*A[[0, 2]], "o", color=INK, ms=7); ax.plot(*B[[0, 2]], "o", color=INK, ms=7)
    ax.text(A[0] + 2.2, A[2] + 0.5, "state A", color=CA, fontsize=20, va="center")
    ax.text(B[0] - 2.2, B[2] + 3.6, "state B", color=CB, fontsize=20, ha="right")
    ax.set_xlim(-6, 26); ax.set_ylim(-4, 34); ax.set_xlabel("x"); ax.set_ylabel("z")
    ax.set_title("1  Measure each state 300 times\n    same sensor error (sd %.1f)" % sigma, fontsize=19, loc="left")

    lim = 85
    bins = np.linspace(-lim, lim, 121)
    for k, (E, c, name) in enumerate(((EA, CA, "A"), (EB, CB, "B"))):
        a2 = fig.add_axes([0.44, 0.53 - 0.36 * k, 0.53, 0.30])
        a2.hist(E, bins=bins, color=c, alpha=0.85)
        a2.set_xlim(-lim, lim); a2.set_yticks([])
        a2.spines["left"].set_visible(False)
        a2.text(0.985, 0.72, "at %s: error sd %.1f" % (name, E.std()), transform=a2.transAxes, ha="right", fontsize=21, color=c, fontweight="bold")
        if k == 0:
            a2.set_xticklabels([])
            a2.set_title("2  Put the measured states into  dy/dt = 28x − y − xz\n    error in the equation, same scale for A and B", fontsize=19, loc="left")
        else:
            a2.set_xlabel("error in dy/dt  (measured state − true state)")
    fig.savefig(os.path.join(OUT, "final_idea.png"), dpi=150)
    plt.close(fig)
