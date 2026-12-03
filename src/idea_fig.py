"""The idea in one picture: the same sensor error is a small error where the equation is flat and a
large one where it is steep.

One equation, dx/dt = x - x^3, and two states measured with the same sensor error.  The band of
measured states (horizontal) is carried through the curve to the band of values of the equation (vertical).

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
plt.rcParams.update({"font.sans-serif": ["DejaVu Sans", "Arial"], "axes.unicode_minus": False, "font.size": 22,
                     "axes.edgecolor": MUTE, "axes.labelcolor": INK, "text.color": INK, "xtick.color": INK, "ytick.color": INK,
                     "axes.spines.top": False, "axes.spines.right": False, "figure.facecolor": BG, "axes.facecolor": BG,
                     "savefig.facecolor": BG})

f = lambda x: x - x ** 3
slope = lambda x: abs(1 - 3 * x ** 2)

if __name__ == "__main__":
    import sys
    SEED = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    rng = np.random.default_rng(0)
    sigma, A, B, X0 = 0.08, 0.6, 1.45, 0.0
    e = sigma * rng.standard_normal(200000)
    sd = {n: (f(x + e) - f(x)).std() for n, x in (("A", A), ("B", B))}
    for n, x in (("A", A), ("B", B)):
        print("%s: x %.2f  slope %.2f  error sd %.3f  sigma*slope %.3f" % (n, x, slope(x), sd[n], sigma * slope(x)))
    print("ratio %.1f" % (sd["B"] / sd["A"]))

    # what E-SINDy has during the experiment: an ensemble of equations fitted to 10 noisy points
    lib = lambda x: np.stack([np.ones_like(x), x, x ** 2, x ** 3], -1)
    r2 = np.random.default_rng(SEED)
    xt = np.linspace(0.05, 1.7, 10)
    xm, y = xt + sigma * r2.standard_normal(10), f(xt)
    fits = []
    for _ in range(20):
        i = r2.integers(0, 10, 10)
        if len(set(i)) >= 5:
            fits.append(np.linalg.lstsq(lib(xm[i]), y[i], rcond=None)[0])
    mean = np.mean(fits, 0)
    print("mean fit", np.round(mean, 2))
    g = f
    f = lambda x: lib(np.asarray(x, float)) @ mean                 # the bands use the fitted equation, not the truth
    # the existing rule looks at the disagreement of the fits; take B where it equals the one at A
    spread = lambda x: (lib(np.atleast_1d(float(x))) @ np.array(fits).T).std()
    grid = np.linspace(1.33, 1.6, 300)
    B = grid[np.argmin([abs(spread(q) - spread(A)) for q in grid])]
    dfit = lambda x: abs(mean[1] + 2 * mean[2] * x + 3 * mean[3] * x ** 2)
    for n, x in (("A", A), ("B", B)):
        print("%s: x %.2f  disagreement of the fits %.3f  slope of the fit %.2f  noise %.3f  score %.2f"
              % (n, x, spread(x), dfit(x), sigma * dfit(x), (spread(x) / (sigma * dfit(x))) ** 2))

    fig, ax = plt.subplots(figsize=(11.5, 7.6))
    xs = np.linspace(X0, 1.75, 400)
    for c in fits:
        ax.plot(xs, lib(xs) @ c, color=MUTE, lw=1.2, alpha=0.45)
    ax.plot(xm, y, "o", color=INK, ms=6, alpha=0.6)
    for x, c, n in ((A, CA, "A"), (B, CB, "B")):
        lo, hi = x - sigma, x + sigma
        ylo, yhi = sorted((f(np.linspace(lo, hi, 50)).min(), f(np.linspace(lo, hi, 50)).max()))
        ax.fill_between([lo, hi], -4.2, [f(lo), f(hi)], color=c, alpha=0.22, lw=0)           # measured states
        ax.fill_betweenx([ylo, yhi], X0, [x, x], color=c, alpha=0.22, lw=0)                    # values of the equation
        ax.plot([X0, X0], [ylo, yhi], color=c, lw=9, solid_capstyle="butt", clip_on=False)
        ax.plot([lo, hi], [-4.2, -4.2], color=c, lw=9, solid_capstyle="butt", clip_on=False)
        ax.plot(x, f(x), "o", color=c, ms=13, zorder=5)
        ax.errorbar(x, f(x), yerr=2 * spread(x), color=INK, lw=3.5, capsize=9, capthick=3.5, zorder=6)
    ax.plot(xs, f(xs), color=INK, lw=3.5)
    ax.text(A + 0.05, f(A) + 0.5, "A: flat", color=CA, ha="left", fontsize=26, fontweight="bold")
    ax.text(B + 0.1, f(B) + 0.25, "B: steep", color=CB, fontsize=26, fontweight="bold")
    ax.text(0.04, f(A) + 0.42, "small error", color=CA, fontsize=22, va="center", bbox=dict(facecolor=BG, edgecolor="none", alpha=0.8, pad=2))
    ax.text(1.73, 0.95, "grey: the fitted equations\nbars: how much they disagree (±2 sd)", color=MUTE, fontsize=19, ha="right", va="center")
    ax.text(0.04, f(B) + 0.05, "large error", color=CB, fontsize=22, va="center",
            bbox=dict(facecolor=BG, edgecolor="none", alpha=0.8, pad=2))
    ax.text((A + B) / 2, -3.85, "same sensor error", color=INK, fontsize=22, ha="center")
    ax.set_xlim(X0, 1.75); ax.set_ylim(-4.2, 1.2)
    ax.set_xlabel("measured state  x"); ax.set_ylabel("dx/dt  from the fitted equations")
    ax.set_xticks([]); ax.set_yticks([])
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "final_idea.png"), dpi=150)
    plt.close(fig)
