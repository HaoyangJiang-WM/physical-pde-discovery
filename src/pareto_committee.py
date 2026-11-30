"""Does the noise bias of disagreement-based acquisition also hit a different kind of proposer?

Proposer: multi-gene genetic-programming symbolic regression (no SINDy, no fixed library).  An
individual is a set of gene trees over {+, x, state variables}; its prediction is the least-squares
combination of its genes.  The Pareto front (complexity vs error) is the committee, as in
query-by-committee active symbolic regression (Haut, Banzhaf & Punch 2023).

Protocol: the point protocol of Active E-SINDy (20 noisy states, then +1 of 200 candidates, to 100;
state noisy, derivative exact).  Arms:
  random     reference
  qbc        committee disagreement: std of the committee's predictions at the candidate
  qbc_w      the same disagreement divided by the predicted local noise  sigma |grad f(x)|  of the
             selected model (our noise formula; sigma cancels)
  qbc_ww     qbc_w, and the regression fitness is weighted by the same noise model
  iopt_w     I-optimal design on the union of the committee's genes, rows whitened by the local noise
  iopt_ww    iopt_w, and the regression fitness is weighted by the same noise model

    python src/pareto_committee.py [n_seeds] [systems] [noises] [arms] [out.json]
"""
import json
import sys
import time
import zlib
from multiprocessing import Pool

import numpy as np

import experiments as ex

ARMS = ["random", "qbc", "qbc_w", "qbc_ww"]
MAX_GENES, MAX_DEPTH, POP, GENS = 6, 3, 100, 10


# ----------------------------------------------------------------- gene trees
def rand_tree(rng, d, depth):
    if depth == 0 or rng.random() < 0.35:
        return int(rng.integers(d))
    return ("*" if rng.random() < 0.7 else "+", rand_tree(rng, d, depth - 1), rand_tree(rng, d, depth - 1))


def size(t):
    return 1 if isinstance(t, int) else 1 + size(t[1]) + size(t[2])


def value(t, X):
    if isinstance(t, int):
        return X[:, t]
    a, b = value(t[1], X), value(t[2], X)
    return a * b if t[0] == "*" else a + b


def poly(t, d):
    """Tree -> polynomial {exponent tuple: coefficient}."""
    if isinstance(t, int):
        return {tuple(int(i == t) for i in range(d)): 1.0}
    a, b = poly(t[1], d), poly(t[2], d)
    out = {}
    if t[0] == "+":
        for p in (a, b):
            for k, v in p.items():
                out[k] = out.get(k, 0.0) + v
    else:
        for k1, v1 in a.items():
            for k2, v2 in b.items():
                k = tuple(i + j for i, j in zip(k1, k2))
                out[k] = out.get(k, 0.0) + v1 * v2
    return out


def mutate(rng, genes, d):
    genes = list(genes)
    r = rng.random()
    if r < 0.3 and len(genes) < MAX_GENES:
        genes.append(rand_tree(rng, d, MAX_DEPTH))
    elif r < 0.5 and len(genes) > 1:
        genes.pop(int(rng.integers(len(genes))))
    else:
        genes[int(rng.integers(len(genes)))] = rand_tree(rng, d, MAX_DEPTH)
    return tuple(sorted(set(genes), key=repr))


def cross(rng, a, b):
    pool = list(set(a) | set(b))
    k = int(rng.integers(1, min(MAX_GENES, len(pool)) + 1))
    return tuple(sorted((pool[i] for i in rng.choice(len(pool), k, replace=False)), key=repr))


class Model:
    def __init__(self, genes, X, y, w):
        self.genes, self.d = genes, X.shape[1]
        F = np.stack([value(g, X) for g in genes], 1)
        self.w = np.linalg.lstsq(F * w[:, None], y * w, rcond=None)[0]
        self.mse = float(np.mean((w * (y - F @ self.w)) ** 2))
        self.size = sum(size(g) for g in genes) + len(genes)

    def predict(self, X):
        return np.stack([value(g, X) for g in self.genes], 1) @ self.w

    def terms(self):
        out = {}
        for g, c in zip(self.genes, self.w):
            for k, v in poly(g, self.d).items():
                out[k] = out.get(k, 0.0) + c * v
        return out

    def grad_norm(self, X):
        T = self.terms()
        g = np.zeros_like(X)
        for k, c in T.items():
            for i in range(self.d):
                if k[i]:
                    e = np.array(k); e[i] -= 1
                    g[:, i] += c * k[i] * np.prod(X ** e, axis=1)
        return np.linalg.norm(g, axis=1)


def front(models):
    """Pareto front: for each complexity, the best error, kept only if it improves on all simpler ones."""
    best = {}
    for m in models:
        if np.isfinite(m.mse) and (m.size not in best or m.mse < best[m.size].mse):
            best[m.size] = m
    out, lo = [], np.inf
    for s in sorted(best):
        if best[s].mse < lo * (1 - 1e-9):
            out.append(best[s]); lo = best[s].mse
    return out


def evolve(rng, X, y, w, seeds):
    d = X.shape[1]
    make = lambda genes: Model(genes, X, y, w)
    pop = {g: make(g) for g in seeds}
    while len(pop) < POP:
        g = tuple(sorted({rand_tree(rng, d, MAX_DEPTH) for _ in range(int(rng.integers(1, 4)))}, key=repr))
        pop.setdefault(g, make(g))
    for _ in range(GENS):
        ms = list(pop.values())
        for _ in range(POP):
            a, b = (min((ms[i] for i in rng.integers(len(ms), size=3)), key=lambda m: m.mse) for _ in range(2))
            g = cross(rng, a.genes, b.genes) if rng.random() < 0.4 else mutate(rng, a.genes, d)
            if g and g not in pop:
                pop[g] = make(g)
        ms = list(pop.values())
        keep = front(ms)
        rest = sorted((m for m in ms if m not in keep), key=lambda m: m.mse)[: POP - len(keep)]
        pop = {m.genes: m for m in keep + rest}
    return front(list(pop.values()))


def select(committee, n):
    """The committee member reported as 'the' equation: lowest BIC."""
    return min(committee, key=lambda m: n * np.log(m.mse + 1e-300) + len(m.genes) * np.log(n))


# ------------------------------------------------------------------ one trial
def trial(args):
    system, noise, arm, seed = args
    env = np.random.default_rng([seed, 0])
    rng = np.random.default_rng([seed, zlib.crc32(arm.encode())])
    prob = ex.Points(env, system, noise)
    d = prob.lib.d
    truth = [{tuple(int((prob.lib.idx[j] == i + 1).sum()) for i in range(d)) for j in np.nonzero(prob.C[:, c])[0]} for c in range(d)]
    test = np.random.default_rng([seed, 99])
    Xt = prob.lo + (prob.hi - prob.lo) * test.random((2000, d)); Yt = prob.lib(Xt) @ prob.C
    gtrue = lambda X: np.sqrt(sum(np.linalg.norm(np.einsum("npd,p->nd", prob.lib.grad(X), prob.C[:, c]), axis=1) ** 2 for c in range(d)))
    A, B, _, _ = prob.initial()
    X, Y = A[:, :d], B
    seeds = [[] for _ in range(d)]
    w = [np.ones(len(X)) for _ in range(d)]
    log, picked_noise, edge = [], [], []
    for step in range(prob.n_steps + 1):
        coms, sel = [], []
        for c in range(d):
            com = evolve(rng, X, Y[:, c], w[c], seeds[c])
            if arm in ("qbc_ww", "iopt_ww"):                                    # one reweighting pass with the selected model's noise
                g = select(com, len(X)).grad_norm(X)
                w[c] = 1.0 / np.sqrt(g ** 2 + 1e-3 * np.mean(g ** 2) + 1e-300)
                w[c] = w[c] / np.sqrt(np.mean(w[c] ** 2))
                com = evolve(rng, X, Y[:, c], w[c], [m.genes for m in com])
            seeds[c] = [m.genes for m in com]
            coms.append(com); sel.append(select(com, len(X)))
        n = len(X)
        if n % 10 == 0:
            sup = []
            for m in sel:
                T = m.terms(); top = max([abs(v) for v in T.values()] + [1e-300])
                sup.append({k for k, v in T.items() if abs(v) > 1e-6 * top})
            pred = np.stack([m.predict(Xt) for m in sel], 1)
            log.append(dict(n=n, exact=sup == truth, extra=sum(len(s - t) for s, t in zip(sup, truth)),
                            missing=sum(len(t - s) for s, t in zip(sup, truth)),
                            nmse=float(np.mean((pred - Yt) ** 2) / np.mean(Yt ** 2))))
        if step == prob.n_steps:
            break
        _, idx = prob.candidates(None)
        Xc = prob.X
        if arm == "random":
            k = int(rng.integers(len(idx)))
        elif arm.startswith("iopt"):                              # I-optimal on the committee's genes, rows whitened by the local noise
            score = np.zeros(len(Xc))
            for c in range(d):
                genes = sorted({g for m in coms[c] for g in m.genes}, key=repr)
                gd, gc = sel[c].grad_norm(X), sel[c].grad_norm(Xc)
                floor = 1e-3 * np.mean(gd ** 2) + 1e-300
                Fd = np.stack([value(g, X) for g in genes], 1) / np.sqrt(gd ** 2 + floor)[:, None]
                Fc = np.stack([value(g, Xc) for g in genes], 1) / np.sqrt(gc ** 2 + floor)[:, None]
                nrm = np.sqrt((Fd ** 2).sum(0)) + 1e-300
                Fd, Fc = Fd / nrm, Fc / nrm
                Gi = np.linalg.inv(Fd.T @ Fd + 1e-6 * np.eye(len(genes)))
                U = Fc @ Gi
                score += np.einsum("ap,pq,aq->a", U, Fc.T @ Fc / len(Fc), U) / (1.0 + np.einsum("ap,ap->a", U, Fc))
            k = int(np.argmax(np.nan_to_num(score, nan=-np.inf)))
        else:
            score = np.zeros(len(Xc))
            for c in range(d):
                dis = np.std(np.stack([m.predict(Xc) for m in coms[c]]), 0) if len(coms[c]) > 1 else np.zeros(len(Xc))
                if arm != "qbc":
                    g = sel[c].grad_norm(Xc)
                    dis = dis / np.sqrt(g ** 2 + 1e-3 * np.mean(g ** 2) + 1e-300)
                score += dis / (np.mean(dis) + 1e-300)
            k = int(np.argmax(np.nan_to_num(score, nan=-np.inf)))
        picked_noise.append(float(gtrue(Xc[k:k + 1])[0] / np.mean(gtrue(Xc))))      # diagnostic only (uses the true model)
        edge.append(bool((np.abs((Xc[k] - (prob.lo + prob.hi) / 2) / ((prob.hi - prob.lo) / 2)) > 0.9).any()))
        a, b, _, _ = prob.measure(idx[k])
        X, Y = np.concatenate([X, a[:, :d]]), np.concatenate([Y, b])
        w = [np.concatenate([wc, [1.0]]) for wc in w]
    return dict(protocol="pareto", system=system, noise=noise, arm=arm, seed=seed, log=log,
                picked_noise=float(np.mean(picked_noise)), edge=float(np.mean(edge)))


if __name__ == "__main__":
    arg = lambda i, dflt: sys.argv[i] if len(sys.argv) > i and sys.argv[i] != "-" else dflt
    n = int(arg(1, "32"))
    systems = arg(2, "lorenz,vanderpol,hopf,lotka").split(",")
    noises = [float(v) for v in arg(3, "0.1,0.2").split(",")]
    arms = arg(4, ",".join(ARMS)).split(",")
    out = arg(5, "results/pareto_committee.json")
    jobs = [(s, nz, a, sd) for s in systems for nz in noises for a in arms for sd in range(n)]
    t0 = time.time()
    with Pool() as pool:
        R = pool.map(trial, jobs, chunksize=1)
    json.dump(R, open(out, "w"))
    print(f"{len(jobs)} trials in {time.time() - t0:.0f}s")
    print(f"\n{'system':10s}{'noise':>6s}  " + "".join(f"{a:>26s}" for a in arms))
    print(" " * 18 + "".join(f"{'exact% / nmse / noise / edge':>26s}" for _ in arms))
    for s in systems:
        for nz in noises:
            row = ""
            for a in arms:
                rs = [r for r in R if (r["system"], r["noise"], r["arm"]) == (s, nz, a)]
                row += f"{100 * np.mean([[l['exact'] for l in r['log']] for r in rs]):9.1f} /{np.median([r['log'][-1]['nmse'] for r in rs]):8.1e} /{np.mean([r['picked_noise'] for r in rs]):5.2f} /{np.mean([r['edge'] for r in rs]):5.2f}"
            print(f"{s:10s}{int(nz * 100):5d}%  {row}")
    ex.show(R)
