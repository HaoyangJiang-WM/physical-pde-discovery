"""Where space filling puts points as d grows: distance from the centre of the box, and the D-optimal
(leverage) value of its picks for a degree-2 polynomial library, against random and D-optimal picks.

Box [-1, 1]^d, 10 random initial points, 11 picks each from 200 fresh random candidates (the paper's
protocol, without noise).  Reported: mean normalised distance of the picks from the centre (1 = vertex
direction at full radius sqrt(d)) and log det of the information matrix of the 21 points.

    python src/vertex.py   ->  results/vertex.json
"""
import itertools
import json

import numpy as np


def lib(X, deg=2):
    d = X.shape[-1]
    cols = [np.ones(len(X))]
    for k in range(1, deg + 1):
        for c in itertools.combinations_with_replacement(range(d), k):
            cols.append(np.prod(X[:, c], 1))
    return np.stack(cols, 1)


def run(d, rule, rng):
    M = rng.uniform(-1, 1, (10, d))
    picks = []
    for _ in range(11):
        C = rng.uniform(-1, 1, (200, d))
        if rule == "random":
            i = 0
        elif rule == "maxmin":
            i = np.argmax(np.sqrt(((C[:, None] - M[None]) ** 2).sum(-1)).min(1))
        else:
            A = lib(M); G = A.T @ A + 1e-6 * np.eye(A.shape[1]); a = lib(C)
            i = np.argmax(np.einsum("np,pq,nq->n", a, np.linalg.inv(G), a))
        picks.append(C[i]); M = np.vstack([M, C[i]])
    A = lib(M)
    return np.mean(np.linalg.norm(picks, axis=1)) / np.sqrt(d), np.linalg.slogdet(A.T @ A + 1e-9 * np.eye(A.shape[1]))[1]


out = []
for d in (1, 2, 3, 4, 5, 6):
    row = dict(d=d)
    for rule in ("random", "maxmin", "dopt"):
        r = np.array([run(d, rule, np.random.default_rng(s)) for s in range(200)])
        row[rule] = dict(radius=float(r[:, 0].mean()), logdet=float(r[:, 1].mean()))
    out.append(row)
    print(d, {k: (round(v["radius"], 2), round(v["logdet"], 1)) for k, v in row.items() if k != "d"})
json.dump(out, open("../results/vertex.json", "w"), indent=1)
