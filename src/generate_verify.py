"""Transformer proposes, probabilistic model verifies (passive, one noisy trajectory of 100 points).

A pretrained ODEFormer (d'Ascoli et al.) returns a beam of candidate equations.  Each candidate's
structure (its monomials that exist in the library) is scored, per equation, with the Gaussian
likelihood of our noise model, Cov(r) = sigma^2 J J^T:

    BIC(S) = n log(RSS_w / n) + log det(J J^T) + |S| log n,     rows whitened at the fit on S

and competes with the structure found by our own identification.  Arms, all on the same data:
  ours        whitening + significance test (as in compare_pretrained.py)
  odeformer   top beam candidate
  beam-best   best of the ODEFormer beam by our BIC                (transformer generates, we verify)
  combined    best of {ours} + beam by our BIC

    python src/generate_verify.py ODEFORMER_PKG_DIR ODEFORMER_WEIGHTS [n_seeds] [out.json]
"""
import json
import sys
import time
import zlib
from multiprocessing import Pool

import numpy as np

import compare_pretrained as cp
import noise_aware as na

TOP = 10


def bic(A, b, dA, dB, S, passes=3):
    """Whitened BIC of one equation restricted to support S (rows of one trajectory: one block)."""
    n = len(b)
    if not len(S):
        return n * np.log(b @ b / n + 1e-300)
    xi = np.linalg.lstsq(A[:, S], b, rcond=None)[0]
    for _ in range(passes):
        J = dB - (dA[:, S, :] * xi[:, None]).sum(-2)
        cov = J @ J.T
        L = np.linalg.cholesky(cov + (1e-3 * np.mean(np.diag(cov)) + 1e-300) * np.eye(n))
        Aw, bw = np.linalg.solve(L, A[:, S]), np.linalg.solve(L, b)
        xi = np.linalg.lstsq(Aw, bw, rcond=None)[0]
    r = bw - Aw @ xi
    return n * np.log(r @ r / n + 1e-300) + 2 * np.log(np.diag(L)).sum() + len(S) * np.log(n)


def trial(args):
    system, noise, seed = args
    s, Yn = cp.data(system, noise, seed)
    lib, d = s["lib"], s["lib"].d
    rng = np.random.default_rng([seed, zlib.crc32(b"ours")])
    A, B, dA, dB = na.flat(na.integral_rows(lib, Yn[None], s["dt"], 1))
    ours = [frozenset(lib.names[j] for j in e["support"]) for e in na.identify((A, B, dA, dB), rng, 0.2, True, True, block=cp.N_POINTS - 1)]
    reg = cp._REG["reg"]
    beam = []
    try:
        reg.fit(np.arange(cp.N_POINTS) * s["dt"], Yn)
        for cand in reg.predictions[0][:TOP]:
            eqs = cand.infix().split("|")
            if len(eqs) == d:
                beam.append([cp.monomials(e, d, ["x", "y", "z"]) for e in eqs])
    except Exception:
        pass
    truth = cp.true_terms(s)
    in_lib = lambda f: frozenset(t for t in f if t in lib.names)
    idx = lambda f: np.array(sorted(lib.names.index(t) for t in f), int)

    def best(pools):                       # per equation: the candidate structure with the lowest BIC
        return [min(pool, key=lambda f: bic(A, B[:, c], dA, dB[:, c], idx(f))) for c, pool in enumerate(pools)]

    beam_pools = [list({in_lib(cand[c]) for cand in beam}) for c in range(d)] if beam else None
    out = dict(system=system, noise=noise, seed=seed, n_beam=len(beam),
               ours=ours == truth,
               odeformer=bool(beam) and beam[0] == truth,
               truth_in_beam=bool(beam) and all(truth[c] in beam_pools[c] for c in range(d)),
               beam_best=bool(beam) and best(beam_pools) == truth,
               combined=best([[ours[c]] + (beam_pools[c] if beam else []) for c in range(d)]) == truth)
    return out


if __name__ == "__main__":
    pkg, weights = sys.argv[1], sys.argv[2]
    n = int(sys.argv[3]) if len(sys.argv) > 3 else 32
    out = sys.argv[4] if len(sys.argv) > 4 else "results/generate_verify.json"
    t0 = time.time()
    with Pool(4, initializer=cp.init_odeformer, initargs=(pkg, weights)) as pool:
        R = pool.map(trial, [(s, nz, sd) for s in cp.SYSTEMS for nz in cp.NOISES for sd in range(n)], chunksize=1)
    json.dump(R, open(out, "w"))
    print(f"{len(R)} trials in {time.time() - t0:.0f}s")
    keys = ["ours", "odeformer", "truth_in_beam", "beam_best", "combined"]
    print(f"\nexact structure from one trajectory of {cp.N_POINTS} noisy points (% of {n} seeds)")
    print(f"{'system':12s}{'noise':>6s}" + "".join(f"{k:>15s}" for k in keys))
    for s in cp.SYSTEMS:
        for nz in cp.NOISES:
            rs = [t for t in R if (t["system"], t["noise"]) == (s, nz)]
            print(f"{s:12s}{int(nz * 100):5d}%" + "".join(f"{100 * np.mean([t[k] for t in rs]):15.1f}" for k in keys))
    print(f"{'mean':18s}" + "".join(f"{100 * np.mean([t[k] for t in R]):15.1f}" for k in keys))
