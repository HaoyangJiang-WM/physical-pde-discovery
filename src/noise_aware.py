"""Noise-aware E-SINDy: identification and experiment selection from one noise model.

A regression row is  r = b - a . xi,  where a (library features) and b (target)
are computed from noisy measurements m = m_true + sigma * eps.  To first order

    Cov(r) = sigma^2 * J J^T,      J = d r / d m = db/dm - (da/dm) xi

so the noise of a row depends on where it was measured and on the equation
itself, and rows that share measurements are correlated.  E-SINDy and the acquisition scores built on it assume it is constant.
Three consequences, all from this one formula:

  estimation   whiten the rows with this covariance       (`whiten`)
  selection    with correct weights the standard errors are valid, so a term
               must also be distinguishable from zero    (`stlsq(test=True)`)
  acquisition  measure where the model's prediction variance over the experimental
               range drops most, rows noise-whitened     (`prediction_score`, I-optimal)

Rows are passed as a tuple (A [n, p], B [n, d], dA [n, p, M] | None, dB [n, d, M] | None);
dA = None means the features are noise-free (weights 1), dB = None means the
targets are.  Candidate experiments carry extra leading axes [Na, m, ...]: each
candidate would add m rows.  Nothing here uses the true system or a candidate's label.
"""
import itertools
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np


# ----------------------------------------------------------------- library
class PolyLibrary:
    """Monomials of total degree 1..degree in d variables (no constant, as in
    the official Active E-SINDy code)."""

    def __init__(self, d, degree, names):
        combos = [c for k in range(1, degree + 1)
                  for c in itertools.combinations_with_replacement(range(d), k)]
        self.d, self.p = d, len(combos)
        self.idx = np.zeros((self.p, degree), dtype=int)       # 0 -> factor 1
        for j, c in enumerate(combos):
            self.idx[j, : len(c)] = np.array(c, dtype=int) + 1
        self.names = ["*".join(names[i] for i in c) for c in combos]

    def _factors(self, X):
        X1 = np.concatenate([np.ones(X.shape[:-1] + (1,)), X], axis=-1)
        return [X1[..., self.idx[:, s]] for s in range(self.idx.shape[1])]

    def __call__(self, X):
        return np.prod(self._factors(X), axis=0)

    def grad(self, X):
        """d Theta / d x : [..., p, d]."""
        cols = self._factors(X)
        out = np.zeros(X.shape[:-1] + (self.p, self.d))
        for s in range(len(cols)):
            rest = np.prod([c for t, c in enumerate(cols) if t != s], axis=0)
            for k in range(self.d):
                out[..., k] += rest * (self.idx[:, s] == k + 1)
        return out


def simulate(lib, C, x0, h, n_steps, every, lo, hi):
    """RK4 of dx/dt = Theta(x) C from x0 [B, d] -> [B, n_steps / every + 1, d]."""
    f = lambda x: lib(x) @ C
    x = np.clip(x0, lo, hi)
    out = [x]
    with np.errstate(all="ignore"):          # a diverging model is clipped to the box
        for s in range(n_steps):
            k1 = f(x)
            k2 = f(x + 0.5 * h * k1)
            k3 = f(x + 0.5 * h * k2)
            k4 = f(x + h * k3)
            x = np.clip(np.nan_to_num(x + h / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)), lo, hi)
            if (s + 1) % every == 0:
                out.append(x)
    return np.stack(out, axis=1)


# ------------------------------------------------------------------- rows
def stack(*rows):
    return tuple(None if parts[0] is None else np.concatenate(parts) for parts in zip(*rows))


def flat(rows, lead=2):
    return tuple(None if x is None else x.reshape((-1,) + x.shape[lead:]) for x in rows)


def integral_rows(lib, Y, dt, window):
    """Trajectories Y [E, n, d] -> rows [E, n - w, ...] of the integral form
    x(t + w dt) - x(t) = int Theta(x) dt . xi  (trapezoid), with their Jacobians
    w.r.t. all n * d measured states of the trajectory."""
    E, n, d = Y.shape
    K, q = n - window, dt * np.r_[0.5, np.ones(window - 1), 0.5]
    th, gr = lib(Y), lib.grad(Y)
    A, dA, dB = np.zeros((E, K, lib.p)), np.zeros((E, K, lib.p, n, d)), np.zeros((K, d, n, d))
    for k in range(K):
        A[:, k] = np.einsum("j,ejp->ep", q, th[:, k:k + window + 1])
        dA[:, k, :, k:k + window + 1] = (q[:, None, None] * gr[:, k:k + window + 1]).transpose(0, 2, 1, 3)
        dB[k, np.arange(d), k + window, np.arange(d)], dB[k, np.arange(d), k, np.arange(d)] = 1.0, -1.0
    return (A, Y[:, window:] - Y[:, :-window], dA.reshape(E, K, lib.p, -1),
            np.broadcast_to(dB.reshape(K, d, -1), (E, K, d, n * d)))


# ------------------------------------------------------------ noise model
def whiten(A, b, dA, dB, e):
    """Rows of one experiment share measurements, so their residuals have
    covariance sigma^2 J J^T with J = dr/dm = dB - dA . xi  [..., K, M].
    Returns L^-1 A (and L^-1 b), L L^T = J J^T: rows with unit, uncorrelated
    noise.  For a single row this is division by |dr/dm|."""
    if dA is None or not len(e["support"]):
        return A, b
    J = -(dA[..., e["support"], :] * e["xi"][:, None]).sum(-2)
    J = J if dB is None else J + dB
    cov = J @ np.swapaxes(J, -1, -2)
    floor = e.get("floor") or 1e-3 * np.mean(np.diagonal(cov, axis1=-2, axis2=-1)) + 1e-300
    e["floor"] = floor
    L = np.linalg.cholesky(cov + floor * np.eye(cov.shape[-1]))
    return np.linalg.solve(L, A), None if b is None else np.linalg.solve(L, b[..., None])[..., 0]


def laplacian(lib, X, h):
    """Sum of the second derivatives of every library column with respect to the state, [..., p]
    (central differences with steps h [d])."""
    E, A0 = np.diag(h), lib(X)
    return sum((lib(X + E[k]) - 2 * A0 + lib(X - E[k])) / h[k] ** 2 for k in range(len(h)))


# --------------------------------------------------------- identification
def stlsq(A, b, lam, test):
    """Sequential thresholding: drop every term with |xi| < lam.  With `test`,
    then also drop the least significant term while its t^2 < log n (the BIC
    rule for one coefficient): a term must be large *and* distinguishable from 0."""
    n, p = A.shape
    S = np.arange(p)
    xi = np.zeros(0)
    while len(S):
        G = np.linalg.pinv(A[:, S].T @ A[:, S])
        xi = G @ (A[:, S].T @ b)
        small = np.abs(xi) < lam
        if not small.any() and test:
            s2 = np.sum((A[:, S] @ xi - b) ** 2) / max(n - len(S), 1)
            t2 = xi ** 2 / (s2 * np.diag(G) + 1e-300)
            small[np.argmin(t2)] = t2.min() < np.log(n)
        if not small.any():
            break
        S = S[~small]
    out = np.zeros(p)
    out[S] = xi[: len(S)]
    return out


def sbl(A, b, lam, iters=300):
    """ARD / relevance-vector regression (Tipping 2001) as used by Zhang & Lin (2018), followed by
    thresholding of the posterior mean at lam and re-running on the kept terms."""
    n, p = A.shape
    keep = np.arange(p)
    mu = np.zeros(p)
    for _ in range(5):
        if not len(keep):
            break
        X = A[:, keep]; s = np.linalg.norm(X, axis=0) + 1e-300; X = X / s
        alpha = np.ones(len(keep)); beta = 1.0 / (np.var(b) + 1e-300) * 100
        active = np.ones(len(keep), bool)
        for _ in range(iters):
            Xa = X[:, active]
            Sig = np.linalg.inv(beta * Xa.T @ Xa + np.diag(alpha[active]))
            m_ = beta * Sig @ Xa.T @ b
            gam = 1 - alpha[active] * np.diag(Sig)
            alpha_new = gam / (m_ ** 2 + 1e-300)
            beta = (n - gam.sum()) / (np.sum((b - Xa @ m_) ** 2) + 1e-300)
            a = alpha.copy(); a[active] = alpha_new
            converged = np.max(np.abs(np.log(a[active] + 1e-300) - np.log(alpha[active] + 1e-300))) < 1e-3
            alpha = a
            active = active & (alpha < 1e6)
            if not active.any() or converged:
                break
        mu_s = np.zeros(len(keep))
        if active.any():
            Xa = X[:, active]
            Sig = np.linalg.inv(beta * Xa.T @ Xa + np.diag(alpha[active]))
            mu_s[active] = beta * Sig @ Xa.T @ b
        coef = mu_s / s
        new_keep = keep[(coef != 0) & (np.abs(coef) >= lam)]
        mu = np.zeros(p); mu[keep] = coef
        if len(new_keep) == len(keep):
            break
        keep = new_keep
        mu = np.zeros(p)
        if len(keep):
            mu[keep] = np.linalg.lstsq(A[:, keep], b, rcond=None)[0]
    mu[np.abs(mu) < lam] = 0
    return mu


def esindy(A, b, rng, lam, test, n_lib=100, n_data=100, lib_frac=0.9, lib_tol=0.4, inc_tol=0.6, solver="stlsq"):
    """E-SINDy double bagging (Fasel et al. 2022).  Returns (support, mean
    coefficients on it, ensemble [n_data, p]).  `solver` is the sparse regression inside each
    bag: "stlsq" (thresholding, plus the t-test if `test`) or "ard" (sparse Bayesian learning)."""
    n, p = A.shape
    fit = (lambda A_, b_: sbl(A_, b_, lam, iters=50)) if solver == "ard" else (lambda A_, b_: stlsq(A_, b_, lam, test))
    hits, drawn = np.zeros(p), np.zeros(p)
    for _ in range(n_lib):
        cols = rng.choice(p, int(lib_frac * p), replace=False)
        drawn[cols] += 1
        hits[cols] += fit(A[:, cols], b) != 0
    keep = np.nonzero(hits / np.maximum(drawn, 1) >= lib_tol)[0]
    ens = np.zeros((n_data, p))
    for k in range(n_data if len(keep) else 0):
        rows = rng.integers(0, n, n)
        ens[k, keep] = fit(A[rows][:, keep], b[rows])
    S = np.nonzero((ens != 0).mean(0) >= inc_tol)[0] if len(keep) else keep
    return S, ens[:, S].mean(0), ens


def identify(rows, rng, lam, weighted, test, block=1, passes=3, solver="stlsq"):
    """One E-SINDy per equation.  `weighted` re-fits on rows whitened with the
    noise model of the previous estimate (iteratively reweighted least squares);
    `block` = number of rows per experiment."""
    A, B, dA, dB = (None if x is None else x.reshape((-1, block) + x.shape[1:]) for x in rows)
    eqs = []
    for c in range(B.shape[-1]):
        Aw, bw = A, B[..., c]
        for _ in range(passes if weighted and dA is not None else 1):
            S, xi, ens = esindy(Aw.reshape(-1, A.shape[-1]), bw.ravel(), rng, lam, test, solver=solver)
            e = dict(c=c, support=S, xi=xi, ensemble=ens, A=Aw.reshape(-1, A.shape[-1]), b=bw.ravel())
            res = bw.ravel() - e["A"][:, S] @ xi
            e["s2"] = float(res @ res / max(len(res) - len(S), 1))          # with whitened rows: estimate of sigma^2
            e["s2_robust"] = float(np.median(res ** 2) / 0.4549)             # the same from the median (chi-square, 1 d.o.f.)
            if not weighted:
                break
            Aw, bw = whiten(A, B[..., c], dA, None if dB is None else dB[..., c, :], e)
        eqs.append(e)
    return eqs


# ------------------------------------------------------------- acquisition
def whitened(eqs, rows, block=1):
    """Copies of the equations whose data rows are whitened with the noise model of their own
    coefficients.  Lets the I-optimal score be used after an identifier that does not whiten."""
    A, B, dA, dB = (None if x is None else x.reshape((-1, block) + x.shape[1:]) for x in rows)
    out = []
    for e in eqs:
        Aw, _ = whiten(A, B[..., e["c"]], dA, None if dB is None else dB[..., e["c"], :], e)
        out.append(dict(e, A=Aw.reshape(-1, A.shape[-1])))
    return out


def dopt_score(eqs, cand):
    """Baseline from "How Low Can You Go?": D-optimal (leverage) on the raw library features,
    noise-blind, log det(I + A G^-1 A^T) with a unit-information prior diag(G)/n."""
    Aa = cand[0]
    total = 0.0
    for e in eqs:
        G = e["A"].T @ e["A"]
        G = G + np.diag(np.diag(G)) / len(e["A"]) + 1e-300 * np.eye(len(G))
        M = np.eye(Aa.shape[1]) + np.einsum("amp,pq,anq->amn", Aa, np.linalg.inv(G), Aa)
        total = total + np.linalg.slogdet(M)[1]
    return total


def qr_score(eqs, cand):
    """Pivoted QR on the noise-whitened library: the next experiment is the one whose whitened
    rows are least covered by the data, log det(I + A_w G_w^-1 A_w^T) (for one row: the leverage
    a_w G_w^-1 a_w^T).  No prior and no tuning; invariant to the scaling of the library columns."""
    Aa, _, dAa, dBa = cand
    total = 0.0
    for e in eqs:
        Aw, _ = whiten(Aa, None, dAa, None if dBa is None else dBa[..., e["c"], :], e)
        G = e["A"].T @ e["A"]
        d = np.sqrt(np.diag(G)); d[d <= 1e-12 * max(d.max(), 1e-300)] = 1.0
        Gi = np.linalg.inv(G / np.outer(d, d) + 1e-6 * np.eye(len(G)))
        As = Aw / d
        bad = ~np.isfinite(As).all((1, 2)) | (np.abs(np.nan_to_num(As)).max((1, 2)) > 1e100)
        As[bad] = 0.0
        M = np.eye(As.shape[1]) + np.einsum("amp,pq,anq->amn", As, Gi, As)
        bad = bad | ~np.isfinite(M).all((1, 2))
        M[bad] = np.eye(As.shape[1])
        total = total + np.where(bad, -np.inf, np.linalg.slogdet(M)[1])
    return total


def ensemble_score(eqs, cand, mix=True, whitened_rows=None):
    """Whitened leverage with the E-SINDy ensemble's coefficient covariance as the uncertainty:

        log det(I + A_w M A_w^T),   M = Cov(ensemble) / s^2  (+ G_w^-1 / p  if `mix`)

    For one row, a_w Cov a_w^T is the ensemble variance of the prediction divided by the noise variance
    of a measurement there.  The G_w^-1 / p part keeps some weight on directions every member has dropped.
    `whitened_rows` = candidate rows already whitened per equation (exact noise model); otherwise
    they are whitened here with the first-order model."""
    Aa, _, dAa, dBa = cand
    total = 0.0
    for k, e in enumerate(eqs):
        Aw = whitened_rows[k] if whitened_rows is not None else whiten(Aa, None, dAa, None if dBa is None else dBa[..., e["c"], :], e)[0]
        G = e["A"].T @ e["A"]
        d = np.sqrt(np.diag(G)); d[d <= 1e-12 * max(d.max(), 1e-300)] = 1.0
        s2 = e.get("s2_whitened", e.get("s2", 1.0)) or 1.0
        M = np.cov(e["ensemble"].T) * np.outer(d, d) / s2 if len(e["ensemble"]) > 1 else np.zeros_like(G)
        if mix:
            M = M + np.linalg.inv(G / np.outer(d, d) + 1e-6 * np.eye(len(G))) / len(G)
        As = Aw / d
        bad = ~np.isfinite(As).all((1, 2)) | (np.abs(np.nan_to_num(As)).max((1, 2)) > 1e100)
        As[bad] = 0.0
        K = np.eye(As.shape[1]) + np.einsum("amp,pq,anq->amn", As, M, As)
        bad = bad | ~np.isfinite(K).all((1, 2))
        K[bad] = np.eye(As.shape[1])
        total = total + np.where(bad, -np.inf, np.linalg.slogdet(K)[1])
    return total


def structure_score(eqs, cand, whitened_rows=None):
    """Selection aimed at the structure.  The identifier keeps a term when t_j^2 >= log n (BIC).  The same
    statistic, from the full-library whitened least squares, gives the probability that term j belongs,
    q_j = 1 / (1 + exp(-(t_j^2 - log n) / 2)), for every library term, kept or dropped.  A term is undecided
    when q_j (1 - q_j) is large.  The score is the relative drop in the variance of each coefficient,
    weighted by how undecided the term is:

        sum_j q_j (1 - q_j) * (G^-1 a_w)_j^2 / ([G^-1]_jj (1 + a_w G^-1 a_w^T)).

    Decided terms, present or absent, get no budget; with too few data every term is undecided alike and
    the score falls back to a design on the whole library.  Single-row experiments only."""
    Aa, _, dAa, dBa = cand
    total = 0.0
    for k, e in enumerate(eqs):
        Aw = whitened_rows[k] if whitened_rows is not None else whiten(Aa, None, dAa, None if dBa is None else dBa[..., e["c"], :], e)[0]
        A, b = e["A"], e["b"]
        n = len(A)
        G = A.T @ A
        d = np.sqrt(np.diag(G)); d[d <= 1e-12 * max(d.max(), 1e-300)] = 1.0
        Gi = np.linalg.inv(G / np.outer(d, d) + 1e-6 * np.eye(len(G)))
        xi = Gi @ ((A / d).T @ b)
        s2 = e.get("s2_whitened") or max(float(np.sum((b - (A / d) @ xi) ** 2)) / max(n - len(G), 1), 1e-300)
        t2 = xi ** 2 / (s2 * np.diag(Gi))
        q = 1.0 / (1.0 + np.exp(np.clip(-(t2 - np.log(n)) / 2, -50, 50)))
        w = q * (1 - q)
        As = (Aw / d)[:, 0, :]
        U = As @ Gi
        h = np.einsum("ap,ap->a", U, As)
        val = (U ** 2 / np.diag(Gi)) @ w / (1 + np.maximum(h, 0))
        total = total + np.where(np.isfinite(val), val, -np.inf)
    return total


def support_score(eqs, cand, truth, whitened_rows=None):
    """DIAGNOSTIC ONLY (uses the true equation): whitened leverage restricted to the columns of the true
    support of each equation.  It shows how much a rule could gain by spending the budget only on the terms
    that matter, if it knew which they are."""
    Aa, _, dAa, dBa = cand
    total = 0.0
    for k, e in enumerate(eqs):
        Aw = whitened_rows[k] if whitened_rows is not None else whiten(Aa, None, dAa, None if dBa is None else dBa[..., e["c"], :], e)[0]
        S = np.nonzero(truth[:, e["c"]])[0]
        A = e["A"][:, S]
        G = A.T @ A
        d = np.sqrt(np.diag(G)); d[d <= 1e-12 * max(d.max(), 1e-300)] = 1.0
        Gi = np.linalg.inv(G / np.outer(d, d) + 1e-6 * np.eye(len(G)))
        As = (Aw[:, :, S] / d)
        K = np.eye(As.shape[1]) + np.einsum("amp,pq,anq->amn", As, Gi, As)
        ok = np.isfinite(K).all((1, 2))
        K[~ok] = np.eye(As.shape[1])
        total = total + np.where(ok, np.linalg.slogdet(K)[1], -np.inf)
    return total


def design_score(eqs, cand, uncertainty="lsq", criterion="qr", whitened_rows=None):
    """Selection score  with a choice of coefficient uncertainty M and of criterion.

        uncertainty  "lsq": M = G_w^-1                       (least squares on the whole library)
                     "ens": M = Cov(ensemble) / s^2 + G_w^-1 / p
        criterion    "qr":   log det(I + A_w M A_w^T)        (coverage of the candidate itself)
                     "iopt": tr(P [M - (M^-1 + A_w^T A_w)^-1])   (drop of the prediction variance averaged
                             over the candidate pool, P = mean of a_w a_w^T)

    `whitened_rows`: candidate rows already whitened per equation (noise model of exact_noise.py)."""
    Aa, _, dAa, dBa = cand
    total = 0.0
    for k, e in enumerate(eqs):
        Aw = whitened_rows[k] if whitened_rows is not None else whiten(Aa, None, dAa, None if dBa is None else dBa[..., e["c"], :], e)[0]
        G = e["A"].T @ e["A"]
        d = np.sqrt(np.diag(G)); d[d <= 1e-12 * max(d.max(), 1e-300)] = 1.0
        M = np.linalg.inv(G / np.outer(d, d) + 1e-6 * np.eye(len(G)))
        if uncertainty == "ens":
            s2 = e.get("s2_whitened", e.get("s2", 1.0)) or 1.0
            C = np.cov(e["ensemble"].T) * np.outer(d, d) / s2 if len(e["ensemble"]) > 1 else 0.0
            M = C + M / len(G)
        As = Aw / d
        bad = ~np.isfinite(As).all((1, 2)) | (np.abs(np.nan_to_num(As)).max((1, 2)) > 1e100)
        As[bad] = 0.0
        U = As @ M
        K = np.eye(As.shape[1]) + np.einsum("amp,anp->amn", U, As)
        bad = bad | ~np.isfinite(K).all((1, 2)) | ~np.isfinite(U).all((1, 2))
        K[bad] = np.eye(As.shape[1]); U[bad] = 0.0
        if criterion == "qr":
            val = np.linalg.slogdet(K)[1]
        else:
            P = np.einsum("amp,amq->pq", As, As) / max((~bad).sum() * As.shape[1], 1)
            val = np.einsum("amp,amn,anq,qp->a", U, np.linalg.pinv(K), U, P)
        total = total + np.where(bad, -np.inf, val)
    return total


def prediction_score(eqs, cand):
    """I-optimal design: how much a candidate experiment lowers the average variance of the
    model's prediction over the candidate pool (the experimental range),

        tr(P [G^-1 - (G + A_w^T A_w)^-1]),   P = mean of a_w a_w^T over the pool,

    with all rows noise-whitened.  Directions that change no prediction anywhere in the range
    get no weight; it is invariant to how the library columns are scaled, so no prior is needed."""
    Aa, _, dAa, dBa = cand
    total = 0.0
    for e in eqs:
        Aw, _ = whiten(Aa, None, dAa, None if dBa is None else dBa[..., e["c"], :], e)
        G = e["A"].T @ e["A"]
        d = np.sqrt(np.diag(G)); d[d <= 1e-12 * max(d.max(), 1e-300)] = 1.0
        Gi = np.linalg.inv(G / np.outer(d, d) + 1e-6 * np.eye(len(G)))
        As = Aw / d
        bad = ~np.isfinite(As).all((1, 2)) | (np.abs(np.nan_to_num(As)).max((1, 2)) > 1e100)   # e.g. a diverging predicted trajectory
        As[bad] = 0.0
        P = np.einsum("amp,amq->pq", As, As) / max(((~bad).sum()) * As.shape[1], 1)
        U = As @ Gi                                                          # [Na, m, p]
        M = np.eye(As.shape[1]) + np.einsum("amp,anp->amn", U, As)
        bad = bad | ~np.isfinite(M).all((1, 2)) | ~np.isfinite(U).all((1, 2))
        M[bad] = np.eye(As.shape[1]); U[bad] = 0.0
        total = total + np.where(bad, -np.inf, np.einsum("amp,amn,anq,qp->a", U, np.linalg.pinv(M), U, P))
    return total


def variance_score(eqs, cand):
    """Published Active E-SINDy score: ensemble std of the prediction, averaged
    over equations (and over the rows of a candidate)."""
    return np.mean([(cand[0] @ e["ensemble"].T).std(-1).mean(-1) for e in eqs], axis=0)
