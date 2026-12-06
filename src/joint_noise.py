"""All equations together: the residuals of one experiment share the same state error.

A measurement x~ = x + e enters every equation, so the residual vector of one experiment,
    r = Theta(x) Xi - a_bar(x~) Xi        (d equations),
has the d x d covariance
    S(x~) = Xi^T C(x~) Xi,                C = Cov[a(x~ - e)]  (exact_noise.moments)
and to first order S = sigma^2 J J^T with J the Jacobian of f.  exact_noise treats the d diagonal entries
of S as separate equations; here S is used whole.

Identification: generalised least squares across equations (seemingly unrelated regressions).  With
S_i = L_i L_i^T, the whitened rows of experiment i are L_i^-1 b_i = (L_i^-1 kron a_bar_i) vec(Xi): one sparse
regression on d p unknowns, E-SINDy unchanged.  A conservation law (sum of the equations constant)
makes S singular: that combination of the residuals carries no noise.

Selection: the information gain of one experiment about vec(Xi) is
    log det(I + G^-1 (S^-1 kron a a^T)) = log det(I_d + S^-1/2 V S^-1/2),   V = (I kron a)^T G^-1 (I kron a),
the d x d predictive covariance against the d x d noise: v/s^2 with matrices.  For d = 1 it is the score of
exact_noise.qr_score.
"""
import numpy as np

import exact_noise as xn
import noise_aware as na


def _blocks(cov, Xi, floor, diag=False):
    S = np.einsum("pc,npq,qk->nck", Xi, cov, Xi)
    if diag:                                                  # ablation: one pooled regression, equations independent
        S = S * np.eye(S.shape[-1])
    S = S + floor * np.eye(S.shape[-1])
    return np.linalg.cholesky(S)


def _design(mean, L):
    """rows (i, k) and columns vec(Xi) = (term j, equation c) -> index j * d + c."""
    n, p = mean.shape
    d = L.shape[-1]
    Li = np.linalg.inv(L)                                     # [n, d, d]
    A = np.einsum("nkc,nj->nkjc", Li, mean).reshape(n * d, p * d)
    return A, Li


def identify(lib, X, B, rng, lam, sigma2, test=True, passes=3, box=None, diag=False):
    mean, cov = xn.moments(lib, X, np.sqrt(sigma2), box)
    if not (np.isfinite(mean).all() and np.isfinite(cov).all() and np.abs(mean).max() < 1e100):
        raise np.linalg.LinAlgError("non-finite feature moments")
    n, p = mean.shape
    d = B.shape[-1]
    Xi = np.linalg.lstsq(mean, B, rcond=None)[0]              # start: ordinary least squares, all terms
    floor = None
    for _ in range(passes):
        if floor is None:
            s = np.einsum("pc,npq,qc->nc", Xi, cov, Xi)
            floor = 1e-3 * float(np.mean(s)) + 1e-300
        L = _blocks(cov, Xi, floor, diag)
        A, Li = _design(mean, L)
        y = np.einsum("nkc,nc->nk", Li, B).reshape(-1)
        S, coef, ens = na.esindy(A, y, rng, lam, test)
        Xi = np.zeros(p * d)
        Xi[S] = coef
        Xi = Xi.reshape(p, d)
    ens = ens.reshape(len(ens), p, d)
    eqs = []
    for c in range(d):
        sup = np.flatnonzero(Xi[:, c])
        eqs.append(dict(c=c, support=sup, xi=Xi[sup, c], ensemble=ens[:, :, c], sigma2=sigma2, box=box,
                        A=mean, b=B[:, c], s2_robust=float(sigma2)))
    eqs[0]["joint"] = dict(Xi=Xi, G=A.T @ A, floor=floor, diag=diag, mean=mean, cov=cov, ens=ens)
    return eqs


def _gain(a, cov, Xi, G, floor, diag):
    L = _blocks(cov, Xi, floor, diag)
    Aw, _ = _design(a, L)                                      # [N d, p d]
    N, d = len(a), Xi.shape[1]
    dg = np.sqrt(np.diag(G)); dg[dg <= 1e-12 * max(dg.max(), 1e-300)] = 1.0
    Gi = np.linalg.inv(G / np.outer(dg, dg) + 1e-6 * np.eye(len(G)))
    As = (Aw / dg).reshape(N, d, -1)
    M = np.eye(d) + np.einsum("nkp,pq,nlq->nkl", As, Gi, As)
    sign, ld = np.linalg.slogdet(M)
    return np.where((sign > 0) & np.isfinite(ld), ld, -np.inf)


def score(eqs, lib, Xc):
    """log det(I_d + S^-1/2 V S^-1/2) for every candidate state, at the point estimate of Xi."""
    J = eqs[0]["joint"]
    _, cov = xn.moments(lib, Xc, np.sqrt(eqs[0]["sigma2"]), eqs[0]["box"])
    return _gain(lib(Xc), cov, J["Xi"], J["G"], J["floor"], J["diag"])


def score_union_bound(eqs, lib, Xc, lam):
    """Minus the union bound on the probability of a wrong support after measuring each candidate.

    With Sigma = G^-1 (whitened, so in coefficient units), a term is kept when |xi_j| >= lam and
    xi_j^2 >= Sigma_jj log n.  For a term the estimate drops (taken as false) the error is
    2 Phi(-max(lam / sd_j, sqrt(log n))); for a kept term (taken as true, value xi_j) it is
    P(|xi_j + sd_j z| < max(lam, sd_j sqrt(log n))).  A candidate's rows update Sigma by a rank-d step."""
    from scipy.stats import norm
    J = eqs[0]["joint"]
    Xi, G, floor, diag = J["Xi"], J["G"], J["floor"], J["diag"]
    _, cov = xn.moments(lib, Xc, np.sqrt(eqs[0]["sigma2"]), eqs[0]["box"])
    Aw, _ = _design(lib(Xc), _blocks(cov, Xi, floor, diag))
    N, d = len(Xc), Xi.shape[1]
    Aw = Aw.reshape(N, d, -1)
    P = len(G)
    Sig = np.linalg.inv(G + 1e-9 * np.trace(G) / P * np.eye(P))
    SA = np.einsum("pq,nkq->nkp", Sig, Aw)                                  # Sigma a^T, [N, d, P]
    K = np.eye(d) + np.einsum("nkp,nlp->nkl", Aw, SA)
    Ki = np.linalg.inv(K)
    var = np.diag(Sig)[None] - np.einsum("nkp,nkl,nlp->np", SA, Ki, SA)    # diag of the updated Sigma
    sd = np.sqrt(np.clip(var, 1e-300, None))
    n = (len(J["mean"]) + 1) * d                                           # rows after this experiment
    xi = Xi.reshape(-1)[None]                                               # vec(Xi) index j*d+c matches _design
    false = xi == 0
    cut = np.maximum(lam / sd, np.sqrt(np.log(n)))
    e_false = 2 * norm.cdf(-cut)
    c = np.maximum(lam, sd * np.sqrt(np.log(n)))
    e_true = norm.cdf((c - np.abs(xi)) / sd) - norm.cdf((-c - np.abs(xi)) / sd)
    err = np.where(false, e_false, e_true).sum(1)
    ok = np.isfinite(err)
    return np.where(ok, -err, -np.inf)


def score_posterior(eqs, lib, Xc, members=16):
    """The same information gain averaged over the posterior of Xi (E-SINDy ensemble members).

    Both S at the candidate and the whitening of the data already taken (hence G) depend on Xi;
    the plug-in score fixes them at the point estimate, here each member uses its own."""
    J = eqs[0]["joint"]
    _, cov = xn.moments(lib, Xc, np.sqrt(eqs[0]["sigma2"]), eqs[0]["box"])
    a = lib(Xc)
    ens = J["ens"]
    out = []
    for m in np.linspace(0, len(ens) - 1, min(members, len(ens))).astype(int):
        Xi = ens[m]
        if not np.any(Xi):
            continue
        A, _ = _design(J["mean"], _blocks(J["cov"], Xi, J["floor"], J["diag"]))
        out.append(_gain(a, cov, Xi, A.T @ A, J["floor"], J["diag"]))
    if not out:
        return score(eqs, lib, Xc)
    out = np.array(out)
    out[~np.isfinite(out)] = np.nan
    return np.nan_to_num(np.nanmean(out, 0), nan=-np.inf)
