"""Noise model without linearisation, for point observations (state measured with noise, derivative exact).

"Exact" in the file name means: the first two moments of a feature row are computed without linearising.
It is not an exact noise model; see the list at the end of this docstring.

The first-order model propagates the state noise through the library with the Jacobian:
Var(r) = sigma^2 |grad f|^2.  It is wrong where the library is curved, which is where a design
criterion likes to measure (the edges of the range).  Here the noise is propagated exactly.

A measurement is x~ = x + e, e ~ N(0, sigma^2 I), so given x~ the true state is x = x~ - e and the
true feature row a(x) has

    mean   a_bar(x~) = E_e[a(x~ - e)]            (the feature row to regress on: no attenuation bias)
    cov    C(x~)     = Cov_e[a(x~ - e)]          (p x p)

Both are computed once per row by Gauss-Hermite quadrature and do not depend on the coefficients.
The residual b - a_bar . xi then has variance  xi^T C xi,  which replaces sigma^2 |J|^2 in the
whitening.  As sigma -> 0, a_bar -> a(x~) and xi^T C xi -> sigma^2 |grad f|^2: the first-order model.

Still approximate: only two moments are propagated and the residual is then treated as Gaussian although
it is skewed; the 4-node rule is exact only for polynomial features up to degree 7; sigma^2 is estimated;
xi^T C xi uses the current estimate of xi.

Unlike the first-order model this needs sigma^2 (it no longer cancels).  It is estimated from the
whitened residuals of the first-order fit (`noise_variance`), or given.
"""
import itertools

import numpy as np

import noise_aware as na


def quadrature(d, n_nodes=4):
    """Tensor Gauss-Hermite rule for N(0, I_d): points [q, d], weights [q] (exact to degree 2 n - 1 per axis)."""
    z, w = np.polynomial.hermite_e.hermegauss(n_nodes)
    w = w / w.sum()
    Z = np.array(list(itertools.product(z, repeat=d)))
    W = np.prod(np.array(list(itertools.product(w, repeat=d))), axis=1)
    return Z, W


def moments(lib, X, sigma, box=None):
    """Mean [n, p] and covariance [n, p, p] of the true feature row given the measured states X [n, d].
    `box` = (lo, hi) of the feasible range: the experimenter set the true state inside it, so the
    quadrature points are kept inside it too (this also keeps them away from poles outside the range)."""
    Z, W = quadrature(X.shape[-1])
    P = X[:, None, :] - sigma * Z[None]
    if box is not None:
        P = np.clip(P, box[0], box[1])
    with np.errstate(all="ignore"):
        F = np.nan_to_num(lib(P), nan=0.0, posinf=1e150, neginf=-1e150)                                    # [n, q, p]
    mean = np.einsum("q,nqp->np", W, F)
    D = F - mean[:, None]
    return mean, np.einsum("q,nqp,nqr->npr", W, D, D)


def noise_variance(eqs, X):
    """sigma^2 from the first-order fit: median-based variance of its whitened residuals, smallest over
    equations.  It cannot exceed the variance of the measured states themselves (Var x~ = Var x + sigma^2)."""
    s2 = [e["s2_robust"] for e in eqs if len(e["support"])]
    return min(min(s2), float(X.var(0).min())) if s2 else None


def bias_rows(lib, X, sigma, box):
    """Systematic error of the regression row: E[a(x) - a_bar(x~) | x] = a(x) - a_{2 sigma^2}(x), the library
    smoothed twice by the sensor noise (the row a_bar is a smoothing of a(x~), and x~ is itself x smoothed).
    Plugged in at the given states.  Its product with xi is a residual the noise model C does not contain:
    zero mean over many experiments but fixed for a given state, about -sigma^2 times the Laplacian of f."""
    return lib(X) - moments(lib, X, np.sqrt(2.0) * sigma, box)[0]


def _weights(cov, e, D=None):
    """1 / sd of a row's residual.  Plug-in: xi^T C xi at the point estimate.  Marginal: the average of
    xi_m^T C xi_m over the ensemble members, = tr(C E[xi xi^T]); every member has its own slope, and the
    structure is not known yet, so the noise is averaged over what the ensemble still considers possible."""
    S = e["support"]
    if e.get("marginal") and np.any(e["ensemble"]):
        v = np.einsum("npq,pq->n", cov, e["ensemble"].T @ e["ensemble"] / len(e["ensemble"]))
    else:
        v = np.einsum("p,npq,q->n", e["xi"], cov[:, S][:, :, S], e["xi"]) if len(S) else np.ones(len(cov))
    if D is not None and len(S):                                    # mean squared error: variance + systematic part squared
        v = v + (D[:, S] @ e["xi"]) ** 2
    e.setdefault("floor", 1e-3 * np.mean(v) + 1e-300)
    return 1.0 / np.sqrt(v + e["floor"])


def identify(lib, X, B, rng, lam, sigma2, test=True, passes=3, box=None, marginal=False, bias=False):
    """E-SINDy on the expected features, each row whitened with its exact residual variance (as noise_aware.identify)."""
    mean, cov = moments(lib, X, np.sqrt(sigma2), box)
    if not (np.isfinite(mean).all() and np.isfinite(cov).all() and np.abs(mean).max() < 1e100):
        raise np.linalg.LinAlgError("non-finite feature moments")
    D = bias_rows(lib, X, np.sqrt(sigma2), box) if bias else None
    eqs = []
    for c in range(B.shape[-1]):
        Aw, bw = mean, B[:, c]
        for _ in range(passes):
            S, xi, ens = na.esindy(Aw, bw, rng, lam, test)
            e = dict(c=c, support=S, xi=xi, ensemble=ens, A=Aw, b=bw, sigma2=sigma2, box=box, marginal=marginal, bias=bias)
            e["s2_whitened"] = 1.0                                   # rows are divided by their full standard deviation
            res = bw - Aw[:, S] @ xi
            e["s2_robust"] = float(np.median(res ** 2) / 0.4549)
            w = _weights(cov, e, D)
            Aw, bw = mean * w[:, None], B[:, c] * w
        eqs.append(e)
    return eqs


def whitened_candidates(eqs, lib, Xc):
    """Candidate rows whitened with their exact noise, one array [Na, 1, p] per equation."""
    A = lib(Xc)
    _, cov = moments(lib, Xc, np.sqrt(eqs[0]["sigma2"]), eqs[0]["box"])
    D = bias_rows(lib, Xc, np.sqrt(eqs[0]["sigma2"]), eqs[0]["box"]) if eqs[0].get("bias") else None
    return [(A * _weights(cov, e, D)[:, None])[:, None, :] for e in eqs]


def qr_score(eqs, lib, Xc, bias=False):
    """Pivoted QR on the whitened library (noise_aware.qr_score) with the exact noise of each candidate state."""
    A = lib(Xc)
    _, cov = moments(lib, Xc, np.sqrt(eqs[0]["sigma2"]), eqs[0]["box"])
    D = bias_rows(lib, Xc, np.sqrt(eqs[0]["sigma2"]), eqs[0]["box"]) if bias or eqs[0].get("bias") else None
    total = 0.0
    for e in eqs:
        Aw = A * _weights(cov, e, D)[:, None]
        G = e["A"].T @ e["A"]
        d = np.sqrt(np.diag(G)); d[d <= 1e-12 * max(d.max(), 1e-300)] = 1.0
        Gi = np.linalg.inv(G / np.outer(d, d) + 1e-6 * np.eye(len(G)))
        As = Aw / d
        h = np.einsum("ap,pq,aq->a", As, Gi, As)
        total = total + np.where(np.isfinite(h), np.log1p(np.maximum(h, 0)), -np.inf)
    return total
