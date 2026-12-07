"""The joint noise model for trajectory experiments.

A trajectory experiment records n noisy states m = x + e (n d numbers).  Its K integral rows
    x(t_{k+w}) - x(t_k) = sum_j q_j Theta(x(t_j)) Xi         (k = 1..K, d equations each)
all reuse the same measurements, so the residual vector r of the whole trajectory (K d entries) has,
to first order, the covariance
    S = sigma^2 R R^T,     R = dr/dm = dB - dA . Xi          (K d x n d),
which couples rows (neighbouring windows share states) and equations (one state error enters every
equation).  The per-equation model of noise_aware.whiten keeps the first coupling and drops the
second; for a single point (K = 1, the derivative observed) S is the d x d matrix of joint_noise.

Identification: generalised least squares with S, one sparse regression on vec(Xi) (d p unknowns),
E-SINDy unchanged; sigma cancels (the t-test estimates the scale from the residuals).
Selection: the information gain of a candidate trajectory, log det(I + S^-1/2 V S^-1/2) with V the
K d x K d predictive covariance of its rows, i.e. log det(I + A_w G^-1 A_w^T) on its whitened rows.
The candidate's rows are those the current model predicts it would record.
"""
import numpy as np

import noise_aware as na


def _R(dA, dB, Xi):
    """[E, K, p, M], [E, K, d, M], Xi [p, d] -> dr/dm [E, K d, M] (row index k * d + c)."""
    R = dB - np.einsum("ekpm,pc->ekcm", dA, Xi)
    return R.reshape(R.shape[0], -1, R.shape[-1])


def _chol(R, floor):
    cov = R @ np.swapaxes(R, -1, -2)
    return np.linalg.cholesky(cov + floor * np.eye(cov.shape[-1]))


def _kron(A, d):
    """Rows A [E, K, p] -> design [E, K d, p d] of vec(Xi) (column j * d + c), row k * d + c."""
    E, K, p = A.shape
    X = np.einsum("ekj,cl->ekcjl", A, np.eye(d))
    return X.reshape(E, K * d, p * d)


def _whiten(A, B, dA, dB, Xi, floor):
    L = _chol(_R(dA, dB, Xi), floor)
    X = np.linalg.solve(L, _kron(A, Xi.shape[1]))
    y = None if B is None else np.linalg.solve(L, B.reshape(B.shape[0], -1)[..., None])[..., 0]
    return X, y


def identify(rows, rng, lam, test, block, start, passes=3):
    """rows: flat (A, B, dA, dB) with `block` rows per trajectory; start: per-equation eqs (noise_aware)."""
    A, B, dA, dB = (x.reshape((-1, block) + x.shape[1:]) for x in rows)
    p, d = A.shape[-1], B.shape[-1]
    Xi = np.zeros((p, d))
    for e in start:
        Xi[e["support"], e["c"]] = e["xi"]
    R0 = _R(dA, dB, Xi)
    floor = 1e-3 * float(np.mean(np.einsum("ekm,ekm->ek", R0, R0))) + 1e-300
    for _ in range(passes):
        X, y = _whiten(A, B, dA, dB, Xi, floor)
        X, y = X.reshape(-1, p * d), y.reshape(-1)
        S, coef, ens = na.esindy(X, y, rng, lam, test)
        Xi = np.zeros(p * d)
        Xi[S] = coef
        Xi = Xi.reshape(p, d)
    ens = ens.reshape(len(ens), p, d)
    Af, Bf = A.reshape(-1, p), B.reshape(-1, d)
    eqs = [dict(c=c, support=np.flatnonzero(Xi[:, c]), xi=Xi[np.flatnonzero(Xi[:, c]), c], ensemble=ens[:, :, c],
                A=Af, b=Bf[:, c], s2_robust=1.0) for c in range(d)]
    eqs[0]["jtraj"] = dict(Xi=Xi, G=X.T @ X, floor=floor, ens=ens)
    return eqs


def score(eqs, cand):
    """log det(I + A_w G^-1 A_w^T) for every candidate trajectory; cand = rows [Nc, K, ...] predicted by the model."""
    J = eqs[0]["jtraj"]
    Xi, G, floor = J["Xi"], J["G"], J["floor"]
    A, _, dA, dB = cand
    X, _ = _whiten(A, None, dA, dB, Xi, floor)                   # [Nc, K d, p d]
    dg = np.sqrt(np.diag(G)); dg[dg <= 1e-12 * max(dg.max(), 1e-300)] = 1.0
    Gi = np.linalg.inv(G / np.outer(dg, dg) + 1e-6 * np.eye(len(G)))
    Xs = X / dg
    bad = ~np.isfinite(Xs).all((1, 2)) | (np.abs(np.nan_to_num(Xs)).max((1, 2)) > 1e100)
    Xs[bad] = 0.0
    M = np.eye(Xs.shape[1]) + np.einsum("akp,pq,alq->akl", Xs, Gi, Xs)
    sign, ld = np.linalg.slogdet(M)
    return np.where((sign > 0) & np.isfinite(ld) & ~bad, ld, -np.inf)


def score_members(eqs, prob, idx, members=16):
    """The information gain averaged over the posterior of Xi: each E-SINDy member simulates the candidate
    itself and whitens its predicted rows with its own S.  The candidate's rows depend on Xi through the
    states it will visit, which the plug-in score fixes at the point estimate."""
    J = eqs[0]["jtraj"]
    ens, out = J["ens"], []
    for m in np.linspace(0, len(ens) - 1, min(members, len(ens))).astype(int):
        Xi = ens[m]
        if not np.any(Xi):
            continue
        with np.errstate(all="ignore"):
            Y = na.simulate(prob.lib, Xi, prob.actions[idx], **prob.sim)
            if not np.isfinite(Y).all(1).all(1).any():
                continue
            cand = na.integral_rows(prob.lib, np.nan_to_num(Y, nan=0.0, posinf=0.0, neginf=0.0), prob.dt, prob.window)
            g = score([dict(eqs[0], jtraj=dict(J, Xi=Xi))], cand)
        g = np.where(np.isfinite(Y).all((1, 2)), g, np.nan)
        out.append(np.where(np.isfinite(g), g, np.nan))
    if not out:
        return score(eqs, prob.candidates(eqs)[0])
    with np.errstate(all="ignore"):
        return np.nan_to_num(np.nanmean(np.array(out), 0), nan=-np.inf)
