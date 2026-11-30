"""Probabilistic state estimation for the trajectory setting.

State-space model of one experiment (a short noisy trajectory):

    x_{k+1} = F(x_k; xi) + w_k,   w_k ~ N(0, Q_k)      process: one sampling interval of the current model (RK4)
    y_k     = x_k + v_k,          v_k ~ N(0, sigma^2 I) measurement

Q_k is not tuned: it is the spread of the one-step predictions of the E-SINDy ensemble members at x_k,
so the state estimator trusts the model exactly as much as the ensemble agrees on it.  sigma^2 is
estimated from the whitened regression residuals.  The filter is an unscented Kalman filter, the
smoother an unscented Rauch-Tung-Striebel smoother (Sarkka 2008); `smooth` returns the smoothed
states and their joint posterior covariance over the whole trajectory.

`smoothed_rows` rebuilds the regression rows from the smoothed states.  The noise model of the rows
is then  Cov(r) = J Sigma J^T  with Sigma the smoother's joint covariance, instead of sigma^2 J J^T:
the Jacobians are multiplied by a Cholesky factor of Sigma and everything downstream is unchanged.
Nothing here uses the true system.
"""
import numpy as np

import noise_aware as na


def flow(lib, C, X, sim):
    """One sampling interval of dx/dt = Theta(x) C.  C [p, d] or broadcastable [..., p, d]."""
    f = lambda x: np.einsum("...p,...pd->...d", lib(x), C)
    x = X
    with np.errstate(all="ignore"):
        for _ in range(sim["every"]):
            h = sim["h"]
            k1 = f(x); k2 = f(x + 0.5 * h * k1); k3 = f(x + 0.5 * h * k2); k4 = f(x + h * k3)
            x = np.clip(np.nan_to_num(x + h / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)), sim["lo"], sim["hi"])
    return x


def models(eqs, shape, n_members=20):
    """Point model C [p, d] and ensemble member models [M, p, d] from the per-equation E-SINDy output."""
    C = np.zeros(shape)
    for e in eqs:
        C[e["support"], e["c"]] = e["xi"]
    M = min([n_members] + [len(e["ensemble"]) for e in eqs])
    Cm = np.zeros((M,) + shape)
    for e in eqs:
        Cm[:, :, e["c"]] = e["ensemble"][:M]
    return C, Cm


def smooth(lib, C, Cm, Y, sigma2, sim):
    """Unscented RTS smoother, batched over trajectories.
    Y [E, n, d] -> smoothed states [E, n, d], joint covariance [E, n d, n d]."""
    E, n, d = Y.shape
    kappa = max(3.0 - d, 1.0)
    w = np.r_[kappa, np.full(2 * d, 0.5)] / (d + kappa)
    R, I = sigma2 * np.eye(d), np.eye(d)
    jit = 1e-9 * sigma2 * I
    m, P = [Y[:, 0]], [np.broadcast_to(R, (E, d, d)).copy()]
    mp, Pp, G = [], [], []
    for k in range(n - 1):
        L = np.linalg.cholesky(P[k] + jit) * np.sqrt(d + kappa)
        X = np.concatenate([m[k][:, None], m[k][:, None] + L.transpose(0, 2, 1), m[k][:, None] - L.transpose(0, 2, 1)], 1)   # [E, 2d+1, d]
        Z = flow(lib, C, X, sim)
        mz = np.einsum("s,esd->ed", w, Z)
        dZ, dX = Z - mz[:, None], X - m[k][:, None]
        step = flow(lib, Cm[:, None], np.broadcast_to(m[k], (len(Cm), E, d)), sim)           # [M, E, d]
        dS = step - step.mean(0)
        Q = np.einsum("med,mef->edf", dS, dS) / max(len(Cm) - 1, 1)
        Pz = np.einsum("s,esd,esf->edf", w, dZ, dZ) + Q + jit
        Cx = np.einsum("s,esd,esf->edf", w, dX, dZ)
        K = Pz @ np.linalg.inv(Pz + R)
        mp.append(mz); Pp.append(Pz); G.append(Cx @ np.linalg.inv(Pz))
        m.append(mz + np.einsum("edf,ef->ed", K, Y[:, k + 1] - mz))
        P.append((I - K) @ Pz @ np.swapaxes(I - K, -1, -2) + K @ R @ np.swapaxes(K, -1, -2))
    ms, Ps = [None] * n, [None] * n
    ms[-1], Ps[-1] = m[-1], P[-1]
    for k in range(n - 2, -1, -1):
        ms[k] = m[k] + np.einsum("edf,ef->ed", G[k], ms[k + 1] - mp[k])
        Ps[k] = P[k] + G[k] @ (Ps[k + 1] - Pp[k]) @ np.swapaxes(G[k], -1, -2)
    S = np.zeros((E, n, d, n, d))
    for j in range(n):
        S[:, j, :, j, :] = Ps[j]
        blk = Ps[j]
        for k in range(j - 1, -1, -1):                                   # Cov(x_k, x_j | Y) = G_k Cov(x_{k+1}, x_j | Y)
            blk = G[k] @ blk
            S[:, k, :, j, :] = blk
            S[:, j, :, k, :] = np.swapaxes(blk, -1, -2)
    return np.stack(ms, 1), S.reshape(E, n * d, n * d)


def smoothed_rows(lib, eqs, Y, sigma2, sim, dt, window=1, floor=1e-6):
    """Regression rows from smoothed states, Jacobians taken w.r.t. unit-covariance variables."""
    C, Cm = models(eqs, (lib.p, lib.d))
    Xs, S = smooth(lib, C, Cm, Y, sigma2, sim)
    A, B, dA, dB = na.integral_rows(lib, Xs, dt, window)
    S = 0.5 * (S + np.swapaxes(S, -1, -2)) + floor * sigma2 * np.eye(S.shape[-1])
    w, V = np.linalg.eigh(S)
    L = V * np.sqrt(np.clip(w, floor * sigma2, None))[:, None, :]       # S = L L^T
    return A, B, dA @ L[:, None], dB @ L[:, None]


def noise_variance(eqs):
    """sigma^2 from the whitened residuals of the current fit (median over equations)."""
    return float(np.median([e["s2"] for e in eqs]))
