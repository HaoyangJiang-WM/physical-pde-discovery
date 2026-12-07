"""Active E-SINDy vs its noise-aware version, on the published protocols.

  points  Active E-SINDy (Fasel et al. 2022, official code): 20 random states,
          then +1 state per step chosen among 200 fresh candidates, up to 100;
          states are noisy, derivatives exact.
  traj    "How Low Can You Go?" ODE: one experiment = choose an initial state,
          record a 10-point noisy trajectory; start from 1, add 9; candidates
          are 100 Latin-hypercube initial states.
  pde     "How Low Can You Go?" PDE: candidates are space-time grid points with
          known library features; measuring one returns u_t there with noise.
          Noise is on the target only, so the noise weights are 1.

An arm is  identification + acquisition:
  identification  esindy | esindy_w (noise weights) | esindy_t (significance
                  test) | esindy_wt (both)
  acquisition     variance (Active E-SINDy) | dopt (How Low's D-optimal, noise-blind) |
                  iopt (ours: I-optimal on noise-whitened rows) | random (reference only, not active)
Our method: esindy_wt+iopt (points), esindy_t+iopt (pde), esindy_wt+variance (traj: I-optimal needs the
candidate trajectories predicted by the current model, and that prediction is the weak point).
No arm sees a candidate's label before measuring it.

    python src/experiments.py points|traj|pde [n_seeds] [systems] [noise levels] [arms] [out.json]
    python src/experiments.py show results.json
"""
import json
import sys
import time
import zlib
from multiprocessing import Pool

import numpy as np
from scipy.stats import qmc

import baselines as bl
import noise_aware as na
import state_estimation as se
import exact_noise as xn
import joint_noise as jn
import traj_joint as tj

ODE_ARMS = ["esindy+variance", "esindy+dopt", "esindy+random", "esindy_w+random", "esindy_t+random",
            "esindy_wt+random", "esindy_wt+variance", "esindy_wt+iopt"]
PDE_ARMS = ["esindy+variance", "esindy+dopt", "esindy+random",
            "esindy_t+random", "esindy_t+variance", "esindy_t+iopt"]
DEFAULT = dict(points=(["lorenz", "vanderpol", "hopf", "lotka"], [0.05, 0.1, 0.2], ODE_ARMS),
               traj=(["lorenz", "vanderpol", "hopf", "lotka"], [0.05, 0.1], ODE_ARMS),
               pde=(["burgers", "ks"], [0.5, 2.0], PDE_ARMS))


# ---------------------------------------------------------------- systems
SYSTEMS = dict(     # true terms, box (lo, hi), reference state, sampling step and RK4 sub-steps
    lorenz=({("x", 0): -10, ("y", 0): 10, ("x", 1): 28, ("y", 1): -1, ("x*z", 1): -1, ("x*y", 2): 1, ("z", 2): -8 / 3},
            [-25, -25, 0], [25, 25, 50], [-8, 7, 27], 0.01, 2),          # box and dt as in the Active E-SINDy code
    chen=({("x", 0): -35, ("y", 0): 35, ("x", 1): -7, ("y", 1): 28, ("x*z", 1): -1, ("x*y", 2): 1, ("z", 2): -3},
          [-25, -25, 0], [25, 25, 50], [-5, -5, 20], 0.005, 2),
    vanderpol=({("y", 0): 1, ("x", 1): -1, ("y", 1): 2, ("x*x*y", 1): -2}, [-3, -4], [3, 4], [2, 0], 0.1, 5),
    duffing=({("y", 0): 1, ("x", 1): 1, ("y", 1): -0.5, ("x*x*x", 1): -1}, [-2, -2], [2, 2], [1.5, 0], 0.1, 5),
    hopf=({("x", 0): 1, ("y", 0): -1, ("x*x*x", 0): -1, ("x*y*y", 0): -1,
           ("x", 1): 1, ("y", 1): 1, ("x*x*y", 1): -1, ("y*y*y", 1): -1}, [-2, -2], [2, 2], [1, 0], 0.1, 5),
    lotka=({("x", 0): 1, ("x*y", 0): -1, ("y", 1): -1, ("x*y", 1): 1}, [0, 0], [3, 3], [1.5, 1], 0.1, 5))


def make_system(name, noise, n_points=10):
    terms, lo, hi, ref, dt, every = SYSTEMS[name]
    lib = na.PolyLibrary(len(lo), 3, ["x", "y", "z"][: len(lo)])
    s = dict(lo=lo, hi=hi, dt=dt, every=every, ref=ref)
    C = np.zeros((lib.p, lib.d))
    for (t, c), v in terms.items():
        C[lib.names.index(t), c] = v
    lo, hi = np.array(s["lo"], float), np.array(s["hi"], float)
    sim = dict(h=s["dt"] / s["every"], n_steps=(n_points - 1) * s["every"], every=s["every"],
               lo=lo - 3 * (hi - lo), hi=hi + 3 * (hi - lo))
    ref = na.simulate(lib, C, np.array([s["ref"]], float), **{**sim, "n_steps": 2000 * s["every"]})
    return dict(lib=lib, C=C, lo=lo, hi=hi, dt=s["dt"], sim=sim, sigma=noise * np.sqrt(np.mean(ref ** 2)))


# --------------------------------------------------------------- protocols
class Points:
    lam, n_init, n_steps, n_cand, block, per = 0.2, 20, 80, 200, 1, 1

    def __init__(self, env, system, noise):
        self.__dict__.update(make_system(system, noise), env=env)
        self.truth = self.C != 0

    def _states(self, n):
        return self.lo + (self.hi - self.lo) * self.env.random((n, self.lib.d))

    noise_kind = "gauss"                        # robustness runs (kdd.py): "t3" heavy tails, "aniso" a different sd per coordinate, "dnoise" noisy derivatives

    def _noise(self, shape):
        if self.noise_kind == "t3":                                 # Student t, 3 dof, scaled to unit variance
            return self.env.standard_t(3, shape) / np.sqrt(3.0)
        if self.noise_kind == "aniso":                              # sd per coordinate from 0.5 to 1.5 times sigma, rms 1
            k = np.linspace(0.5, 1.5, shape[-1]) if shape[-1] > 1 else np.ones(1)
            return self.env.standard_normal(shape) * k / np.sqrt(np.mean(k ** 2))
        return self.env.standard_normal(shape)

    def _measure(self, X):
        noisy = X + self.sigma * self._noise(X.shape)
        self.H = getattr(self, "H", []) + [na.laplacian(self.lib, noisy, 1e-3 * (self.hi - self.lo))]
        self.Xn = getattr(self, "Xn", []) + [noisy]             # measured states, for the exact noise model (exact_noise.py)
        y = self.lib(X) @ self.C
        if self.noise_kind == "dnoise":                             # derivatives noisy too, same fraction of their RMS over the box
            if not hasattr(self, "_dsd"):
                Z = self.lo + (self.hi - self.lo) * np.random.default_rng(7).random((4000, self.lib.d))
                self._dsd = self.sigma / np.sqrt(np.mean(Z ** 2)) * np.sqrt(np.mean((self.lib(Z) @ self.C) ** 2, 0))
            y = y + self._dsd * self.env.standard_normal(y.shape)
        return self.lib(noisy), y, self.lib.grad(noisy), None

    def debiased(self, rows, sigma2):           # second-order correction: E a(x + e) = a(x) + sigma^2/2 * Laplacian a(x)
        return (rows[0] - 0.5 * sigma2 * np.concatenate(self.H),) + tuple(rows[1:])

    def initial(self):
        return self._measure(self._states(self.n_init))

    def candidates(self, eqs):                  # fresh every step, as in the original code
        self.X = self._states(self.n_cand)
        return (self.lib(self.X)[:, None], None, self.lib.grad(self.X)[:, None], None), np.arange(self.n_cand)

    def measure(self, i):
        return self._measure(self.X[i:i + 1])


class Trajectories:
    lam, n_steps, n_cand, n_init, per, n_points = 0.2, 9, 100, 10, 10, 10

    def __init__(self, env, system, noise):
        self.__dict__.update(make_system(system, noise, self.n_points), env=env)
        self.truth = self.C != 0
        self.actions = qmc.scale(qmc.LatinHypercube(self.lib.d, seed=env).random(self.n_cand), self.lo, self.hi)
        self.free = np.ones(self.n_cand, bool)
        self.Ys = []                            # raw noisy trajectories, for identifiers that need them

    def _measure(self, x0):
        self.X0 = getattr(self, "X0", []) + [np.array(x0, float)]
        y = na.simulate(self.lib, self.C, x0[None], **self.sim)
        y = y + self.sigma * self.env.standard_normal(y.shape)
        self.Ys.append(y[0])
        return na.flat(na.integral_rows(self.lib, y, self.dt, self.window))

    def initial(self):
        return self._measure(self.env.uniform(self.lo, self.hi))

    def candidates(self, eqs):                  # what the current model predicts each experiment would record
        idx = np.nonzero(self.free)[0]
        C = np.zeros_like(self.C)
        for e in eqs or []:
            C[e["support"], e["c"]] = e["xi"]
        return na.integral_rows(self.lib, na.simulate(self.lib, C, self.actions[idx], **self.sim), self.dt, self.window), idx

    def measure(self, i):
        self.free[i] = False
        return self._measure(self.actions[i])

    def member_score(self, eqs, kind, n_members=20):
        """Model discrimination with every ensemble member simulating the candidate itself.
        ydis: spread of the members' predicted trajectories (the measurement has the same noise everywhere,
              so this is the symmetric KL between members in measurement space).
        kl:   the same in regression space: the residual of member v on member u's predicted trajectory,
              whitened with v's noise model J J^T, averaged over pairs.  sigma cancels in both."""
        idx = np.nonzero(self.free)[0]
        _, Cm = se.models(eqs, self.C.shape, n_members)
        Y = np.stack([na.simulate(self.lib, C, self.actions[idx], **self.sim) for C in Cm])      # [M, Na, n, d]
        if kind == "ydis":
            return Y.var(0).sum((1, 2))
        total = np.zeros(len(idx))
        for u in range(len(Cm)):
            A, B, dA, dB = na.integral_rows(self.lib, Y[u], self.dt, self.window)
            for v in range(len(Cm)):
                if v == u:
                    continue
                r = B - A @ Cm[v]                                                               # [Na, K, d]
                J = dB - np.einsum("akpm,pc->akcm", dA, Cm[v])                                  # [Na, K, d, n d]
                for c in range(r.shape[-1]):
                    cov = J[:, :, c] @ np.swapaxes(J[:, :, c], -1, -2)
                    cov = cov + (1e-3 * np.mean(np.diagonal(cov, axis1=-2, axis2=-1)) + 1e-300) * np.eye(cov.shape[-1])
                    total += np.einsum("ak,ak->a", r[..., c], np.linalg.solve(cov, r[..., c][..., None])[..., 0])
        return total

    # --- with the state estimator (flag s): rows from UKF/RTS-smoothed states, noise model = smoother covariance
    def smoothed(self, eqs, sigma2):
        return na.flat(se.smoothed_rows(self.lib, eqs, np.stack(self.Ys), sigma2, self.sim, self.dt, self.window))

    def smoothed_candidates(self, eqs, sigma2):
        idx = np.nonzero(self.free)[0]
        C, _ = se.models(eqs, self.C.shape)
        Y = na.simulate(self.lib, C, self.actions[idx], **self.sim)      # predicted record; its smoother covariance needs no data
        return se.smoothed_rows(self.lib, eqs, Y, sigma2, self.sim, self.dt, self.window), idx


def etdrk4(u0, L, k, dt, n_steps, every):
    """u_t = L u - (u^2/2)_x, pseudo-spectral ETDRK4 (Kassam & Trefethen 2005)."""
    E, E2 = np.exp(dt * L), np.exp(dt * L / 2)
    r = np.exp(1j * np.pi * (np.arange(1, 17) - 0.5) / 16)
    LR = dt * L[:, None] + r[None]
    Q = dt * np.real(np.mean((np.exp(LR / 2) - 1) / LR, 1))
    f1 = dt * np.real(np.mean((-4 - LR + np.exp(LR) * (4 - 3 * LR + LR ** 2)) / LR ** 3, 1))
    f2 = dt * np.real(np.mean((2 + LR + np.exp(LR) * (-2 + LR)) / LR ** 3, 1))
    f3 = dt * np.real(np.mean((-4 - 3 * LR - LR ** 2 + np.exp(LR) * (4 - LR)) / LR ** 3, 1))
    N = lambda v: -0.5j * k * np.fft.fft(np.real(np.fft.ifft(v)) ** 2)
    v, out = np.fft.fft(u0), []
    for s in range(n_steps):
        if s % every == 0:
            out.append(v)
        Nv = N(v)
        a = E2 * v + Q * Nv
        Na = N(a)
        b = E2 * v + Q * Na
        Nb = N(b)
        c = E2 * a + Q * (2 * Nb - Nv)
        v = E * v + Nv * f1 + 2 * (Na + Nb) * f2 + N(c) * f3
    return np.array(out)


class PDEPoints:
    """Library: {1, u, u^2} x {u_x, u_xx, u_xxx, u_xxxx} plus u, u^2 (14 terms)."""
    lam, n_pool, block, per = 0.2, 5000, 1, 1
    names = ["u", "u^2"] + [f"{a}{d}" for d in ["u_x", "u_xx", "u_xxx", "u_xxxx"]
                            for a in ["", "u*", "u^2*"]]

    def __init__(self, env, kind, noise):
        if kind == "burgers":       # u_t = -u u_x + 0.1 u_xx
            n, length, self.n_steps = 256, 16.0, 34
            x = np.arange(n) * length / n - 8
            k = 2 * np.pi * np.fft.fftfreq(n, length / n)
            L, u0, dt, steps, every, skip = -0.1 * k ** 2, np.exp(-(x + 2) ** 2), 0.01, 1000, 10, 0
            true = {"u*u_x": -1, "u_xx": 0.1}
        else:                       # Kuramoto-Sivashinsky: u_t = -u u_x - u_xx - u_xxxx
            n, length, self.n_steps = 128, 32 * np.pi, 84
            x = np.arange(n) * length / n
            k = 2 * np.pi * np.fft.fftfreq(n, length / n)
            L, u0 = k ** 2 - k ** 4, np.cos(x / 16) * (1 + np.sin(x / 16))
            dt, steps, every, skip = 0.25, 600, 2, 50
            true = {"u*u_x": -1, "u_xx": -1, "u_xxxx": -1}
        V = etdrk4(u0, L, k, dt, steps, every)[skip:]
        u = np.real(np.fft.ifft(V)).ravel()
        D = [np.real(np.fft.ifft((1j * k) ** m * V)).ravel() for m in range(1, 5)]
        F = np.stack([u, u ** 2] + [p * d for d in D for p in (1, u, u ** 2)], 1)
        xi = np.zeros(len(self.names))
        for t, v in true.items():
            xi[self.names.index(t)] = v
        pool = env.choice(len(u), self.n_pool, replace=False)
        clean = F[pool] @ xi
        scale = np.sqrt(np.mean(clean ** 2))
        self.F = F[pool] / F.std(0)                       # unit-variance features, unit-RMS target
        self.y = (clean / scale + noise * env.standard_normal(self.n_pool))[:, None]
        self.truth = (xi != 0)[:, None]
        self.n_init = len(self.names) + 2
        self.free = np.ones(self.n_pool, bool)

    def initial(self):
        self.free[: self.n_init] = False                  # pool order is already random
        return self.F[: self.n_init], self.y[: self.n_init], None, None

    def candidates(self, eqs):
        idx = np.nonzero(self.free)[0]
        return (self.F[idx][:, None], None, None, None), idx

    def measure(self, i):
        self.free[i] = False
        return self.F[i:i + 1], self.y[i:i + 1], None, None


PROTOCOLS = dict(points=Points, traj=Trajectories, pde=PDEPoints)


# --------------------------------------------------------------- one trial
def run_trial(args):
    protocol, system, noise, arm, seed = args
    ident, acq = arm.split("+")
    flags = ident.partition("_")[2]            # K (with J): pooled regression with the diagonal of S only (ablation), J: all equations whitened together with the d x d residual covariance (joint_noise.py), B: systematic part of the row error added to the noise (exact_noise.bias_rows), w: noise weights, t: significance test, b: ARD inside the ensemble, d: debiased features, u/U: exact noise propagation, e: noise averaged over the ensemble
    env = np.random.default_rng([seed, 0])                    # shared by all arms
    rng = np.random.default_rng([seed, zlib.crc32(arm.encode())])
    prob = PROTOCOLS[protocol](env, system, noise)
    baseline = ident in ("wsindy", "sbl", "wsbl", "msindy", "jukf")     # literature identifiers (baselines.py)
    if protocol == "traj":      # whitening makes the shortest window optimal; unweighted rows need a long one
        prob.window = 1 if ("w" in flags or baseline) else 5
        prob.block = prob.n_points - prob.window
    rows = prob.initial()
    checks = set(np.unique(np.linspace(0, prob.n_steps, 9).astype(int)).tolist()) | {prob.n_steps}
    if protocol == "traj" or getattr(prob, "check_all", False):
        checks = set(range(prob.n_steps + 1))
    log = []
    for step in range(prob.n_steps + 1):
        eqs = None
        if acq != "random" or step in checks:
            eqs = (bl.identify(ident, rows, prob, rng) if baseline else
                   na.identify(rows, rng, prob.lam, "w" in flags, "t" in flags, prob.block,
                               solver="ard" if "b" in flags else "stlsq"))
        if eqs is not None and "d" in flags and hasattr(prob, "debiased"):   # one pass; sigma^2 from the whitened residuals
            s2 = [e["s2_robust"] for e in eqs if len(e["support"])]
            if s2:
                eqs = na.identify(prob.debiased(rows, min(s2)), rng, prob.lam, True, "t" in flags, prob.block)
        if eqs is not None and "D" in flags:                                # diagnostic only: the true sigma^2
            eqs = na.identify(prob.debiased(rows, prob.sigma ** 2), rng, prob.lam, True, "t" in flags, prob.block)
        exact = eqs is not None and ("u" in flags or "U" in flags) and hasattr(prob, "Xn")     # noise propagated without linearisation
        if exact:
            Xn = np.concatenate(prob.Xn)
            s2 = prob.sigma ** 2 if "U" in flags else xn.noise_variance(eqs, Xn)                 # U: true sigma, diagnostic only
            exact = s2 is not None and s2 > 0
        if exact:
            try:
                eqs = (jn.identify(prob.lib, Xn, rows[1], rng, prob.lam, s2, "t" in flags,
                                   box=(getattr(prob, "wlo", prob.lo), getattr(prob, "whi", prob.hi)), diag="K" in flags) if "J" in flags else
                       xn.identify(prob.lib, Xn, rows[1], rng, prob.lam, s2, "t" in flags,
                                  box=(getattr(prob, "wlo", prob.lo), getattr(prob, "whi", prob.hi)), marginal="e" in flags, bias="B" in flags))
            except np.linalg.LinAlgError:                                                          # keep the first-order result
                exact = False
        smooth = eqs is not None and "s" in flags and protocol == "traj"
        if smooth:                                 # E-step with the current model, then identify again
            s2 = se.noise_variance(eqs)
            eqs = na.identify(prob.smoothed(eqs, s2), rng, prob.lam, True, "t" in flags, prob.block)
        if eqs is not None and protocol == "traj" and "J" in flags:      # all rows and equations of a trajectory together
            eqs = tj.identify(rows, rng, prob.lam, "t" in flags, prob.block, eqs)
        if step in checks:
            mask = np.zeros_like(prob.truth)
            for e in eqs:
                mask[e["support"], e["c"]] = True
            log.append(dict(n=prob.n_init + step * prob.per, exact=bool((mask == prob.truth).all()),
                            extra=int((mask & ~prob.truth).sum()), missing=int((~mask & prob.truth).sum())))
        if step == prob.n_steps:
            break
        cand, idx = prob.smoothed_candidates(eqs, s2) if smooth else prob.candidates(eqs)
        if acq in ("iopt", "qr") and "w" not in flags and not baseline:      # the acquisition whitens the data itself
            eqs = na.whitened(eqs, rows, prob.block)
        score = (tj.score(eqs, cand) if acq == "qr" and "jtraj" in eqs[0] else
                 tj.score_members(eqs, prob, idx) if acq == "qrE" and "jtraj" in eqs[0] else
                 na.variance_score(eqs, cand) if acq == "variance" else
                 na.prediction_score(eqs, cand) if acq == "iopt" else
                 jn.score(eqs, prob.lib, prob.X) if acq == "qr" and exact and "joint" in eqs[0] else
                 jn.score_posterior(eqs, prob.lib, prob.X) if acq == "qrE" and exact and "joint" in eqs[0] else
                 jn.score_union_bound(eqs, prob.lib, prob.X, prob.lam) if acq == "ub" and exact and "joint" in eqs[0] else
                 xn.qr_score(eqs, prob.lib, prob.X, acq == "qrB") if acq in ("qr", "qrB") and exact else
                 na.ensemble_score(eqs, cand, acq == "ecov", xn.whitened_candidates(eqs, prob.lib, prob.X) if exact else None)
                 if acq in ("ecov", "evar") else
                 na.design_score(eqs, cand, "ens" if acq.startswith("e") else "lsq", acq[1:],
                                 xn.whitened_candidates(eqs, prob.lib, prob.X) if exact else None) if acq in ("eqr", "eiopt", "liopt", "lqr") else
                 na.structure_score(eqs, cand, xn.whitened_candidates(eqs, prob.lib, prob.X) if exact else None) if acq == "bic" else
                 na.support_score(eqs, cand, prob.truth, xn.whitened_candidates(eqs, prob.lib, prob.X) if exact else None) if acq == "osup" else
                 na.qr_score(eqs, cand) if acq == "qr" else
                 prob.member_score(eqs, acq) if acq in ("ydis", "kl") else
                 na.dopt_score(eqs, cand) if acq in ("dopt", "dflat", "dsteep") else rng.random(len(idx)))
        if acq in ("maxmin", "blade") and protocol == "traj":     # space filling over initial states
            M, w = np.array(prob.X0), prob.hi - prob.lo
            dist = np.sqrt((((prob.actions[idx][:, None, :] - M[None]) / w) ** 2).sum(-1)).min(1)
            score = dist if acq == "maxmin" else (np.argsort(np.argsort(np.nan_to_num(na.variance_score(eqs, cand), nan=-np.inf)))
                                                   + np.argsort(np.argsort(dist)))
        elif acq in ("maxmin", "blade"):          # baselines: space filling, and uncertainty + space filling (BLADE-style, equal-weight ranks)
            M, w = np.concatenate(prob.Xn), getattr(prob, "whi", prob.hi) - getattr(prob, "wlo", prob.lo)
            dist = np.sqrt((((prob.X[:, None, :] - M[None]) / w) ** 2).sum(-1)).min(1)
            score = dist if acq == "maxmin" else (np.argsort(np.argsort(np.nan_to_num(na.variance_score(eqs, cand), nan=-np.inf)))
                                                   + np.argsort(np.argsort(dist)))
        if acq in ("dflat", "dsteep", "rflat", "rsteep"):     # diagnostic: the same rule, restricted to the flat or the steep half
            sl = np.sqrt((np.einsum("npd,pc->ncd", prob.lib.grad(prob.X), prob.C) ** 2).sum((1, 2)))[idx]
            keep = sl <= np.median(sl) if acq.endswith("flat") else sl > np.median(sl)
            score = np.where(keep, np.nan_to_num(score, nan=-np.inf), -np.inf)
        rows = na.stack(rows, prob.measure(idx[int(np.argmax(np.nan_to_num(score, nan=-np.inf)))]))
    return dict(protocol=protocol, system=system, noise=noise, arm=arm, seed=seed, log=log)


def safe_trial(args):
    """run_trial that reports a failure instead of raising, so one bad trial does not lose a whole batch."""
    try:
        return run_trial(args)
    except Exception as err:                                   # noqa: BLE001
        return dict(protocol=args[0], system=args[1], noise=args[2], arm=args[3], seed=args[4], error=repr(err)[:200])


def keep_ok(results):
    bad = [r for r in results if "error" in r]
    if bad:
        print(f"{len(bad)} trials failed and were left out, e.g. {bad[0]['system']} {bad[0]['arm']} seed {bad[0]['seed']}: {bad[0]['error']}")
    return [r for r in results if "error" not in r]


def show(results):
    cfgs = list(dict.fromkeys((t["system"], t["noise"]) for t in results))
    arms = list(dict.fromkeys(t["arm"] for t in results))
    for s, nz in cfgs:
        H = {a: np.array([[r["exact"] for r in t["log"]] for t in sorted(
            (t for t in results if (t["system"], t["noise"], t["arm"]) == (s, nz, a)),
            key=lambda t: t["seed"])], float) for a in arms}
        ns = [r["n"] for r in next(t for t in results if (t["system"], t["noise"]) == (s, nz))["log"]]
        print(f"\n== {s}, noise {100 * nz:g}%: exact-support recovery (%) by number of measured points")
        print(f"{'identification+acquisition':22s}" + "".join(f"{n:>5d}" for n in ns) + "   mean")
        for a, h in H.items():
            print(f"{a:22s}" + "".join(f"{100 * v:5.0f}" for v in h.mean(0)) + f"   {100 * h.mean():.1f}")
        full, base = arms[-1], [a for a in arms if a != arms[-1]]
        print(f"paired difference of {full} to each other arm (percentage points, +- 1 s.e.)")
        for b in base:
            d = H[full].mean(1) - H[b].mean(1)
            print(f"  - {b:20s} {100 * d.mean():+6.1f} +- {100 * d.std() / np.sqrt(len(d)):.1f}")


if __name__ == "__main__":
    if sys.argv[1] == "show":
        show(json.load(open(sys.argv[2])))
        sys.exit()
    protocol = sys.argv[1]
    arg = lambda i, default, f=str: [f(v) for v in sys.argv[i].split(",")] if len(sys.argv) > i and sys.argv[i] != "-" else default
    seed_arg = sys.argv[2] if len(sys.argv) > 2 else "64"                  # "64" or a range "32:64"
    seeds = range(*map(int, seed_arg.split(":"))) if ":" in seed_arg else range(int(seed_arg))
    systems, noises, arms = arg(3, DEFAULT[protocol][0]), arg(4, DEFAULT[protocol][1], float), arg(5, DEFAULT[protocol][2])
    out = sys.argv[6] if len(sys.argv) > 6 else f"results/{protocol}.json"
    jobs = [(protocol, s, nz, a, sd) for s in systems for nz in noises for a in arms for sd in seeds]
    t0 = time.time()
    with Pool() as pool:
        results = keep_ok(pool.map(safe_trial, jobs, chunksize=1))
    json.dump(results, open(out, "w"))
    print(f"{len(jobs)} trials in {time.time() - t0:.0f}s")
    show(results)
