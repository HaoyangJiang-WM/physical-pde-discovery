"""How much the noise of one experiment varies between candidates: points against trajectories.

For each system, with the true model: the spread over candidates (sd, and the 90/10 ratio of the
per-dimension geometric mean) of the residual covariance S of one experiment.
    points:        S = J J^T at a random state of the box (d x d)
    trajectories:  S = R R^T of a trajectory from a random initial state (K d x K d), per row
Per-dimension log det, so that both are comparable: (1/dim) log det S.  Also h |J|_2 along the
trajectories: the state-dependent part of a trajectory row's residual is O(h |J|), the rest e_{k+1} - e_k.

    python src/s_traj.py   ->  results/s_traj.json
"""
import json

import numpy as np

import experiments as ex
import noise_aware as na
import traj_joint as tj

out = []
for s in ["lorenz", "vanderpol", "hopf", "lotka"]:
    rng = np.random.default_rng(0)
    pr = ex.Trajectories(rng, s, 0.0)
    pr.window = 1
    X0 = pr.actions
    Y = na.simulate(pr.lib, pr.C, X0, **pr.sim)
    A, B, dA, dB = na.integral_rows(pr.lib, Y, pr.dt, 1)
    R = tj._R(dA, dB, pr.C)
    ld_t = np.linalg.slogdet(R @ np.swapaxes(R, -1, -2))[1] / R.shape[1]
    Xp = pr.lo + (pr.hi - pr.lo) * rng.random((2000, pr.lib.d))
    J = np.einsum("npm,pc->ncm", pr.lib.grad(Xp), pr.C)
    ld_p = np.linalg.slogdet(J @ np.swapaxes(J, -1, -2))[1] / pr.lib.d
    f = lambda v: dict(sd=float(np.std(v)), ratio_90_10=float(np.exp(np.percentile(v, 90) - np.percentile(v, 10))))
    Jt = np.einsum("enpm,pc->encm", pr.lib.grad(Y), pr.C)
    hJ = pr.dt * np.linalg.norm(Jt, 2, axis=(-2, -1))                        # step times the spectral norm of J
    out.append(dict(system=s, dt=pr.dt, hJ_median=float(np.median(hJ)), hJ_90=float(np.percentile(hJ, 90)),
                    points=f(ld_p[np.isfinite(ld_p)]), traj=f(ld_t[np.isfinite(ld_t)])))
    print(out[-1])
json.dump(out, open("../results/s_traj.json", "w"), indent=1)
