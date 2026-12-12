"""Can a real data set test point-experiment selection?  Two candidates, checked before any selection run.

Silverbox (Wigren & Schoukens, ECC 2013): an electronic Duffing oscillator, input u = V1, output y = V2,
fs = 610.35 Hz.  The ten multisine blocks; v = y', a = y'' by spectral differentiation inside the excited
band (0-200 Hz, where the input has power).  Library: monomials <= 3 in (y, v, u), unit-RMS columns.

Chemostat (Blasius et al., Nature 2020): algae A and rotifers R in ten chemostats, sampled about daily.
Derivatives by the three-point formula on the (uneven) time grid, gaps over 2.5 days skipped.
Library: monomials <= 2 and <= 3 in (A, R), unit-RMS columns.

For each: 1 - R^2 of the least-squares fit on all samples, and the support E-SINDy (lambda = 0.2, t-test)
finds on all samples.

Data (not redistributed; see the papers): data/silverbox/SNLS80mV.csv, data/blasius/C1.csv .. C10.csv
    python src/realdata_check.py  ->  results/realdata_check.json
"""
import itertools
import json

import numpy as np

import noise_aware as na


def library(X, names, deg):
    cols = [()] + [c for k in range(1, deg + 1) for c in itertools.combinations_with_replacement(range(X.shape[1]), k)]
    Z = X / X.std(0)
    A = np.stack([np.prod([Z[:, i] for i in c], 0) if c else np.ones(len(Z)) for c in cols], 1)
    return A / np.sqrt((A ** 2).mean(0)), ["*".join(names[i] for i in c) or "1" for c in cols]


def fit(A, names, b):
    b = b / b.std()
    xi = np.linalg.lstsq(A, b, rcond=None)[0]
    S, coef, _ = na.esindy(A, b, np.random.default_rng(0), 0.2, True)
    return dict(one_minus_R2=float(np.var(b - A @ xi)), lsq={n: round(float(x), 4) for n, x in zip(names, xi)},
                esindy={names[j]: round(float(c), 4) for j, c in zip(S, coef)})


def silverbox():
    D = np.genfromtxt("data/silverbox/SNLS80mV.csv", delimiter=",", skip_header=1)[:, :2]
    u, y = D[:, 0] - D[:, 0].mean(), D[:, 1] - D[:, 1].mean()
    fs = 1e7 / 2 ** 14
    z = np.sqrt(np.convolve(u ** 2, np.ones(50) / 50, "same"))
    q = np.flatnonzero(z < 0.002); q = q[q > 38000]
    br = np.flatnonzero(np.diff(q) > 100)
    segs = [(q[b] + 1, q[b + 1]) for b in br][:10]

    def diff(x, k):
        f = np.fft.rfftfreq(len(x), 1 / fs); X = np.fft.rfft(x); X[f > 200] = 0
        return np.fft.irfft(X * (2j * np.pi * f) ** k, len(x))
    P = np.concatenate([np.stack([diff(y[a:b], 0), diff(y[a:b], 1), diff(u[a:b], 0), diff(y[a:b], 2)], 1)[300:-300]
                        for a, b in segs])
    A, names = library(P[:, :3], ["y", "v", "u"], 3)
    return dict(n=len(P), y_ddot=fit(A, names, P[:, 3]))


def chemostat():
    P = []
    for k in range(1, 11):
        D = np.genfromtxt(f"data/blasius/C{k}.csv", delimiter=",", skip_header=1)
        t, A, R = D[:, 0], D[:, 1], D[:, 2]
        ok = np.isfinite(A) & np.isfinite(R); t, A, R = t[ok], A[ok], R[ok]
        for i in range(1, len(t) - 1):
            h1, h2 = t[i] - t[i - 1], t[i + 1] - t[i]
            if max(h1, h2) > 2.5:
                continue
            w = np.array([-h2 / (h1 * (h1 + h2)), (h2 - h1) / (h1 * h2), h1 / (h2 * (h1 + h2))])
            P.append([A[i], R[i], w @ A[i - 1:i + 2], w @ R[i - 1:i + 2]])
    P = np.array(P)
    out = dict(n=len(P))
    for deg in (2, 3):
        Th, names = library(P[:, :2], ["A", "R"], deg)
        out[f"degree{deg}"] = {"A'": fit(Th, names, P[:, 2]), "R'": fit(Th, names, P[:, 3])}
    return out


if __name__ == "__main__":
    res = dict(silverbox=silverbox(), chemostat=chemostat())
    json.dump(res, open("results/realdata_check.json", "w"), indent=1)
    sb = res["silverbox"]["y_ddot"]
    print("silverbox n", res["silverbox"]["n"], "1-R2", f"{sb['one_minus_R2']:.1e}", "esindy", sb["esindy"])
    for deg in (2, 3):
        for c, r in res["chemostat"][f"degree{deg}"].items():
            print("chemostat deg", deg, c, "R2", round(1 - r["one_minus_R2"], 3), "esindy", r["esindy"])
