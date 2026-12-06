# Noise-aware active equation discovery

Given a few noisy measurements and the current SINDy result, which experiment should be run next so that the next equation is better?

This repository answers that with one noise model. The model fixes how the equation is identified and how the next experiment is chosen. It is compared, on the published protocols, against the two active methods it builds on:

- **Active E-SINDy** (Fasel et al. 2022): ensemble variance.
- ***How Low Can You Go?*** (Larrañaga, Fasel & Brunton 2026): ensemble variance on trajectories and a residual-weighted ensemble score on PDEs, with **D-optimal design** as its baseline. D-optimal is compared here as the classical design criterion; the PDE score of that paper uses the candidate's measured label and was left out.

**Main result: the choice of experiments.** With the identifier held fixed:

- The two published selection criteria pick the noisiest places and are worse than random sampling in all four point-type settings.
- Our criterion, pivoted QR on the noise-whitened library, is better than ensemble variance in 31 of 95 configurations and worse in 10, and better than D-optimal in 33 and worse in 3.
- When experiments are few it pays most: after 11 chosen experiments it recovers the exact equation in 78% of runs, against 65% for random sampling, 70% for ensemble variance and 67% for D-optimal (74 configurations, 256 seeds).
- Near 100 points random sampling catches up, and on trajectories ensemble variance remains the best criterion.

**Current main method for point experiments: one noise model for all equations together** ([docs/METHOD.md](docs/METHOD.md) 3.2, [RESULTS 22](docs/RESULTS.md)). One state error enters every equation, so the residuals of one experiment have the d × d covariance `S = ΞᵀCΞ ≈ σ²JJᵀ`. Identification whitens by `S` (to first order: the error measured in state space), and the next experiment maximises `log det(I + S^{-1/2} V S^{-1/2})`, its expected information gain. Same identifier for every rule, 11 chosen experiments, exact recovery:

| | random | ensemble variance | D-optimal | space filling | **ours** |
|---|---|---|---|---|---|
| 40 configurations, 128 seeds | 74.6 | 77.4 | 75.8 | 82.8 | **84.8** |
| widened range, 34 configurations, 128 seeds | 83.3 | 84.4 | 87.6 | 89.6 | **92.5** |

Ahead of every rule in all seven robustness settings except space filling, which it ties in three (RESULTS 22). Michaelis–Menten (a conservation law makes `S` singular) and Arrhenius at 10% noise remain losses.

Slides (3 pages, PDF): [slides/noise-aware-active-esindy.pdf](slides/noise-aware-active-esindy.pdf).

## The idea in one formula

A sparse-regression row is `r = b − a·ξ`. The features `a` and the target `b` are both computed from noisy measurements `m`. To first order:

```
Cov(r) = σ² J Jᵀ,      J = ∂r/∂m = ∂b/∂m − (∂a/∂m) ξ
```

So the regression noise is not constant. It depends on where the experiment was run and on the equation itself, and rows that share a measurement are correlated. E-SINDy and the acquisition scores built on it assume constant, independent noise.

![The same state noise gives regression errors that differ by more than an order of magnitude, as the formula predicts](figs/noise_explain.png)

An identified equation can be wrong in only two ways. Each part of the method fixes one of them:

| Error | Cause | Fix |
|---|---|---|
| **extra terms** | wrong standard errors, because the noise model is wrong, and a threshold that looks only at coefficient size | **identification**: whiten each experiment's rows with `σ²JJᵀ`, then keep a term only if its coefficient passes `λ` *and* `t² ≥ log n` (the BIC test, valid only after whitening) |
| **missing terms** | not enough information about that term | **acquisition**: choose the experiment whose rows, whitened by the same noise model, are least covered by the data (pivoted QR on the whitened library). |

No new hyperparameters are added. E-SINDy's bagging, `λ = 0.2` and inclusion thresholds stay unchanged, and `σ` cancels out. The algorithm never uses the true equation or a candidate's label. The full algorithm is in [docs/METHOD.md](docs/METHOD.md).

Settings are all special cases of the same formula:

| Setting | `J` | Acquisition |
|---|---|---|
| point observations (state noisy, derivative exact) | `−∇f(x)`, one row | whitened pivoted QR |
| trajectories (integral form) | ±1 at window ends minus quadrature weights × `∇f`; one trajectory is one correlated block | ensemble variance (see limits) |
| PDE (noise on `u_t` only) | constant, so weights are 1 | pivoted QR |
| network dynamics (graph known) | 10×10 per snapshot, sparse along the edges | whitened pivoted QR |

## A time-series and state-estimation view

A trajectory experiment is a state-space model: `x_{k+1} = F(x_k; ξ) + w_k`, `y_k = x_k + v_k`. The noise formula above is the linearised measurement model of an extended Kalman filter, applied to the regression residual instead of the state. Whitening with `σ²JJᵀ` marginalises the state noise to first order; it never conditions on an estimate of the state.

Three experiments place the method next to standard time-series tools (details in [docs/RESULTS.md](docs/RESULTS.md), sections 11–12):

| Question | Result |
|---|---|
| **Classical joint state-parameter estimation.** An unscented Kalman filter on the augmented state `[x, coefficients]` with sequential thresholding (`jukf`), 8 trajectory configurations | mean recovery 28.2 passive, 43.5 with our active selection; ours 61.1. Ours is better in 6 of 8 and tied in 2. Our acquisition improves the joint UKF in 7 of 8 |
| **Smoothing as a front end.** UKF + Rauch–Tung–Striebel smoother with process noise from the E-SINDy ensemble; regression rows rebuilt from smoothed states with the smoother's joint covariance (`esindy_wts`) | the smoother is calibrated (state RMSE 1.59 → 0.50 on Lorenz, predicted sd 0.51), but structure recovery does not improve: 7 ties and 1 loss (Lorenz 10%: 12.8 vs 26.2). Smoothing with the current model pulls the states toward its false terms. **Not adopted** |
| **Transformer proposes, probabilistic model verifies.** A pretrained ODEFormer returns a beam of 10 candidates; each is scored with the likelihood of our noise model (whitened BIC) | ODEFormer's top candidate is exactly right in 10.9% of 384 trajectories. When the truth is in its beam (75 cases), our score picks it in 72. Our identification alone: 45.6%; choosing among ours plus the beam: **51.3%** (+5.7 ± 1.5) |

## Not specific to SINDy

The same test was run with a different proposer: a genetic-programming symbolic regressor whose Pareto front is the committee (query-by-committee, as in Haut et al. 2023), with no SINDy and no fixed library. See [docs/RESULTS.md](docs/RESULTS.md), section 13.

- Committee disagreement picks points with 1.5–1.9× the average noise, 79–98% of them at the edge of the box, and is worse than random sampling in all 8 configurations.
- I-optimal design on the committee's genes, with whitened rows and a noise-weighted fit, beats disagreement in 8 of 8 and random in 6 of 8 (2 ties).
- Simply dividing the disagreement by the local noise does not fix it.

## Related work: what is and is not new here

The principle is not new. Weighting a measurement's information by its own noise is standard in optimal design, and it has been worked out for exactly this kind of noise:

- **Konstantinou & Dette (2015)**, locally optimal designs for errors-in-variables models. For `Y = m(x, θ) + η` observed at `X = x + ε`, the information matrix of the maximum-likelihood estimator is `Σ ω_i ∇θm ∇θmᵀ / σ₁(x_i)` with `σ₁ = (1, ∂m/∂x) Σ (1, ∂m/∂x)ᵀ`. With no response noise this is `σ²‖∂m/∂x‖²`, the first-order formula used here, and D-optimality on that matrix is the whitened pivoted-QR score. Their setting: a known model with 2–3 parameters and one covariate (Michaelis–Menten, EMAX, exponential), a design computed once at assumed parameter values, first-order asymptotics.
- Sequential designs for errors-in-variables models go back to Keeler & Reilly (1992) and Dovì et al. (1993), as cited there.
- Active learning under heteroscedastic noise in general: Chaudhuri et al. (2017), Weltz et al. (2023).
- Inside SINDy, covariance-weighted (GLS) identification with heteroscedastic noise appears in a 2026 preprint on multi-fidelity SINDy, for identification, not for choosing experiments.

What this repository adds is narrower:

1. The diagnosis for SINDy: the published ensemble-variance rule and classical D-optimal design ignore this noise, sample where it is largest, and after 11 experiments are no better than random sampling.
2. The errors-in-variables design criterion used sequentially when the model structure is unknown: the information matrix is over the whole library, the slope comes from the current sparse estimate, and the same noise model also drives the significance test.
3. Exact propagation of the noise instead of the first-order formula, which is what makes the rule hold on strongly curved libraries.

Two searches found no earlier use of a noise-aware acquisition in SINDy; that is a search result, not a proof.

## One run, step by step

The run uses Selkov glycolysis at 5% state noise. Ten initial points come from a limited range, and the 11 chosen experiments may leave it. The identifier is the same in all three panels; only the selection rule differs.

![Fig. 1: initial data and the equations found from it](figs/small_process_1.png)
![Fig. 2: the next 11 experiments chosen by each selection rule](figs/small_process_2.png)
![Fig. 3: equations and trajectories after 21 points](figs/small_process_3.png)

## Results

The question is the choice of experiments, so the identifier is the same in every column and only the selection rule changes. Protocol: point experiments, 10 random initial states, then 11 experiments chosen one by one from 200 candidates. 74 configurations (18 polynomial, 22 biology, chemistry and materials models, 34 with a widened range), 256 seeds each. Cells give exact recovery (%) after k chosen experiments and, in brackets, ours against that column: better / tie / worse configurations. Full tables: [docs/RESULTS.md](docs/RESULTS.md), section 17; `python src/small_table.py`.

![Recovery after each chosen experiment, same identifier, four selection rules](figs/final_curve.png)

| k | Random | Ensemble variance | D-optimal | **Ours: least squares + QR** | Least squares + I-optimal | Ensemble + QR | Ensemble + I-optimal | Ensemble only |
|---|---|---|---|---|---|---|---|---|
| 3 | 39.6 (52/21/1) | 47.8 (29/41/4) | 46.3 (31/42/1) | 51.3 | 49.9 (5/69/0) | 50.7 (4/67/3) | 48.3 (18/56/0) | 49.3 (14/57/3) |
| 7 | 58.3 (51/23/0) | 65.4 (35/39/0) | 62.4 (39/35/0) | 72.0 | 70.2 (10/61/3) | 71.5 (4/69/1) | 68.5 (17/54/3) | 70.2 (11/59/4) |
| 11 | 65.4 (46/26/2) | 70.0 (39/32/3) | 66.5 (48/26/0) | 77.8 | 76.0 (11/62/1) | 77.8 (2/71/1) | 75.7 (12/57/5) | 76.4 (9/62/3) |

- **Ours is one score: how new a point is, divided by how noisy a measurement there is.** After 11 experiments it is 12.4 ± 1.7 points above random sampling, 7.9 ± 1.3 above ensemble variance and 11.3 ± 1.6 above D-optimal, and worse in at most 3 of 74 configurations.
- **The gain is the denominator.** The three rules it beats are the ones that do not divide by the noise.
- **More elaborate numerators do not help.** Adding the ensemble's covariance changes nothing (0.0 ± 0.4); using it alone or switching to I-optimal is 1.4 to 2.1 points worse.

![Polynomial systems](figs/final_points.png)
![Curved libraries, widened range](figs/final_wide.png)

The sections below are earlier and wider comparisons (about 100 points, trajectories, PDE, network dynamics, whole methods). They are kept for the record and are outside the scope of the slides.

### Selection only: same identifier, different acquisition

At the standard budget of about 100 points, with the identifier again held fixed and only the acquisition changing (`python src/selection.py`; [docs/RESULTS.md](docs/RESULTS.md), section 14). Cells give mean recovery and, in brackets, our acquisition against that column: better / tie / worse configurations.

With our identifier:

| Setting | Configs | Random | Ensemble variance | D-optimal | I-optimal variant, whitened | **Ours: pivoted QR, whitened** |
| --- | --- | --- | --- | --- | --- | --- |
| point observations | 18 | 90.5 (3/15/0) | 86.1 (8/8/2) | 86.4 (7/11/0) | 93.4 (0/17/1) | 93.1 |
| domain models, original range | 22 | 65.3 (2/13/7) | 57.7 (6/13/3) | 50.3 (7/12/3) | 63.4 (1/15/6) | 60.3 |
| experiments may leave the range | 34 | 83.8 (3/30/1) | 77.3 (10/22/2) | 72.8 (12/22/0) | 86.3 (0/31/3) | 83.9 |
| network dynamics | 9 | 77.5 (1/8/0) | 67.1 (5/4/0) | 66.4 (6/3/0) | 79.1 (0/9/0) | 79.3 |
| trajectories | 8 | 44.1 (8/0/0) | 60.7 (0/5/3) | 57.5 (0/8/0) | 57.6 (0/7/1) | 57.2 |
| PDE | 4 | 33.2 (4/0/0) | 60.0 (2/2/0) | 63.2 (1/3/0) | 62.7 (0/4/0) | 64.4 |
| **all** | 95 | 21/66/8 | 31/54/10 | 33/59/3 | 1/83/11 |  |

- Against the two published active criteria our acquisition is better in 31 and 33 configurations and worse in 10 and 3. With the original E-SINDy identifier the counts are 31 / 15 and 30 / 6.
- Both published criteria are worse than random sampling in all four point-type settings.
- At this budget (about 100 points) the gain over random sampling is small, and on the domain models our acquisition is lower than random.
- The I-optimal variant adds an average over the feasible range to the score. It is equivalent on polynomial libraries and about 3 points higher on the domain models.

### Whole methods at about 100 points

Here the identifier changes together with the acquisition, so part of each gain comes from identification.

The metric is exact-support recovery averaged over the whole acquisition curve, then over seeds (32–64 per configuration). "Better / tie / worse" is the paired difference over seeds, beyond 2 standard errors.

- **Ours** is our identifier with the whitened pivoted-QR acquisition (ensemble variance on trajectories).
- **Bayesian SINDy + active** is sparse Bayesian learning (Zhang & Lin 2018) with the I-optimal variant of our acquisition added. It is the strongest literature identifier we found. Weak SINDy and Modified SINDy were also re-implemented and given active selection; see [docs/RESULTS.md](docs/RESULTS.md).
- Random sampling is a reference only, not a competitor.

| Setting | Configs | vs Active E-SINDy | vs D-optimal | vs Bayesian SINDy + active | Mean: ours / best competitor |
|---|---|---|---|---|---|
| point observations, 6 ODEs × 5/10/20% | 18 | 15 / 3 / 0 | 15 / 3 / 0 | 11 / 5 / 2 | **93.1** / 71.4 |
| biology, chemistry, materials, 11 models × 5/10% | 22 | 13 / 9 / 0 | 15 / 6 / 1 | 6 / 9 / 7 | 60.3 / **62.8** |
| **experiments may leave the initial range**, 17 models | 34 | 30 / 4 / 0 | 30 / 4 / 0 | 22 / 9 / 3 | **83.9** / 59.8 |
| trajectories, 4 ODEs × 5/10% | 8 | 8 / 0 / 0 | – | 6 / 2 / 0 | **60.7** / 47.0 |
| PDE (Burgers, Kuramoto–Sivashinsky) × 50/100% | 4 | 4 / 0 / 0 | 4 / 0 / 0 | 1 / 1 / 2 | 64.4 / **72.6** |
| network dynamics (SIS, bistable, competition) × 5/10/20% | 9 | 8 / 1 / 0 | 8 / 1 / 0 | 6 / 3 / 0 | **79.3** / 62.1 |

Per-configuration tables come from `python src/report.py` and are collected in [docs/RESULTS.md](docs/RESULTS.md).

![Recovery curves, point-observation setting](figs/points.png)

### Noise propagated by quadrature

The formula above is first order. Where the library is curved it underestimates the noise and ignores the bias of noisy features, and a design criterion measures exactly there. `src/exact_noise.py` propagates the noise without linearisation: given a measured state, the mean and covariance of the true feature row come from Gauss–Hermite quadrature, the regression uses the mean, and each row is whitened with its exact residual variance. Nothing is tuned; σ² is estimated from the first-order fit ([docs/RESULTS.md](docs/RESULTS.md), section 16).

| Setting | First-order: random / ours | Exact: random / ours | Exact vs first-order, ours |
|---|---|---|---|
| small budget, all point-type (74), after 11 | 63.7 / 72.9 | 66.4 / **76.5** | 6 / 68 / 0 |
| standard budget, polynomial systems (18) | 91.6 / 93.3 | 89.7 / 93.2 | 2 / 16 / 0 |
| standard budget, domain models (22) | 65.3 / 60.3 | 68.3 / **69.2** | 7 / 14 / 1 |
| standard budget, widened range (34) | 83.8 / 83.9 | 85.7 / **89.1** | 6 / 28 / 0 |

It removes most of the loss to random sampling at 100 points and changes nothing on polynomial systems. "Exact" in the table is shorthand: only the mean and covariance of each feature row are propagated, under Gaussian noise with an estimated σ; the error itself is skewed and is still treated as Gaussian. The other tables and figures in this README still use the first-order model.

### Where it does not win

- **Collinear libraries.** The "threshold + test" selection is weaker than ARD (Bayesian SINDy) when library columns are nearly parallel, and on the domain models at about 100 points Bayesian SINDy with active sampling is ahead on average (62.8 against 60.3). Examples are the Hill toggle switch, Selkov at 10% on its original range, and SIS at 20% on a graph, where column correlations are 0.95–0.99. ARD is weaker on high-noise polynomial systems (Lorenz 20%: 19 vs 77). We tried to unify the two and failed. Every unified variant lost badly on one side.
- **PDE with target-only noise.** Whitening does nothing there, and ARD wins on Burgers.
- **Against random sampling on the domain models, at about 100 points.** With the identifier fixed, our acquisition is lower than random in 7 of 22 configurations (toggle, Allen–Cahn, Selkov 10%, Michaelis–Menten 5%, Arrhenius 10%). The diagnosis below was run with the I-optimal variant, which loses on the same models. The errors are extra terms that grow with the data. When the noise follows the first-order model exactly, the loss disappears (ours is at least as good as random in all 8 tested configurations), so the cause is the second-order effect of state noise that the noise model omits. Active selection concentrates points at the edge of the range and makes the test sensitive to it. A second-order correction of the features removes part of the loss (mean 53.7 to 56.7 on 8 configurations) but lowers random sampling by 5 points and fails on libraries with poles, so it is not adopted.
- **Trajectories.** A design criterion must predict which states a candidate initial condition will visit, using the current, possibly wrong, model. It trails ensemble variance by 3–11 points. With the true model's prediction it catches up, so the trajectory setting keeps ensemble variance and only the identification changes. Letting every ensemble member simulate the candidate and scoring how well it tells them apart closes most of the gap (59.3 against 60.7) but does not beat ensemble variance.
- **Acquisition gain over random on graphs is small at the standard budget** (+1.8 on average). Random network states already cover the space evenly, so most of the gain there comes from identification.
- **Information limits.** On the original range, Arrhenius cannot be identified by any sampling: a c-optimal bound needs over 10⁴ points. Allowing experiments outside the range helps, but only partly (Arrhenius 10%: 7.6%).

## Reproduce

Python 3.10+:

```bash
pip install -r requirements.txt
```

```bash
python src/report.py
```

Each experiment below writes `results/<setting>.json`. Pass `-` for any argument to keep its default.

```bash
python src/experiments.py points 64
```

```bash
python src/experiments.py traj 64
```

```bash
python src/experiments.py pde 64 - 0.5,1
```

```bash
python src/domains.py 32
```

```bash
python src/expand.py 32
```

```bash
python src/graphs.py 32
```

Checks run in CI. They confirm noise-free identifiability of every model, and that measured residual noise matches the formula:

```bash
python src/domains.py check
```

```bash
python src/graphs.py check
```

Figures:

```bash
python src/plot.py results/points.json
```

```bash
python src/noise_explain.py
```

```bash
python src/process_fig.py selkov 0.05 0
```

```bash
python src/slide_figs.py
```

## Repository layout

| Path | Contents |
|---|---|
| `src/noise_aware.py` | the method: libraries, noise model and whitening (`whiten`), E-SINDy with the significance test (`stlsq`, `esindy`, `identify`), acquisition scores (`qr_score` = ours, `prediction_score` = its I-optimal variant, `variance_score`, `dopt_score`) |
| `src/experiments.py` | point, trajectory and PDE protocols; the trial loop `run_trial` |
| `src/domains.py` | general function library; 11 biology, chemistry and materials models |
| `src/expand.py` | protocol where experiments may leave the initial range |
| `src/graphs.py` | network-dynamics protocol: graph library with exact gradients, snapshot experiments |
| `src/baselines.py` | Weak SINDy, Bayesian SINDy (SBL) and Modified SINDy, re-implemented from the papers; joint state-parameter UKF |
| `src/state_estimation.py` | unscented Kalman filter and RTS smoother for the trajectory setting; rows rebuilt from smoothed states |
| `src/compare_pretrained.py` | passive comparison with the pretrained ODEFormer |
| `src/generate_verify.py` | ODEFormer beam candidates scored by the whitened BIC of our noise model |
| `src/pareto_committee.py` | the same diagnosis and fix on a different proposer: a genetic-programming Pareto committee |
| `src/selection.py` | selection-only tables: the identifier is fixed and only the acquisition changes |
| `src/exact_noise.py` | noise propagated without linearisation: expected features and exact residual variance by Gauss–Hermite quadrature |
| `src/small_table.py`, `src/final_figs.py` | the final small-budget comparison of eight selection rules (256 seeds) and its three figures |
| `src/small_budget.py`, `src/small_figs.py` | small-budget protocol (10 initial points, 11 chosen experiments) and its figures |
| `src/selection_diagnosis.py` | why selection loses to random on some domain models: first-order-noise control and sampling locations |
| `src/report.py`, `src/plot.py`, `src/noise_explain.py`, `src/process_fig.py`, `src/slide_figs.py` | tables and figures (`slide_figs.py` draws the slide figures) |
| `slides/` | the slide deck as PDF |
| `results/` | raw results (`*.json`) and printed summaries (`*.txt`) |
| `docs/METHOD.md` | full algorithm, hyperparameters, every protocol |
| `docs/RESULTS.md` | all tables, diagnostics and approaches that were tried and dropped |

## References

- U. Fasel, J. N. Kutz, B. W. Brunton, S. L. Brunton. Ensemble-SINDy. *Proc. R. Soc. A* 478 (2022).
- A. Larrañaga, U. Fasel, S. L. Brunton. How Low Can You Go? Active learning for sparse model discovery in the ultra-low-data limit. arXiv:2606.12182 (2026). Its own acquisition is ensemble-based; D-optimal design is its baseline. No code was released, so unspecified settings follow the Active E-SINDy code.
- G. E. P. Box, N. R. Draper. A basis for the selection of a response surface design. *JASA* 54 (1959): the I-optimal criterion.
- M. Konstantinou, H. Dette. Locally optimal designs for errors-in-variables models. *Biometrika* 102 (2015).
- K. Chaudhuri, P. Jain, N. Natarajan. Active heteroscedastic regression. *ICML* (2017).
- Z. Drmač, S. Gugercin. A new selection operator for the discrete empirical interpolation method. *SIAM J. Sci. Comput.* 38 (2016); K. Manohar, B. W. Brunton, J. N. Kutz, S. L. Brunton. Data-driven sparse sensor placement for reconstruction. *IEEE Control Syst. Mag.* 38 (2018): pivoted QR for selecting measurements.
- D. A. Messenger, D. M. Bortz. Weak SINDy. *Multiscale Model. Simul.* 19 (2021).
- S. Zhang, G. Lin. Robust data-driven discovery of governing physical laws with error bars. *Proc. R. Soc. A* 474 (2018).
- K. Kaheman, S. L. Brunton, J. N. Kutz. Automatic differentiation to simultaneously identify nonlinear dynamics and extract noise probability distributions. *Mach. Learn.: Sci. Technol.* 3 (2022).
- S. d'Ascoli et al. ODEFormer. *ICLR* (2024).
- S. Särkkä. Unscented Rauch–Tung–Striebel smoother. *IEEE Trans. Autom. Control* 53 (2008).

This is a research prototype on synthetic benchmarks, not a peer-reviewed result.
