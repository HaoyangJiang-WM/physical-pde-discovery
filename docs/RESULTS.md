# Results

All numbers are exact-support recovery (%) averaged over the acquisition curve and over seeds. Settings are described in [METHOD.md](METHOD.md).

## 1. Final comparison

Tables are produced by `python src/report.py` from `results/*.json`. For each configuration, the best value is in bold.

- **Ours** is our identifier with the whitened pivoted-QR acquisition (ensemble variance on trajectories).
- The bottom row gives the paired comparison of ours against each column (better / tie / worse, by more than 2 standard errors over common seeds).
- "Bayesian SINDy + active" is sparse Bayesian learning with the I-optimal variant of our acquisition (32 seeds).
- "our identification + random" is a reference, not a competitor.

### Point observations (Active E-SINDy protocol) (18 configurations)

| system | noise | Active E-SINDy | D-optimal | Bayesian SINDy + active | **ours** | our identification + random |
|---|---|---|---|---|---|---|
| lorenz | 5% | 66.0 | 65.1 | 52.4 | **94.6** | 91.5 |
| lorenz | 10% | 22.7 | 18.4 | 30.9 | **84.9** | 81.6 |
| lorenz | 20% | 2.6 | 2.1 | 19.1 | **76.2** | 58.2 |
| vanderpol | 5% | 93.1 | 98.1 | 95.1 | **100.0** | **100.0** |
| vanderpol | 10% | 69.6 | 81.9 | 62.8 | **96.5** | **96.5** |
| vanderpol | 20% | 20.7 | 31.1 | 20.1 | **89.6** | 83.0 |
| hopf | 5% | **100.0** | 99.8 | **100.0** | **100.0** | **100.0** |
| hopf | 10% | 73.6 | 78.8 | 95.1 | 99.1 | **99.3** |
| hopf | 20% | 48.8 | 58.2 | 16.0 | **90.1** | 86.5 |
| lotka | 5% | **100.0** | **100.0** | **100.0** | **100.0** | **100.0** |
| lotka | 10% | 91.0 | 93.4 | **99.7** | 99.1 | **99.7** |
| lotka | 20% | 33.3 | 29.0 | **97.6** | 93.6 | 91.7 |
| chen | 5% | 56.2 | 52.6 | **96.2** | 87.0 | 87.7 |
| chen | 10% | 14.8 | 11.6 | 78.5 | 84.0 | **85.2** |
| chen | 20% | 1.0 | 1.2 | 63.5 | **81.2** | 68.6 |
| duffing | 5% | 99.8 | **100.0** | **100.0** | **100.0** | **100.0** |
| duffing | 10% | 97.6 | 94.1 | 98.3 | **100.0** | **100.0** |
| duffing | 20% | 38.2 | 50.3 | 59.0 | **99.8** | **99.8** |
| **mean** | | 57.2 | 59.2 | 71.4 | 93.1 | 90.5 |
| ours: better / tie / worse | | 15/3/0 | 15/3/0 | 11/5/2 |  | 3/15/0 |

### Biology, chemistry and materials models, original range (22 configurations)

| system | noise | Active E-SINDy | D-optimal | Bayesian SINDy + active | **ours** | our identification + random |
|---|---|---|---|---|---|---|
| sir | 5% | 95.5 | 94.1 | **99.3** | 98.6 | 99.0 |
| sir | 10% | 53.1 | 54.5 | **90.6** | 87.5 | 88.9 |
| fhn | 5% | 99.0 | 98.3 | **100.0** | 99.7 | 99.7 |
| fhn | 10% | 87.5 | 85.8 | **99.0** | **99.0** | 98.6 |
| selkov | 5% | 2.1 | 3.5 | **79.2** | 64.9 | 64.9 |
| selkov | 10% | 0.0 | 0.3 | **28.5** | 2.1 | 16.3 |
| toggle | 5% | 52.1 | 35.4 | **93.4** | 41.7 | 69.4 |
| toggle | 10% | 18.4 | 7.3 | **75.0** | 16.7 | 48.3 |
| mm | 5% | 47.6 | 1.0 | 64.9 | 61.1 | **75.7** |
| mm | 10% | 5.6 | 0.0 | 18.1 | 32.6 | **42.4** |
| brusselator | 5% | 1.7 | 3.5 | **92.7** | 84.4 | 74.3 |
| brusselator | 10% | 0.0 | 0.0 | **47.9** | 38.2 | 33.0 |
| binding | 5% | 96.5 | 95.1 | **99.3** | 97.9 | 97.2 |
| binding | 10% | 70.5 | 68.4 | **93.8** | 90.3 | 86.5 |
| arrhenius | 5% | 0.0 | 0.0 | 0.0 | 5.9 | **12.2** |
| arrhenius | 10% | 0.0 | 0.0 | 0.0 | 0.3 | **9.7** |
| allencahn | 5% | 12.8 | 4.5 | 26.4 | 78.8 | **94.8** |
| allencahn | 10% | 1.4 | 0.7 | 11.8 | 60.8 | **78.5** |
| grain | 5% | **100.0** | **100.0** | **100.0** | **100.0** | **100.0** |
| grain | 10% | 59.4 | 48.3 | 92.4 | **100.0** | **100.0** |
| landau | 5% | 37.8 | **55.6** | 18.1 | 33.0 | 42.7 |
| landau | 10% | 35.8 | 37.5 | **50.7** | 33.0 | 5.2 |
| **mean** | | 39.9 | 36.1 | 62.8 | 60.3 | 65.3 |
| ours: better / tie / worse | | 13/9/0 | 15/6/1 | 6/9/7 |  | 2/13/7 |

### Experiments may leave the initial range (34 configurations)

| system | noise | Active E-SINDy | D-optimal | Bayesian SINDy + active | **ours** | our identification + random |
|---|---|---|---|---|---|---|
| sir | 5% | 95.8 | 97.2 | **99.7** | 98.6 | 99.0 |
| sir | 10% | 76.4 | 84.0 | **95.5** | 94.4 | 91.0 |
| fhn | 5% | 97.6 | 95.8 | 97.6 | **99.7** | **99.7** |
| fhn | 10% | 70.5 | 75.3 | 70.5 | **99.3** | **99.3** |
| selkov | 5% | 4.2 | 10.4 | 78.8 | **89.6** | 77.4 |
| selkov | 10% | 0.0 | 0.3 | 14.9 | 40.6 | **44.4** |
| toggle | 5% | 85.8 | 83.0 | **99.0** | 89.6 | 85.8 |
| toggle | 10% | 58.3 | 43.1 | **90.3** | 58.0 | 69.4 |
| mm | 5% | 77.4 | 13.9 | 60.8 | **93.4** | 88.5 |
| mm | 10% | 27.8 | 2.1 | 32.6 | **68.4** | 66.0 |
| brusselator | 5% | 5.2 | 17.7 | **91.3** | 89.9 | 85.4 |
| brusselator | 10% | 0.3 | 0.7 | 37.8 | **49.3** | 49.0 |
| binding | 5% | 96.9 | 96.9 | **99.3** | 97.9 | 97.9 |
| binding | 10% | 81.9 | 87.2 | **95.8** | 95.1 | 89.2 |
| arrhenius | 5% | 0.3 | 0.3 | 16.7 | 41.0 | **51.4** |
| arrhenius | 10% | 0.0 | 0.3 | 0.0 | 6.2 | **17.7** |
| allencahn | 5% | 87.8 | 88.5 | 95.8 | **99.3** | 99.0 |
| allencahn | 10% | 60.8 | 39.6 | 82.3 | **97.9** | 97.2 |
| grain | 5% | 94.1 | 96.9 | 96.5 | **100.0** | **100.0** |
| grain | 10% | 31.6 | 43.4 | 29.2 | **100.0** | **100.0** |
| landau | 5% | 15.3 | 11.8 | 48.6 | **90.6** | 90.3 |
| landau | 10% | 2.8 | 19.8 | 5.6 | **84.7** | 83.0 |
| lorenz | 10% | 14.6 | 13.2 | 44.1 | **86.1** | 85.4 |
| lorenz | 20% | 1.7 | 2.1 | 19.1 | **75.3** | 64.9 |
| chen | 10% | 11.8 | 10.4 | 80.6 | 85.8 | **90.6** |
| chen | 20% | 1.0 | 0.3 | 67.7 | 79.9 | **81.2** |
| vanderpol | 10% | 74.0 | 69.8 | 24.3 | **94.8** | **94.8** |
| vanderpol | 20% | 36.5 | 38.2 | 6.9 | 63.9 | **68.1** |
| duffing | 10% | 72.2 | 86.1 | 81.9 | **100.0** | **100.0** |
| duffing | 20% | 54.9 | 52.4 | 15.6 | 99.7 | **100.0** |
| hopf | 10% | 71.5 | 74.0 | 53.5 | 99.0 | **99.3** |
| hopf | 20% | 56.6 | 50.0 | 3.1 | **90.6** | 88.5 |
| lotka | 10% | 99.3 | 99.3 | **99.7** | 99.3 | **99.7** |
| lotka | 20% | 86.8 | 92.7 | **97.6** | 96.2 | 95.5 |
| **mean** | | 48.6 | 47.0 | 59.8 | 83.9 | 83.8 |
| ours: better / tie / worse | | 30/4/0 | 30/4/0 | 22/9/3 |  | 3/30/1 |

### Trajectories (How Low Can You Go? ODE protocol); ours uses ensemble variance here (8 configurations)

| system | noise | Active E-SINDy | Bayesian SINDy + active | Modified SINDy + active | Weak SINDy + active | **ours** | our identification + random |
|---|---|---|---|---|---|---|---|
| lorenz | 5% | 16.1 | 11.9 | 0.0 | 0.0 | **56.4** | 38.9 |
| lorenz | 10% | 1.4 | 1.2 | 0.0 | 0.0 | **25.5** | 8.4 |
| vanderpol | 5% | 64.5 | **74.4** | 56.2 | 22.5 | 72.8 | 66.1 |
| vanderpol | 10% | 47.7 | **65.9** | 44.1 | 14.1 | 64.7 | 55.2 |
| hopf | 5% | 60.8 | 65.6 | 51.9 | 0.3 | **69.5** | 55.8 |
| hopf | 10% | 48.6 | 43.8 | 27.5 | 0.0 | **59.4** | 38.6 |
| lotka | 5% | 65.9 | 64.4 | 14.7 | 33.8 | **73.0** | 53.1 |
| lotka | 10% | 56.6 | 48.4 | 4.7 | 21.9 | **64.5** | 36.6 |
| **mean** | | 45.2 | 47.0 | 24.9 | 11.6 | 60.7 | 44.1 |
| ours: better / tie / worse | | 8/0/0 | 6/2/0 | 8/0/0 | 8/0/0 |  | 8/0/0 |

### PDE (How Low Can You Go? PDE protocol); noise on the target only (4 configurations)

| system | noise | Active E-SINDy | D-optimal | Bayesian SINDy + active | **ours** | our identification + random |
|---|---|---|---|---|---|---|
| burgers | 50% | 39.6 | 37.2 | **79.5** | 61.6 | 4.5 |
| burgers | 100% | 7.8 | 3.3 | **55.9** | 33.2 | 2.3 |
| ks | 50% | 76.2 | 75.9 | 85.8 | **87.3** | 67.9 |
| ks | 100% | 42.2 | 30.6 | 69.1 | **75.5** | 58.3 |
| **mean** | | 41.4 | 36.7 | 72.6 | 64.4 | 33.2 |
| ours: better / tie / worse | | 4/0/0 | 4/0/0 | 1/1/2 |  | 4/0/0 |

### Network dynamics, topology known (9 configurations)

| system | noise | Active E-SINDy | D-optimal | Bayesian SINDy + active | **ours** | our identification + random |
|---|---|---|---|---|---|---|
| sis | 5% | 46.5 | 39.6 | 87.8 | **96.2** | 86.5 |
| sis | 10% | 4.9 | 2.8 | 55.6 | 62.8 | **63.9** |
| sis | 20% | 0.3 | 0.0 | **29.9** | 19.1 | 21.5 |
| bistable | 5% | **100.0** | **100.0** | **100.0** | **100.0** | **100.0** |
| bistable | 10% | 89.9 | 90.3 | 90.6 | **100.0** | **100.0** |
| bistable | 20% | 20.5 | 21.9 | 37.8 | **91.3** | 88.5 |
| competition | 5% | 42.7 | 49.0 | 85.1 | 99.0 | **99.3** |
| competition | 10% | 10.8 | 4.9 | 47.2 | **89.9** | 85.4 |
| competition | 20% | 0.3 | 0.7 | 24.7 | **55.2** | 52.4 |
| **mean** | | 35.1 | 34.3 | 62.1 | 79.3 | 77.5 |
| ours: better / tie / worse | | 8/1/0 | 8/1/0 | 6/3/0 |  | 1/8/0 |

## 2. Diagnosis of Active E-SINDy

| Observation | Cause |
|---|---|
| Errors are almost all extra terms; true terms are rarely lost (Lorenz fails mostly by adding x, y to ż) | λ compares coefficient size, not significance. An x term just above 0.2 contributes far less than the local noise and is still kept |
| Residual noise varies tens of times across the state space | state noise enters through the features, and E-SINDy treats it as constant |
| Points chosen by ensemble variance carry 1.4–2.1× the noise of random points and hug the box boundary | the ensemble varies most where the features are large, which is also where the noise is large |
| At ≥ 10% noise in the point setting, Active E-SINDy is worse than random sampling | as above: acquisition runs to the noisiest region |

## 3. The noise formula holds outside polynomial ODEs

The experiment covers 11 biology, chemistry and materials models (23 equations, including Hill, Michaelis–Menten and Arrhenius forms). With 5% state noise at 40,000 random states, it compares the measured residual sd with `σ‖∂f/∂x‖`:

| Field | Model | Measured / predicted | Noise spread within one equation |
|---|---|---|---|
| biology | SIR | 0.97–1.08 | 6–7× (third equation linear: 1×) |
| biology | FitzHugh–Nagumo | 0.98–1.04 | 5× (second linear: 1×) |
| biology | Selkov | 0.93–1.39 | 37–52× |
| biology | toggle switch (Hill) | 0.97–1.04 | 2.7× |
| chemistry | Michaelis–Menten | 0.93–1.07 | 38× |
| chemistry | Brusselator | 0.94–1.34 | 25–33× |
| chemistry | binding A+B⇌C | 0.98–1.01 | 3.9× |
| chemistry | Arrhenius | 0.91–1.32 | 13–15× |
| materials | Allen–Cahn | 1.00–2.09 | 31× |
| materials | grain growth | 0.98–1.12 | 20× |
| materials | Landau | 0.98–1.42 | 37× (first linear: 1×) |

In 20 of the 23 equations, the noise varies by more than 2× (median 13×); the other 3 are linear. The largest deviations occur where the Jacobian is near zero (Allen–Cahn), where the second-order term dominates. This check uses the true model on purpose; the algorithm does not.

## 4. Which part fixes which error

The table shows the share of runs with each kind of error at 20% noise, in the point setting:

| System | E-SINDy + variance: extra / missing | our identification + variance: extra / missing | ours: extra / missing |
|---|---|---|---|
| Lorenz | 97 / 7 | 11 / 57 | 15 / 12 |
| Chen | 99 / 0 | 16 / 21 | 17 / 6 |
| Van der Pol | 66 / 27 | 11 / 31 | 8 / 3 |
| Hopf | 30 / 34 | 8 / 26 | 10 / 2 |

- **Identification removes extra terms.** It cuts extra terms from 30–99% to 8–16%.
- **Variance sampling then loses true terms.** Paired with the original variance acquisition, missing terms rise to 21–57%, because that score samples the noisiest places.
- **Our acquisition recovers them.** With our acquisition, missing terms drop to 2–12%, and extra terms stay low.
- **Whitening and the test need each other.** On Lorenz and Chen, whitening alone does nothing and the test is needed. On Van der Pol and Hopf, the test alone makes things worse, because its standard errors are wrong, and whitening is needed.

## 5. Information limits: Arrhenius

A c-optimal design gives the best t² any sampling could reach for the constant and T terms of dT/dt. It assumes 100 points, a threshold t² = log 100 = 4.6, and that the true model is known:

| Upper temperature | 5%: best t² (const / T) | 5%: points needed | 10%: best t² | 10%: points needed |
|---|---|---|---|---|
| 1.6 (initial box) | 0.07 / 0.01 | 13,742 / 163,843 | 0.02 / 0.00 | 63,165 / 684,430 |
| 2.0 (widening rule) | 1.8 / 0.2 | 329 / 5,295 | 0.4 / 0.04 | 1,684 / 24,349 |
| 3.0 | 36.4 / 6.0 | 100 / 100 | 9.1 / 1.5 | 100 / 399 |
| 4.0 | 56.9 / 22.1 | 100 / 100 | 14.2 / 5.5 | 100 / 100 |

So on the original box no acquisition rule can identify Arrhenius. With the temperature widened to 4.0 (32 seeds, `results/arrhenius_T4.json`):

| Noise | Active E-SINDy | D-optimal | our identification + variance | ours |
|---|---|---|---|---|
| 5% | 1.0 | 1.7 | 38.9 | **51.4** |
| 10% | 0.3 | 0.0 | 2.4 | **12.5** |

The result points the way theory predicts, but stays far below the bound. The bound is for one term with a known model.

## 6. Trajectories: why a design criterion is not used there

Mean recovery over 32 seeds, with our identification:

| Acquisition | Lorenz 5% | Hopf 10% | Lotka–Volterra 10% |
|---|---|---|---|
| ensemble variance | 55.6 | 60.6 | 66.6 |
| I-optimal | 43.8 | 54.4 | 58.4 |
| I-optimal, candidate trajectories simulated with the true model (diagnostic only) | **54.4** | **60.6** | **66.9** |
| I-optimal, noise weights from the true model (diagnostic only) | 51.9 | 56.9 | 59.4 |

The gap comes from predicting which states a candidate initial condition will visit. It does not come from the criterion or from the noise weights. Fixes that were tried, none of which closed the gap:

| Fix | Lorenz 5% | Hopf 10% | Lotka–V. 10% |
|---|---|---|---|
| features at the initial state only | 46.2 | 55.0 | 54.4 |
| ensemble-mean model for the prediction | 48.4 | 57.8 | 58.4 |
| ensemble covariance in place of G⁻¹ | 51.9 | 52.5 | 61.3 |
| both | 43.4 | 55.6 | 61.6 |
| averaging I-optimal over ensemble members (pseudo-Bayesian) | tie with I-optimal | | |

**Lorenz 10% stays low because of an information limit.** The only missed term is −y in ẏ = 28x − y − xz, kept in 44% of runs; every other true term is kept 100% of the time. Even when the true structure is given, the median t² of −y is about 3, below log n ≈ 4.5. Dropping it is the correct behaviour under weak evidence. The original E-SINDy keeps it only because it also keeps about 3 extra terms.

## 7. Literature identifiers, passive and with our active selection

Each method was re-implemented from its paper (`src/baselines.py`) and run twice:

- **passive**, with random sampling, as in the paper;
- **active**, with our I-optimal acquisition.

The loop, candidates and budget are identical in both. Weak SINDy and Modified SINDy need time-ordered data, so they run only in the trajectory setting. Results are in `results/baselines.json`, 32 seeds.

| Setting | Configs | Bayesian SINDy passive / active |
|---|---|---|
| points | 18 | 74.2 / 71.4 |
| domain models, original box | 22 | 64.3 / 62.8 |
| widened range, domain models | 22 | 69.8 / 65.4 |
| widened range, polynomial ODEs | 12 | 59.9 / 49.5 |
| PDE | 4 | 37.2 / 72.6 |

| Trajectories (8 configs) | passive | active |
|---|---|---|
| Weak SINDy | 6.4 | 11.6 |
| Bayesian SINDy | 33.0 | 47.0 |
| Modified SINDy | 13.4 | 24.9 |

- Adding our acquisition improves all three literature methods on trajectories.
- Bayesian SINDy with our whitening added (`wsbl`) is never worse than plain Bayesian SINDy in 74 point-type configurations. The noise model helps another identifier too.
- Weak SINDy is poor here because each trajectory has only 10 samples, too short for its smooth test functions. This is a protocol mismatch, not a flaw of the method.

## 8. Pretrained model (passive)

Each seed gives one 100-sample noisy trajectory, the input format ODEFormer was trained on. All methods get the same data and no acquisition. ODEFormer runs with the official weights and beam size 50, with no training or tuning (`src/compare_pretrained.py`, 32 seeds, exact structure):

| System | Noise | E-SINDy | our identification | ODEFormer |
|---|---|---|---|---|
| Lorenz | 5 / 10% | 6.2 / 0.0 | **37.5** / 0.0 | 0.0 / 0.0 |
| Chen | 5 / 10% | 15.6 / 9.4 | **37.5** / 9.4 | 0.0 / 0.0 |
| Van der Pol | 5 / 10% | 100 / 81.2 | 100 / **93.8** | 12.5 / 9.4 |
| Duffing | 5 / 10% | 15.6 / 6.2 | **56.2 / 34.4** | 6.2 / 0.0 |
| Hopf | 5 / 10% | 40.6 / **12.5** | **59.4** / 3.1 | 0.0 / 0.0 |
| Lotka–Volterra | 5 / 10% | 50.0 / 46.9 | **65.6 / 50.0** | 28.1 / 25.0 |

ODEFormer does not know the answer is polynomial. In 169 of its 384 outputs it used non-polynomial terms such as sin or reciprocals. Only structure is compared here, not prediction accuracy.

## 9. Approaches tried and dropped

| Attempt | Target | Result | Decision |
|---|---|---|---|
| pseudo-Bayesian I-optimal (average over ensemble members) | trajectories, Landau 10% | 28 configs: 0 better / 28 tie / 0 worse vs I-optimal | dropped |
| model-discrimination design (T-optimal, grouped by structure) | imitating terms | vs I-optimal: 3 / 14 / 5 | dropped; useful only when candidates come from different libraries |
| unify selection: whitening + ARD (single, ensemble), Bayesian selection with a shared g-prior and Gibbs sampling over structures, with and without a non-local prior | collinear libraries | large gains on collinear libraries, but Lorenz and Chen 20% lose 14–60; with a minimum-effect prior the trade reverses | ensemble ARD kept as variant `esindy_wb` |
| second-order coefficient debiasing | attenuation bias | larger variance; coefficient error did not drop | dropped |
| A-optimal in place of D-optimal | saturating libraries | fixes Hill / Michaelis–Menten, but Lorenz 20% −45 | replaced by I-optimal |

The unification results (24 seeds, mean recovery):

| Variant | Lorenz 20% | Chen 20% | Hopf 20% | toggle 5% | M–M 5% | Allen–Cahn 10% |
|---|---|---|---|---|---|---|
| ours (E-SINDy + test) | **75.9** | **83.3** | 95.4 | 42.1 | 79.2 | 65.3 |
| whitening + single ARD | 44.9 | 63.4 | 95.4 | 96.8 | **99.5** | 47.7 |
| whitening + ensemble ARD (`esindy_wb`) | 48.1 | 69.0 | **95.8** | 97.2 | **99.5** | 53.7 |
| unified Bayesian selection (shared g, Gibbs) | 15.7 | 42.6 | 64.4 | **100** | 63.9 | **97.7** |
| same + non-local prior | **78.7** | 76.4 | 76.9 | 35.6 | 25.5 | 93.5 |

In theory, the threshold test, ARD and E-SINDy's inclusion frequency all approximate the same Bayesian model selection. In practice, no single version worked on both kinds of library:

- **Polynomial systems** need a minimum-effect constraint to block small spurious terms created by the noise approximation.
- **Collinear libraries** need that constraint relaxed, because the true coefficients themselves are unstable.

## 10. Attenuation bias

Noisy features also shrink the coefficients. In the point setting, with 100 random points and a whitened fit of the true structure, the mean ratio of estimated to true coefficient is:

| Noise | Mean ratio |
|---|---|
| 5% | 0.996–0.999 |
| 10% | 0.983–0.991 |
| 20% | 0.935–0.959 |

With random sampling this does not cause structural errors. Second-order debiasing brings the ratio back to 1.00–1.01, but increases the variance, so the coefficient error does not improve. It is not part of the method. With active selection on curved libraries the second-order effects do cause extra terms; see section 14.

## 11. Probabilistic state estimation in the trajectory setting

A trajectory experiment is the state-space model `x_{k+1} = F(x_k; ξ) + w_k`, `y_k = x_k + v_k`. Code: `src/state_estimation.py`, `joint_ukf` in `src/baselines.py`. Results: `results/state_estimation.json`, 32 seeds, 8 configurations, mean recovery over the acquisition curve.

| System | Noise | Joint UKF + random | Joint UKF + active | Ours + smoother | **Ours** |
|---|---|---|---|---|---|
| Lorenz | 5% | 7.8 | 15.0 | 50.0 | **55.6** |
| Lorenz | 10% | 1.9 | 2.5 | 12.8 | **26.2** |
| Van der Pol | 5% | 63.4 | 72.5 | **73.1** | 72.2 |
| Van der Pol | 10% | 46.9 | 61.6 | 63.1 | **63.7** |
| Hopf | 5% | 42.5 | 60.0 | 68.8 | **69.7** |
| Hopf | 10% | 18.8 | 38.8 | **60.6** | **60.6** |
| Lotka–Volterra | 5% | 33.4 | 53.8 | **74.1** | **74.1** |
| Lotka–Volterra | 10% | 11.2 | 43.8 | 64.4 | **66.6** |
| **mean** | | 28.2 | 43.5 | 58.4 | **61.1** |
| ours: better / tie / worse | | 8/0/0 | 6/2/0 | 1/7/0 | |

"Ours" is `esindy_wt+variance`. "Ours + smoother" is `esindy_wts+variance`. "Joint UKF + active" uses our I-optimal acquisition.

**Joint UKF baseline.** An unscented Kalman filter runs on the augmented state `[x, θ]`, where θ holds the active library coefficients. The state is reset at each trajectory and the parameters carry over. Sparsity comes from sequential thresholding at λ. It keeps many more false terms than our method. Our active selection helps it in 7 of 8 configurations.

**Smoother front end.** The filter is an unscented Kalman filter and the smoother is the unscented Rauch–Tung–Striebel smoother.

- *Process noise* is not tuned: `Q_k` is the spread of the one-step predictions of the E-SINDy ensemble members.
- *Measurement noise* `σ²` is estimated from the whitened regression residuals.
- *Rows* are rebuilt from the smoothed states, and their noise model becomes `J Σ Jᵀ`, with Σ the smoother's joint covariance over the trajectory.
- *Candidates* get the covariance the smoother would have along their predicted trajectory; this needs no data.

With the true model the smoother is calibrated: on Lorenz at 10% noise the state RMSE drops from 1.59 to 0.50, and the predicted sd is 0.51.

It does not improve structure recovery. Seven configurations tie, and Lorenz 10% is worse (12.8 vs 26.2). The smoother conditions on the current model, which early in a run still contains false terms. The smoothed states move toward that model, so the false terms become harder to remove: the mean number of extra terms on Lorenz rises from 7.2 to 7.8 at 5% and from 7.9 to 8.9 at 10% (16-seed pilot). Whitening avoids this, because it marginalises the state noise instead of conditioning on a state estimate. The smoother is therefore not part of the method.

With I-optimal acquisition the smoother version (`esindy_wts+iopt`, mean 53.9) also stays below ours: better in none, worse in 5.

## 12. Transformer proposes, probabilistic model verifies

Code: `src/generate_verify.py`. Results: `results/generate_verify.json`. The setting is passive: one 100-sample noisy trajectory per seed, 6 systems × 5, 10% noise × 32 seeds = 384 trajectories. The pretrained ODEFormer (official weights, beam size 50, no tuning) returns its 10 best candidates. For each equation, every candidate structure is scored with the Gaussian likelihood of our noise model:

```
BIC(S) = n log(RSS_w / n) + log det(J Jᵀ) + |S| log n        rows whitened at the fit on S
```

Exact structure (%):

| System | Noise | Our identification | ODEFormer top-1 | Truth in beam | Beam, picked by our BIC | Ours + beam, picked by our BIC |
|---|---|---|---|---|---|---|
| Lorenz | 5% | 37.5 | 0.0 | 0.0 | 0.0 | 37.5 |
| Lorenz | 10% | 0.0 | 0.0 | 0.0 | 0.0 | 6.2 |
| Chen | 5% | 37.5 | 0.0 | 0.0 | 0.0 | 34.4 |
| Chen | 10% | 9.4 | 0.0 | 0.0 | 0.0 | 9.4 |
| Van der Pol | 5% | 100.0 | 12.5 | 43.8 | 37.5 | 93.8 |
| Van der Pol | 10% | 93.8 | 9.4 | 31.2 | 28.1 | 90.6 |
| Duffing | 5% | 56.2 | 6.2 | 15.6 | 15.6 | 62.5 |
| Duffing | 10% | 34.4 | 0.0 | 6.2 | 6.2 | 46.9 |
| Hopf | 5% | 59.4 | 0.0 | 0.0 | 0.0 | 50.0 |
| Hopf | 10% | 3.1 | 0.0 | 0.0 | 0.0 | 3.1 |
| Lotka–Volterra | 5% | 65.6 | 65.6 | 78.1 | 78.1 | 96.9 |
| Lotka–Volterra | 10% | 50.0 | 37.5 | 59.4 | 59.4 | 84.4 |
| **mean** | | 45.6 | 10.9 | 19.5 | 18.8 | **51.3** |

- **Verification works.** The truth is in the beam in 75 of 384 trajectories. ODEFormer ranks it first in 42 of them; our score picks it in 72.
- **The combination helps on average.** Choosing among our structure plus the beam gives 51.3% against 45.6% for ours alone (paired +5.7 ± 1.5; 29 trajectories gained, 7 lost). The gain is on Lotka–Volterra and Duffing.
- **It can also hurt.** Van der Pol and Hopf 5% lose 3–9 points: the BIC sometimes prefers a beam candidate over our correct structure, because it has no minimum-effect threshold.
- **Three-dimensional systems get nothing from the beam.** ODEFormer never proposes the true Lorenz, Chen or Hopf structure.
- **Run-to-run variation.** ODEFormer's beam sampling is unseeded. Its top-1 on Lotka–Volterra is 65.6 / 37.5 here, against 28.1 / 25.0 in the earlier run of section 8, which ran on CPU. We have not found the cause of a difference this large.

## 13. Is the acquisition bias specific to E-SINDy? A Pareto-committee test

Code: `src/pareto_committee.py`. Results: `results/pareto_committee.json`, `results/pareto_committee_iopt.json`.

The proposer here is not SINDy. It is a multi-gene genetic-programming symbolic regressor with no fixed library. Its Pareto front (complexity against error) is the committee, as in query-by-committee active symbolic regression (Haut, Banzhaf & Punch 2023). The protocol is the point protocol: 20 noisy states, then one of 200 candidates per step up to 100 points. There are 4 systems × 10, 20% noise × 32 seeds.

Prediction error (NMSE on 2000 clean test states, geometric mean over seeds) after 100 points:

| System | Noise | Random | Committee disagreement | Disagreement ÷ noise, weighted fit | I-optimal, whitened | **I-optimal, whitened, weighted fit** |
|---|---|---|---|---|---|---|
| Lorenz | 10% | 4.7e-3 | 1.1e-2 | 1.0e-2 | 2.8e-3 | **1.8e-3** |
| Lorenz | 20% | 1.9e-2 | 4.0e-2 | 3.4e-2 | 1.0e-2 | **9.2e-3** |
| Van der Pol | 10% | 9.0e-3 | 1.7e-2 | 1.5e-2 | 4.9e-3 | **1.9e-3** |
| Van der Pol | 20% | 3.3e-2 | 6.2e-2 | 4.1e-2 | 2.4e-2 | **1.4e-2** |
| Hopf | 10% | 4.5e-3 | 1.1e-2 | 9.4e-3 | 3.2e-3 | **1.4e-3** |
| Hopf | 20% | 1.7e-2 | 3.7e-2 | 2.5e-2 | 1.4e-2 | **6.7e-3** |
| Lotka–Volterra | 10% | 1.4e-3 | 1.6e-2 | 1.5e-2 | 1.7e-3 | **1.2e-3** |
| Lotka–Volterra | 20% | **7.0e-3** | 3.2e-2 | 3.6e-2 | 8.6e-3 | 8.2e-3 |
| better / tie / worse than random | | | 0 / 0 / 8 | 0 / 1 / 7 | 4 / 4 / 0 | **6 / 2 / 0** |
| better / tie / worse than disagreement | | 8 / 0 / 0 | | 4 / 4 / 0 | 8 / 0 / 0 | **8 / 0 / 0** |

Comparisons are paired by seed on log NMSE, beyond 2 standard errors.

- **The diagnosis carries over.** Committee disagreement chooses points with 1.5–1.9× the average local noise, and 79–98% of them lie at the edge of the box (random: 18–28%). It is worse than random sampling in all 8 configurations. Active E-SINDy on Lorenz gave 1.56× and 96%.
- **Dividing the disagreement by the local noise is not enough.** It never reaches random, and on Hopf, without the weighted fit, it is worse than plain disagreement: the points collapse into the low-noise centre.
- **The full method carries over.** I-optimal design on the union of the committee's genes, with rows whitened by `‖∇f̂‖` and the fit weighted by the same noise model, beats disagreement in all 8 configurations and random in 6, with 2 ties.
- **Both parts matter here too.** Whitened acquisition alone beats random in 4 of 8; adding the weighted fit raises that to 6.
- **Scope.** This genetic-programming regressor rarely recovers the exact structure (it keeps many extra terms), so the comparison is on prediction error and sampling location, not on exact recovery. The systems are polynomial and the genes are polynomial.

## 14. Selection only: the identifier is fixed and only the acquisition changes

Code: `src/selection.py`. Results: the original files plus `results/selE_*.json` (E-SINDy identifier), `results/selW_*.json` (our identifier) and `results/selQ_*.json` (pivoted QR). Summary: `results/selection.txt`. Per-configuration tables: `python src/selection.py <setting>`.

Section 1 compares whole methods, so the identifier and the acquisition change together. Here the identifier is held fixed and five acquisitions are compared in every setting. Cells give the mean recovery (%), and in brackets the paired comparison of our acquisition against that column (better / tie / worse configurations).

When the identifier does not whiten (`esindy`), a whitened acquisition whitens the data itself with the noise model of the current coefficients (`whitened` in `src/noise_aware.py`). The identifier is not changed.

### Our identifier (whitening + significance test)

| Setting | Configs | Random | Ensemble variance | D-optimal | I-optimal variant, whitened | **Ours: pivoted QR, whitened** |
| --- | --- | --- | --- | --- | --- | --- |
| point observations | 18 | 90.5 (3/15/0) | 86.1 (8/8/2) | 86.4 (7/11/0) | 93.4 (0/17/1) | 93.1 |
| domain models, original range | 22 | 65.3 (2/13/7) | 57.7 (6/13/3) | 50.3 (7/12/3) | 63.4 (1/15/6) | 60.3 |
| experiments may leave the range | 34 | 83.8 (3/30/1) | 77.3 (10/22/2) | 72.8 (12/22/0) | 86.3 (0/31/3) | 83.9 |
| network dynamics | 9 | 77.5 (1/8/0) | 67.1 (5/4/0) | 66.4 (6/3/0) | 79.1 (0/9/0) | 79.3 |
| trajectories | 8 | 44.1 (8/0/0) | 60.7 (0/5/3) | 57.5 (0/8/0) | 57.6 (0/7/1) | 57.2 |
| PDE | 4 | 33.2 (4/0/0) | 60.0 (2/2/0) | 63.2 (1/3/0) | 62.7 (0/4/0) | 64.4 |
| **all** | 95 | 21/66/8 | 31/54/10 | 33/59/3 | 1/83/11 |  |

### Original E-SINDy identifier

| Setting | Configs | Random | Ensemble variance | D-optimal | I-optimal variant, whitened | **Ours: pivoted QR, whitened** |
| --- | --- | --- | --- | --- | --- | --- |
| point observations | 18 | 65.5 (0/13/5) | 57.2 (5/12/1) | 59.2 (6/10/2) | 63.5 (0/17/1) | 62.4 |
| domain models, original range | 22 | 40.5 (3/16/3) | 39.9 (4/15/3) | 36.1 (7/14/1) | 41.6 (2/18/2) | 42.2 |
| experiments may leave the range | 34 | 54.5 (7/19/8) | 48.6 (14/14/6) | 47.0 (9/23/2) | 53.1 (3/26/5) | 51.6 |
| network dynamics | 9 | 46.1 (0/9/0) | 35.1 (6/3/0) | 34.3 (6/3/0) | 47.0 (0/9/0) | 47.7 |
| trajectories | 8 | 28.2 (7/1/0) | 45.2 (0/4/4) | 40.9 (0/7/1) | 38.2 (1/7/0) | 39.4 |
| PDE | 4 | 3.1 (4/0/0) | 41.4 (2/1/1) | 36.7 (2/2/0) | 37.1 (3/1/0) | 42.6 |
| **all** | 95 | 21/58/16 | 31/49/15 | 30/59/6 | 9/78/8 |  |

### What this shows

- **Against the two published active criteria, our acquisition is better with either identifier.** With our identifier it is better in 31 and worse in 10 configurations against ensemble variance, and better in 33 and worse in 3 against D-optimal. With the E-SINDy identifier the counts are 31 / 15 and 30 / 6.
- **The two published criteria are worse than random sampling in all four point-type settings, with either identifier.** Example, our identifier: 86.1 and 86.4 against 90.5 on points; 67.1 and 66.4 against 77.5 on graphs.
- **At this budget the gain over random sampling is small.** With our identifier: +2.6 on points, +1.8 on graphs, +0.1 on the widened range, and −5.0 on the domain models. With the E-SINDy identifier our acquisition only matches random (21 better, 16 worse): that identifier's errors are extra terms, which no choice of points removes. The gain is large when the budget is small (section 15).
- **Domain models, original range: our acquisition loses to random in 7 configurations.** These are toggle (5, 10%), Allen–Cahn (5, 10%), Selkov 10%, Michaelis–Menten 5% and Arrhenius 10%. The cause is the second-order effect of state noise, which the first-order noise model omits (below). The two published criteria are lower still there.
- **Trajectories: ensemble variance is the best acquisition** with either identifier (section 6). All active criteria are far above random.
- **PDE: pivoted QR is the highest** (64.4), close to D-optimal and the I-optimal variant, and all are far above random.

### Why selection loses to random on some domain models

Code: `src/selection_diagnosis.py`. Results: `results/selection_diagnosis.json`. 8 configurations (6 losses and 2 wins as controls), 32 seeds, our identifier. This diagnosis and the correction after it were run with the I-optimal variant of the acquisition, which loses on the same models; "ours" in these two subsections means that variant.

The errors are extra terms, and they grow with the data. On toggle 5%, exact recovery with random sampling rises from 22% at 20 points to 91% at 100; with our acquisition it peaks near 60 points and falls to 44%, while the mean number of extra terms rises to 1.84 (random: 0.41). On Allen–Cahn no true term is ever missed.

The diagnostic repeats the experiment with noise that follows the first-order model exactly: features from the true state, target `f(x) + σ ∇f(x)·e`. Everything else is unchanged.

| Model | Noise | Real state noise: random / ours | First-order noise: random / ours | Share of our picks at the edge (random) |
|---|---|---|---|---|
| toggle | 5% | **69.4** / 46.9 | 69.4 / **73.3** | 0.62 (0.19) |
| toggle | 10% | **48.3** / 28.5 | 33.3 / **42.7** | 0.70 (0.19) |
| Allen–Cahn | 5% | **94.8** / 88.9 | 94.1 / **98.6** | 0.25 (0.09) |
| Allen–Cahn | 10% | **78.5** / 63.2 | 92.4 / **95.5** | 0.16 (0.09) |
| Selkov | 10% | **16.3** / 6.6 | 39.2 / **52.8** | 0.72 (0.19) |
| Michaelis–Menten | 10% | **42.4** / 33.7 | 47.2 / **54.2** | 0.70 (0.19) |
| Selkov (control) | 5% | 64.9 / **75.0** | 70.1 / **83.7** | 0.65 (0.19) |
| Brusselator (control) | 5% | 74.3 / **79.9** | 80.9 / **82.3** | 0.62 (0.19) |
| ours: better / tie / worse | | 0 / 3 / 5 | 2 / 6 / 0 | |

- **With first-order noise the loss disappears.** Our acquisition is at least as good as random in all 8 configurations. So the selection geometry is not the cause.
- **The cause is what the first-order noise model leaves out.** Noisy features also carry a second-order bias (section 10) and non-Gaussian, higher-order noise. The whitening corrects the variance only.
- **Active selection exposes it.** Our acquisition puts 62–72% of its points within 5% of the box edge (random: 19%), where the features are large and curved. It also concentrates information, so standard errors shrink and the significance test accepts the bias as real terms. Random sampling has too little information for the test to see the bias.
- The chosen points do not have more noise than the pool (ratio 0.62–1.13), so this is not the high-noise bias of ensemble variance.
- This is a limit of the noise model, not of the criterion. A second-order correction of the features was tried next; it removes only part of the loss.

### Second-order correction of the features (tried, not adopted)

Code: flag `d` in the identifier name (`esindy_wtd`), `laplacian` in `src/noise_aware.py`, `debiased` in `src/experiments.py`. Results: `results/debias_test.json`. 4 models × 5, 10% noise × 32 seeds.

A noisy feature has the mean `a(x) + ½σ² Δa(x)`, so each row is replaced by `a(x̃) − ½σ̂² Δa(x̃)` and the identification is repeated once. `σ̂²` is the median-based variance of the whitened residuals, so nothing is tuned. The flag `D` uses the true `σ²` and is a diagnostic only.

Mean recovery (%), random / our acquisition; the sign compares ours with random, paired by seed:

| Model | Noise | No correction | Correction, estimated σ² | Correction, true σ² (diagnostic) |
|---|---|---|---|---|
| toggle | 5% | 69.4 / 46.9 (−) | 69.1 / 60.4 (=) | 69.4 / 57.6 (=) |
| toggle | 10% | 48.3 / 28.5 (−) | 29.9 / 24.7 (=) | 34.0 / 29.2 (=) |
| Allen–Cahn | 5% | 94.8 / 88.9 (−) | 92.0 / 87.8 (=) | 94.4 / 94.4 (=) |
| Allen–Cahn | 10% | 78.5 / 63.2 (−) | 75.3 / 57.6 (−) | 81.9 / 53.8 (−) |
| Selkov | 5% | 64.9 / 75.0 (=) | 56.6 / 74.3 (+) | 60.1 / 72.9 (=) |
| Selkov | 10% | 16.3 / 6.6 (−) | 14.2 / 20.8 (=) | 17.7 / 20.1 (=) |
| Brusselator | 5% | 74.3 / 79.9 (=) | 73.6 / 85.4 (+) | 78.1 / 80.6 (=) |
| Brusselator | 10% | 33.0 / 40.6 (=) | 29.5 / 42.4 (+) | 22.9 / 38.9 (+) |
| **mean** | | 59.9 / 53.7 | 55.0 / 56.7 | 57.3 / 55.9 |
| ours against random: better / tie / worse | | 0 / 3 / 5 | 3 / 4 / 1 | 1 / 6 / 1 |

- **The correction removes part of the loss.** With our acquisition the mean rises from 53.7 to 56.7, most on Selkov 10% (6.6 to 20.8) and toggle 5% (46.9 to 60.4). So the second-order bias is one real cause.
- **It is not the whole cause.** Even with the true `σ²`, our acquisition still loses to random on Allen–Cahn 10%, whose library goes up to degree 5. Terms beyond second order remain.
- **It hurts random sampling.** With random sampling the mean falls from 59.9 to 55.0 (toggle 10%: 48.3 to 29.9). The correction adds variance, as section 10 found, and random designs gain nothing in return.
- **It is fragile.** With 20 points `σ̂²` is occasionally wrong by a factor of 15 to 1350. Michaelis–Menten was left out: its feature `S/(K+S)` has a pole next to the range, where the second derivative is up to 3×10⁵ times the feature and the expansion fails. Two earlier versions (mean-based `σ̂²`, two iterations) diverged.

**Not adopted.** The gain is partial, it costs random sampling about 5 points, and it needs a library without poles. The loss to random on these models stays as a stated limit of the first-order noise model.

### Trajectories: every ensemble member simulates the candidate

Code: `member_score` in `src/experiments.py` (acquisitions `kl` and `ydis`). Results: `results/selM_traj.json`. 8 configurations, 64 seeds.

I-optimal trails ensemble variance on trajectories because one point model predicts the states a candidate will visit (section 6). Here each of 20 ensemble members simulates the candidate initial state itself, and the candidate is scored by how well it tells the members apart (Box & Hill 1967):

- `ydis`: the spread of the members' predicted trajectories. The measurement has the same noise everywhere, so this is the symmetric KL divergence between members in measurement space.
- `kl`: the same in regression space. The residual of member v on member u's predicted trajectory is whitened with v's noise model `JJᵀ` and averaged over pairs.

`σ` cancels in both, and nothing is tuned.

| Identifier | Random | Ensemble variance | D-optimal | I-optimal | Pivoted QR | `ydis` | `kl` |
|---|---|---|---|---|---|---|---|
| ours | 44.1 | **60.7** | 57.5 | 57.6 | 57.2 | 57.8 | 59.3 |
| original E-SINDy | 28.2 | 45.2 | 40.9 | 38.2 | 39.4 | 44.4 | **46.4** |

| `kl` against (better / tie / worse) | Ensemble variance | I-optimal | Random |
|---|---|---|---|
| our identifier | 0 / 7 / 1 | 2 / 6 / 0 | 8 / 0 / 0 |
| original E-SINDy identifier | 2 / 6 / 0 | 8 / 0 / 0 | 8 / 0 / 0 |

- **Member-wise simulation closes most of the gap.** With our identifier `kl` reaches 59.3, against 57.6 for I-optimal and 60.7 for ensemble variance. With the E-SINDy identifier it is the best acquisition (46.4) and beats I-optimal in all 8 configurations.
- **It matches ensemble variance; it does not beat it.** With our identifier it ties in 7 and loses on Lorenz 10% (17.0 against 25.5). So the trajectory setting keeps ensemble variance.
- **Whitening helps a little.** `kl` is above `ydis` by 1.5 and 2.0 points on average.
- This confirms the cause given in section 6: the weakness of I-optimal on trajectories is the single-model prediction of the candidate, not the criterion.

### The I-optimal variant

`prediction_score` multiplies the whitened leverage by the range average `P`: it scores the drop in average prediction variance over the feasible range instead of the coverage of the candidate itself. Pivoted QR is the same score without `P`.

- On polynomial libraries (points, graphs, trajectories) the two are equivalent: of 35 configurations with our identifier, I-optimal is better in 2 and worse in none.
- On the domain models I-optimal is about 3 points higher (63.4 against 60.3; widened range 86.3 against 83.9). Over all 95 configurations with our identifier it is better in 11 and worse in 1.
- With a small budget pivoted QR is equal or better in every setting, and far better on PDE (section 15).
- So the range average helps only for non-polynomial libraries at large budgets. Pivoted QR is the method; I-optimal is kept as a variant for that case.

## 15. Small budget: 10 initial points and 11 chosen experiments

Code: `src/small_budget.py`. Results: `results/small.json`, `results/smallwide.json`, `results/smallgraph.json`, `results/smallpde.json`; tables in `results/small_budget.txt` (`python src/small_budget.py show`).

Section 14 averages the recovery over a curve of 80 chosen experiments. Read by budget, those runs show that the gain of our acquisition over random sampling is largest early and that random sampling catches up near 100 points. This section tests that directly with a protocol fixed before the runs: 10 random initial states, then 11 chosen experiments, 200 fresh candidates per step. Libraries, noise levels and identifiers are unchanged. With 10 points several libraries have more columns than rows. There are 74 point-type configurations (18 polynomial, 22 domain models, 34 with the widened range) and 64 seeds. The metric is exact recovery after k = 3, 7 and 11 chosen experiments; brackets give our acquisition against that column (better / tie / worse configurations).

### Our identifier

| setting | configs | k | Random | Ensemble variance | D-optimal | I-optimal variant, whitened | **Ours: pivoted QR, whitened** |
|---|---|---|---|---|---|---|---|
| points, polynomial systems | 18 | 3 | 47.0 (5/13/0) | 51.7 (2/16/0) | 51.6 (2/15/1) | 53.0 (0/17/1) | 52.6 |
| points, polynomial systems | 18 | 7 | 69.0 (9/8/1) | 72.5 (2/15/1) | 72.5 (4/14/0) | 75.0 (3/15/0) | 77.7 |
| points, polynomial systems | 18 | 11 | 75.6 (8/10/0) | 75.1 (6/12/0) | 74.0 (6/12/0) | 80.7 (2/16/0) | 85.2 |
| points, domain models | 22 | 3 | 34.3 (8/14/0) | 39.6 (2/20/0) | 37.6 (6/16/0) | 45.2 (1/19/2) | 44.0 |
| points, domain models | 22 | 7 | 44.5 (8/14/0) | 48.0 (7/15/0) | 41.3 (11/11/0) | 54.8 (1/20/1) | 54.3 |
| points, domain models | 22 | 11 | 48.4 (9/13/0) | 50.5 (7/15/0) | 41.8 (11/11/0) | 59.4 (0/22/0) | 56.5 |
| experiments may leave the range | 34 | 3 | 42.7 (17/17/0) | 49.9 (5/29/0) | 51.4 (3/30/1) | 52.1 (2/32/0) | 53.3 |
| experiments may leave the range | 34 | 7 | 59.7 (18/16/0) | 65.6 (11/23/0) | 63.9 (13/21/0) | 70.7 (4/30/0) | 74.2 |
| experiments may leave the range | 34 | 11 | 68.4 (16/18/0) | 69.8 (12/22/0) | 66.6 (14/20/0) | 76.7 (2/32/0) | 79.5 |
| all point-type settings | 74 | 3 | 41.2 (30/44/0) | 47.3 (9/65/0) | 47.3 (11/61/2) | 50.3 (3/68/3) | 50.4 |
| all point-type settings | 74 | 7 | 57.5 (35/38/1) | 62.0 (20/53/1) | 59.2 (28/46/0) | 67.0 (8/65/1) | 69.2 |
| all point-type settings | 74 | 11 | 64.2 (33/41/0) | 65.3 (25/49/0) | 61.0 (31/43/0) | 72.5 (4/70/0) | 74.1 |

Recovery (%) after each chosen experiment, mean over the 74 configurations:

| acquisition | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Random | 24.5 | 30.5 | 35.6 | 41.2 | 45.8 | 52.6 | 55.1 | 57.5 | 59.9 | 61.3 | 62.3 | 64.2 |
| Ensemble variance | 24.3 | 34.9 | 41.9 | 47.3 | 52.3 | 59.1 | 61.7 | 62.0 | 63.4 | 63.8 | 64.3 | 65.3 |
| D-optimal | 24.3 | 33.5 | 41.4 | 47.3 | 51.2 | 56.7 | 59.6 | 59.2 | 59.6 | 60.7 | 60.8 | 61.0 |
| I-optimal variant, whitened | 24.2 | 36.1 | 44.3 | 50.3 | 54.9 | 63.1 | 65.9 | 67.0 | 68.0 | 70.0 | 71.4 | 72.5 |
| **Ours: pivoted QR, whitened** | 24.8 | 36.2 | 45.0 | 50.4 | 54.6 | 64.3 | 67.4 | 69.2 | 71.0 | 72.2 | 73.2 | 74.1 |

### Original E-SINDy identifier

| setting | configs | k | Random | Ensemble variance | D-optimal | I-optimal variant, whitened | **Ours: pivoted QR, whitened** |
|---|---|---|---|---|---|---|---|
| points, polynomial systems | 18 | 3 | 33.3 (7/11/0) | 39.1 (1/17/0) | 39.8 (1/17/0) | 42.3 (0/18/0) | 41.8 |
| points, polynomial systems | 18 | 7 | 43.5 (4/14/0) | 46.3 (3/15/0) | 47.6 (1/17/0) | 48.9 (0/18/0) | 49.5 |
| points, polynomial systems | 18 | 11 | 48.9 (3/14/1) | 48.1 (4/13/1) | 47.7 (3/15/0) | 51.3 (2/15/1) | 51.5 |
| points, domain models | 22 | 3 | 17.0 (7/15/0) | 22.2 (4/18/0) | 21.4 (5/17/0) | 27.1 (0/22/0) | 27.5 |
| points, domain models | 22 | 7 | 24.8 (8/14/0) | 26.1 (7/15/0) | 25.1 (8/14/0) | 33.5 (0/22/0) | 32.8 |
| points, domain models | 22 | 11 | 27.7 (5/17/0) | 28.7 (7/14/1) | 25.8 (9/12/1) | 36.1 (0/20/2) | 34.0 |
| experiments may leave the range | 34 | 3 | 23.6 (17/17/0) | 29.4 (11/22/1) | 30.8 (8/24/2) | 35.6 (0/33/1) | 37.3 |
| experiments may leave the range | 34 | 7 | 34.8 (13/21/0) | 34.7 (15/18/1) | 37.2 (11/21/2) | 44.1 (1/32/1) | 45.0 |
| experiments may leave the range | 34 | 11 | 39.8 (10/22/2) | 40.5 (11/20/3) | 37.9 (10/23/1) | 47.2 (1/29/4) | 46.0 |
| all point-type settings | 74 | 3 | 24.0 (31/43/0) | 29.6 (16/57/1) | 30.2 (14/58/2) | 34.7 (0/73/1) | 35.5 |
| all point-type settings | 74 | 7 | 34.0 (25/49/0) | 35.0 (25/48/1) | 36.1 (20/52/2) | 42.1 (1/72/1) | 42.5 |
| all point-type settings | 74 | 11 | 38.4 (18/53/3) | 38.9 (22/47/5) | 36.7 (22/50/2) | 44.9 (3/64/7) | 43.8 |

| acquisition | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Random | 13.6 | 16.9 | 21.0 | 24.0 | 26.9 | 29.6 | 32.1 | 34.0 | 35.4 | 36.8 | 37.5 | 38.4 |
| Ensemble variance | 14.1 | 20.5 | 25.6 | 29.6 | 30.2 | 31.8 | 34.9 | 35.0 | 35.9 | 36.7 | 37.8 | 38.9 |
| D-optimal | 13.3 | 21.9 | 26.8 | 30.2 | 32.2 | 34.2 | 35.9 | 36.1 | 36.7 | 36.6 | 36.4 | 36.7 |
| I-optimal variant, whitened | 14.0 | 22.6 | 30.4 | 34.7 | 38.1 | 40.8 | 42.5 | 42.1 | 43.6 | 44.1 | 44.1 | 44.9 |
| **Ours: pivoted QR, whitened** | 14.5 | 22.7 | 29.8 | 35.5 | 38.6 | 41.4 | 42.3 | 42.5 | 42.9 | 43.5 | 44.3 | 43.8 |

### Small budget in the other settings

Network dynamics starts from 1 snapshot instead of 3 and chooses 6 more (9 configurations). PDE starts from 8 points instead of 16 and chooses 11 (4 configurations; the library has 14 terms). 64 seeds.

Our identifier:

| setting | configs | k | Random | Ensemble variance | D-optimal | I-optimal variant, whitened | **Ours: pivoted QR, whitened** |
|---|---|---|---|---|---|---|---|
| network dynamics (1 initial snapshot) | 9 | 2 | 69.3 (2/7/0) | 67.0 (1/8/0) | 66.7 (2/7/0) | 72.2 (1/8/0) | 73.3 |
| network dynamics (1 initial snapshot) | 9 | 4 | 73.6 (2/7/0) | 65.3 (5/4/0) | 64.4 (5/4/0) | 77.3 (0/9/0) | 78.5 |
| network dynamics (1 initial snapshot) | 9 | 6 | 75.3 (1/8/0) | 60.9 (4/5/0) | 59.2 (5/4/0) | 79.2 (0/9/0) | 79.5 |
| PDE (8 initial points) | 4 | 3 | 0.0 (0/4/0) | 0.0 (0/4/0) | 0.0 (0/4/0) | 0.0 (0/4/0) | 0.0 |
| PDE (8 initial points) | 4 | 7 | 1.6 (2/2/0) | 5.5 (1/3/0) | 9.8 (0/4/0) | 5.1 (1/3/0) | 12.1 |
| PDE (8 initial points) | 4 | 11 | 10.9 (4/0/0) | 31.6 (4/0/0) | 35.2 (3/1/0) | 19.9 (4/0/0) | 53.1 |

Original E-SINDy identifier:

| setting | configs | k | Random | Ensemble variance | D-optimal | I-optimal variant, whitened | **Ours: pivoted QR, whitened** |
|---|---|---|---|---|---|---|---|
| network dynamics (1 initial snapshot) | 9 | 2 | 33.7 (1/8/0) | 32.5 (1/8/0) | 33.0 (2/7/0) | 36.6 (0/9/0) | 37.3 |
| network dynamics (1 initial snapshot) | 9 | 4 | 43.4 (0/9/0) | 35.2 (3/6/0) | 33.7 (4/5/0) | 44.8 (0/9/0) | 45.5 |
| network dynamics (1 initial snapshot) | 9 | 6 | 45.7 (0/9/0) | 32.8 (5/4/0) | 30.7 (4/5/0) | 44.8 (0/9/0) | 46.2 |
| PDE (8 initial points) | 4 | 3 | 0.0 (0/4/0) | 0.0 (0/4/0) | 0.0 (0/4/0) | 0.0 (0/4/0) | 0.0 |
| PDE (8 initial points) | 4 | 7 | 0.0 (0/4/0) | 0.0 (0/4/0) | 0.4 (0/4/0) | 0.0 (0/4/0) | 0.8 |
| PDE (8 initial points) | 4 | 11 | 0.0 (2/2/0) | 2.3 (2/2/0) | 4.3 (2/2/0) | 1.2 (2/2/0) | 12.9 |

The trajectory protocol is already a small budget (1 initial trajectory, 9 chosen) and records every step. Recovery (%) after k chosen trajectories, our identifier, mean over 8 configurations:

| k | Random | Ensemble variance | D-optimal | Pivoted QR | I-optimal variant | `kl` (members simulate) |
|---|---|---|---|---|---|---|
| 2 | 9.8 | 20.9 | 16.8 | 15.6 | 18.9 | 20.5 |
| 3 | 25.2 | 55.1 | 47.3 | 43.4 | 44.9 | **57.0** |
| 4 | 42.6 | **79.1** | 69.7 | 68.6 | 70.9 | 75.2 |
| 9 | 82.6 | 91.8 | 92.4 | **94.1** | 91.8 | 90.6 |

### What this shows

- **With a small budget, active selection pays.** After 11 experiments our acquisition recovers the exact structure in 74.1% of runs, against 64.2% for random sampling: better in 33 of 74 configurations and worse in none. After 7 it is 69.2 against 57.5 (35 better, 1 worse). In the standard protocol the gain was at most 2.6 points.
- **It also holds on the domain models**, where the standard protocol loses to random: 56.5 against 48.4 after 11 experiments (9 better, 0 worse). The second-order effects of section 14 need many concentrated points before the test detects them.
- **The two published criteria help early and then stall.** After 3 experiments they are 6 points above random; after 11 they are level with it (65.3 and 61.0 against 64.2). Ours is better than ensemble variance in 25 configurations and worse in none, and better than D-optimal in 31 and worse in none.
- **The same holds with the original E-SINDy identifier**: 43.8 against 38.4 for random (18 better, 3 worse), and 38.9 and 36.7 for the published criteria.
- **Network dynamics.** After 6 snapshots our acquisition is at 79.5%, against 75.3 for random and 60.9 and 59.2 for the published criteria, which fall as snapshots are added.
- **PDE.** Our acquisition reaches 53.1% after 11 points, against 35.2 for D-optimal, 31.6 for ensemble variance, 19.9 for the I-optimal variant and 10.9 for random. It is better than random, ensemble variance and I-optimal in all 4 configurations and better than D-optimal in 3. The noise is on the target only, so whitening does nothing here: pivoted QR is D-optimal without the data-scaled prior and with standardised columns, and the range average of I-optimal is taken from a model fitted to 8 points.
- **Trajectories.** Any active criterion is far above random at every budget. Ensemble variance and the member-wise `kl` score lead in the first 4 trajectories; the criteria that simulate a candidate with one point model (pivoted QR, I-optimal, D-optimal) are about 10 points behind there and catch up by 9.
- **Scope.** The gain is in the first tens of points. Near 100 points random sampling catches up (section 14), and on the domain models it overtakes.

### Whole methods at a small budget

The tables above fix the identifier. This one compares whole methods, as section 1 does at 100 points: ours (our identifier with pivoted QR) against Active E-SINDy (E-SINDy with ensemble variance) and D-optimal (E-SINDy with D-optimal), from the same runs. Exact recovery (%); brackets: ours better / tie / worse configurations.

| Setting | Budget | Ours | Active E-SINDy | D-optimal | E-SINDy + random (ref.) |
|---|---|---|---|---|---|
| point-type (74) | 3 chosen | **50.4** | 29.6 (47/27/0) | 30.2 (45/29/0) | 24.0 (52/22/0) |
| point-type (74) | 7 chosen | **69.2** | 35.0 (64/10/0) | 36.1 (61/13/0) | 34.0 (62/12/0) |
| point-type (74) | 11 chosen | **74.1** | 38.9 (66/8/0) | 36.7 (61/13/0) | 38.4 (59/15/0) |
| network dynamics (9) | 6 snapshots | **79.5** | 32.8 (8/1/0) | 30.7 (8/1/0) | 45.7 (7/2/0) |
| PDE (4) | 11 chosen | **53.1** | 2.3 (4/0/0) | 4.3 (4/0/0) | 0.0 (4/0/0) |

After 11 chosen experiments ours recovers the exact structure about twice as often as either published method on the point-type settings (74.1 against 38.9 and 36.7) and is worse in no configuration of any setting.

### Bayesian SINDy at a small budget

Results: `results/smallsbl*.json`, 32 seeds. Bayesian SINDy (sparse Bayesian learning) is the strongest literature identifier at 100 points (section 7). Here it runs in the small-budget protocols, with random sampling and with our pivoted-QR acquisition. Exact recovery (%); brackets: ours better / tie / worse configurations.

| Setting | Budget | Ours | Bayesian SINDy + random | Bayesian SINDy + our acquisition |
|---|---|---|---|---|
| point-type (74) | 3 chosen | 50.4 | 47.3 (26/35/13) | **52.4** (12/43/19) |
| point-type (74) | 7 chosen | **69.2** | 52.7 (36/32/6) | 54.0 (32/35/7) |
| point-type (74) | 11 chosen | **74.1** | 52.8 (38/32/4) | 54.4 (34/35/5) |
| – polynomial systems (18) | 11 chosen | **85.2** | 57.1 (8/10/0) | 56.6 (9/9/0) |
| – domain models (22) | 11 chosen | **56.5** | 54.0 (5/15/2) | 55.7 (6/13/3) |
| – widened range (34) | 11 chosen | **79.5** | 49.7 (25/7/2) | 52.4 (19/13/2) |
| network dynamics (9) | 6 snapshots | **79.5** | 65.3 (4/4/1) | 60.8 (4/5/0) |
| PDE (4) | 11 chosen | 53.1 | 7.8 (4/0/0) | **74.2** (0/2/2) |

- **On the point-type settings and on graphs ours is ahead from 7 experiments on**: 74.1 against 54.4 after 11 (better in 34 configurations, worse in 5), and 79.5 against 60.8 on graphs. Bayesian SINDy stops improving after about 7 experiments there.
- **After only 3 experiments Bayesian SINDy with our acquisition is slightly ahead** (52.4 against 50.4; better in 19 configurations, worse in 12): with 13 points its prior helps more than the significance test.
- **On the domain models the two are level** (56.5 against 55.7), as at 100 points.
- **On PDE Bayesian SINDy with our acquisition is the best method** (74.2 against 53.1), as at 100 points. Our acquisition is what makes it work there: with random sampling it reaches 7.8.

### Pivoted QR against the I-optimal variant

| Regime | Pivoted QR against I-optimal |
|---|---|
| small budget, point-type (74 configurations) | better in 4, worse in 0 after 11 experiments (74.1 against 72.5) |
| small budget, network dynamics (9) | tie (79.5 against 79.2) |
| small budget, PDE (4) | better in 4 (53.1 against 19.9) |
| standard budget, polynomial libraries, graphs, trajectories, PDE (39) | tie in 37, worse in 2 (within 1.2 points on average) |
| standard budget, domain models and widened range (56) | worse in 9, better in 1 (about 3 points lower) |

Pivoted QR is the method: it is one quantity, needs no model of the range, and is equal or better everywhere except the non-polynomial libraries at large budgets.

## 16. Noise propagated by quadrature instead of the first-order formula

Code: `src/exact_noise.py`; identifier flag `u` (`esindy_wtu`), or `U` with the true σ as a diagnostic. Results: `results/exact_*.json`, 32 seeds.

The first-order formula `Var(r) = σ²‖J‖²` is least accurate where the library is curved, and a design criterion measures exactly there (section 14). Here the noise is propagated without linearisation. A measurement is `x̃ = x + e`, so given `x̃` the true state is `x̃ − e`, and the true feature row has mean `ā(x̃) = E_e[a(x̃ − e)]` and covariance `C(x̃) = Cov_e[a(x̃ − e)]`. Both come from Gauss–Hermite quadrature, once per row, independent of the coefficients. The regression uses `ā` (so the attenuation bias of section 10 is gone) and each row is whitened with its residual variance `ξᵀCξ`. As σ → 0 this is the first-order model. Nothing is tuned.

Unlike the first-order model it needs σ². It is estimated from the whitened residuals of the first-order fit (median-based), bounded by the variance of the measured states. Quadrature points are kept inside the feasible range, where the experimenter set the true state. If the moments are not finite, the first-order result is kept.

**The name.** The code and the tables below say "exact" for short. It is exact only in this sense: for Gaussian state noise of known size it gives the mean and the covariance of a feature row without linearising. It is not an exact noise model:

- Only two moments are used. The error of a curved feature is skewed (measured |skewness| 0.1 to 0.8 at 10% noise on the domain models), while whitened least squares and the t-test treat it as Gaussian.
- The quadrature has 4 nodes per axis: exact for polynomial features up to degree 7, approximate for Hill, rational and Arrhenius features.
- σ² is estimated from residuals, and the row variance `ξᵀCξ` uses the current estimate of ξ, not the truth.
- "The true state given the measurement" is taken as `x̃ − e`, which assumes nothing is known about the state beforehand except the feasible range.

Checked against Monte Carlo at the true coefficients (400 states per model, 4000 draws): the quadrature variance is within 4 to 9% of the simulated one for 90% of states on Lorenz, toggle, Michaelis–Menten, Arrhenius, Selkov and Landau, and the mean is within 0.014 standard deviations. The first-order variance is also right on average there (median ratio 0.96 to 1.01) and too small by up to 25% for 5% of states. So at the true coefficients the two formulas differ less than the results below might suggest; where the gain comes from (the corrected mean, the variance under a wrong current model, or rows with a near-zero slope) has not been separated.

Check against simulation: exact variance ÷ Monte-Carlo variance is 1.01. At 20% noise on Lorenz the first-order formula underestimates the variance by up to 11×; on Allen–Cahn, where `∇f` crosses zero, by many orders, and the bias of a row reaches 0.7 of its standard deviation.

Mean recovery (%), random sampling / our acquisition, and the paired comparison of the exact against the first-order model with our acquisition (better / tie / worse configurations):

| Setting | First-order: random / ours | Exact: random / ours | Exact vs first-order, ours |
|---|---|---|---|
| small budget, polynomial systems (18), after 11 | 73.6 / 83.2 | 74.8 / 80.4 | 0 / 18 / 0 |
| small budget, domain models (22), after 11 | 49.1 / 55.8 | 52.8 / **63.4** | 3 / 19 / 0 |
| small budget, widened range (34), after 11 | 67.8 / 78.6 | 70.8 / **82.9** | 3 / 31 / 0 |
| standard budget, polynomial systems (18) | 91.6 / 93.3 | 89.7 / 93.2 | 2 / 16 / 0 |
| standard budget, domain models (22) | 65.3 / 60.3 | 68.3 / **69.2** | 7 / 14 / 1 |
| standard budget, widened range (34) | 83.8 / 83.9 | 85.7 / **89.1** | 6 / 28 / 0 |
| all (148) | | | 21 / 126 / 1 |

Our acquisition against random sampling, with the exact model: small budget (74 configurations) 19 better, 54 tied, 1 worse (76.5 against 66.4); standard budget, domain models 5 / 14 / 3 (first-order: 2 / 13 / 7); standard budget, widened range 8 / 26 / 0 (first-order: 3 / 30 / 1).

- **It fixes most of the loss to random sampling at 100 points.** On the domain models our acquisition rises from 60.3 to 69.2 and is no longer below random on average. With the first-order model its recovery stopped rising after 30 points (61 to 62); with the exact model it stays at 70 to 73.
- **The largest gains are on curved libraries**: widened range, Arrhenius 10% from 6 to 41, Brusselator 10% from 49 to 82, Selkov 10% from 41 to 73, Michaelis–Menten 10% from 68 to 84.
- **Polynomial systems do not change** (0 or 2 better, none worse): the first-order formula is adequate there.
- **The estimated σ is as good as the true σ** (small budget: 76.5 against 76.4; domain models at 100 points: 69.2 against 68.9).
- **The share of chosen points at the edge of the range does not fall.** With the exact model it is equal or higher (Lorenz 10%: 0.82 to 0.86; Hopf 20%: 0.32 to 0.55; Allen–Cahn 10%: 0.17 to 0.34). The edge is where the information is, also after the noise is accounted for exactly; what was wrong was how the first-order model treated those rows.
- **Still open.** Toggle (5, 10%) and Allen–Cahn 10% remain below random at 100 points, and Landau 10% falls from 33 to 12, the one configuration that gets worse. Near 100 points random sampling is still slightly ahead on the domain models (74.9 against 72.0 at the last checkpoint).
- **Scope.** Point observations only (points, domain models, widened range). The tensor quadrature has 4^d points, so network snapshots (d = 10) need another rule; trajectories and PDE are unchanged.

### Noise averaged over the ensemble (tried, not adopted)

Code: identifier flag `e` (`esindy_wtue`), `_weights` in `src/exact_noise.py`. Results: `results/marg_*.json`, 32 seeds.

A row's noise variance `ξᵀCξ` depends on the equation, and the equation is only an estimate. The method uses one equation for it, the ensemble's representative (terms kept by at least 60% of the members, mean coefficients). The classical theory assumes a known model and does not have this problem. A variant specific to E-SINDy averages over the members instead:

```
v(x) = mean_m ξ_mᵀ C(x) ξ_m = ξ̄ᵀ C ξ̄ + tr(C · Cov(ξ))
```

so the uncertainty about the equation adds to the noise, in the identification and in the acquisition alike. Nothing is tuned.

Mean recovery (%), random sampling / our acquisition:

| Setting | One equation (method) | Ensemble average | Ensemble average vs one equation, ours |
|---|---|---|---|
| small budget, all point-type (74), after 3 | 39.9 / 52.2 | 43.2 / 52.0 | |
| small budget, all point-type (74), after 11 | 66.4 / 76.5 | 64.7 / 77.0 | 0 / 73 / 1 |
| standard budget, domain models (22) | 68.3 / 69.2 | 69.3 / 69.3 | 1 / 21 / 0 |

- **No effect on our acquisition**: 96 configurations, 1 better and 1 worse.
- The only visible effect is on random sampling after 3 experiments (39.9 to 43.2), where the model is least certain; it is gone by 7 experiments.
- Likely reasons, not tested separately: the identification already re-computes the slope over three passes; whitening uses only the relative noise between rows, and the added term is similar across rows; and with good experiments the ensemble members agree soon, so the added term shrinks.

**Not adopted**: it adds a term to the formula and changes nothing measurable.

## 17. Point experiments at a small budget: final comparison of the selection rules

Code: `src/small_table.py` (tables), `src/final_figs.py` (figures). Results: `results/exact_small*.json`, `results/ecov_small*.json`, `results/des_small*.json`, `results/q_small*_s2.json` (this machine, seeds 0 to 63) and `results/k8s/k_small*.json` (cluster, seeds 64 to 255). 151,552 runs.

This is the comparison the slides use. One protocol: 10 random initial states, then 11 experiments chosen one by one from 200 fresh candidates. One identifier in every column (ours, with the noise propagated by quadrature). 74 configurations, **256 seeds** each. Cells give exact recovery (%) after k chosen experiments and, in brackets, ours against that column (better / tie / worse configurations).

The rules: random sampling; ensemble variance; D-optimal; and five scores that divide by the measurement noise, differing in the numerator (least-squares uncertainty of the whole library, the ensemble's covariance plus 1/p of it, or the ensemble's covariance alone) and in the criterion (pivoted QR or I-optimal).

### All 74 configurations

| k | Random | Ensemble variance | D-optimal | **Ours: least squares + QR** | Least squares + I-optimal | Ensemble + QR | Ensemble + I-optimal | Ensemble only |
|---|---|---|---|---|---|---|---|---|
| 3 | 39.6 (52/21/1) | 47.8 (29/41/4) | 46.3 (31/42/1) | 51.3 | 49.9 (5/69/0) | 50.7 (4/67/3) | 48.3 (18/56/0) | 49.3 (14/57/3) |
| 7 | 58.3 (51/23/0) | 65.4 (35/39/0) | 62.4 (39/35/0) | 72.0 | 70.2 (10/61/3) | 71.5 (4/69/1) | 68.5 (17/54/3) | 70.2 (11/59/4) |
| 11 | 65.4 (46/26/2) | 70.0 (39/32/3) | 66.5 (48/26/0) | 77.8 | 76.0 (11/62/1) | 77.8 (2/71/1) | 75.7 (12/57/5) | 76.4 (9/62/3) |

| rule | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Random | 21.6 | 28.0 | 34.3 | 39.6 | 44.8 | 52.7 | 56.1 | 58.3 | 60.4 | 61.8 | 63.8 | 65.4 |
| Ensemble variance | 21.5 | 32.6 | 41.2 | 47.8 | 53.1 | 60.5 | 63.5 | 65.4 | 66.5 | 68.1 | 69.2 | 70.0 |
| D-optimal | 21.7 | 32.2 | 40.5 | 46.3 | 50.7 | 58.7 | 61.0 | 62.4 | 63.6 | 64.5 | 65.6 | 66.5 |
| **Ours: least squares + QR** | 21.8 | 34.0 | 44.1 | 51.3 | 56.3 | 65.8 | 69.7 | 72.0 | 74.2 | 75.7 | 76.8 | 77.8 |
| Least squares + I-optimal | 21.4 | 34.0 | 43.2 | 49.9 | 55.3 | 64.3 | 67.5 | 70.2 | 71.7 | 73.5 | 74.9 | 76.0 |
| Ensemble + QR | 21.5 | 33.6 | 43.6 | 50.7 | 56.3 | 65.2 | 68.8 | 71.5 | 73.2 | 74.7 | 76.1 | 77.8 |
| Ensemble + I-optimal | 21.5 | 33.2 | 42.0 | 48.3 | 54.1 | 62.9 | 66.0 | 68.5 | 70.5 | 72.5 | 74.2 | 75.7 |
| Ensemble only | 21.5 | 33.1 | 42.6 | 49.3 | 55.5 | 64.1 | 67.5 | 70.2 | 71.7 | 73.6 | 75.3 | 76.4 |

Difference to ours after 11 experiments, mean over configurations ± standard error over configurations: random −12.4 ± 1.7, ensemble variance −7.9 ± 1.3, D-optimal −11.3 ± 1.6, least squares + I-optimal −1.8 ± 0.5, ensemble + QR 0.0 ± 0.4, ensemble + I-optimal −2.1 ± 0.7, ensemble only −1.4 ± 0.5.

### By group, after 11 experiments

Polynomial systems (18):

| k | Random | Ensemble variance | D-optimal | **Ours: least squares + QR** | Least squares + I-optimal | Ensemble + QR | Ensemble + I-optimal | Ensemble only |
|---|---|---|---|---|---|---|---|---|
| 11 | 76.9 (8/10/0) | 78.7 (8/10/0) | 76.9 (9/9/0) | 84.9 | 83.2 (3/15/0) | 85.4 (0/18/0) | 83.7 (1/17/0) | 84.3 (1/17/0) |

Domain models, initial range (22):

| k | Random | Ensemble variance | D-optimal | **Ours: least squares + QR** | Least squares + I-optimal | Ensemble + QR | Ensemble + I-optimal | Ensemble only |
|---|---|---|---|---|---|---|---|---|
| 11 | 50.8 (14/6/2) | 57.8 (11/8/3) | 50.2 (15/7/0) | 63.3 | 62.4 (2/19/1) | 63.5 (2/19/1) | 62.4 (3/17/2) | 62.3 (2/19/1) |

Domain models and polynomial systems, widened range (34):

| k | Random | Ensemble variance | D-optimal | **Ours: least squares + QR** | Least squares + I-optimal | Ensemble + QR | Ensemble + I-optimal | Ensemble only |
|---|---|---|---|---|---|---|---|---|
| 11 | 68.8 (24/10/0) | 73.2 (20/14/0) | 71.6 (24/10/0) | 83.5 | 81.1 (6/28/0) | 83.1 (0/34/0) | 80.2 (8/23/3) | 81.5 (6/26/2) |

### What this shows

- **The method is one score: least-squares uncertainty of the whole library divided by the measurement noise.** It is the best of the eight rules or level with the best, and it is the simplest of the five noise-aware ones.
- **The gain comes from the denominator.** Against the three rules that do not divide by the noise it is ahead by 8 to 12 points and better in 39 to 48 of 74 configurations, worse in at most 3.
- **The numerator hardly matters.** Adding the ensemble's covariance changes nothing (0.0 ± 0.4). Using it alone is slightly worse (−1.4 ± 0.5). The mixture is therefore not adopted: it adds a term and a weight for no gain.
- **I-optimal is worse at this budget** (−1.8 ± 0.5 and −2.1 ± 0.7). At about 100 points on the domain models it is better by 4 points (section 16 runs and `results/des_domains.json`); that is outside the scope chosen here.
- **Focusing on fewer terms does not help.** Two further rules were run with 32 seeds on the same configurations: weighting each term by how undecided the significance test leaves it (72.7 against 76.5 for ours at 32 seeds), and a diagnostic that is told the true terms and designs only for them (71.0). The diagnostic leaves as many extra terms as random sampling (27% of runs against 19% for ours): rejecting a false term needs data too.
- **Scope.** Point experiments with 21 points in all. Trajectories, PDE, network dynamics and the 100-point budget are documented in the earlier sections and are not part of this comparison.


## 18. Where the rules measure, and why: three tests

Code: `src/experiments.py` (acquisitions `rflat`, `rsteep`, `dflat`, `dsteep`), `src/scaling_test.py` (parts A, B, C). Results: `results/slope_small.json`, `results/scaling_A.json`, `results/scaling_B.json`, `results/scaling_C.json`. Same protocol as section 17: 10 random initial points, 11 chosen from 200 candidates.

Location of the chosen points: ρ(x) = max_k |x_k| / max(|lo_k|, |hi_k|), the distance from the origin relative to the farthest point of the box (1 = edge). Tables give the mean of ρ over the 11 chosen points and runs.

### Flat or steep candidates

The same rule, restricted to the half of the candidates where the slope ‖∇f(x)‖ of the true equations is below the median (flat) or above it (steep). 40 configurations (section 15), 64 seeds. Exact recovery after 11 experiments, flat minus steep, mean ± standard error over configurations, then configurations better / tie (±5 points) / worse:

| identifier + rule | flat | steep | flat − steep |
|---|---|---|---|
| original E-SINDy + random | 39.1 | 34.3 | +4.8 ± 1.6 (11/27/2) |
| ours + random | 62.1 | 59.0 | +3.1 ± 1.7 (13/22/5) |
| ours + D-optimal | 62.9 | 60.4 | +2.5 ± 1.3 (13/23/4) |

Flat points are worth more, as the noise formula says, but the effect of the slope alone is small and mostly a tie. The gain of section 17 is not "avoid steep regions": it needs the ratio v/s².

### Scaling argument (not supported)

For monomials up to degree d and true equations of degree d_f, far from the origin v ~ r^(2d) and s² ~ r^(2(d_f−1)), so v/s² ~ r^(2(d − d_f + 1)). Predictions: ours moves inwards (A) for d_f = 3 against d_f = 2 at d = 3, and (B) for a lower library degree. Noise 5, 10 and 20% (A), 10% (B), 32 seeds.

A, library degree 3, mean ρ over the three noise levels:

| system | d_f | ours | ensemble variance | D-optimal |
|---|---|---|---|---|
| Lorenz | 2 | 0.94 | 0.95 | 0.97 |
| Chen | 2 | 0.94 | 0.96 | 0.97 |
| Lotka–Volterra | 2 | 0.67 | 0.97 | 0.98 |
| Van der Pol | 3 | 0.87 | 0.97 | 0.97 |
| Duffing | 3 | 0.93 | 0.98 | 0.98 |
| Hopf | 3 | 0.73 | 0.98 | 0.98 |

Group means for ours: 0.848 (d_f = 2) against 0.842 (d_f = 3). No difference.

B, mean ρ of ours at library degree 3 / 4 / 5: Hopf 0.72 / 0.77 / 0.81, Van der Pol 0.87 / 0.88 / 0.90, Duffing 0.93 / 0.91 / 0.91. Ensemble variance stays at 0.97 to 0.98. The direction is the opposite of the prediction for two systems and flat for the third.

The asymptotic argument does not describe where the points go: the box is not "far from the origin", and a pure power law of r would not move the argmax anyway. It is not used.

### Slope–radius hypothesis (supported in part)

Formed after A and B: the points of our rule stay inside when the residual noise rises towards the edge as v does, so that the division cancels the pull to the edge. Predictor, from the true equations only: c = corr(‖∇f(x)‖, ρ(x)) over 5,000 uniform points in the box. Predictions were written into the script before the run, on configurations not used to form the hypothesis: the 11 domain models and the six polynomial systems with the box shrunk (×0.5), enlarged (×1.5) or shifted (by half a width).

- C1: across configurations, larger c gives smaller ρ for ours (Spearman < 0).
- C2: the same within each polynomial system across its boxes.
- C3: ensemble variance stays near the edge (ρ > 0.9) whatever c.

Noise 10%, 32 seeds, 2,240 runs, no errors.

C1, Spearman correlation of c with mean ρ (the original boxes of part A excluded):

| configurations | n | ours | ensemble variance |
|---|---|---|---|
| all new | 29 | **−0.44 (p = 0.017)** | +0.09 (p = 0.63) |
| polynomial systems, new boxes | 18 | **−0.71 (p = 0.001)** | −0.37 (p = 0.13) |
| domain models | 11 | −0.53 (p = 0.096) | +0.54 (p = 0.089) |

C2: negative in all six systems. Lorenz, Chen and Hopf −1.00 (Hopf: small box c = 0.60, ρ = 0.94; shifted c = 0.89, ρ = 0.55), Lotka–Volterra −0.60, Van der Pol and Duffing −0.40. For the last two the effect comes mostly from the shifted box, which changes more than c.

C3: ρ > 0.9 in 89% of the configurations. Exceptions: toggle switch (0.63) and Michaelis–Menten (0.69), whose libraries contain saturating Hill functions that stop growing at large values, so v itself is not pulled to the edge.

Not explained by c: Selkov (c = 0.65, ρ = 0.59), grain growth (0.75, 0.62) and Allen–Cahn (0.83, 0.58) sit further inside than c predicts. Likely cause: low-noise valleys of s² inside the box, which a single correlation does not see.

### What this shows

- **Mechanism.** The existing rules depend on v alone, and v is pulled to the edge by the high-order terms of the library. Dividing by s² cancels that pull where the residual noise rises with it, and then the low-noise structure inside the box decides. This holds on configurations not used to form it.
- **Not a quantitative law.** c explains part of the spread, and on the domain models alone the correlation is not significant. The asymptotic scaling argument fails.
- **Derivations not affected by these tests.** v/s² is the leverage of the candidate in the library whitened by the residual noise, so the rule is D-optimal design on the whitened library (matrix determinant lemma). log det is monotone submodular, so greedy selection is within 1 − 1/e of the best set of the same size, with s² held at the current estimate (local design).

## 19. Why our rule loses to space filling on some domain models (diagnosis)

Code: `src/saturation_diag.py`, `src/oracle_noise.py`, `src/ideal_hetero.py`. Results: `results/saturation_diag.json`, `results/oracle_noise*.json`, `results/oracle_picks.json`, `results/ideal_hetero.json`. Small-budget protocol, 5% noise unless stated.

Space filling (section 20) ties ours on the 22 domain models; the deficits are on Arrhenius, Michaelis–Menten and the toggle switch at 5% noise (−12 to −14 points). The errors are mostly extra terms.

Ruled out:

| hypothesis | test | result |
|---|---|---|
| the noise formula is wrong where the slope is small | actual / predicted residual variance with the true coefficients, by slope quintile | 0.91–1.03 everywhere |
| the true terms cannot be separated on our points | smallest singular value of the standardised true columns | not lower than for space filling |
| the plug-in noise model (estimated ξ, σ) misleads | true ξ and σ² inside the noise model, for selection and identification, during the run | ours still loses: toggle 0.42 against 0.55, Michaelis–Menten 0.64 against 0.81 (64 seeds) |
| E-SINDy bootstrap of a few heavily weighted rows | the same oracle with one thresholded fit instead of bagging | both rules lose a little, the gap stays |
| false columns are nearly collinear with the true model on our points | whitened R² of each false column on the true columns | not higher for ours |

Replaying a run's chosen points with fresh noise does not reproduce the runs (space filling on toggle: 0.43 replayed against 0.58–0.67 in the runs), because adaptive designs depend on the noise already realised; replay results are therefore not used.

Per step (real runs, 64 seeds), ours is level with or ahead of space filling up to about 7 experiments and then stalls; on Michaelis–Menten exact recovery falls from 0.67 after 8 to 0.59 after 11 while extra terms rise from 2.2 to 2.7.

Decisive test: the model v/s² is derived for. The library is evaluated at the true state and the target gets Gaussian noise of variance σ²‖∇f(x)‖², so v/s² is exactly the information gain (identifier `esindy_wt`, 64 seeds, exact recovery after 11):

| model | ours | space filling | ensemble variance | random | real protocol: ours / space filling |
|---|---|---|---|---|---|
| Michaelis–Menten | 0.50 | 0.41 | 0.66 | 0.30 | 0.59 / 0.73 |
| toggle switch | 0.39 | 0.50 | 0.50 | 0.25 | 0.42 / 0.55 |
| Arrhenius | 0.28 | 0.30 | 0.22 | 0.16 | 0.16 / 0.30 |
| Brusselator | 0.55 | 0.52 | 0.56 | 0.23 | |
| Selkov | 0.53 | 0.41 | 0.34 | 0.17 | |
| Lorenz | 0.89 | 0.78 | 0.80 | 0.83 | |
| Hopf | 1.00 | 1.00 | 1.00 | 1.00 | |

Follow-up with the chosen points recorded (`results/ideal_picks.json`, 48 seeds, 5% and 10%). For each final design, with the exact noise weights: the probability that a false term's least-squares coefficient exceeds λ = 0.2, the relative standard error of the true coefficients, and log det G.

| model, noise | rule | exact | extra | missing | P(false coef > λ) | rel. sd of true coefs | log det G |
|---|---|---|---|---|---|---|---|
| toggle, 5% | ours | 0.44 | 1.90 | 0.48 | 0.46 | 0.55 | 52.5 |
| | space filling | 0.54 | 2.06 | 0.48 | 0.51 | 0.65 | 49.9 |
| | ensemble variance | 0.56 | 2.02 | 0.52 | 0.50 | 0.66 | 50.4 |
| Michaelis–Menten, 5% | ours | 0.52 | 1.67 | 0.40 | 0.46 | 2.21 | 62.2 |
| | space filling | 0.35 | 2.19 | 0.38 | 0.49 | 2.48 | 59.8 |
| | ensemble variance | 0.60 | 1.48 | 0.33 | 0.47 | 2.12 | 58.2 |
| Selkov, 5% | ours | 0.54 | 0.92 | 0.38 | 0.36 | 0.27 | 57.2 |
| | space filling | 0.42 | 1.44 | 0.73 | 0.46 | 0.40 | 53.7 |

In the exact heteroscedastic model our designs are the best on every design measure, for the toggle switch too: highest log det, smallest spread of the true coefficients, lowest chance that a false coefficient survives the λ threshold, and fewest extra terms. The difference in exact recovery on the toggle switch (0.44 against 0.54 here, 0.39 against 0.50 in the first run) is within 1.3 to 1.6 standard errors and is not supported by any design measure.

Conclusion (corrects an earlier reading of the first run, which took the toggle-switch difference as a failure of the objective): in the model v/s² is derived for, there is no evidence that it chooses worse experiments. The deficits in the real protocol come from the errors-in-variables part, the noise inside the library rows, which the derivation does not model. Why this matters at 5% and not at 10% noise is open.

## 20. Further baselines, robustness and sensitivity (paper)

Code: `src/kdd.py` (runs), `src/kdd_table.py` (tables). Results: `results/kdd_*.json`. Small-budget point protocol, identifier `esindy_wtu` in every arm, 64 seeds (0–63). Cells: exact recovery (%) after the last chosen experiment; in brackets ours against that rule (better / tie / worse configurations); then ours minus rule, mean ± standard error over configurations.

### Baselines, 74 configurations, after 11 experiments

Space filling: the candidate farthest from the measured states (distance relative to the box). BLADE-style hybrid: sum of the ranks of ensemble variance and of that distance. The other rules are the section-17 runs at the same seeds.

| rule | exact | ours − rule |
|---|---|---|
| random | 65.9 (28/45/1) | +12.0 ± 1.8 |
| ensemble variance | 69.5 (23/50/1) | +8.4 ± 1.5 |
| D-optimal | 67.1 (28/45/1) | +10.9 ± 1.8 |
| space filling | 74.2 (13/60/1) | +3.7 ± 1.1 |
| BLADE-style hybrid | 72.0 (17/56/1) | +6.0 ± 1.3 |
| **ours** | 77.9 | |

By group after 11: polynomial systems ours 84.6, space filling 79.7; domain models 63.8 and 64.5; widened range 83.5 and 77.6. Largest deficits against space filling: Arrhenius, Michaelis–Menten and toggle switch at 5% noise (−12 to −14; section 19).

### Robustness and sensitivity, 40 configurations

| setting | ours | ensemble variance | D-optimal | random |
|---|---|---|---|---|
| Student t (3 dof) sensor noise | 75.9 | 69.6 (12/27/1), +6.2 ± 1.8 | 63.4 (19/21/0), +12.5 ± 2.4 | 64.0 (21/18/1), +11.9 ± 2.2 |
| sd per coordinate 0.5–1.5 σ | 76.5 | 72.3 (8/32/0), +4.2 ± 1.7 | 66.4 (15/25/0), +10.0 ± 2.1 | 67.1 (13/26/1), +9.4 ± 2.0 |
| 50 candidates per step | 72.1 | 66.7 (11/27/2), +5.4 ± 1.8 | 62.5 (14/26/0), +9.6 ± 2.1 | 61.8 (16/24/0), +10.4 ± 2.0 |
| 1000 candidates per step | 73.6 | 67.1 (12/28/0), +6.5 ± 1.7 | 62.8 (19/21/0), +10.8 ± 2.3 | 63.4 (13/27/0), +10.2 ± 2.2 |
| 5 initial points | 68.2 | 59.1 (13/27/0), +9.0 ± 1.7 | 51.1 (21/19/0), +17.1 ± 2.4 | 56.0 (20/20/0), +12.2 ± 2.1 |
| 20 initial points | 78.5 | 75.2 (4/35/1), +3.3 ± 1.3 | 72.7 (9/31/0), +5.8 ± 1.7 | 72.0 (9/30/1), +6.4 ± 2.1 |
| 30 chosen experiments | 79.3 | 72.3 (12/26/2), +7.0 ± 2.7 | 67.1 (16/24/0), +12.2 ± 3.0 | 75.5 (9/30/1), +3.8 ± 2.1 |

The same 30-experiment runs after 11 experiments: ours 73.2, ensemble variance 66.8, D-optimal 62.7, random 62.4.

### Library collinearity does not predict when dividing by s² helps

Across the 40 configurations of section 17 (256 seeds), the log condition number of the column-normalised library over the box is unrelated to the effect of the division: Spearman −0.01 (p = 0.96) for ensemble disagreement ÷ s² minus ensemble variance, +0.10 for ours minus D-optimal, +0.08 for ours minus ensemble variance. Arrhenius has the most collinear library and gains most (+14.5 over D-optimal). The deficits are at 5% noise only: toggle switch −10.2 against ensemble variance at 5%, +0.8 at 10%; Michaelis–Menten −9.0 and +1.6.

### Runtime

One CPU core, Lorenz, Selkov and toggle switch at 10% noise, 200 candidates, median per step: our score 1.7 ms, ensemble variance 0.2 ms, D-optimal 0.6 ms; the identifier (the same for all rules) 128 ms.

## 21. The systematic part of the row error (selection only)

Code: `bias_rows` in `src/exact_noise.py`; acquisition `qrB` in `src/experiments.py`. Results: `results/kdd_qrB*.json`.

The regression row is a smoothing of the library around the measured state, and the measured state is itself the true state plus noise. Over the noise, the row therefore equals the library smoothed twice, and its error has a systematic part, b(x) = (Θ(x) − Θ_{2σ²}(x))ξ ≈ −σ²Δf(x), fixed for a given state and missing from s² = ξᵀCξ. The mean squared error of the row is s² + b². At the 1% of states with the smallest predicted noise, actual / predicted residual variance (true coefficients):

| model, noise | s² (the method) | s² + b² |
|---|---|---|
| Michaelis–Menten, 5% | 1.81 | 1.02 |
| Michaelis–Menten, 10% | 2.12 | 1.06 |
| toggle switch, 5% | 1.16 | 0.86 |
| Arrhenius, 5% | 1.02 | 0.83 |

Used in the selection score only: at a candidate the state is the one the experiment sets, so b is computed where it is correct. In the identifier b could only be plugged in at the measured state, which overestimates the noise by 1.5 to 12 times near the poles of the Michaelis–Menten terms; it is not used there.

Result, exact recovery after 11 experiments, ours with s² + b² minus ours (40 configurations at 256 seeds, widened range at 64):

| group | difference | better / tie / worse |
|---|---|---|
| all 74 | +0.8 ± 0.4 | 3 / 71 / 0 |
| polynomial systems | +1.0 ± 0.6 | 2 / 16 / 0 |
| domain models | +0.6 ± 0.6 | 1 / 21 / 0 |
| widened range | +0.8 ± 0.7 | 0 / 34 / 0 |

At 5% noise: Arrhenius 32.0 against 21.9, toggle switch 42.6 against 38.7, Michaelis–Menten 65.2 against 63.7; ensemble variance stays ahead on the toggle switch (48.8) and Michaelis–Menten (72.7).

The correction is consistent and never harmful, but small; it does not close the gap to ensemble variance on those two models. It is reported as a refinement of the noise model, and the main comparison keeps the score of section 17.

## 22. All equations together: the joint noise model (current main method for points)

Code: `src/joint_noise.py` (METHOD 3.2); identifier `esindy_wtuJ`, diagonal ablation `esindy_wtuJK`. Results: `results/kdd_joint.json`, `kdd_joint_b.json`, `kdd_joint_c.json` (seeds 0–127), `kdd_joint_diag.json` (0–63). Tables: `python src/kdd_table.py joint`.

Section 19 traced the deficits on the domain models to the errors-in-variables structure, not to the selection principle. One part of that structure had been ignored: a single measurement error enters all d equations, so the residuals of one experiment have the d × d covariance S = ΞᵀCΞ ≈ σ²JJᵀ, and the per-equation model keeps only its diagonal. Using S whole changes both halves of the method and adds no parameter:

- identification becomes a seemingly-unrelated-regressions problem, which to first order is orthogonal-distance regression in state space (the error ‖J⁻¹(ẋ − f(x̃))‖² is measured where it is made);
- selection becomes log det(I + S^{-1/2} V S^{-1/2}), the expected information gain of the experiment, i.e. greedy D-optimal design on the whitened library, with the (1 − 1/e) guarantee for fixed S. For d = 1 it is the score of section 17.

All rules below use the joint identifier, so the comparison is of selection only. 40 configurations (section 17), 128 seeds, exact recovery after 11 chosen experiments:

| rule | exact (%) | ours better / tie / worse | ours − rule |
|---|---|---|---|
| random | 74.6 | 17 / 22 / 1 | +10.2 ± 2.2 |
| ensemble variance | 77.4 | 15 / 24 / 1 | +7.4 ± 1.8 |
| D-optimal (unwhitened) | 75.8 | 16 / 24 / 0 | +9.0 ± 2.0 |
| space filling (maximin) | 82.8 | 6 / 34 / 0 | +2.0 ± 1.0 |
| **ours** | **84.8** | | |

Polynomial systems: 97.1 against 90.6 / 90.0 / 92.0 / 94.9 (random, ensemble variance, D-optimal, space filling). Domain models: 74.7 against 61.4 / 67.0 / 62.5 / 72.8.

**The gain comes from the off-diagonal of S.**

| ours with | exact (%) | joint better / tie / worse | difference |
|---|---|---|---|
| per-equation noise model (section 17, its own identifier) | 73.4 | 19 / 21 / 0 | +11.4 ± 2.1 |
| joint model, off-diagonal of S removed (64 seeds) | 75.1 | 14 / 26 / 0 | +9.6 ± 2.0 |

The joint model is never worse in any configuration by the tally. The toggle switch at 5% noise, the largest deficit of sections 17–19, goes from 62.5 to 91.4 (ensemble variance 75.8, space filling 72.7); with the diagonal of S only it is 46.9 (seeds 0–63, full S 92.2).

**What remains.** Space filling is the strongest baseline: the margin over it is small (+2.0 ± 1.0) though never negative. On Michaelis–Menten, where a conservation law makes S singular, ensemble variance and space filling stay ahead (5%: 81.2 against 76.6; 10%: 50.8 against 46.1), and the joint model does not help there (per-equation 78.1 and 54.3).

**Cost.** Full trials on a loaded 32-core machine (median of 3 seeds, so only the ratios are meaningful): on Lorenz (d = 3) the joint identifier doubles the trial time relative to the per-equation one (46 s against 24 s); on the two-dimensional Selkov, Michaelis–Menten and toggle-switch models it is no slower (17, 15, 18 s against 18, 17, 19 s). With the joint identifier our rule, ensemble variance and space filling take the same time (Lorenz 46, 44, 44 s; toggle 18, 17, 17 s). The selection score is negligible against the identifier.

**Widened range** (experiments may leave the initial box; 34 configurations, 128 seeds, `results/kdd_joint_wide.json`), all rules with the joint identifier:

| rule | exact (%) | ours better / tie / worse | ours − rule |
|---|---|---|---|
| random | 83.3 | 16 / 18 / 0 | +9.2 ± 2.4 |
| ensemble variance | 84.4 | 15 / 19 / 0 | +8.1 ± 2.0 |
| D-optimal (unwhitened) | 87.6 | 11 / 23 / 0 | +4.8 ± 1.4 |
| space filling (maximin) | 89.6 | 6 / 27 / 1 | +2.9 ± 1.2 |
| **ours** | **92.5** | | |

Ours with the per-equation model on the same configurations and seeds: 83.7. The largest gains over space filling are where the residual noise varies most across the box: Lorenz at 20% (83.6 against 56.2), Selkov at 10% (72.7 against 50.8), Van der Pol at 20% (57.8 against 45.3). The one loss is Arrhenius at 10% (47.7 against 61.7), the most collinear library. Michaelis–Menten is ahead at 5% (100 against 91.4) and level at 10% (79.7 against 82.0, a tie).

**Robustness and sensitivity with the joint model** (section 20 settings, 40 configurations, 64 seeds, `results/kdd_<group>_J.json`, `IDENT=esindy_wtuJ python src/kdd.py ...`). Ours (%) and ours minus each rule; in brackets better / tie / worse configurations:

| setting | ours | − random | − ensemble variance | − D-optimal | − space filling |
|---|---|---|---|---|---|
| Student t₃ noise | 85.3 | +9.6 (14/26/0) | +5.6 (11/29/0) | +7.5 (11/29/0) | +1.6 ± 0.8 (3/37/0) |
| sd 0.5–1.5× per coordinate | 85.7 | +7.2 (15/24/1) | +6.7 (12/27/1) | +7.3 (12/28/0) | +0.3 ± 0.6 (1/39/0) |
| 50 candidates | 83.5 | +9.6 (15/25/0) | +7.4 (8/32/0) | +7.0 (12/28/0) | +3.2 ± 0.9 (4/36/0) |
| 1000 candidates | 84.8 | +10.0 (15/25/0) | +7.3 (12/28/0) | +8.3 (11/29/0) | +2.1 ± 0.9 (3/36/1) |
| 5 initial points | 78.7 | +11.5 (15/25/0) | +10.0 (14/24/2) | +11.8 (16/24/0) | +0.8 ± 0.8 (0/40/0) |
| 20 initial points | 87.7 | +5.5 (10/30/0) | +4.5 (6/34/0) | +4.5 (6/34/0) | +2.0 ± 0.8 (4/36/0) |
| 30 chosen experiments | 89.6 | +5.2 (8/31/1) | +8.9 (15/25/0) | +9.8 (11/29/0) | +0.1 ± 1.0 (2/36/2) |

Against random, ensemble variance and D-optimal the gain holds in every setting. Against space filling it is clear in four settings and level in three (unequal noise per coordinate, which the model does not know; 5 initial points, where the first model is poor; 30 experiments, where both approach saturation).

### Tested, not adopted: averaging the score over the posterior of Ξ

Code: `score_posterior` in `src/joint_noise.py`, acquisition `qrE`. Results: `results/kdd_joint_qrE.json`, `results/kdd_i5_J_qrE.json` (64 seeds).

The score fixes S, at the candidate and in the whitening of the data already taken, at the point estimate of Ξ. The Bayesian expected information gain averages over Ξ instead; here over 16 E-SINDy ensemble members, each rebuilding both. If the closeness of space filling came from a poor plug-in S early on, this should help most with few initial points.

| setting | plug-in (ours) | posterior average | difference | better / tie / worse |
|---|---|---|---|---|
| main, 40 configurations | 84.7 | 84.6 | −0.0 ± 0.5 | 0 / 40 / 0 |
| 5 initial points | 78.7 | 79.6 | +0.9 ± 0.7 | 1 / 39 / 0 |

No effect. The uncertainty of S is not what limits the rule, and the plug-in score is kept.

### Where the gain over space filling comes from

Code: `src/s_variation.py`. Results: `results/s_variation.json`. All 74 configurations (40 + widened range), joint model, 128 seeds; S computed with the true coefficients at 2000 states drawn like the candidates.

**Aiming at the support is the wrong target.** Two earlier runs (per-equation model, 32 seeds, `results/osup_small.json`, `results/bic_small.json`) spent the budget only on the terms that matter: an oracle that knows the true support and designs for those columns only reaches 65.6, against 71.0 for the design on the whole library; weighting each term by how undecided its t-test is reaches 69.8 (2 / 37 / 1). Exact recovery needs every false term to fall below the threshold as well, so the coefficients of the false terms must be precise too: information about the whole library is the right target.

**What separates us from space filling.** On a rich library a design for the whole library spreads over the range, as space filling does; the difference is the weighting by S(x). Two measures of how S varies over the range:

| measure | Spearman with ours − space filling (74 configurations) |
|---|---|
| sd of log tr S (noise level) | −0.18 (p = 0.13) |
| sd of log(λ_min / λ_max) of S (shape) | +0.31 (p = 0.007) |

The prediction that the gain grows with the variation of the noise level is not supported. The shape measure is zero wherever S has rank one, i.e. a single equation (Allen–Cahn) or a conservation law (binding, Michaelis–Menten, SIR). Splitting there:

| S | configurations | ours − space filling |
|---|---|---|
| rank one (single equation or conservation law) | 16 | −0.3 |
| full rank, d ≥ 2 | 58 | +3.1 |

Mann–Whitney p = 0.008. Within the full-rank group the shape measure does not predict further (Spearman +0.16, p = 0.25). The gain over space filling comes from the cross-equation structure of S, in agreement with the diagonal ablation; where S has a single noise direction our rule ties space filling.

### Tested, not adopted: minimising the union bound on a wrong support

Code: `score_union_bound` in `src/joint_noise.py`, acquisition `ub`. Results: `results/kdd_joint_ub.json`, `results/kdd_i5_J_ub.json` (64 seeds).

The bound of the paper's proposition (every term must be precise), Σ_j ε_j(Σ_jj), is a probability-of-error target. This score picks the candidate whose rank-d update of Σ minimises it, with the current estimate deciding which terms are taken as true and their values.

| setting | ours (log det) | union bound | ours − union bound | ours better / tie / worse |
|---|---|---|---|---|
| main, 40 configurations | 84.7 | 82.4 | +2.3 ± 1.4 | 5 / 34 / 1 |
| 5 initial points | 78.7 | 75.7 | +3.0 ± 1.3 | 6 / 32 / 2 |

The direct target is worse, and falls below space filling (83.6, 77.9). It acts on the current estimate twice: the estimated support decides which terms count as false, and the estimated values decide how far a true term is from the threshold. Early, both are wrong, and the score spends the budget on the terms the estimate already doubts. The information gain treats all coefficients alike and is robust to that. The proposition stays as the explanation of why the whole library must be covered; the selection score is unchanged.

### 22.x BLADE-style hybrid and noisy derivatives with the joint noise model

`RULES=blade IDENT=esindy_wtuJ python src/kdd.py baselines 128` (74 configurations, seeds 0-127) and
`IDENT=esindy_wtuJ python src/kdd.py dnoise 64` (40 configurations, seeds 0-63); tables: `python src/kdd_table.py joint`.

BLADE-style hybrid (sum of the ranks of ensemble variance and distance), same identifier as every other rule:

| range | space filling | BLADE-style | ours | ours − BLADE |
|---|---|---|---|---|
| initial (40) | 82.8 | 80.4 | 84.8 | +4.3 ± 1.5 (11/28/1) |
| widened (34) | 89.6 | 88.0 | 92.5 | +4.5 ± 1.9 (9/24/1) |
| all (74) | 85.9 | 83.9 | 88.3 | +4.4 ± 1.2 (20/52/2) |

At k = 3 / 7 / 11 in the initial range: BLADE-style 56.8 / 77.1 / 80.4. It is below space filling: its variance half pulls it to the edge of the box.

Noisy derivatives (Gaussian, the same fraction of their RMS over the box as the state noise; neither the identifier nor the score models it):

| rule | exact (%) | ours − rule |
|---|---|---|
| random | 44.8 (13/26/1) | +8.5 ± 2.1 |
| ensemble variance | 49.5 (8/31/1) | +3.8 ± 1.6 |
| D-optimal | 48.3 (5/35/0) | +5.0 ± 1.4 |
| space filling | 51.6 (2/38/0) | +1.7 ± 1.1 |
| **ours** | 53.3 | |

Every rule loses about 30 points; the order is unchanged; the margin over space filling is within noise.

## 23. Trajectory experiments with the joint noise model

Code: `src/traj_joint.py` (identifier flag `J` on the `traj` protocol; acquisitions `qr` plug-in, `qrE` averaged over
the posterior), `src/s_traj.py` (diagnostic). Protocol of How Low Can You Go? / section 6: 1 initial trajectory of
10 samples, 9 chosen from 100 Latin-hypercube initial states; 4 polynomial systems at 5 and 10% noise.

**Noise model.** A trajectory's K integral rows reuse its n measured states, so the residual vector of the whole
trajectory (K d entries) has covariance S = sigma^2 R R^T, R = dr/dm = dB - dA . Xi (K d x n d). It couples rows
(neighbouring windows share states) and equations (one state error enters every equation). The per-equation model
(`esindy_wt`) keeps the first coupling only. For K = 1 with the derivative observed, S is the d x d matrix of
section 22. Selection: log det(I + A_w G^-1 A_w^T) on the candidate's whitened predicted rows.

**Why the noise model has little to choose from here.** With window 1 and the trapezoid rule, a row's residual is
    r_k = (e_{k+1} - e_k) - (h/2)(J_k e_k + J_{k+1} e_{k+1}),
a state-independent difference plus a part of order h|J|. Across candidates, the per-dimension geometric mean of S
(`python src/s_traj.py`, true model) varies by:

| system | h | median h·|J|₂ on trajectories | points: 90/10 ratio | trajectories: 90/10 ratio |
|---|---|---|---|---|
| Lorenz | 0.01 | 0.24 | 10.4 | 1.03 |
| Van der Pol | 0.1 | 0.75 | 23.8 | 1.32 |
| Hopf | 0.1 | 0.30 | 66.5 | 1.01 |
| Lotka–Volterra | 0.1 | 0.24 | 7.9 | 1.06 |

A point experiment observes the derivative, where the noise is J e and nothing else; a finely sampled trajectory
observes differences, where the noise is mostly e_{k+1} - e_k, the same for every candidate. The score then reduces
to an information criterion on predicted rows with nearly constant noise.

**Results** (`results/trajJ_pilot.json`, `trajJ_pilot_qrE.json`, `trajJ_b.json`; 8 configurations, 128 seeds).
Exact recovery (%) after k chosen trajectories, mean over configurations; last row: mean over the 9 steps.

| k | random (per-eq.) | variance (per-eq.) | random | variance | D-optimal | space filling | ours, plug-in | **ours, averaged** |
|---|---|---|---|---|---|---|---|---|
| 2 | 12.0 | 23.2 | 14.8 | 26.8 | 24.1 | 26.2 | 19.2 | 27.2 |
| 3 | 28.6 | 58.5 | 33.7 | 64.5 | 55.2 | 56.5 | 47.9 | 57.9 |
| 4 | 44.5 | 79.4 | 50.4 | 81.5 | 76.6 | 74.5 | 73.8 | 77.9 |
| 9 | 82.6 | 92.0 | 83.5 | 92.0 | 93.5 | 91.0 | 93.3 | 92.9 |
| mean | 45.2 | 61.2 | 48.1 | 62.7 | 61.2 | 60.0 | 59.4 | 62.0 |

Columns 3-8 use the joint identifier. Ours (averaged over 16 ensemble members, each simulating the candidate) minus:
ensemble variance -0.7 ± 1.0 (2/3/3), D-optimal +0.8 ± 0.5 (0/8/0), space filling +2.0 ± 1.7 (4/1/3),
random +14.0 ± 2.1 (8/0/0), plug-in +2.7 ± 0.6 (5/3/0). Ahead of ensemble variance on Van der Pol, the system with
the largest h|J| (76.6 / 72.0 against 74.6 / 68.4 at 5 / 10%).

- **Level with ensemble variance**, as section 6 found with the per-equation model; the cause is now explained by the
  row noise above, not by the criterion.
- **Averaging over the posterior matters here** (+2.7 over the plug-in), unlike for points (section 22): a candidate
  trajectory's rows depend on the model through the states it visits.
- **The joint identifier helps every rule** (random +2.9, ensemble variance +1.5).

## 24. Higher dimension does not widen the gap over space filling

Prediction tested: with 21 points in d >= 4 dimensions, distance-based coverage loses its meaning, so space
filling should fall towards random while the information criterion should not. Code: `src/highdim.py` (systems,
`smallhd` protocol, joint identifier for every rule), `src/vertex.py` (where space filling puts its points).
Results: `results/highdim_0.json` (16 seeds, all systems), `results/highdim_16.json` (seeds 16-63, informative systems).

Systems: Lorenz-96 type in 4, 5 and 6 dimensions (x_i' = (x_{i+1} - x_{i-2}) x_{i-1} - 1.5 x_i + 8 on [-2, 4]^d),
SEIR (a conservation law), a 4-species mass-action network, two coupled Duffing oscillators (degree-3 library,
34 terms); every normalised true coefficient >= 0.3. Lorenz-96 in 6 dimensions (168 unknowns) and the coupled
Duffing oscillators (136 unknowns) stay at 0-6% for every rule with 21 points, so they are left out below.

Exact recovery (%) after k chosen experiments, 8 configurations (Lorenz-96 4 and 5, SEIR, network; 5 and 10%), 64 seeds:

| k | random | ensemble variance | D-optimal | space filling | ours |
|---|---|---|---|---|---|
| 3 | 34.6 | 39.5 | 45.7 | 50.4 | **55.1** |
| 7 | 71.7 | 75.6 | 77.7 | **85.7** | 83.6 |
| 11 | 94.5 | 95.7 | 97.5 | **98.0** | 97.5 |

Ours minus space filling after 11: -0.6 ± 0.4 (0/8/0); minus D-optimal 0.0 ± 1.2; minus random +2.9 ± 2.0.

**The prediction fails.** Space filling does not degrade at d = 4-5. The reason (`python src/vertex.py`, noise-free,
degree-2 library, box [-1, 1]^d, 200 runs): the candidate farthest from the measured states moves towards the
vertices as d grows, which is where polynomial features are largest, so space filling becomes a noise-blind
D-optimal design. Share of D-optimal's gain in log det(A^T A) over random that space filling reaches:

| d | 1 | 2 | 3 | 4 |
|---|---|---|---|---|
| mean radius of picks (random 0.5-0.56) | 0.52 | 0.64 | 0.71 | 0.74 |
| radius of D-optimal picks | 0.88 | 0.88 | 0.83 | 0.79 |
| share of the D-optimal gain | 29% | 59% | 79% | 87% |

So in higher dimension what space filling lacks is only the noise model, and on these systems 21 points already
bring every rule near the ceiling after 11 experiments.

## 25. Real data: two public data sets checked, neither can rank the rules

`src/realdata_check.py` -> `results/realdata_check.json` (data not redistributed; `data/` is git-ignored).

| data set | samples | model | 1 - R^2 (all samples, least squares) | E-SINDy support on all samples |
|---|---|---|---|---|
| Silverbox (Wigren & Schoukens 2013), y'' | 80,411 | monomials <= 3 in (y, y', u) | 2.9e-5 | y, u |
| chemostat (Blasius et al. 2020), A' | 1,894 | monomials <= 2 / <= 3 in (A, R) | 0.91 / 0.90 | 1, R, R^2 / A, AR, AR^2 |
| chemostat, R' | 1,894 | same | 0.93 / 0.91 | 1, A, A^2 / 1, A, A^2, A^3 |

- Silverbox: derivatives by spectral differentiation in the excited band (0-200 Hz). Almost noise-free, and the
  cubic and damping terms have normalised coefficients 0.03-0.09 < lambda. The model is linear, J is constant,
  S is the same everywhere: every rule recovers it; nothing to rank.
- Chemostat: daily samples, three-point derivatives. A two-species polynomial model explains 7-10% of the
  derivative variance (unobserved states: eggs, nitrogen; counting noise), and the support changes with the
  library degree: no reference model to recover.
- Initial-rate enzyme kinetics were considered and not tried: one equation, noise mainly in the measured rate,
  pools of tens of points.

A real test needs several coupled equations, non-negligible state noise, measurable derivatives and many
candidate experiments. In the paper's limitations.
