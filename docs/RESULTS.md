# Results

All numbers are exact-support recovery (%) averaged over the acquisition curve and over seeds. Settings are described in [METHOD.md](METHOD.md).

## 1. Final comparison

Tables are produced by `python src/report.py` from `results/*.json`. For each configuration, the best value is in bold.

- The bottom row gives the paired comparison of ours against each column (better / tie / worse, by more than 2 standard errors over common seeds).
- "Bayesian SINDy + active" is sparse Bayesian learning with our I-optimal acquisition (32 seeds).
- "our identification + random" is a reference, not a competitor.

### Point observations (Active E-SINDy protocol) (18 configurations)

| system | noise | Active E-SINDy | D-optimal | Bayesian SINDy + active | **ours** | our identification + random |
|---|---|---|---|---|---|---|
| lorenz | 5% | 66.0 | 65.1 | 52.4 | **91.7** | 91.5 |
| lorenz | 10% | 22.7 | 18.4 | 30.9 | **83.9** | 81.6 |
| lorenz | 20% | 2.6 | 2.1 | 19.1 | **77.1** | 58.2 |
| vanderpol | 5% | 93.1 | 98.1 | 95.1 | **100.0** | **100.0** |
| vanderpol | 10% | 69.6 | 81.9 | 62.8 | **97.4** | 96.5 |
| vanderpol | 20% | 20.7 | 31.1 | 20.1 | **88.2** | 83.0 |
| hopf | 5% | **100.0** | 99.8 | **100.0** | **100.0** | **100.0** |
| hopf | 10% | 73.6 | 78.8 | 95.1 | 99.1 | **99.3** |
| hopf | 20% | 48.8 | 58.2 | 16.0 | **92.0** | 86.5 |
| lotka | 5% | **100.0** | **100.0** | **100.0** | **100.0** | **100.0** |
| lotka | 10% | 91.0 | 93.4 | **99.7** | 99.5 | **99.7** |
| lotka | 20% | 33.3 | 29.0 | **97.6** | 94.6 | 91.7 |
| chen | 5% | 56.2 | 52.6 | **96.2** | 92.2 | 87.7 |
| chen | 10% | 14.8 | 11.6 | 78.5 | **87.0** | 85.2 |
| chen | 20% | 1.0 | 1.2 | 63.5 | **78.1** | 68.6 |
| duffing | 5% | 99.8 | **100.0** | **100.0** | **100.0** | **100.0** |
| duffing | 10% | 97.6 | 94.1 | 98.3 | **100.0** | **100.0** |
| duffing | 20% | 38.2 | 50.3 | 59.0 | **99.8** | **99.8** |
| **mean** | | 57.2 | 59.2 | 71.4 | 93.4 | 90.5 |
| ours: better / tie / worse | | 15/3/0 | 15/3/0 | 12/5/1 |  | 6/12/0 |

### Biology, chemistry and materials models, original range (22 configurations)

| system | noise | Active E-SINDy | D-optimal | Bayesian SINDy + active | **ours** |
|---|---|---|---|---|---|
| sir | 5% | 95.5 | 94.1 | **99.3** | 99.0 |
| sir | 10% | 53.1 | 54.5 | 90.6 | **92.7** |
| fhn | 5% | 99.0 | 98.3 | **100.0** | **100.0** |
| fhn | 10% | 87.5 | 85.8 | 99.0 | **100.0** |
| selkov | 5% | 2.1 | 3.5 | **79.2** | 75.0 |
| selkov | 10% | 0.0 | 0.3 | **28.5** | 6.6 |
| toggle | 5% | 52.1 | 35.4 | **93.4** | 46.9 |
| toggle | 10% | 18.4 | 7.3 | **75.0** | 28.5 |
| mm | 5% | 47.6 | 1.0 | 64.9 | **81.2** |
| mm | 10% | 5.6 | 0.0 | 18.1 | **31.6** |
| brusselator | 5% | 1.7 | 3.5 | **92.7** | 79.9 |
| brusselator | 10% | 0.0 | 0.0 | **47.9** | 40.6 |
| binding | 5% | 96.5 | 95.1 | **99.3** | 97.9 |
| binding | 10% | 70.5 | 68.4 | **93.8** | 90.3 |
| arrhenius | 5% | 0.0 | 0.0 | 0.0 | **12.5** |
| arrhenius | 10% | 0.0 | 0.0 | 0.0 | **2.4** |
| allencahn | 5% | 12.8 | 4.5 | 26.4 | **88.9** |
| allencahn | 10% | 1.4 | 0.7 | 11.8 | **63.2** |
| grain | 5% | **100.0** | **100.0** | **100.0** | **100.0** |
| grain | 10% | 59.4 | 48.3 | 92.4 | **100.0** |
| landau | 5% | 37.8 | **55.6** | 18.1 | 41.3 |
| landau | 10% | 35.8 | 37.5 | **50.7** | 15.3 |
| **mean** | | 39.9 | 36.1 | 62.8 | 63.4 |
| ours: better / tie / worse | | 16/5/1 | 18/3/1 | 8/8/6 |  |

### Experiments may leave the initial range (34 configurations)

| system | noise | Active E-SINDy | D-optimal | Bayesian SINDy + active | **ours** |
|---|---|---|---|---|---|
| sir | 5% | 95.8 | 97.2 | **99.7** | 99.0 |
| sir | 10% | 76.4 | 84.0 | **95.5** | 94.8 |
| fhn | 5% | 97.6 | 95.8 | 97.6 | **100.0** |
| fhn | 10% | 70.5 | 75.3 | 70.5 | **100.0** |
| selkov | 5% | 4.2 | 10.4 | 78.8 | **89.9** |
| selkov | 10% | 0.0 | 0.3 | 14.9 | **56.2** |
| toggle | 5% | 85.8 | 83.0 | **99.0** | 90.6 |
| toggle | 10% | 58.3 | 43.1 | **90.3** | 74.7 |
| mm | 5% | 77.4 | 13.9 | 60.8 | **94.4** |
| mm | 10% | 27.8 | 2.1 | 32.6 | **71.9** |
| brusselator | 5% | 5.2 | 17.7 | 91.3 | **93.1** |
| brusselator | 10% | 0.3 | 0.7 | 37.8 | **65.6** |
| binding | 5% | 96.9 | 96.9 | **99.3** | 97.9 |
| binding | 10% | 81.9 | 87.2 | **95.8** | 94.8 |
| arrhenius | 5% | 0.3 | 0.3 | 16.7 | **45.1** |
| arrhenius | 10% | 0.0 | 0.3 | 0.0 | **7.6** |
| allencahn | 5% | 87.8 | 88.5 | 95.8 | **99.3** |
| allencahn | 10% | 60.8 | 39.6 | 82.3 | **98.6** |
| grain | 5% | 94.1 | 96.9 | 96.5 | **100.0** |
| grain | 10% | 31.6 | 43.4 | 29.2 | **100.0** |
| landau | 5% | 15.3 | 11.8 | 48.6 | **91.0** |
| landau | 10% | 2.8 | 19.8 | 5.6 | **84.4** |
| lorenz | 10% | 14.6 | 13.2 | 44.1 | **86.8** |
| lorenz | 20% | 1.7 | 2.1 | 19.1 | **79.5** |
| chen | 10% | 11.8 | 10.4 | 80.6 | **90.6** |
| chen | 20% | 1.0 | 0.3 | 67.7 | **80.9** |
| vanderpol | 10% | 74.0 | 69.8 | 24.3 | **96.2** |
| vanderpol | 20% | 36.5 | 38.2 | 6.9 | **65.3** |
| duffing | 10% | 72.2 | 86.1 | 81.9 | **100.0** |
| duffing | 20% | 54.9 | 52.4 | 15.6 | **99.7** |
| hopf | 10% | 71.5 | 74.0 | 53.5 | **99.3** |
| hopf | 20% | 56.6 | 50.0 | 3.1 | **92.0** |
| lotka | 10% | 99.3 | 99.3 | **99.7** | 99.3 |
| lotka | 20% | 86.8 | 92.7 | **97.6** | 95.8 |
| **mean** | | 48.6 | 47.0 | 59.8 | 86.3 |
| ours: better / tie / worse | | 31/3/0 | 31/3/0 | 24/6/4 |  |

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
| burgers | 50% | 39.6 | 37.2 | **79.5** | 57.6 | 4.5 |
| burgers | 100% | 7.8 | 3.3 | **55.9** | 29.3 | 2.3 |
| ks | 50% | 76.2 | 75.9 | 85.8 | **86.8** | 67.9 |
| ks | 100% | 42.2 | 30.6 | 69.1 | **76.9** | 58.3 |
| **mean** | | 41.4 | 36.7 | 72.6 | 62.7 | 33.2 |
| ours: better / tie / worse | | 4/0/0 | 4/0/0 | 1/1/2 |  | 4/0/0 |

### Network dynamics, topology known (9 configurations)

| system | noise | Active E-SINDy | D-optimal | Bayesian SINDy + active | **ours** | our identification + random |
|---|---|---|---|---|---|---|
| sis | 5% | 46.5 | 39.6 | 87.8 | **96.2** | 86.5 |
| sis | 10% | 4.9 | 2.8 | 55.6 | 61.8 | **63.9** |
| sis | 20% | 0.3 | 0.0 | **29.9** | 17.4 | 21.5 |
| bistable | 5% | **100.0** | **100.0** | **100.0** | **100.0** | **100.0** |
| bistable | 10% | 89.9 | 90.3 | 90.6 | **100.0** | **100.0** |
| bistable | 20% | 20.5 | 21.9 | 37.8 | **93.8** | 88.5 |
| competition | 5% | 42.7 | 49.0 | 85.1 | 99.0 | **99.3** |
| competition | 10% | 10.8 | 4.9 | 47.2 | **88.9** | 85.4 |
| competition | 20% | 0.3 | 0.7 | 24.7 | **54.9** | 52.4 |
| **mean** | | 35.1 | 34.3 | 62.1 | 79.1 | 77.5 |
| ours: better / tie / worse | | 8/1/0 | 8/1/0 | 6/2/1 |  | 2/7/0 |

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
| Lorenz | 97 / 7 | 11 / 57 | 14 / 13 |
| Chen | 99 / 0 | 16 / 21 | 19 / 7 |
| Van der Pol | 66 / 27 | 11 / 31 | 9 / 4 |
| Hopf | 30 / 34 | 8 / 26 | 8 / 2 |

- **Identification removes extra terms.** It cuts extra terms from 30–99% to 8–16%.
- **Variance sampling then loses true terms.** Paired with the original variance acquisition, missing terms rise to 21–57%, because that score samples the noisiest places.
- **Our acquisition recovers them.** With our acquisition, missing terms drop to 2–13%, and extra terms stay low.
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

## 6. Trajectories: why I-optimal is not used there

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

| Setting | Configs | Random | Ensemble variance | D-optimal | **Ours: pivoted QR, whitened** | **Ours: I-optimal, whitened** |
|---|---|---|---|---|---|---|
| point observations | 18 | 90.5 (6/12/0) | 86.1 (6/12/0) | 86.4 (7/11/0) | 93.1 (1/17/0) | 93.4 |
| domain models, original range | 22 | 65.3 (1/15/6) | 57.7 (10/9/3) | 50.3 (9/12/1) | 60.3 (6/15/1) | 63.4 |
| experiments may leave the range | 34 | 83.8 (7/26/1) | 77.3 (12/22/0) | 72.8 (16/18/0) | 83.9 (3/31/0) | 86.3 |
| network dynamics | 9 | 77.5 (2/7/0) | 67.1 (4/5/0) | 66.4 (6/3/0) | 79.3 (0/9/0) | 79.1 |
| trajectories | 8 | 44.1 (7/1/0) | 60.7 (0/5/3) | 57.5 (0/7/1) | 57.2 (1/7/0) | 57.6 |
| PDE | 4 | 33.2 (4/0/0) | 60.0 (1/3/0) | 63.2 (1/3/0) | 64.4 (0/4/0) | 62.7 |
| **all** | 95 | 27/61/7 | 33/56/6 | 39/54/2 | 11/83/1 |  |

### Original E-SINDy identifier

| Setting | Configs | Random | Ensemble variance | D-optimal | **Ours: pivoted QR, whitened** | **Ours: I-optimal, whitened** |
|---|---|---|---|---|---|---|
| point observations | 18 | 65.5 (1/13/4) | 57.2 (6/11/1) | 59.2 (5/11/2) | 62.4 (1/17/0) | 63.5 |
| domain models, original range | 22 | 40.5 (5/15/2) | 39.9 (5/13/4) | 36.1 (8/13/1) | 42.2 (2/18/2) | 41.6 |
| experiments may leave the range | 34 | 54.5 (5/22/7) | 48.6 (12/18/4) | 47.0 (10/21/3) | 51.6 (5/26/3) | 53.1 |
| network dynamics | 9 | 46.1 (0/9/0) | 35.1 (6/3/0) | 34.3 (6/3/0) | 47.7 (0/9/0) | 47.0 |
| trajectories | 8 | 28.2 (6/2/0) | 45.2 (0/3/5) | 40.9 (0/7/1) | 39.4 (0/7/1) | 38.2 |
| PDE | 4 | 3.1 (4/0/0) | 41.4 (0/2/2) | 36.7 (0/4/0) | 42.6 (0/1/3) | 37.1 |
| **all** | 95 | 21/61/13 | 29/50/16 | 29/59/7 | 8/78/9 |  |

### What this shows

- **Against the two published active criteria, our acquisition is better with either identifier.** With our identifier it is better in 33 and worse in 6 configurations against ensemble variance, and better in 39 and worse in 2 against D-optimal. With the E-SINDy identifier the counts are 29 / 16 and 29 / 7.
- **The two published criteria are worse than random sampling in all four point-type settings, with either identifier.** Example, our identifier: 86.1 and 86.4 against 90.5 on points; 67.1 and 66.4 against 77.5 on graphs.
- **Against random sampling the gain is small.** With our identifier: +2.9 on points, +2.5 on the widened range, +1.6 on graphs, and −1.9 on the domain models. With the E-SINDy identifier our acquisition only matches random (21 better, 13 worse): that identifier's errors are extra terms, which no choice of points removes.
- **Domain models, original range: our acquisition loses to random in 6 configurations.** These are toggle (5, 10%), Allen–Cahn (5, 10%), Selkov 10% and Michaelis–Menten 10%. The cause is the second-order effect of state noise, which the first-order noise model omits (below). The two published criteria are lower still there.
- **Trajectories: ensemble variance is the best acquisition** with either identifier (section 6). All three active criteria are far above random.
- **PDE: the three active criteria are close**, and all are far above random.

### Why selection loses to random on some domain models

Code: `src/selection_diagnosis.py`. Results: `results/selection_diagnosis.json`. 8 configurations (the 6 losses and 2 wins as controls), 32 seeds, our identifier.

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

### Pivoted QR: a simpler form of the same score

`qr_score` drops the range-average matrix `P` of the I-optimal score and keeps one quantity, the whitened leverage `a_w G_w⁻¹ a_wᵀ` (for an experiment with several rows, `log det(I + A_w G_w⁻¹ A_wᵀ)`). This is the pivot rule of column-pivoted QR and QDEIM sensor placement, and the Christoffel function of optimal weighted least squares, applied to the noise-whitened library. D-optimal design is the same quantity without whitening.

- On polynomial libraries (points, graphs, trajectories) it is equivalent to I-optimal: 35 configurations, 1 better for I-optimal and 1 for pivoted QR with our identifier.
- On the domain models it is about 3 points lower (60.3 against 63.4; widened range 83.9 against 86.3). Over all 95 configurations with our identifier, I-optimal is better in 11 and worse in 1.
- So the matrix `P` matters only for non-polynomial libraries. I-optimal stays the method, and pivoted QR is its one-quantity special case.

## 15. Small budget: 10 initial points and 11 chosen experiments

Code: `src/small_budget.py`. Results: `results/small.json`, `results/smallwide.json`; tables in `results/small_budget.txt` (`python src/small_budget.py show`).

Section 14 averages the recovery over a curve of 80 chosen experiments. Read by budget, those runs show that the gain of our acquisition over random sampling is largest early and that random sampling catches up near 100 points. This section tests that directly with a protocol fixed before the runs: 10 random initial states, then 11 chosen experiments, 200 fresh candidates per step. Libraries, noise levels and identifiers are unchanged. With 10 points several libraries have more columns than rows. There are 74 configurations (18 polynomial, 22 domain models, 34 with the widened range) and 64 seeds. The metric is exact recovery after k = 3, 7 and 11 chosen experiments; brackets give our acquisition against that column (better / tie / worse configurations).

### Our identifier

| setting | configs | k | Random | Ensemble variance | D-optimal | **Ours: pivoted QR, whitened** | **Ours: I-optimal, whitened** |
|---|---|---|---|---|---|---|---|
| points, polynomial systems | 18 | 3 | 47.0 (5/13/0) | 51.7 (0/18/0) | 51.6 (1/17/0) | 52.6 (1/17/0) | 53.0 |
| points, polynomial systems | 18 | 7 | 69.0 (5/12/1) | 72.5 (1/17/0) | 72.5 (2/15/1) | 77.7 (0/15/3) | 75.0 |
| points, polynomial systems | 18 | 11 | 75.6 (3/15/0) | 75.1 (4/14/0) | 74.0 (5/13/0) | 85.2 (0/16/2) | 80.7 |
| points, domain models | 22 | 3 | 34.3 (9/13/0) | 39.6 (6/16/0) | 37.6 (6/16/0) | 44.0 (2/19/1) | 45.2 |
| points, domain models | 22 | 7 | 44.5 (11/10/1) | 48.0 (8/14/0) | 41.3 (13/9/0) | 54.3 (1/20/1) | 54.8 |
| points, domain models | 22 | 11 | 48.4 (9/13/0) | 50.5 (8/14/0) | 41.8 (13/9/0) | 56.5 (0/22/0) | 59.4 |
| experiments may leave the range | 34 | 3 | 42.7 (14/20/0) | 49.9 (4/30/0) | 51.4 (1/32/1) | 53.3 (0/32/2) | 52.1 |
| experiments may leave the range | 34 | 7 | 59.7 (15/19/0) | 65.6 (9/23/2) | 63.9 (9/24/1) | 74.2 (0/30/4) | 70.7 |
| experiments may leave the range | 34 | 11 | 68.4 (11/23/0) | 69.8 (11/23/0) | 66.6 (12/21/1) | 79.5 (0/32/2) | 76.7 |
| all | 74 | 3 | 41.2 (28/46/0) | 47.3 (10/64/0) | 47.3 (8/65/1) | 50.4 (3/68/3) | 50.3 |
| all | 74 | 7 | 57.5 (31/41/2) | 62.0 (18/54/2) | 59.2 (24/48/2) | 69.2 (1/65/8) | 67.0 |
| all | 74 | 11 | 64.2 (23/51/0) | 65.3 (23/51/0) | 61.0 (30/43/1) | 74.1 (0/70/4) | 72.5 |

Recovery (%) after each chosen experiment, mean over the 74 configurations:

| acquisition | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Random | 24.5 | 30.5 | 35.6 | 41.2 | 45.8 | 52.6 | 55.1 | 57.5 | 59.9 | 61.3 | 62.3 | 64.2 |
| Ensemble variance | 24.3 | 34.9 | 41.9 | 47.3 | 52.3 | 59.1 | 61.7 | 62.0 | 63.4 | 63.8 | 64.3 | 65.3 |
| D-optimal | 24.3 | 33.5 | 41.4 | 47.3 | 51.2 | 56.7 | 59.6 | 59.2 | 59.6 | 60.7 | 60.8 | 61.0 |
| **Ours: pivoted QR, whitened** | 24.8 | 36.2 | 45.0 | 50.4 | 54.6 | 64.3 | 67.4 | 69.2 | 71.0 | 72.2 | 73.2 | 74.1 |
| **Ours: I-optimal, whitened** | 24.2 | 36.1 | 44.3 | 50.3 | 54.9 | 63.1 | 65.9 | 67.0 | 68.0 | 70.0 | 71.4 | 72.5 |

### Original E-SINDy identifier

| setting | configs | k | Random | Ensemble variance | D-optimal | **Ours: pivoted QR, whitened** | **Ours: I-optimal, whitened** |
|---|---|---|---|---|---|---|---|
| points, polynomial systems | 18 | 3 | 33.3 (7/11/0) | 39.1 (1/17/0) | 39.8 (1/17/0) | 41.8 (0/18/0) | 42.3 |
| points, polynomial systems | 18 | 7 | 43.5 (4/14/0) | 46.3 (2/16/0) | 47.6 (2/16/0) | 49.5 (0/18/0) | 48.9 |
| points, polynomial systems | 18 | 11 | 48.9 (1/17/0) | 48.1 (2/16/0) | 47.7 (3/15/0) | 51.5 (1/15/2) | 51.3 |
| points, domain models | 22 | 3 | 17.0 (9/13/0) | 22.2 (4/18/0) | 21.4 (6/16/0) | 27.5 (0/22/0) | 27.1 |
| points, domain models | 22 | 7 | 24.8 (8/14/0) | 26.1 (7/15/0) | 25.1 (8/14/0) | 32.8 (0/22/0) | 33.5 |
| points, domain models | 22 | 11 | 27.7 (8/14/0) | 28.7 (8/14/0) | 25.8 (11/11/0) | 34.0 (2/20/0) | 36.1 |
| experiments may leave the range | 34 | 3 | 23.6 (16/18/0) | 29.4 (9/24/1) | 30.8 (8/23/3) | 37.3 (1/33/0) | 35.6 |
| experiments may leave the range | 34 | 7 | 34.8 (12/21/1) | 34.7 (14/19/1) | 37.2 (10/23/1) | 45.0 (1/32/1) | 44.1 |
| experiments may leave the range | 34 | 11 | 39.8 (9/23/2) | 40.5 (11/22/1) | 37.9 (10/24/0) | 46.0 (4/29/1) | 47.2 |
| all | 74 | 3 | 24.0 (32/42/0) | 29.6 (14/59/1) | 30.2 (15/56/3) | 35.5 (1/73/0) | 34.7 |
| all | 74 | 7 | 34.0 (24/49/1) | 35.0 (23/50/1) | 36.1 (20/53/1) | 42.5 (1/72/1) | 42.1 |
| all | 74 | 11 | 38.4 (18/54/2) | 38.9 (21/52/1) | 36.7 (24/50/0) | 43.8 (7/64/3) | 44.9 |

| acquisition | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Random | 13.6 | 16.9 | 21.0 | 24.0 | 26.9 | 29.6 | 32.1 | 34.0 | 35.4 | 36.8 | 37.5 | 38.4 |
| Ensemble variance | 14.1 | 20.5 | 25.6 | 29.6 | 30.2 | 31.8 | 34.9 | 35.0 | 35.9 | 36.7 | 37.8 | 38.9 |
| D-optimal | 13.3 | 21.9 | 26.8 | 30.2 | 32.2 | 34.2 | 35.9 | 36.1 | 36.7 | 36.6 | 36.4 | 36.7 |
| **Ours: pivoted QR, whitened** | 14.5 | 22.7 | 29.8 | 35.5 | 38.6 | 41.4 | 42.3 | 42.5 | 42.9 | 43.5 | 44.3 | 43.8 |
| **Ours: I-optimal, whitened** | 14.0 | 22.6 | 30.4 | 34.7 | 38.1 | 40.8 | 42.5 | 42.1 | 43.6 | 44.1 | 44.1 | 44.9 |

### What this shows

- **With a small budget, active selection pays.** After 11 experiments our acquisition recovers the exact structure in 72.5% of runs, against 64.2% for random sampling: better in 23 configurations and worse in none. After 7 it is 67.0 against 57.5 (31 better, 2 worse). In the standard protocol the gain was 1.6 to 2.9 points.
- **It also holds on the domain models**, where the standard protocol lost to random: 59.4 against 48.4 after 11 experiments (9 better, 0 worse). The second-order effects of section 14 need many concentrated points before the test detects them.
- **The two published criteria help early and then stall.** After 3 experiments they are 6 points above random; after 11 they are level with it (65.3 and 61.0 against 64.2). Ours is better than ensemble variance in 23 configurations and worse in none, and better than D-optimal in 30 and worse in 1.
- **The same holds with the original E-SINDy identifier**: 44.9 against 38.4 for random (18 better, 2 worse), and 38.9 and 36.7 for the published criteria.
- **Pivoted QR is at least as good as I-optimal here.** After 11 experiments it reaches 74.1 against 72.5 with our identifier (better in 4 configurations, worse in none) and 43.8 against 44.9 with E-SINDy. With few points the range average `P` is estimated from a poor model and brings no gain; it helps only later, on the domain models (section 14).
- **Scope.** The gain is in the first tens of points. Near 100 points random sampling catches up (section 14), and on the domain models it overtakes.

### Small budget in the other settings

Network dynamics starts from 1 snapshot instead of 3 and chooses 6 more (9 configurations). PDE starts from 8 points instead of 16 and chooses 11 (4 configurations; the library has 14 terms). 64 seeds. Brackets compare the I-optimal form with each column.

Our identifier:

| setting | configs | k | Random | Ensemble variance | D-optimal | **Ours: pivoted QR, whitened** | **Ours: I-optimal, whitened** |
|---|---|---|---|---|---|---|---|
| network dynamics (1 initial snapshot) | 9 | 2 | 69.3 (1/8/0) | 67.0 (2/7/0) | 66.7 (0/9/0) | 73.3 (0/8/1) | 72.2 |
| network dynamics (1 initial snapshot) | 9 | 4 | 73.6 (1/8/0) | 65.3 (4/5/0) | 64.4 (4/5/0) | 78.5 (0/9/0) | 77.3 |
| network dynamics (1 initial snapshot) | 9 | 6 | 75.3 (1/8/0) | 60.9 (5/4/0) | 59.2 (6/3/0) | 79.5 (0/9/0) | 79.2 |
| PDE (8 initial points) | 4 | 3 | 0.0 (0/4/0) | 0.0 (0/4/0) | 0.0 (0/4/0) | 0.0 (0/4/0) | 0.0 |
| PDE (8 initial points) | 4 | 7 | 1.6 (0/4/0) | 5.5 (0/4/0) | 9.8 (0/3/1) | 12.1 (0/3/1) | 5.1 |
| PDE (8 initial points) | 4 | 11 | 10.9 (1/3/0) | 31.6 (0/3/1) | 35.2 (0/2/2) | 53.1 (0/0/4) | 19.9 |

Original E-SINDy identifier:

| setting | configs | k | Random | Ensemble variance | D-optimal | **Ours: pivoted QR, whitened** | **Ours: I-optimal, whitened** |
|---|---|---|---|---|---|---|---|
| network dynamics (1 initial snapshot) | 9 | 2 | 33.7 (1/8/0) | 32.5 (1/8/0) | 33.0 (2/7/0) | 37.3 (0/9/0) | 36.6 |
| network dynamics (1 initial snapshot) | 9 | 4 | 43.4 (1/8/0) | 35.2 (4/5/0) | 33.7 (4/5/0) | 45.5 (0/9/0) | 44.8 |
| network dynamics (1 initial snapshot) | 9 | 6 | 45.7 (0/9/0) | 32.8 (4/5/0) | 30.7 (5/4/0) | 46.2 (0/9/0) | 44.8 |
| PDE (8 initial points) | 4 | 3 | 0.0 (0/4/0) | 0.0 (0/4/0) | 0.0 (0/4/0) | 0.0 (0/4/0) | 0.0 |
| PDE (8 initial points) | 4 | 7 | 0.0 (0/4/0) | 0.0 (0/4/0) | 0.4 (0/4/0) | 0.8 (0/4/0) | 0.0 |
| PDE (8 initial points) | 4 | 11 | 0.0 (0/4/0) | 2.3 (0/4/0) | 4.3 (0/4/0) | 12.9 (0/2/2) | 1.2 |

The trajectory protocol is already a small budget (1 initial trajectory, 9 chosen) and records every step. Recovery (%) after k chosen trajectories, our identifier, mean over 8 configurations:

| k | Random | Ensemble variance | D-optimal | Pivoted QR | I-optimal | `kl` (members simulate) |
|---|---|---|---|---|---|---|
| 2 | 9.8 | 20.9 | 16.8 | 15.6 | 18.9 | 20.5 |
| 3 | 25.2 | 55.1 | 47.3 | 43.4 | 44.9 | **57.0** |
| 4 | 42.6 | **79.1** | 69.7 | 68.6 | 70.9 | 75.2 |
| 9 | 82.6 | 91.8 | 92.4 | **94.1** | 91.8 | 90.6 |

- **Network dynamics.** After 6 snapshots both forms of our acquisition are near 79%, against 75.3 for random and 60.9 and 59.2 for the published criteria, which fall as snapshots are added.
- **PDE.** Pivoted QR reaches 53.1% after 11 points, against 35.2 for D-optimal, 31.6 for ensemble variance, 19.9 for I-optimal and 10.9 for random. It is better than I-optimal in all 4 configurations. Here the noise is on the target only, so whitening does nothing: pivoted QR is D-optimal without the data-scaled prior and with standardised columns, and I-optimal's range average is taken from a model fitted to 8 points.
- **Trajectories.** Any active criterion is far above random at every budget. Ensemble variance and the member-wise `kl` score lead in the first 4 trajectories; the criteria that simulate a candidate with one point model (I-optimal, pivoted QR, D-optimal) are 10 points behind there and catch up by 9.

### Which form of the score

Both forms are the same noise-whitened design; pivoted QR is I-optimal without the range average `P`.

| Regime | Pivoted QR against I-optimal |
|---|---|
| small budget, point-type (74 configurations) | better in 4, worse in 0 after 11 experiments (74.1 against 72.5) |
| small budget, network dynamics (9) | tie (79.5 against 79.2) |
| small budget, PDE (4) | better in 4 (53.1 against 19.9) |
| standard budget, polynomial libraries, graphs, trajectories, PDE (39) | tie in 37, worse in 2 (within 1.2 points on average) |
| standard budget, domain models and widened range (56) | worse in 9, better in 1 (about 3 points lower) |

Pivoted QR is the default: it is one quantity, needs no model of the range, and is equal or better everywhere except the non-polynomial libraries at large budgets. I-optimal is kept as the variant for that case.

