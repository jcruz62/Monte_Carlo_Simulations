# Variance Inflation From Simulating Under Estimated Parameters: A Monte Carlo Study

**Jade Cruz**
UC San Diego, Herbert Wertheim School of Public Health · Work in progress with Xin Tu, PhD
Original Investigation · Biostatistical Methods

---

## Key Points

**Question** When researchers simulate data from an *estimated* parameter, as in simulation-based power analysis or a parametric bootstrap, how much extra variability does that add?

**Findings** In this simulation study, simulating from the estimate roughly doubled the sampling variance of the second-stage estimator. The ratio was 2.00 to 2.07 for a normal mean at every sample size. For a logistic regression slope it was close to 2 at moderate and large samples but rose to 2.49 at n = 50. With a pilot of 40 per group, plug-in power estimates for a study with true power of 0.56 ranged widely: 47% of pilots suggested power below 0.50 and 24% suggested power above 0.90.

**Meaning** Simulation results built on estimated inputs carry about twice the uncertainty they appear to, and more in small samples. Power analyses based on small pilot studies should account for this.

---

## Abstract

**Importance** Simulation is widely used to plan studies and quantify uncertainty. Because true parameters are unknown, simulations are usually run under estimates from earlier data, which adds a second layer of randomness that is often ignored.

**Objective** To quantify the variance inflation caused by simulating under an estimated parameter, to check how general the theoretical factor of 2 is, and to illustrate its effect on simulation-based power analysis.

**Design, Setting, and Participants** A Monte Carlo study with 2 estimators (a normal mean and a logistic regression slope), 5 sample sizes (n = 50 to 1000) and 4000 replicates per setting. A separate pilot-study experiment simulated 3000 pilot studies.

**Exposures** Two-layer simulation. Layer 1 draws data under the true parameter θ₀ and estimates θ̂. Layer 2 draws new data under θ̂ and estimates θ̂′.

**Main Outcomes and Measures** Variance inflation ratio, Var(θ̂′)/Var(θ̂), with Monte Carlo SEs from 500 bootstrap resamples. For the power study: the distribution of plug-in power estimates compared with true power.

**Results** For the normal mean, inflation ratios ranged from 2.00 to 2.07 (Monte Carlo SE, ≈0.04) across all sample sizes. For the logistic slope, ratios were 2.10 at n = 100, 2.04 at n = 250, 2.03 at n = 500 and 1.93 at n = 1000, but 2.49 (SE, 0.09) at n = 50. In the power experiment (true standardized difference, 0.3; pilot, 40 per group; planned study, 100 per group; true power, 0.56), plug-in power estimates had a mean of 0.54. However, 46.5% fell below 0.50 and 24.2% exceeded 0.90.

**Conclusions and Relevance** Simulating under an estimate approximately doubles the sampling variance, as the law of total variance predicts, and inflates it further for nonlinear estimators in small samples. Pilot-based power calculations are highly unreliable unless this uncertainty is taken into account.

---

## Introduction

Monte Carlo simulation is a standard tool in biostatistics. It is used to estimate power when no closed-form formula exists, to check how methods behave, and to build parametric bootstrap confidence intervals. Each of these needs a "true" parameter to simulate from. In practice the true value is never known, so an estimate is plugged in, often from a small pilot study or a previous trial.

What is easy to overlook is that this plug-in step adds randomness. The estimate itself would have been different with a different pilot sample. Simulating from it then adds a second round of sampling variability on top of the first. This project asks how large that extra variability is, whether a simple rule describes it, and what it means for one of the most common uses of simulation: power analysis.

## Methods

### Two-Layer Simulation
For each setting, the following was repeated M = 4000 times:
1. **Layer 1.** Simulate n observations under the true parameter θ₀ and compute the estimate θ̂.
2. **Layer 2.** Simulate n new observations under θ̂ and compute θ̂′.

The empirical variance of θ̂′ was then compared with that of θ̂.

### Theory
By the law of total variance,

Var(θ̂′) = E[Var(θ̂′ | θ̂)] + Var(E[θ̂′ | θ̂]).

The first term is the usual sampling variance V(θ̂), which is about V(θ₀). If θ̂′ is approximately unbiased, the second term is Var(θ̂) ≈ V(θ₀). So Var(θ̂′) ≈ 2V(θ₀). For a normal mean this is exact: Var(μ̂′) = 2σ²/n.

### Estimators and Settings
- **Normal mean:** y ~ N(1, 1).
- **Logistic regression slope:** x ~ N(0, 1) and logit P(y = 1) = −0.5 + 0.5x, with the slope estimated by maximum likelihood.

Sample sizes were n = 50, 100, 250, 500 and 1000. Monte Carlo SEs for the ratio came from 500 bootstrap resamples of the replicates.

### Power Experiment
A total of 3000 pilot studies were simulated (40 per group; true standardized mean difference d = 0.3) and the standardized difference was computed from each. Using each pilot estimate, the power of a 2-sample *t* test with 100 per group (α = .05) was then calculated and compared with the true power.

Analyses used R. Code is in `analysis/variance_inflation_simulation.R`. The initial normal-mean simulation (`analysis/Simulation Study for Monte Carlo Power Analysis.Rmd`) was written by Muhan An.

## Results

### Variance Inflation
For the normal mean, the ratio matched the theoretical value of 2 at every sample size (**Table**). For the logistic slope, it was close to 2 for n ≥ 100 but noticeably higher at n = 50 (2.49; SE, 0.09).

**Table. Variance Inflation Ratio, Var(θ̂′)/Var(θ̂), by Sample Size**

| n | Normal mean (SE) | Logistic slope (SE) |
|---|---|---|
| 50 | 2.07 (0.05) | 2.49 (0.09) |
| 100 | 2.00 (0.04) | 2.10 (0.05) |
| 250 | 2.00 (0.05) | 2.04 (0.05) |
| 500 | 2.05 (0.04) | 2.03 (0.05) |
| 1000 | 2.02 (0.05) | 1.93 (0.04) |

![Figure 1](figures/01_inflation_ratio.png)
**Figure 1.** Variance inflation ratio by sample size. The dashed line shows the theoretical value of 2; bars show ±2 Monte Carlo SEs.

### Plug-in Power
True power for the planned study was 0.56. Plug-in power estimates averaged 0.54 but varied widely (**Figure 2**): 46.5% of pilots suggested power below 0.50, and 24.2% suggested power above 0.90.

![Figure 2](figures/02_plugin_power.png)
**Figure 2.** Distribution of plug-in power estimates from 3000 simulated pilot studies. The red line marks true power.

## Discussion

Simulating under an estimated parameter roughly doubled the sampling variance, matching what the law of total variance predicts. The factor of 2 was exact for the normal mean and approximately right for the logistic slope at moderate sample sizes. In small samples, the logistic slope showed *extra* inflation. One likely reason is that its sampling variance depends on the parameter itself, and maximum likelihood estimates are biased away from zero in small samples. When θ̂ overshoots, layer 2 simulates from a more extreme parameter with higher variance.

The power experiment shows why this matters. A researcher with a 40-per-group pilot is about as likely to conclude the main study is underpowered as adequately powered, even though true power is a fixed 0.56. Treating the pilot estimate as the truth hides this uncertainty.

### Next Steps
1. Derive the small-sample excess for generalized linear models analytically, using the bias of θ̂ and the derivative of V(θ) with respect to θ.
2. Propose a corrected variance estimator and check its coverage.
3. Extend to Poisson, Cox proportional hazards and mixed-model estimators.
4. Give guidance on how large a pilot must be for plug-in power to be within ±0.10 of the truth with high probability.

### Limitations
This is an early-stage study with 2 estimators, a single parameter value each and one power scenario. The size of the small-sample excess will depend on the true parameter and design.

## Conclusions

Simulation under estimated parameters approximately doubles sampling variance, and more for nonlinear estimators in small samples. Researchers using pilot-based power analysis or parametric bootstraps should account for this extra uncertainty.
