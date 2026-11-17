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

**Results** For the normal mean, inflation ratios ranged from 2.00 to 2.07 (Monte Carlo SE, ≈0.04) across all sample sizes. For the logistic slope, ratios were 2.10 at n = 100, 2.04 at n = 250, 2.03 at n = 500 and 1.93 at n = 1000, but 2.49 (SE, 0.09) at n = 50. In the power experiment (true standardized difference, 0.3; pilot, 40 per group; planned study, 100 per group; true power, 0.56), plug-in power estimates had a mean of 0.54, but 46.5% fell below 0.50 and 24.2% exceeded 0.90.

**Conclusions and Relevance** Simulating under an estimate approximately doubles the sampling variance, as the law of total variance predicts, and inflates it further for nonlinear estimators in small samples. Pilot-based power calculations are highly unreliable unless this uncertainty is taken into account.

---

## Introduction

Monte Carlo simulation is one of the most widely used tools in modern biostatistics. It is used to estimate statistical power when no closed-form formula exists, to evaluate how a new method behaves under known conditions, and to build confidence intervals through the parametric bootstrap.¹,² The idea is simple: if the data-generating process is known, data can be generated from it many times and the results summarized.

The catch is that the data-generating process is almost never known. Each of these uses needs a "true" parameter to simulate from, so in practice an estimate is plugged in, often from a small pilot study, a previous trial or the current data. What is easy to overlook is that this plug-in step adds randomness. A different pilot sample would have produced a different estimate. Simulating from that estimate then adds a second round of sampling variability on top of the first. The simulation output is treated as if it describes the truth, when it actually describes 1 random draw of what the truth might be.

This problem is best known in the context of pilot studies. Pilot effect size estimates are notoriously unstable, and power calculations based on them can badly mislead study planning.³,⁴ Kraemer and colleagues showed that using pilot effect sizes to justify sample size tends to produce studies that are either underpowered or never funded, depending on which way the pilot estimate happened to fall.³ What has received less attention is the general structure behind this: how much extra variance the plug-in step adds, whether a simple rule describes it, and when that rule breaks down.

This study had 3 goals. First, derive the expected variance inflation from simulating under an estimate. Second, check with simulation how well that prediction holds for a linear estimator (a normal mean) and a nonlinear one (a logistic regression slope) across sample sizes. Third, illustrate the practical consequence for one of the most common uses of simulation, pilot-based power analysis.

## Methods

### Two-Layer Simulation
For each setting, the following was repeated M = 4000 times:
1. **Layer 1.** Simulate n observations under the true parameter θ₀ and compute the estimate θ̂.
2. **Layer 2.** Simulate n new observations under θ̂ and compute θ̂′.

The empirical variance of θ̂′ was then compared with that of θ̂. Layer 1 represents the real world (the data actually collected), and layer 2 represents a simulation built on what was learned from it.

### Theory
By the law of total variance,

Var(θ̂′) = E[Var(θ̂′ | θ̂)] + Var(E[θ̂′ | θ̂]).

The first term is the average variance of the layer-2 estimate given the layer-1 estimate. If the sampling variance V(θ) does not change much with θ, this is about V(θ₀). The second term measures how much the layer-2 estimate moves because θ̂ itself is random. If θ̂′ is approximately unbiased for θ̂, then E[θ̂′ | θ̂] ≈ θ̂, and the second term is Var(θ̂) ≈ V(θ₀). So,

Var(θ̂′) ≈ 2V(θ₀).

For a normal mean this is exact: Var(μ̂′) = σ²/n + σ²/n = 2σ²/n. For nonlinear estimators such as maximum likelihood estimates in logistic regression, 2 assumptions can fail in small samples. V(θ) can depend strongly on θ, and θ̂ can be biased. In logistic regression, small-sample maximum likelihood estimates are biased away from zero,⁵ so layer 2 is often simulated from a more extreme parameter than the truth.

### Estimators and Settings
- **Normal mean.** y ~ N(1, 1), estimated by the sample mean.
- **Logistic regression slope.** x ~ N(0, 1) and logit P(y = 1) = −0.5 + 0.5x, with the slope estimated by maximum likelihood.

Sample sizes were n = 50, 100, 250, 500 and 1000, with 4000 replicates per setting. Monte Carlo SEs for each ratio came from 500 bootstrap resamples of the replicates. The design and reporting follow published guidance for simulation studies, including stating the aims, data-generating mechanisms, estimands, methods and performance measures, and reporting Monte Carlo uncertainty.¹

### Power Experiment
To show the practical impact, a common planning scenario was simulated. A total of 3000 pilot studies were simulated (40 per group; true standardized mean difference d = 0.3), and the standardized difference was computed from each. Using each pilot estimate, the power of a 2-sample *t* test with 100 per group (α = .05) was then calculated and compared with the true power. Here the "simulation under an estimate" is the power calculation itself, which treats the pilot effect size as if it were the truth.

### Software
Analyses used R (tidyverse). Code is in `analysis/variance_inflation_simulation.R`. The initial normal-mean simulation (`analysis/Simulation Study for Monte Carlo Power Analysis.Rmd`) was written by Muhan An.

## Results

### Variance Inflation
For the normal mean, the ratio matched the theoretical value of 2 at every sample size (**Table**). For the logistic slope, it was close to 2 for n ≥ 100 but noticeably higher at n = 50 (2.49; SE, 0.09), about 5 Monte Carlo SEs above 2. At n = 1000, the logistic ratio was slightly below 2 (1.93; SE, 0.04), which may reflect Monte Carlo noise or a mild departure in the other direction.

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
True power for the planned study was 0.56. Plug-in power estimates averaged 0.54, so on average the method was nearly unbiased. Individual estimates, however, varied enormously (**Figure 2**): 46.5% of pilots suggested power below 0.50, and 24.2% suggested power above 0.90. In other words, about half of researchers would conclude the main study is underpowered, and about a quarter would conclude it is very well powered, even though every one of them is planning the same study.

![Figure 2](figures/02_plugin_power.png)
**Figure 2.** Distribution of plug-in power estimates from 3000 simulated pilot studies. The red line marks true power.

## Discussion

Simulating under an estimated parameter roughly doubled the sampling variance, matching what the law of total variance predicts. The factor of 2 was exact for the normal mean and approximately right for the logistic slope at moderate sample sizes. In small samples, the logistic slope showed *extra* inflation. The likely reason is that its sampling variance depends on the parameter itself, and maximum likelihood estimates in logistic regression are biased away from zero in small samples.⁵ When θ̂ overshoots, layer 2 simulates from a more extreme parameter, which has higher variance, so the inflation compounds. This suggests the factor of 2 is a floor rather than a ceiling for nonlinear models in small samples.

The power experiment shows why this matters in practice. Power is a nonlinear function of the effect size, so even modest uncertainty in a pilot estimate spreads into a very wide range of power values. A researcher with a 40-per-group pilot is about as likely to conclude the main study is underpowered as adequately powered, even though true power is a fixed 0.56. This supports long-standing warnings against using pilot effect sizes to set sample sizes.³,⁴ The variance-inflation framing adds a simple explanation: the pilot-based calculation carries the pilot's sampling error forward, so its uncertainty is at least as large as the uncertainty in the pilot estimate itself.

There are practical ways to respond. One is to report power as a distribution or interval rather than a single number, by propagating uncertainty in the pilot estimate. Another is to base sample size on the smallest clinically important effect rather than on a pilot estimate.⁴ For parametric bootstrap and other plug-in simulations, a correction that accounts for the layer-1 variance, roughly halving the naive variance for linear estimators, could restore accurate uncertainty. Its performance for nonlinear models in small samples remains to be studied.

### Limitations
This is an early-stage study. It used 2 estimators, a single true parameter value for each, and 1 power scenario. The size of the small-sample excess for logistic regression likely depends on the true slope, the outcome prevalence and the predictor distribution, none of which were varied here. The study also did not yet evaluate any correction method.

### Next Steps
1. Derive the small-sample excess for generalized linear models analytically, using the bias of θ̂ and the derivative of V(θ) with respect to θ.
2. Propose a corrected variance estimator and evaluate its bias and coverage.
3. Extend to Poisson, Cox proportional hazards and mixed-model estimators, and vary the true parameter values.
4. Give guidance on how large a pilot must be for plug-in power to fall within ±0.10 of the truth with high probability.

## Conclusions

Simulation under estimated parameters approximately doubles sampling variance, and more for nonlinear estimators in small samples. Researchers using pilot-based power analysis or parametric bootstraps should account for this extra uncertainty rather than treating simulation output as if it came from the true parameter.

---

## References

1. Morris TP, White IR, Crowther MJ. Using simulation studies to evaluate statistical methods. *Stat Med*. 2019;38(11):2074-2102. doi:10.1002/sim.8086
2. Efron B, Tibshirani RJ. *An Introduction to the Bootstrap*. Chapman & Hall; 1993.
3. Kraemer HC, Mintz J, Noda A, Tinklenberg J, Yesavage JA. Caution regarding the use of pilot studies to guide power calculations for study proposals. *Arch Gen Psychiatry*. 2006;63(5):484-489. doi:10.1001/archpsyc.63.5.484
4. Leon AC, Davis LL, Kraemer HC. The role and interpretation of pilot studies in clinical research. *J Psychiatr Res*. 2011;45(5):626-629. doi:10.1016/j.jpsychires.2010.10.008
5. Firth D. Bias reduction of maximum likelihood estimates. *Biometrika*. 1993;80(1):27-38. doi:10.1093/biomet/80.1.27
