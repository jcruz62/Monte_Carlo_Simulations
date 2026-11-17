# Variance Inflation in Two-Layer Monte Carlo Simulation

**Full write-up:** [REPORT.md](REPORT.md) (JAMA-style: key points, structured abstract, methods, results, discussion)

Research project with **Dr. Xin Tu** (UC San Diego). Work in progress.
The starting simulation in `analysis/Simulation Study for Monte Carlo Power Analysis.Rmd` was written by **Muhan An**. The generalized simulation in `analysis/variance_inflation_simulation.R` is by **Jade Cruz**.

## The problem
Simulation-based power analysis and parametric bootstraps usually **simulate from an estimate** (e.g. an effect size from a pilot study), not from the unknown truth. That adds a second layer of randomness:

1. **Layer 1:** data ~ model(θ₀) → estimate θ̂
2. **Layer 2:** data ~ model(θ̂) → estimate θ̂′

By the law of total variance,

$$
\operatorname{Var}(\hat\theta') = \underbrace{\mathbb{E}\left[\operatorname{Var}(\hat\theta' \mid \hat\theta)\right]}_{\approx\, V(\theta_0)} + \underbrace{\operatorname{Var}\left(\mathbb{E}[\hat\theta' \mid \hat\theta]\right)}_{\approx\, \operatorname{Var}(\hat\theta) = V(\theta_0)} \approx 2\,V(\theta_0).
$$

For a normal mean this is exact: Var(μ̂′) = 2σ²/n. The question is how general the factor of 2 is, and what it does to downstream quantities like estimated power.

## Results so far

![Inflation ratio](figures/01_inflation_ratio.png)

| n | Normal mean: ratio | Logistic slope: ratio |
|---|---|---|
| 50 | 2.07 | **2.49** |
| 100 | 2.00 | 2.10 |
| 250 | 2.00 | 2.04 |
| 500 | 2.05 | 2.03 |
| 1000 | 2.02 | 1.93 |

4,000 replicates per cell. The Monte Carlo SE of each ratio is about 0.04–0.09 (`results/inflation_by_n.csv`).

- **Normal mean:** the ratio matches the theoretical 2 at every n.
- **Logistic regression slope:** the ratio is about 2 for moderate and large n but **inflates above 2 in small samples** (2.49 at n = 50). Here the sampling variance depends on θ, and small-sample estimates are biased away from zero and heavy-tailed. This finite-sample excess looks like a promising direction to characterize analytically.

![Plug-in power](figures/02_plugin_power.png)

**Plug-in power is very noisy.** With a pilot of 40 per group and a true d = 0.3, the true power for a 100-per-group study is 0.56. The plug-in power estimates are centered nearby (mean 0.54) but spread across almost the whole range: 47% of pilots give power < 0.5 and 24% give power > 0.9.

## Possible next steps (to discuss with Dr. Tu)
1. **Derive the small-sample excess** for GLMs. An expansion of Var(θ̂′) using the derivative of V(θ) with respect to θ, plus the bias of θ̂, should explain the 2.49.
2. **Corrections:** a deflated estimator (e.g. Var(θ̂′)/2, or subtract the layer-1 variance estimate), and a check of its coverage.
3. **More estimators:** a Poisson rate, a difference in proportions, a Cox model hazard ratio, and a mixed-model fixed effect.
4. **Power-analysis guidance:** how large a pilot is needed for plug-in power to land within ±0.1 of the truth with 80% probability.

## Reproduce
```bash
# R with tidyverse
Rscript analysis/variance_inflation_simulation.R   # ~90 s; writes figures/ and results/
```

## Layout
```
analysis/Simulation Study for Monte Carlo Power Analysis.Rmd   original normal-mean study (Muhan An)
analysis/variance_inflation_simulation.R                       generalized simulator, grid over n, plug-in power
figures/, results/                                             outputs of the R script
```
