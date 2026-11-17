# =============================================================================
# Variance inflation in two-layer ("plug-in") Monte Carlo simulation
#
# Setup (generalizing analysis/Simulation Study for Monte Carlo Power Analysis.Rmd):
#   Layer 1: draw data from the TRUE model with parameter theta0 and
#            estimate theta_hat.
#   Layer 2: draw new data from the FITTED model (theta = theta_hat) and
#            estimate theta_hat_prime.
#
# Law of total variance:
#   Var(theta_hat_prime) = E[ Var(theta_hat_prime | theta_hat) ]
#                          + Var( E[theta_hat_prime | theta_hat] )
#                        ~ V(theta_hat) + V(theta0)
#                        ~ 2 * V(theta0)      (when V does not depend much on theta)
# so the second layer inflates the sampling variance by a factor of about 2.
# This matters whenever we simulate "from the estimate", e.g. simulation-based
# power analysis or a parametric bootstrap built on a pilot study.
#
# Run from the repository root:
#     Rscript analysis/variance_inflation_simulation.R
# Outputs: figures/*.png and results/*.csv
# =============================================================================

library(tidyverse)

set.seed(seed = 2026)
dir.create(path = "figures", showWarnings = FALSE)
dir.create(path = "results", showWarnings = FALSE)
theme_set(new = theme_minimal(base_size = 12))

# ---- 1. Generic two-layer simulator -----------------------------------------
# simulate_data(theta, n): returns one simulated data set from the model.
# estimate(data):          returns the estimate of theta from one data set.
# Both are passed in as functions, so the same simulator works for any model.
run_two_layer <- function(simulate_data, estimate, theta0, n, n_reps) {
  first_layer  <- numeric(length = n_reps)
  second_layer <- numeric(length = n_reps)
  for (rep_index in seq_len(n_reps)) {
    data_layer1 <- simulate_data(theta = theta0, n = n)
    first_layer[rep_index] <- estimate(data = data_layer1)

    data_layer2 <- simulate_data(theta = first_layer[rep_index], n = n)
    second_layer[rep_index] <- estimate(data = data_layer2)
  }
  return(tibble(first_layer = first_layer, second_layer = second_layer))
}

# ---- 2. Model A: normal mean (the original Rmd setting) ----------------------
normal_simulate <- function(theta, n) {
  return(rnorm(n = n, mean = theta, sd = 1))
}
normal_estimate <- function(data) {
  return(mean(data))
}

# ---- 3. Model B: logistic regression slope -----------------------------------
# y ~ Bernoulli(plogis(intercept + theta * x)), x ~ N(0, 1).
# Here the sampling variance DOES depend on theta, so the factor is only
# approximately 2: a good check of how general the result is.
logistic_intercept <- -0.5
logistic_simulate <- function(theta, n) {
  x <- rnorm(n = n, mean = 0, sd = 1)
  success_probability <- plogis(q = logistic_intercept + theta * x)
  y <- rbinom(n = n, size = 1, prob = success_probability)
  return(tibble(x = x, y = y))
}
logistic_estimate <- function(data) {
  fit <- glm(formula = y ~ x, family = binomial(link = "logit"), data = data)
  return(unname(coef(object = fit)["x"]))
}

# ---- 4. Run a grid of sample sizes ------------------------------------------
sample_sizes <- c(50, 100, 250, 500, 1000)
n_reps <- 4000

results_rows <- list()
for (n in sample_sizes) {
  normal_draws <- run_two_layer(simulate_data = normal_simulate, estimate = normal_estimate,
                                theta0 = 1, n = n, n_reps = n_reps)
  logistic_draws <- run_two_layer(simulate_data = logistic_simulate, estimate = logistic_estimate,
                                  theta0 = 0.5, n = n, n_reps = n_reps)

  for (model_name in c("Normal mean", "Logistic slope")) {
    draws <- if (model_name == "Normal mean") normal_draws else logistic_draws
    variance_layer1 <- var(draws$first_layer)
    variance_layer2 <- var(draws$second_layer)
    # Bootstrap the variance ratio to get a Monte Carlo standard error.
    bootstrap_ratios <- replicate(n = 500, expr = {
      resample_index <- sample(x = seq_len(n_reps), size = n_reps, replace = TRUE)
      var(draws$second_layer[resample_index]) / var(draws$first_layer[resample_index])
    })
    results_rows[[paste(model_name, n)]] <- tibble(
      model = model_name,
      n = n,
      var_first_layer = variance_layer1,
      var_second_layer = variance_layer2,
      inflation_ratio = variance_layer2 / variance_layer1,
      ratio_mc_se = sd(bootstrap_ratios)
    )
  }
  cat("finished n =", n, "\n")
}
inflation_results <- bind_rows(results_rows)
print(inflation_results)
write_csv(x = inflation_results |> mutate(across(where(is.numeric), ~ signif(.x, 4))),
          file = "results/inflation_by_n.csv")

plot_inflation <- ggplot(data = inflation_results,
                         mapping = aes(x = n, y = inflation_ratio, color = model)) +
  geom_hline(yintercept = 2, linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = 1, linetype = "dotted", color = "grey60") +
  geom_pointrange(mapping = aes(ymin = inflation_ratio - 2 * ratio_mc_se,
                                ymax = inflation_ratio + 2 * ratio_mc_se),
                  position = position_dodge(width = 0.08)) +
  geom_line(position = position_dodge(width = 0.08)) +
  scale_x_log10(breaks = sample_sizes) +
  scale_color_manual(values = c("Normal mean" = "#2E6FBA", "Logistic slope" = "#D1495B")) +
  coord_cartesian(ylim = c(0.8, 2.6)) +
  labs(title = "Simulating from the estimate roughly doubles sampling variance",
       subtitle = "Var(layer 2) / Var(layer 1); dashed = theory (2); bars = +/- 2 Monte Carlo SE",
       x = "Sample size n (log scale)", y = "Variance inflation ratio", color = NULL)
ggsave(filename = "figures/01_inflation_ratio.png", plot = plot_inflation,
       width = 8, height = 4.5, dpi = 200)

# ---- 5. Why it matters: plug-in power analysis -------------------------------
# A researcher runs a pilot study (size n_pilot), estimates the effect, and
# then computes power for a main study of size n_main by simulating from the
# pilot estimate. How variable is that power estimate, and is it biased?
true_effect <- 0.3      # true standardized mean difference
n_pilot <- 40           # per group
n_main <- 100           # per group
alpha <- 0.05

# Exact power of a two-sample t-test with effect size d and n per group.
exact_power <- function(effect, n_per_group) {
  return(power.t.test(n = n_per_group, delta = abs(effect), sd = 1,
                      sig.level = alpha, type = "two.sample")$power)
}
true_power <- exact_power(effect = true_effect, n_per_group = n_main)

n_pilots <- 3000
pilot_effects <- numeric(length = n_pilots)
for (pilot_index in seq_len(n_pilots)) {
  control   <- rnorm(n = n_pilot, mean = 0, sd = 1)
  treatment <- rnorm(n = n_pilot, mean = true_effect, sd = 1)
  pooled_sd <- sqrt((var(control) + var(treatment)) / 2)
  pilot_effects[pilot_index] <- (mean(treatment) - mean(control)) / pooled_sd
}
plugin_power <- vapply(X = pilot_effects,
                       FUN = function(effect) exact_power(effect = effect, n_per_group = n_main),
                       FUN.VALUE = numeric(1))

power_summary <- tibble(
  true_power = true_power,
  mean_plugin_power = mean(plugin_power),
  median_plugin_power = median(plugin_power),
  share_below_50pct = mean(plugin_power < 0.5),
  share_above_90pct = mean(plugin_power > 0.9)
)
print(power_summary)
write_csv(x = power_summary |> mutate(across(where(is.numeric), ~ round(.x, 3))),
          file = "results/plugin_power_summary.csv")

plot_power <- ggplot(data = tibble(plugin_power = plugin_power), mapping = aes(x = plugin_power)) +
  geom_histogram(binwidth = 0.025, boundary = 0, fill = "#2E6FBA", color = "white") +
  geom_vline(xintercept = true_power, color = "#D1495B", linewidth = 1) +
  annotate(geom = "text", x = true_power, y = Inf, vjust = 1.5, hjust = -0.05,
           label = sprintf("true power = %.2f", true_power), color = "#D1495B") +
  labs(title = "Power estimated from a pilot study is highly uncertain",
       subtitle = sprintf("Pilot n = %d/group, main study n = %d/group, true d = %.1f; %d simulated pilots",
                          n_pilot, n_main, true_effect, n_pilots),
       x = "Plug-in power estimate", y = "Number of pilots")
ggsave(filename = "figures/02_plugin_power.png", plot = plot_power,
       width = 8, height = 4.5, dpi = 200)

cat("\nDone. Figures in figures/, tables in results/\n")
