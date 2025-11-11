# Statistical Utilities for Phase 2 Oncology Trials
# Exact binomial test, sample size calculations, power analysis

library(binom)

# Exact binomial test for single-arm Phase 2 trial
exact_binomial_test <- function(n_responders, n_total, p0, alternative = "greater") {
  # H0: true response rate <= p0
  # H1: true response rate > p0
  test_result <- binom.test(
    x = n_responders,
    n = n_total,
    p = p0,
    alternative = alternative
  )

  return(list(
    p_value = test_result$p.value,
    observed_rate = n_responders / n_total,
    ci_lower = test_result$conf.int[1],
    ci_upper = test_result$conf.int[2],
    decision = ifelse(test_result$p.value < 0.05, "Reject H0 - Promising", "Fail to reject H0")
  ))
}

# Sample size calculation for single-arm Phase 2 trial
# Using exact binomial test
calculate_sample_size <- function(p0, p1, alpha = 0.05, power = 0.80) {
  # p0 = null hypothesis response rate (uninteresting)
  # p1 = alternative hypothesis response rate (target)
  # alpha = Type I error (one-sided)
  # power = 1 - beta (Type II error)

  # Start with approximation from normal theory
  z_alpha <- qnorm(1 - alpha)
  z_beta <- qnorm(power)

  n_approx <- ((z_alpha * sqrt(p0 * (1 - p0)) + z_beta * sqrt(p1 * (1 - p1)))^2) / (p1 - p0)^2
  n_approx <- ceiling(n_approx)

  # Refine using exact binomial
  # Find the critical value (number of responders) for the test
  for (n in seq(n_approx - 10, n_approx + 50, by = 1)) {
    if (n < 1) next

    # Find critical value c such that P(X >= c | p0) <= alpha
    crit_value <- qbinom(1 - alpha, size = n, prob = p0)

    # Calculate power: P(X >= c | p1)
    actual_power <- 1 - pbinom(crit_value - 1, size = n, prob = p1)

    if (actual_power >= power) {
      return(list(
        n = n,
        critical_value = crit_value,
        actual_alpha = 1 - pbinom(crit_value - 1, size = n, prob = p0),
        actual_power = actual_power,
        p0 = p0,
        p1 = p1
      ))
    }
  }

  # If we reach here, return the approximation
  return(list(
    n = n_approx,
    critical_value = qbinom(1 - alpha, size = n_approx, prob = p0),
    actual_alpha = alpha,
    actual_power = power,
    p0 = p0,
    p1 = p1,
    note = "Using approximation"
  ))
}

# Simon's two-stage design (optional enhancement)
# Stage 1: Enroll n1 patients, if r1 or fewer respond, stop for futility
# Stage 2: Enroll additional n2 patients (total n), if r or fewer respond, declare not promising
simon_two_stage <- function(p0, p1, alpha = 0.05, beta = 0.20, type = "optimal") {
  # This is a simplified version - full implementation would require exhaustive search
  # For interview purposes, we'll use approximations

  # Minimax design minimizes maximum sample size
  # Optimal design minimizes expected sample size under H0

  # Approximation for optimal design
  total_n_approx <- calculate_sample_size(p0, p1, alpha, 1 - beta)$n
  n1 <- ceiling(total_n_approx * 0.4)  # Stage 1 is ~40% of total
  n <- total_n_approx

  # Critical values (simplified)
  r1 <- qbinom(0.5 * alpha, n1, p0)  # Stage 1 futility boundary
  r <- qbinom(1 - alpha, n, p0)       # Final decision boundary

  return(list(
    design_type = type,
    n1 = n1,
    r1 = r1,
    n = n,
    r = r,
    interpretation = sprintf(
      "Stage 1: Enroll %d patients. Stop if ≤%d respond.\nStage 2: Enroll %d more (total %d). Reject if ≤%d/%d respond overall.",
      n1, r1, n - n1, n, r, n
    )
  ))
}

# Calculate confidence interval for response rate
response_rate_ci <- function(n_responders, n_total, conf_level = 0.95) {
  # Wilson score interval (preferred for proportions)
  ci <- binom.confint(n_responders, n_total, conf.level = conf_level, methods = "wilson")

  return(list(
    rate = n_responders / n_total,
    lower = ci$lower,
    upper = ci$upper,
    method = "Wilson"
  ))
}

# Decision boundary visualization data
generate_decision_boundary <- function(n, p0, alpha = 0.05) {
  # Generate a table of responders vs decision
  responders <- 0:n
  p_values <- sapply(responders, function(r) {
    binom.test(r, n, p0, alternative = "greater")$p.value
  })

  observed_rates <- responders / n

  data.frame(
    responders = responders,
    rate = observed_rates,
    p_value = p_values,
    decision = ifelse(p_values < alpha, "Promising", "Not Promising"),
    stringsAsFactors = FALSE
  )
}
