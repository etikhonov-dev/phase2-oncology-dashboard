# Simulated Phase 2 Oncology Trial Data Generator
# Generates realistic RECIST-based tumor response and survival data

library(dplyr)
library(tibble)

generate_oncology_data <- function(n_patients = 80, seed = 123) {
  set.seed(seed)

  # Generate patient IDs
  patient_ids <- sprintf("PT-%03d", 1:n_patients)

  # Demographics
  demographics <- tibble(
    USUBJID = patient_ids,
    AGE = round(rnorm(n_patients, mean = 62, sd = 10)),
    SEX = sample(c("M", "F"), n_patients, replace = TRUE, prob = c(0.55, 0.45)),
    ECOG = sample(c(0, 1, 2), n_patients, replace = TRUE, prob = c(0.3, 0.5, 0.2)),
    BASELINE_SIZE = round(rnorm(n_patients, mean = 50, sd = 20), 1), # mm
    BIOMARKER = sample(c("Positive", "Negative"), n_patients, replace = TRUE, prob = c(0.4, 0.6))
  )

  # Tumor response data (RECIST 1.1)
  # Best % change from baseline in target lesions
  response_data <- demographics %>%
    mutate(
      # Biomarker positive patients tend to respond better
      mean_change = ifelse(BIOMARKER == "Positive", -25, -5),
      sd_change = ifelse(BIOMARKER == "Positive", 30, 35),
      BEST_CHANGE_PCT = pmin(100, pmax(-100, rnorm(n_patients, mean = mean_change, sd = sd_change))),

      # RECIST response category
      RESPONSE = case_when(
        BEST_CHANGE_PCT <= -100 ~ "CR",  # Complete Response (disappearance)
        BEST_CHANGE_PCT <= -30 ~ "PR",   # Partial Response
        BEST_CHANGE_PCT <= 20 ~ "SD",    # Stable Disease
        TRUE ~ "PD"                       # Progressive Disease
      ),

      # Duration on treatment (weeks)
      TREATMENT_DURATION = case_when(
        RESPONSE == "CR" ~ round(rnorm(n(), mean = 52, sd = 20)),
        RESPONSE == "PR" ~ round(rnorm(n(), mean = 40, sd = 15)),
        RESPONSE == "SD" ~ round(rnorm(n(), mean = 24, sd = 10)),
        RESPONSE == "PD" ~ round(rnorm(n(), mean = 12, sd = 6))
      ),
      TREATMENT_DURATION = pmax(4, TREATMENT_DURATION), # At least 4 weeks

      # Ongoing treatment flag (25% still on treatment)
      ONGOING = sample(c(TRUE, FALSE), n_patients, replace = TRUE, prob = c(0.25, 0.75))
    ) %>%
    select(-mean_change, -sd_change)

  # Survival data
  # PFS = Progression-Free Survival
  # OS = Overall Survival
  survival_data <- response_data %>%
    mutate(
      # PFS time (months) - better for responders and biomarker positive
      pfs_lambda = case_when(
        RESPONSE %in% c("CR", "PR") & BIOMARKER == "Positive" ~ 0.03,
        RESPONSE %in% c("CR", "PR") ~ 0.05,
        RESPONSE == "SD" ~ 0.10,
        TRUE ~ 0.20
      ),
      PFS_MONTHS = pmax(1, rexp(n_patients, rate = pfs_lambda)),
      PFS_EVENT = ifelse(ONGOING, 0, 1), # 0 = censored, 1 = progressed

      # OS time (months) - longer than PFS
      os_lambda = pfs_lambda * 0.5, # OS rate is slower than PFS
      OS_MONTHS = pmax(PFS_MONTHS, rexp(n_patients, rate = os_lambda) + PFS_MONTHS),
      OS_EVENT = sample(c(0, 1), n_patients, replace = TRUE, prob = c(0.4, 0.6)) # Some censored
    ) %>%
    select(-pfs_lambda, -os_lambda)

  # Subgroup data for forest plot
  subgroup_data <- survival_data %>%
    mutate(
      AGE_GROUP = ifelse(AGE < 65, "<65 years", "≥65 years"),
      BASELINE_TUMOR_GROUP = ifelse(BASELINE_SIZE > median(BASELINE_SIZE), "Large", "Small")
    )

  return(subgroup_data)
}

# Helper function to calculate ORR (Overall Response Rate)
calculate_orr <- function(data) {
  data %>%
    summarise(
      n = n(),
      responders = sum(RESPONSE %in% c("CR", "PR")),
      ORR = responders / n,
      # Wilson score 95% CI
      p = ORR,
      z = qnorm(0.975),
      denominator = 1 + z^2/n,
      center = (p + z^2/(2*n)) / denominator,
      margin = z * sqrt(p*(1-p)/n + z^2/(4*n^2)) / denominator,
      ORR_LOWER = pmax(0, center - margin),
      ORR_UPPER = pmin(1, center + margin)
    ) %>%
    select(n, responders, ORR, ORR_LOWER, ORR_UPPER)
}

# Helper function to calculate ORR by subgroup
calculate_orr_by_subgroup <- function(data, subgroup_var) {
  data %>%
    group_by(across(all_of(subgroup_var))) %>%
    calculate_orr() %>%
    rename(SUBGROUP = 1)
}
