library(dplyr)
library(tidyr)
library(parallelly)
library(furrr)

# 1. Configure parallel workers safely for HPC/cgroups
n_workers <- max(1, parallelly::availableCores() - 1)
plan(multisession, workers = n_workers)

# 2. Extract model formula and unique cluster IDs once before the loop
outcome_formula <- formula(outcome_fit)
unique_ids <- unique(analytic_df$hospital_block_id)
all_time_blocks <- sort(unique(analytic_df$time_block))
min_time_block <- min(all_time_blocks)

# 3. Define single bootstrap iteration
run_boot_iter <- function(b, ids, df, form, covs, times, min_t) {
  # Resample hospital_block_id with replacement and assign unique boot_id
  boot_sample <- tibble(
    hospital_block_id = sample(ids, size = length(ids), replace = TRUE),
    boot_id = seq_along(ids)
  )
  
  # Join back to person-time analytic_df (preserves both clones and all time_blocks per draw)
  boot_df <- boot_sample |>
    inner_join(df, by = "hospital_block_id", relationship = "many-to-many")
  
  # Refit weighted pooled logistic regression holding trimmed_block_ipcw fixed
  boot_fit <- glm(
    formula = form,
    family = binomial(),
    weights = trimmed_block_ipcw,
    data = boot_df
  )
  
  # Extract 1 baseline row per resampled episode (filter BEFORE selecting covariates)
  boot_baseline <- boot_df |>
    filter(time_block == min_t) |>
    distinct(boot_id, .keep_all = TRUE) |>
    select(boot_id, all_of(covs))
  
  # Build counterfactual grid across both arms and all time_blocks
  gcomp_grid <- boot_baseline |>
    crossing(
      icu_arm = c(0, 1),
      time_block = times
    ) |>
    mutate(time_block2 = time_block^2)
  
  # Predict conditional hazards h_i(t)
  gcomp_grid$estimate <- predict(boot_fit, newdata = gcomp_grid, type = "response")
  
  # Compute individual survival S_i(t), average risk, and calculate RD/RR at every time_block
  cum_risk <- gcomp_grid |>
    arrange(boot_id, icu_arm, time_block) |>
    mutate(
      surv_i = cumprod(1 - estimate),
      risk_i = 1 - surv_i,
      .by = c(boot_id, icu_arm)
    ) |>
    summarise(
      risk = mean(risk_i, na.rm = TRUE),
      .by = c(icu_arm, time_block)
    ) |>
    pivot_wider(names_from = icu_arm, values_from = risk, names_prefix = "risk_") |>
    mutate(
      boot_iter = b,
      rd = risk_1 - risk_0,
      rr = risk_1 / risk_0
    )
  
  return(cum_risk)
}

# 4. Run 500 parallel bootstrap replicates (change 1:500 to 1:10 first if testing)
set.seed(2026)
boot_results <- future_map_dfr(
  1:10,
  run_boot_iter,
  ids = unique_ids,
  df = analytic_df,
  form = outcome_formula,
  covs = covariates,
  times = all_time_blocks,
  min_t = min_time_block,
  .options = furrr_options(seed = TRUE, scheduling = 1),
  .progress = FALSE
)

# Shut down parallel workers when finished
plan(sequential)

# Save raw bootstrap replicates to disk immediately
saveRDS(boot_results, "ccw_boot_results.rds")

# 5. Summarize SEs and 95% percentile CIs across all time_blocks
boot_summary <- boot_results |>
  summarise(
    se_risk_0 = sd(risk_0, na.rm = TRUE),
    risk_0_low = quantile(risk_0, 0.025, na.rm = TRUE),
    risk_0_high = quantile(risk_0, 0.975, na.rm = TRUE),
    se_risk_1 = sd(risk_1, na.rm = TRUE),
    risk_1_low = quantile(risk_1, 0.025, na.rm = TRUE),
    risk_1_high = quantile(risk_1, 0.975, na.rm = TRUE),
    se_rd = sd(rd, na.rm = TRUE),
    rd_low = quantile(rd, 0.025, na.rm = TRUE),
    rd_high = quantile(rd, 0.975, na.rm = TRUE),
    rr_low = quantile(rr, 0.025, na.rm = TRUE),
    rr_high = quantile(rr, 0.975, na.rm = TRUE),
    .by = time_block
  )

# View end-of-follow-up summary
boot_summary |> filter(time_block == max(time_block))
