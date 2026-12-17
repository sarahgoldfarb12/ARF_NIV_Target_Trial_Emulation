library(dplyr)
library(tidyr)
library(parallelly)
library(furrr)

# 1. Start workers (4 workers leaves 1 core free for the main session)
n_workers <- max(1, parallelly::availableCores() - 1)
plan(multisession, workers = n_workers)

# 2. Run 500 bootstrap iterations cleanly without terminal progress-bar lag
set.seed(2026)
boot_results <- future_map_dfr(
  1:500,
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

# 3. Shut down workers
plan(sequential)

# 4. Save immediately to disk so you never lose a run
saveRDS(boot_results, "ccw_boot_results.rds")

# 5. Summarize SEs and 95% percentile CIs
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

boot_summary |> filter(time_block == max(time_block))

