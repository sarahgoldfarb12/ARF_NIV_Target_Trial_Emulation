library(dplyr)
library(tidyr)
library(data.table)
library(parallelly)
library(furrr)

# 1. Pre-trim analytic_df to ONLY columns used in the formula + IDs + weights
needed_cols <- unique(c(
  all.vars(formula(outcome_fit)),
  "hospital_block_id", "icu_arm", "time_block", "trimmed_block_ipcw"
))

slim_dt <- as.data.table(analytic_df)[, ..needed_cols]
setkey(slim_dt, hospital_block_id)

outcome_formula <- formula(outcome_fit)
unique_ids <- unique(slim_dt$hospital_block_id)
all_time_blocks <- sort(unique(slim_dt$time_block))
min_time_block <- min(all_time_blocks)
n_times <- length(all_time_blocks)
n_ids <- length(unique_ids)

# 2. Fast single bootstrap iteration (matrix-vectorized survival)
run_boot_iter_fast <- function(b, ids, dt, form, covs, times, min_t, n_t, n_id) {
  # Fast data.table resample + join
  boot_sample <- data.table(
    hospital_block_id = sample(ids, size = n_id, replace = TRUE),
    boot_id = seq_len(n_id)
  )
  boot_dt <- dt[boot_sample, on = "hospital_block_id", allow.cartesian = TRUE]
  
  # Fit weighted pooled logistic regression (model = FALSE saves memory)
  boot_fit <- glm(
    formula = form,
    family = binomial(),
    weights = trimmed_block_ipcw,
    data = boot_dt,
    model = FALSE,
    y = FALSE
  )
  
  # 1 baseline row per resampled episode, sorted by boot_id
  boot_base <- unique(boot_dt[time_block == min_t], by = "boot_id")
  setorder(boot_base, boot_id)
  boot_base <- boot_base[, ..covs]
  
  # Helper to compute marginal risk curve for one arm using fast matrix cumprod
  calc_arm_risk <- function(arm_val) {
    # Repeat each patient n_t times consecutively (already sorted by boot_id, time_block)
    grid <- boot_base[rep(seq_len(n_id), each = n_t)]
    grid[, `:=`(
      icu_arm = arm_val,
      time_block = rep(times, times = n_id),
      time_block2 = rep(times^2, times = n_id)
    )]
    
    # Predict discrete-time hazards h_i(t)
    h <- predict(boot_fit, newdata = grid, type = "response")
    
    # Reshape 1 - h into an [n_times x n_ids] matrix and take column-wise cumprod
    surv_mat <- apply(matrix(1 - h, nrow = n_t, ncol = n_id), 2, cumprod)
    
    # Row means across all n_ids give marginal survival S(t); 1 - S(t) is marginal risk
    1 - rowMeans(surv_mat, na.rm = TRUE)
  }
  
  risk_0 <- calc_arm_risk(0)
  risk_1 <- calc_arm_risk(1)
  
  data.table(
    boot_iter = b,
    time_block = times,
    risk_0 = risk_0,
    risk_1 = risk_1,
    rd = risk_1 - risk_0,
    rr = risk_1 / risk_0
  )
}

# 3. Configure workers (cap OpenMP threads per worker so workers don't fight for CPU)
Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1)
n_workers <- max(1, parallelly::availableCores() - 1)
plan(multisession, workers = n_workers)

# 4. Run 10 iterations first to benchmark speed (should take a few seconds)
set.seed(2026)
t0 <- Sys.time()
boot_results <- future_map_dfr(
  1:10,
  run_boot_iter_fast,
  ids = unique_ids,
  dt = slim_dt,
  form = outcome_formula,
  covs = covariates,
  times = all_time_blocks,
  min_t = min_time_block,
  n_t = n_times,
  n_id = n_ids,
  .options = furrr_options(seed = TRUE, scheduling = 1),
  .progress = FALSE
)
print(Sys.time() - t0)

plan(sequential)
