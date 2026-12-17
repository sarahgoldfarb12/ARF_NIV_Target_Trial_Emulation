library(data.table)

# 1. Cap BLAS/OpenMP threads to 1
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
  RhpcBLASctl::blas_set_num_threads(1)
  RhpcBLASctl::omp_set_num_threads(1)
}

# 2. Prepare data and design matrix preserving exact factor levels from outcome_fit
outcome_formula <- formula(outcome_fit)
model_vars <- all.vars(outcome_formula)
rhs_terms <- delete.response(terms(outcome_formula))
fit_xlev <- outcome_fit$xlevels

dt <- as.data.table(analytic_df)
dt <- na.omit(dt, cols = c(model_vars, "trimmed_block_ipcw"))
dt[, orig_row := .I]

X_all <- model.matrix(rhs_terms, data = dt, xlev = fit_xlev)
y_all <- dt[[model_vars[1]]]
w_all <- dt$trimmed_block_ipcw

all_time_blocks <- sort(unique(dt$time_block))
n_times <- length(all_time_blocks)

# 1 baseline row per hospital_block_id
setorder(dt, hospital_block_id, time_block)
base_dt <- unique(dt, by = "hospital_block_id")
unique_ids <- base_dt$hospital_block_id
n_ids <- length(unique_ids)

format_arm <- function(val, template_col) {
  if (is.factor(template_col)) factor(as.character(val), levels = levels(template_col))
  else as(val, class(template_col))
}

# Small [n_ids x p] matrix with time_block = 0, time_block2 = 0, icu_arm = 0
base_zero <- copy(base_dt)
base_zero[, `:=`(
  icu_arm = format_arm(0, dt$icu_arm),
  time_block = 0,
  time_block2 = 0
)]
X_base_0 <- model.matrix(rhs_terms, data = base_zero, xlev = fit_xlev)

# Tiny [n_times x p] matrices for time effects in arm 0 and arm 1
zero_row <- base_zero[1]
X_origin <- model.matrix(rhs_terms, data = zero_row, xlev = fit_xlev)

make_time_delta <- function(arm_val) {
  t_dt <- zero_row[rep(1L, n_times)]
  t_dt[, `:=`(
    icu_arm = format_arm(arm_val, dt$icu_arm),
    time_block = all_time_blocks,
    time_block2 = all_time_blocks^2
  )]
  Xt <- model.matrix(rhs_terms, data = t_dt, xlev = fit_xlev)
  sweep(Xt, 2, as.vector(X_origin), "-")
}

X_time_delta_0 <- make_time_delta(0)
X_time_delta_1 <- make_time_delta(1)

id_to_rows <- split(dt$orig_row, dt$hospital_block_id)[as.character(unique_ids)]

# 3. Bootstrap iteration function
run_boot_ultra <- function(b, id_rows, X, y, w, Xb0, Xtd0, Xtd1, times, n_id) {
  sampled_idx <- sample.int(n_id, size = n_id, replace = TRUE)
  train_rows <- unlist(id_rows[sampled_idx], use.names = FALSE)
  
  fit <- glm.fit(
    x = X[train_rows, , drop = FALSE],
    y = y[train_rows],
    weights = w[train_rows],
    family = binomial()
  )
  beta <- fit$coefficients
  beta[is.na(beta)] <- 0
  
  eta_base <- as.vector(Xb0[sampled_idx, , drop = FALSE] %*% beta)
  eta_t0   <- as.vector(Xtd0 %*% beta)
  eta_t1   <- as.vector(Xtd1 %*% beta)
  
  h0 <- plogis(outer(eta_t0, eta_base, "+"))
  h1 <- plogis(outer(eta_t1, eta_base, "+"))
  
  surv_mat_0 <- exp(apply(log1p(-h0), 2, cumsum))
  surv_mat_1 <- exp(apply(log1p(-h1), 2, cumsum))
  
  risk_0 <- 1 - rowMeans(surv_mat_0, na.rm = TRUE)
  risk_1 <- 1 - rowMeans(surv_mat_1, na.rm = TRUE)
  
  data.table(
    boot_iter = b,
    time_block = times,
    risk_0 = risk_0,
    risk_1 = risk_1,
    rd = risk_1 - risk_0,
    rr = risk_1 / risk_0
  )
}

# 4. Run 1 verification iteration first
set.seed(2026)
t0 <- Sys.time()
test_1 <- run_boot_ultra(
  b = 1, id_rows = id_to_rows, X = X_all, y = y_all, w = w_all,
  Xb0 = X_base_0, Xtd0 = X_time_delta_0, Xtd1 = X_time_delta_1,
  times = all_time_blocks, n_id = n_ids
)
print(Sys.time() - t0)
print(head(test_1))
print(tail(test_1))

library(parallel)
library(data.table)

# Optional: suppress the expected non-integer weight warning inside the loop
run_boot_quiet <- function(b) {
  suppressWarnings(
    run_boot_ultra(
      b = b, id_rows = id_to_rows, X = X_all, y = y_all, w = w_all,
      Xb0 = X_base_0, Xtd0 = X_time_delta_0, Xtd1 = X_time_delta_1,
      times = all_time_blocks, n_id = n_ids
    )
  )
}

# Run 500 replicates across 4 cores (leaves 1 core free for your session)
set.seed(2026)
t0 <- Sys.time()
boot_list <- mclapply(1:, run_boot_quiet, mc.cores = 4)
print(Sys.time() - t0)

# Check that all 500 iterations returned valid data.tables
valid_idx <- vapply(boot_list, is.data.table, logical(1))
message("Successful iterations: ", sum(valid_idx), " / 500")

boot_results <- rbindlist(boot_list[valid_idx])
saveRDS(boot_results, "ccw_boot_results.rds")

# Summarize SEs and 95% percentile CIs at every time_block
boot_summary <- boot_results[, .(
  se_risk_0   = sd(risk_0, na.rm = TRUE),
  risk_0_low  = quantile(risk_0, 0.025, na.rm = TRUE),
  risk_0_high = quantile(risk_0, 0.975, na.rm = TRUE),
  se_risk_1   = sd(risk_1, na.rm = TRUE),
  risk_1_low  = quantile(risk_1, 0.025, na.rm = TRUE),
  risk_1_high = quantile(risk_1, 0.975, na.rm = TRUE),
  se_rd       = sd(rd, na.rm = TRUE),
  rd_low      = quantile(rd, 0.025, na.rm = TRUE),
  rd_high     = quantile(rd, 0.975, na.rm = TRUE),
  se_rr       = sd(rr, na.rm = TRUE),
  rr_low      = quantile(rr, 0.025, na.rm = TRUE),
  rr_high     = quantile(rr, 0.975, na.rm = TRUE)
), by = time_block]

saveRDS(boot_summary, "ccw_boot_summary.rds")

# Print end-of-follow-up summary (time_block = 672)
print(boot_summary[time_block == max(time_block)])
