#------------------------------------------------------------------
### Boostrapped Standard Errors and Confidence Intervals
#------------------------------------------------------------------
data.table::setDTthreads(1L)
B_BOOT <- 10L      # Increase to 500L for final manuscript CIs
M_BOOT <- 1L        # Imputations per bootstrap replicate
BOOT_SEED <- 32284L

# ------------------------------------------------------------------
# 1. Precompute minimal objects ONCE outside the bootstrap loop
# ------------------------------------------------------------------
exclude_cols <- c("icu_arm", "time_block", "time_block2")
aux_cols <- c("triage_outcome", "death_hospice_summary")
base_covars <- setdiff(unique(covariates), c(exclude_cols, "hospital_block_id"))

# 1 row per hospital_block_id with ONLY baseline covariates + aux_cols
base_1row <- analytic_df |>
  dplyr::mutate(
    death_hospice_summary = as.integer(any(death_or_hospice_by_28d == 1L, na.rm = TRUE)),
    .by = hospital_block_id
  ) |>
  dplyr::arrange(hospital_block_id, time_block) |>
  dplyr::distinct(hospital_block_id, .keep_all = TRUE) |>
  dplyr::select(dplyr::all_of(c("hospital_block_id", base_covars, aux_cols))) |>
  dplyr::mutate(dplyr::across(dplyr::where(is.character), as.factor))

na_counts <- colSums(is.na(base_1row[base_covars]))
vars_with_na <- names(na_counts[na_counts > 0])
obs_covars <- setdiff(base_covars, vars_with_na)

# Precompute predictor matrix and method vector ONCE for mice
imp_template <- base_1row |> dplyr::select(dplyr::all_of(c(base_covars, aux_cols)))
boot_meth <- mice::make.method(imp_template)
boot_meth[aux_cols] <- ""
boot_pred <- mice::make.predictorMatrix(imp_template)

# Precompute minimal outcome slices (drop vars_with_na so we join them fresh)
base_slices_once <- prepare_outcome_slices(analytic_df)

keep_28d <- unique(c("hospital_block_id", "icu_arm", "time_block", "time_block2",
                     "trimmed_block_ipcw", "death_or_hospice_by_28d", "death_28d", obs_covars))
keep_7d  <- unique(c("hospital_block_id", "icu_arm", "time_block", "time_block2",
                     "trimmed_block_ipcw", "imv_death_7d", "organ_support_7d", obs_covars))
keep_48h <- unique(c("hospital_block_id", "icu_arm", "time_block", "time_block2",
                     "trimmed_block_ipcw", "imv_death_48h", "organ_support_48h", obs_covars))

# Convert to data.table for fast keyed subsetting inside each worker
slices_dt <- list(
  df_28d = data.table::as.data.table(base_slices_once$df_28d[, intersect(keep_28d, names(base_slices_once$df_28d))]),
  df_7d  = data.table::as.data.table(base_slices_once$df_7d[,  intersect(keep_7d,  names(base_slices_once$df_7d))]),
  df_48h = data.table::as.data.table(base_slices_once$df_48h[, intersect(keep_48h, names(base_slices_once$df_48h))])
)
rm(base_slices_once); gc()

time_grids <- list(
  df_28d = sort(unique(slices_dt$df_28d$time_block)),
  df_7d  = sort(unique(slices_dt$df_7d$time_block)),
  df_48h = sort(unique(slices_dt$df_48h$time_block))
)

all_ids <- unique(base_1row$hospital_block_id)
n_clusters <- length(all_ids)
rhs_fml <- paste(unique(covariates), collapse = " + ")

# Fast g-comp helper that groups by boot_id (safe for duplicate sampled clusters)
# Drop-in replacement for fit_dh_gcomp_boot()
fit_dh_gcomp_boot <- function(fit_dt, outcome, time_grid, weight_col = "trimmed_block_ipcw") {
  fml <- stats::as.formula(paste0(outcome, " ~ ", rhs_fml))
  fit <- stats::glm(
    formula = fml,
    data = fit_dt,
    family = stats::binomial(link = "logit"),
    weights = fit_dt[[weight_col]],
    model = FALSE,
    y = FALSE
  )

  # 1 row per boot_id (just N rows, NOT N * T)
  min_t <- min(fit_dt$time_block, na.rm = TRUE)
  base_g <- fit_dt[time_block == min_t]
  data.table::setorder(base_g, boot_id, icu_arm)
  base_g <- unique(base_g, by = "boot_id")
  base_g[, `:=`(icu_arm = 0L, time_block = 0, time_block2 = 0)]

  # Baseline linear predictor once per patient
  eta0 <- as.numeric(stats::predict(fit, newdata = base_g, type = "link"))

  coefs <- stats::coef(fit)
  beta_arm <- if (!is.na(coefs["icu_arm"]))     unname(coefs["icu_arm"])     else 0
  beta_t1  <- if (!is.na(coefs["time_block"]))  unname(coefs["time_block"])  else 0
  beta_t2  <- if (!is.na(coefs["time_block2"])) unname(coefs["time_block2"]) else 0

  t_eff <- beta_t1 * time_grid + beta_t2 * (time_grid^2)

  # Accumulate survival in two length-N vectors (no crossing/grid allocation)
  s0 <- rep(1, length(eta0))
  s1 <- rep(1, length(eta0))
  for (tj in t_eff) {
    s0 <- s0 * (1 - stats::plogis(eta0 + tj))
    s1 <- s1 * (1 - stats::plogis(eta0 + beta_arm + tj))
  }

  surv_imc <- mean(s0, na.rm = TRUE)
  surv_icu <- mean(s1, na.rm = TRUE)
  risk_imc <- 1 - surv_imc
  risk_icu <- 1 - surv_icu

  tibble::tibble(
    outcome = outcome,
    horizon_time_block = max(time_grid),
    surv_imc = surv_imc,
    surv_icu = surv_icu,
    risk_imc = risk_imc,
    risk_icu = risk_icu,
    rd_risk  = risk_icu - risk_imc,
    rr_risk  = risk_icu / risk_imc
  )
}


# ------------------------------------------------------------------
# 2. One Boot-MI replicate function
# ------------------------------------------------------------------
log_dir <- file.path(project_location, "log")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
log_file <- file.path(log_dir, "boot_progress.log")
unlink(log_file)

run_one_boot_mi <- function(b) {
  Sys.setenv(
  OPENBLAS_NUM_THREADS = "1",
  OMP_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1"
)
  data.table::setDTthreads(1L)
    cat(sprintf("[%s] started boot %d\n", Sys.time(), b),
      file = log_file, append = TRUE)
  # Cluster bootstrap with unique boot_id per draw
  draw_idx <- sample.int(n_clusters, size = n_clusters, replace = TRUE)
  id_map <- data.table::data.table(
    boot_id = seq_len(n_clusters),
    hospital_block_id = all_ids[draw_idx]
  )

  # Resample 1-row baseline table and run mice (m = M_BOOT)
  boot_base <- base_1row[draw_idx, ]
  if (length(vars_with_na) > 0L) {
    imp_in <- boot_base[, c(base_covars, aux_cols), drop = FALSE]
    imp_b <- mice::mice(
      imp_in,
      m = M_BOOT,
      maxit = 5,
      method = boot_meth,
      predictorMatrix = boot_pred,
      printFlag = FALSE
    )
    patches_b <- lapply(seq_len(M_BOOT), function(k) {
      dt_k <- data.table::as.data.table(mice::complete(imp_b, action = k)[, vars_with_na, drop = FALSE])
      dt_k[, boot_id := seq_len(n_clusters)]
      dt_k
    })
  } else {
    patches_b <- list(NULL)
  }

  # Expand each minimal slice once for this bootstrap draw using allow.cartesian = TRUE
  boot_slices <- lapply(slices_dt, function(sl) {
    sl[id_map, on = "hospital_block_id", allow.cartesian = TRUE, nomatch = 0L]
  })

  # Fit across M_BOOT imputations and average within replicate b
  rep_res <- purrr::imap_dfr(patches_b, function(patch_k, k) {
    slices_k <- if (is.null(patch_k)) {
      boot_slices
    } else {
      lapply(boot_slices, function(sl) sl[patch_k, on = "boot_id", nomatch = 0L])
    }

    purrr::pmap_dfr(outcome_specs, function(outcome, horizon_hours, df_name) {
      tg <- time_grids[[df_name]]
      tg <- tg[tg <= horizon_hours]
      fit_dh_gcomp_boot(slices_k[[df_name]], outcome = outcome, time_grid = tg)
    }) |>
      dplyr::mutate(.imp = k)
  })

  out <- rep_res |>
    dplyr::summarise(
      boot_id = b,
      horizon_time_block = dplyr::first(horizon_time_block),
      surv_imc = mean(surv_imc),
      surv_icu = mean(surv_icu),
      risk_imc = mean(risk_imc),
      risk_icu = mean(risk_icu),
      rd_risk  = mean(rd_risk),
      rr_risk  = mean(risk_icu) / mean(risk_imc),
      .by = outcome
    )

  # Inside run_one_boot_mi(b), right before returning:
  cat(sprintf("[%s] finished boot %d\n", Sys.time(), b),
      file = log_file, append = TRUE)
  out
}

# ------------------------------------------------------------------
# 3. Execute in parallel with reproducible L'Ecuyer-CMRG streams
# ------------------------------------------------------------------
RNGkind("L'Ecuyer-CMRG")
set.seed(BOOT_SEED)
n_workers <- max(1L, min(6L, parallelly::availableCores() - 1L))
Sys.setenv(
  OPENBLAS_NUM_THREADS = "1",
  OMP_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1"
)
future::plan(future::multisession, workers = n_workers)

boot_horizon_raw <- future.apply::future_lapply(
  X = seq_len(B_BOOT),
  FUN = run_one_boot_mi,
  future.seed = TRUE,
  future.packages = c("dplyr", "tidyr", "purrr", "tibble", "data.table", "mice")
) |>
  dplyr::bind_rows()

future::plan(future::sequential)

# ------------------------------------------------------------------
# 4. Summarize bootstrap SEs & 95% CIs and join onto point estimates
# ------------------------------------------------------------------
boot_summary <- boot_horizon_raw |>
  dplyr::summarise(
    B_ok         = dplyr::n(),
    se_surv_imc  = stats::sd(surv_imc),
    se_surv_icu  = stats::sd(surv_icu),
    se_risk_imc  = stats::sd(risk_imc),
    se_risk_icu  = stats::sd(risk_icu),
    se_rd_risk   = stats::sd(rd_risk),
    se_log_rr    = stats::sd(log(rr_risk)),
    rd_lci_pct   = stats::quantile(rd_risk, 0.025, names = FALSE),
    rd_uci_pct   = stats::quantile(rd_risk, 0.975, names = FALSE),
    rr_lci_pct   = stats::quantile(rr_risk, 0.025, names = FALSE),
    rr_uci_pct   = stats::quantile(rr_risk, 0.975, names = FALSE),
    .by = outcome
  )

final_horizon_results <- point_horizon_tbl_mice |>
  dplyr::left_join(boot_summary, by = "outcome") |>
  dplyr::mutate(
    rd_lci_norm = rd_risk - 1.96 * se_rd_risk,
    rd_uci_norm = rd_risk + 1.96 * se_rd_risk,
    rr_lci_norm = exp(log(rr_risk) - 1.96 * se_log_rr),
    rr_uci_norm = exp(log(rr_risk) + 1.96 * se_log_rr)
  )

out_dir <- file.path(project_location, paste0(site, "_project_output"))
saveRDS(boot_horizon_raw, file.path(out_dir, paste0(site, "_boot_mi_raw.rds")))
readr::write_csv(final_horizon_results, file.path(out_dir, paste0(site, "_final_horizon_boot_mi.csv")))

#Turn Data Table Threads Back to Default
data.table::setDTthreads(0L)