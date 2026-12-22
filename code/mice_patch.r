# Add "mice" to your packages vector

# 1. Create m compact per-patient imputed baseline patches
make_baseline_imputations <- function(
    df,
    covars = covariates,
    id_col = "hospital_block_id",
    exclude_cols = c("icu_arm", "time_block", "time_block2"),
    aux_cols = c("triage_outcome", "death_hospice_summary"),
    m = 10,
    maxit = 5,
    seed = 32284
) {
  base_covars <- setdiff(unique(covars), c(exclude_cols, id_col))

  # 1 row per hospital_block_id so clones share identical baseline values
base_df <- df |>
  dplyr::mutate(
    death_hospice_summary = as.integer(any(death_or_hospice_by_28d == 1L, na.rm = TRUE)),
    .by = 'hospital_block_id'
  ) |>
  dplyr::arrange(.data[[id_col]], time_block) |>
  dplyr::distinct(.data[[id_col]], .keep_all = TRUE) |>
  dplyr::select(dplyr::all_of(c(id_col, base_covars, aux_cols))) |>
  dplyr::mutate(dplyr::across(dplyr::where(is.character), as.factor))

  na_counts <- colSums(is.na(base_df[base_covars]))
  vars_with_na <- names(na_counts[na_counts > 0])

  if (length(vars_with_na) == 0L) {
    message("No missing values in baseline covariates.")
    return(list(vars_with_na = character(0), patches = list(NULL)))
  }

  message(
    "Running mice (m = ", m, ") for ", length(vars_with_na),
    " baseline covariate(s) on ", nrow(base_df), " unique ", id_col, " rows: ",
    paste(vars_with_na, collapse = ", ")
  )

imp_input <- base_df |> dplyr::select(dplyr::all_of(c(base_covars, aux_cols)))
meth <- mice::make.method(imp_input)
meth[aux_cols] <- ""   # use auxillary columns as predictors only; never impute them
pred <- mice::make.predictorMatrix(imp_input)

  imp <- mice::mice(
    imp_input,
    m = m,
    maxit = maxit,
    predictorMatrix = pred,
    seed = seed,
    printFlag = FALSE
  )

  patches <- purrr::map(seq_len(m), function(k) {
    mice::complete(imp, action = k) |>
      dplyr::mutate(!!id_col := base_df[[id_col]], .before = 1) |>
      dplyr::select(dplyr::all_of(c(id_col, vars_with_na)))
  })

  list(vars_with_na = vars_with_na, patches = patches)
}

# Helper to apply one patch to analytic_df
apply_baseline_patch <- function(df, patch, vars_with_na, id_col = "hospital_block_id") {
  if (is.null(patch) || length(vars_with_na) == 0L) return(df)
  df |>
    dplyr::select(-dplyr::all_of(vars_with_na)) |>
    dplyr::left_join(patch, by = id_col)
}

# 2. Run multiple imputation on unique patients
M_IMP <- 2L #
mi_obj <- make_baseline_imputations(
  analytic_df,
  covars = covariates,
  id_col = "hospital_block_id",
  m = M_IMP,
  maxit = 5,
  seed = 32284
)

# 3. Fit discrete-hazard g-computation on each completed dataset
mi_runs <- purrr::imap(mi_obj$patches, function(patch, k) {
  df_k <- apply_baseline_patch(
    analytic_df,
    patch = patch,
    vars_with_na = mi_obj$vars_with_na,
    id_col = "hospital_block_id"
  )

  outcome_dfs_k <- prepare_outcome_slices(df_k)

  runs_k <- purrr::pmap(outcome_specs, function(outcome, horizon_hours, df_name) {
    fit_df <- outcome_dfs_k[[df_name]]
    time_grid <- sort(unique(fit_df$time_block))
    time_grid <- time_grid[time_grid <= horizon_hours]

    fit_discrete_hazard_gcomp(
      fit_df = fit_df,
      outcome = outcome,
      covars = covariates,
      time_grid = time_grid,
      weight_col = "trimmed_block_ipcw",
      keep_fit = (k == 1L) # keep fits only from imp 1 for cc_audit
    )
  }) |>
    rlang::set_names(outcome_specs$outcome)

  list(
    horizon = purrr::map_dfr(runs_k, "horizon_summary") |> dplyr::mutate(.imp = k, .before = 1),
    curves  = purrr::map_dfr(runs_k, "curves") |> dplyr::mutate(.imp = k, .before = 1),
    fits    = if (k == 1L) purrr::map(runs_k, "fit") else NULL,
    dfs     = if (k == 1L) outcome_dfs_k else NULL
  )
})

# 4. Pool point estimates across the m imputations
point_horizon_raw <- purrr::map_dfr(mi_runs, "horizon")
point_curves_raw  <- purrr::map_dfr(mi_runs, "curves")

point_horizon_tbl <- point_horizon_raw |>
  dplyr::summarise(
    m_imp = dplyr::n(),
    horizon_time_block = dplyr::first(horizon_time_block),
    surv_imc = mean(surv_imc),
    surv_icu = mean(surv_icu),
    risk_imc = mean(risk_imc),
    risk_icu = mean(risk_icu),
    rd_risk  = mean(rd_risk),
    rr_risk  = mean(risk_icu) / mean(risk_imc), # consistent with pooled risks
    .by = outcome
  )

point_curves_tbl <- point_curves_raw |>
  dplyr::summarise(
    surv_imc = mean(surv_imc),
    surv_icu = mean(surv_icu),
    risk_imc = mean(risk_imc),
    risk_icu = mean(risk_icu),
    rd_risk  = mean(rd_risk),
    rr_risk  = mean(risk_icu) / mean(risk_imc),
    .by = c(outcome, time_block)
  )

# Audit complete-case retention on imputation 1 (should be 0 dropped)
cc_audit <- purrr::imap_dfr(mi_runs[[1]]$fits, function(fit, nm) {
  df_name <- outcome_specs$df_name[match(nm, outcome_specs$outcome)]
  audit_glm_complete_case(
    fit = fit,
    raw_df = mi_runs[[1]]$dfs[[df_name]],
    patient_col = "hospital_block_id",
    cluster_col = "hospital_block_id"
  ) |>
    dplyr::mutate(outcome = nm, .before = 1)
})
