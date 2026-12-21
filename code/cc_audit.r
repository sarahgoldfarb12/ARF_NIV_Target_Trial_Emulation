audit_glm_complete_case <- function(fit, raw_df, patient_col = "hospital_block_id", cluster_col = "hospital_block_id") {
  mf <- stats::model.frame(fit)
  kept_idx <- as.integer(rownames(mf)) # matches raw_df row positions when no NAs in weights/subset

  # Fallback if rownames aren't clean integer indices
  if (anyNA(kept_idx) || max(kept_idx) > nrow(raw_df)) {
    model_vars <- intersect(all.vars(stats::formula(fit)), names(raw_df))
    kept_idx <- which(stats::complete.cases(raw_df[model_vars]))
  }

  tibble::tibble(
    raw_rows = nrow(raw_df),
    kept_rows = nrow(mf),
    dropped_rows = nrow(raw_df) - nrow(mf),
    raw_patients = dplyr::n_distinct(raw_df[[patient_col]]),
    kept_patients = dplyr::n_distinct(raw_df[[patient_col]][kept_idx]),
    dropped_patients = raw_patients - kept_patients,
    raw_clusters = dplyr::n_distinct(raw_df[[cluster_col]]),
    kept_clusters = dplyr::n_distinct(raw_df[[cluster_col]][kept_idx])
  )
}

cc_audit <- purrr::imap_dfr(point_fits, function(fit, nm) {
  df_name <- outcome_specs$df_name[match(nm, outcome_specs$outcome)]
  audit_glm_complete_case(
    fit = fit,
    raw_df = outcome_dfs[[df_name]],
    patient_col = "hospital_block_id",   # swap to patient_id if you have a separate column
    cluster_col = "hospital_block_id"
  ) |>
    dplyr::mutate(outcome = nm, .before = 1)
})