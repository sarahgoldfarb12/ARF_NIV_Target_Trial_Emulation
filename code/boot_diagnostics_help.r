# 1. Set BEFORE loading packages or running mice/glm
Sys.setenv(
  OPENBLAS_NUM_THREADS = "1",
  OMP_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1"
)

# 2. Check class & unique-value count of every covariate in base_1row
cov_check <- data.frame(
  col = base_covars,
  class = sapply(base_1row[base_covars], function(x) class(x)[1]),
  n_unique = sapply(base_1row[base_covars], dplyr::n_distinct),
  n_na = sapply(base_1row[base_covars], function(x) sum(is.na(x)))
)
cov_check[order(-cov_check$n_unique), ]



# 1. Check table sizes
data.table::setDTthreads(1L)
sapply(slices_dt, nrow)
format(object.size(slices_dt), units = "MB")

# 2. Time just mice (m = 1, maxit = 5)
system.time({
  draw_idx <- sample.int(n_clusters, n_clusters, replace = TRUE)
  imp_in <- base_1row[draw_idx, c(base_covars, aux_cols), drop = FALSE]
  imp_b <- mice::mice(imp_in, m = 1, maxit = 5, method = boot_meth,
                      predictorMatrix = boot_pred, printFlag = FALSE)
})

# 3. Time just the join + 1 glm on df_28d
id_map <- data.table::data.table(boot_id = seq_len(n_clusters), hospital_block_id = all_ids[draw_idx])
patch_1 <- data.table::as.data.table(mice::complete(imp_b, 1)[, vars_with_na, drop = FALSE])
patch_1[, boot_id := seq_len(n_clusters)]

system.time({
  sl_b <- slices_dt$df_28d[id_map, on = "hospital_block_id", allow.cartesian = TRUE, nomatch = 0L]
  sl_k <- sl_b[patch_1, on = "boot_id", nomatch = 0L]
  X_dim <- dim(stats::model.matrix(
  stats::as.formula(paste0("~ ", rhs_fml)),
  data = sl_k[1:500, ]
))
print(X_dim)
})

system.time({
  fit_test <- stats::glm(
    stats::as.formula(paste0("death_or_hospice_by_28d ~ ", rhs_fml)),
    data = sl_k, family = stats::binomial(), weights = sl_k$trimmed_block_ipcw,
    model = FALSE, y = FALSE
  )
})
