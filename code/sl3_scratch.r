

## ---- Calculate Censoring Weights - Using SuperLearner Ensemble Method --------
set.seed(32284)

# 1. Cap workers to avoid heavy RAM/CPU thrashing on large core counts
n_workers <- max(1L, min(6L, parallelly::availableCores() - 1L))
future::plan(future::multisession, workers = n_workers)
on.exit(future::plan(future::sequential), add = TRUE)

# 2. Explicit 5-fold stratified CV (add cluster_ids if patient-repeated rows exist)
folds <- origami::make_folds(
  n = nrow(calc_weights),
  fold_fun = origami::folds_vfold,
  V = 5,
  cluster_ids = calc_weights[["hospital_block_id"]]
)

task <- make_sl3_Task(
  data = calc_weights,
  covariates = predictor_names,
  outcome = "adherence_cat",
  outcome_type = "categorical",
  folds = folds
)

# 3. Lean learner stack (1 thread per tree learner while parallelizing across folds)
n_classes <- length(unique(calc_weights$adherence_cat))
lrnr_glmnet_lasso <- make_learner(Lrnr_glmnet, alpha = 1, nfolds = 5)
lrnr_glmnet_ridge <- make_learner(Lrnr_glmnet, alpha = 0, nfolds = 5)
lrnr_glmnet_enet  <- make_learner(Lrnr_glmnet, alpha = 0.5, nfolds = 5)
lrnr_rf           <- make_learner(Lrnr_ranger, num.trees = 300, min.node.size = 15, num.threads = 1)
source(paste0(project_location, '/code/custom_xgboost.r'))
lrnr_xgb_ok <- make_learner(
  Lrnr_xgb_custom,
  nrounds = 150L,
  nthread = 1L,
  objective = "multi:softprob",
  num_class = 5L,
  eval_metric = "mlogloss"
)
lrnr_rpart        <- make_learner(Lrnr_rpart)
lrnr_polspline    <- make_learner(Lrnr_polspline)
lrnr_mean         <- make_learner(Lrnr_mean)

stack <- sl3::Stack$new(
  lrnr_glmnet_lasso,
  lrnr_glmnet_enet,
  lrnr_glmnet_ridge,
  lrnr_rf,
  lrnr_xgb_ok,
  lrnr_rpart,
  lrnr_polspline,
  lrnr_mean
)

# 4. Train the Super Learner
sl_multiclass <- Lrnr_sl$new(learners = stack)

message("Superlearner training started at ", format(Sys.time(), "%H:%M:%S"))
timing <- system.time({
     sl_fit <- sl_multiclass$train(task)
})
message(sprintf("Superlearner training finished in %.2f minutes.", timing[["elapsed"]] / 60))

sl_fit_object <- sl_fit$fit_object
saveRDS(sl_fit_object, file = paste0(project_location, "/private_tables/sl_fit.rds"), compress = "xz")

sl_fit_coefficients <- data.frame(sl_fit$coefficients) |>
  rownames_to_column(var = "learner") |>
  rename(coefficient = sl_fit.coefficients)
write_csv(sl_fit_coefficients, paste0(project_location, '/', site, '_project_output/sl_fit_coefficients.csv'))

cv_risk_tbl <- sl_fit$cv_risk(eval_fun = loss_loglik_multinomial)
print(cv_risk_tbl)
write_csv(sl_fit_coefficients, paste0(project_location, '/', site, '_project_output/sl_fit_coefficients.csv'))


#Get Predictions
probs <- as.data.frame(
  sl3::unpack_predictions(sl_fit$predict(task))
)

#Save for Intermediate Processing
#Merge with IDs
prediction_ids <- calc_weights |>
   select(hospital_block_id, time_block)
stopifnot(nrow(prediction_ids) == nrow(probs))
predictions_with_ids <- dplyr::bind_cols(prediction_ids, probs)

#Save Probability 
write_csv(predictions_with_ids, paste0(project_location, '/private_tables/sl_fit_probabilities.csv'))

#Evaluate the gains in Ensemble SL versus Discrete Super Learner (best single learner by CV NLL)
    discrete_sl <- cv_risk_dt[which.min(NLL)]
 
    # 2. Out-of-fold ensemble predictions via cv_fit + cv_meta_fit
    # cv_meta_task holds the out-of-fold base-learner predictions and observed Y
    oof_ens_preds <- sl_fit_object$cv_meta_fit$predict(sl_fit_object$cv_meta_task)
    oof_prob_mat <- as.matrix(as.data.frame(sl3::unpack_predictions(oof_ens_preds)))
 
    y_obs <- sl_fit_object$cv_meta_task$Y
    y_chr <- as.character(y_obs)
    col_idx <- match(y_chr, colnames(oof_prob_mat))
    if (anyNA(col_idx)) {
      col_idx <- match(y_chr, sub("^.*\\.", "", colnames(oof_prob_mat)))
    }
 
    p_true_oof <- pmin(pmax(oof_prob_mat[cbind(seq_along(y_chr), col_idx)], 1e-15), 1 - 1e-15)
    oof_nll_vec <- -log(p_true_oof)
 
    oof_ens_nll <- mean(oof_nll_vec)
    oof_ens_se <- sd(oof_nll_vec) / sqrt(length(oof_nll_vec))
 
    diff_nll <- discrete_sl$NLL - oof_ens_nll
    rel_se <- diff_nll / discrete_sl$se
 
    cat(sprintf(
      "Discrete SL (%s) [CV]: %.6f (SE = %.6f)\nEnsemble SL (solnp) [OOF]: %.6f (SE = %.6f)\nGain (Discrete - Ensemble): %.6f (%.2f SEs)\n",
      discrete_sl$learner, discrete_sl$NLL, discrete_sl$se, oof_ens_nll, oof_ens_se, diff_nll, rel_se
    ))