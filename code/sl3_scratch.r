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
lrnr_glmnet_lasso <- make_learner(Lrnr_glmnet, alpha = 1, nfolds = 5)
lrnr_glmnet_ridge <- make_learner(Lrnr_glmnet, alpha = 0, nfolds = 5)
lrnr_glmnet_enet  <- make_learner(Lrnr_glmnet, alpha = 0.5, nfolds = 5)
lrnr_rf           <- make_learner(Lrnr_ranger, num.trees = 300, min.node.size = 15, num.threads = 1)
'lrnr_lgb <- make_learner(
  Lrnr_lightgbm,
  nrounds = 150L,
  num_threads = 1L
)'
lrnr_xgb <- make_learner(
  Lrnr_xgboost,
  nrounds = 150L,
  nthread = 1L,
  eval_metric = "mlogloss"
)
lrnr_rpart        <- make_learner(Lrnr_rpart)
lrnr_mean         <- make_learner(Lrnr_mean)

stack <- sl3::Stack$new(
  lrnr_glmnet_lasso,
  lrnr_glmnet_enet,
  lrnr_glmnet_ridge,
  lrnr_rf,
  lrnr_xgb,
  lrnr_rpart,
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
