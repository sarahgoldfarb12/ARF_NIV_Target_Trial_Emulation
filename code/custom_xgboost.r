
Lrnr_xgb_custom <- R6::R6Class(
  "Lrnr_xgb_custom",
  inherit = sl3::Lrnr_base,
  portable = TRUE,
  class = TRUE,
  public = list(
    initialize = function(nrounds = 150L, nthread = 1L, max_depth = 6L, eta = 0.3, ...) {
      params <- list(
        nrounds = nrounds,
        nthread = nthread,
        max_depth = max_depth,
        eta = eta,
        ...
      )
      super$initialize(params = params, ...)
    }
  ),
  private = list(
    .properties = c("continuous", "binomial", "categorical"),
    .train = function(task) {
      args <- self$params
      nrounds <- args$nrounds
      args$nrounds <- NULL

      # Convert outcome to 0-indexed integer for multiclass/binary xgboost
      y_raw <- task$Y
      if (is.factor(y_raw) || is.character(y_raw)) {
        levs <- levels(as.factor(y_raw))
        private$.levels <- levs
        y_num <- as.integer(factor(y_raw, levels = levs)) - 1L
        if (length(levs) > 2L && is.null(args$objective)) {
          args$objective <- "multi:softprob"
          args$num_class <- length(levs)
        }
      } else {
        private$.levels <- NULL
        y_num <- as.numeric(y_raw)
      }

      x_mat <- as.matrix(task$X)
      # Convert any factor/character predictors to numeric indicators
      if (!is.numeric(x_mat)) {
        x_mat <- model.matrix(~ . - 1, data = as.data.frame(task$X))
      }

      dtrain <- xgboost::xgb.DMatrix(data = x_mat, label = y_num)
      private$.has_offset <- task$has_node("offset")
      if (private$.has_offset) {
        xgboost::setinfo(dtrain, "base_margin", task$offset)
      }

      fit_obj <- xgboost::xgb.train(
        params = args,
        data = dtrain,
        nrounds = nrounds,
        verbose = 0
      )
      fit_obj
    },
    .predict = function(task) {
      x_mat <- as.matrix(task$X)
      if (!is.numeric(x_mat)) {
        x_mat <- model.matrix(~ . - 1, data = as.data.frame(task$X))
      }
      dtest <- xgboost::xgb.DMatrix(data = x_mat)
      if (isTRUE(private$.has_offset) && task$has_node("offset")) {
        xgboost::setinfo(dtest, "base_margin", task$offset)
      }

      preds <- stats::predict(self$fit_object, newdata = dtest)

      if (!is.null(private$.levels)) {
        k <- length(private$.levels)
        prob_mat <- matrix(preds, ncol = k, byrow = TRUE)
        colnames(prob_mat) <- private$.levels
        return(sl3::pack_predictions(prob_mat))
      }
      preds
    },
    .levels = NULL,
    .has_offset = FALSE
  )
)