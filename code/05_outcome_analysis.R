#' ---

#' title: "IMC_ICU_ARF_TargetTrialEmulation_Analysis - File 05 Outcome Analysis"
#' author: "Chad Hochberg, Lizi Shao, Sarah Goldfarb"
#' date: "`r Sys.Date()`"
#' output: html_document
#' ---
#' 
 ## ----Install Packages---------------------------------------------------------
packages <- c(
                  "tidytable",
                  "lubridate", 
                  "tidyverse", 
                  "dplyr",
                  "tableone", 
                  "broom", 
                  "arrow", 
                  "rvest", 
                  "readr", 
                  "data.table", 
                  "collapse", 
                  "magrittr",
                  "yaml",
                  "this.path",
                  "marginaleffects",
                  "mice", 
                  "future", 
                  "future.apply", 
                  "parallelly"
                  )
    install_if_missing <- function(package) {
      if (!require(package, character.only = TRUE)) {
        install.packages(package, dependencies = TRUE)
        library(package, character.only = TRUE)
      }
    }
    
    sapply(packages, install_if_missing)
    rm(packages, install_if_missing)

##--- 

## ----Globally Defined Variables-----------------------------------------------
MAX_FU = 24*28 # Maximum Amount of Follow-up in Hours at 28 Days
M_IMP <- 10L #Number of imputed Datasets for the Point Estimate
M_BOOT <- 2L #Number of imputed dastsets within each boostrap
B_BOOT <- 500L      # Increase to 500L for final manuscript CIs
M_BOOT <- 2L        # Imputations per bootstrap replicate
BOOT_SEED <- 32284L

#' 
#' 
#' 
## ----Read in Config-----------------------------------------------------------
# Find project root
project_root <- normalizePath(getwd())
    
    # Read YAML config
config <- yaml::read_yaml(file.path(project_root, "config", "config.yaml"))
global_config <- yaml::read_yaml(file.path(project_root, "config", "global_config.yaml"))
    
# Assign config values to R variables
tables_location <- config$tables_location
project_location <- config$project_location
site <- config$institution
site_time_zone <- config$time_zone
file_type <- config$file_type

#Create Folders if They Do NOT already exist
if (!dir.exists(paste0(project_location, "/", site, "_project_output/graphs"))) {
      dir.create(paste0(project_location,"/", site, "_project_output/graphs"))
}

#'
##----Log File-----------------------------------------------------------------------
log_dir <- file.path(project_location, "log")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

run_log_file <- file.path(log_dir, paste0(site, "05_outcome_analysis.log"))
cat(sprintf("[%s] Analysis started\n", Sys.time()),
    file = run_log_file, append = TRUE)

#' 
## ----Load in Functions-------------------------------------------------------------
source(paste0(project_location, '/code/utils/table_functions.r'))
#' 
## ----Load in Data-------------------------------------------------------------
filenames <- list.files(
  paste0(project_location, "/private_tables/"),
  pattern = "\\.csv$",
  full.names = FALSE
)

raw_dfs <- list()

for (filename in filenames) {
  data <- read_csv(paste0(project_location, "/private_tables/", filename), show_col_types = FALSE)
  
  name_key <- tools::file_path_sans_ext(filename)
  
  raw_dfs[[name_key]] <- data
  rm(data)
}

# Add cohort count 
cohort_counts <- read_csv(
  file.path(project_location, paste0(site, "_project_output"), "cohort_counts_00.csv"),
  show_col_types = FALSE
)

#'
##----Read in Analytic Data and Finalize--------------------------------------------
analytic_df <- raw_dfs$analytic_df |>
   mutate(any_1yr_admit=if_else(prior_1yr_admissions>0, 1L, 0L, 0L))

#Alive discharge count
analytic_df <- analytic_df %>%
  dplyr::mutate(
    live_discharge =
      death_or_hospice_by_28d == 0L &
      !is.na(discharge_death_hospice_dttm_by_28d) &
      discharge_death_hospice_dttm_by_28d > block_start &
      discharge_death_hospice_dttm_by_28d <= block_end &
      discharge_death_hospice_dttm_by_28d < t_0 + lubridate::days(28)
  )

## ----Adding CONSORT diagram steps---------------------------------------------

# CONSORT: Treatment strategies — final analytic cohort
cohort_counts <- dplyr::bind_rows(
  cohort_counts,
  analytic_df %>%
    dplyr::ungroup() %>%
    dplyr::group_by(icu_arm) %>%
    dplyr::summarise(
      assigned = dplyr::n_distinct(patient_id),
      
      censored_to_icu = dplyr::n_distinct(
        patient_id[censored_reason == "To ICU" & time_block <= 24],
        na.rm = TRUE
      ),
      
      censored_to_imc = dplyr::n_distinct(
        patient_id[censored_reason == "To IMC" & time_block <= 24],
        na.rm = TRUE
      ),
      
      censored_to_ward = dplyr::n_distinct(
        patient_id[censored_reason == "To Ward" & time_block <= 24],
        na.rm = TRUE
      ),
      
      censored_still_ed_24 = dplyr::n_distinct(
        patient_id[censored_reason == "Still in ED at 24 Hours" & time_block <= 24],
        na.rm = TRUE
      ),
      
      # Alive, still hospitalized, and no recorded strategy-censoring reason at hour 24
      remained_adherent_at_24 = dplyr::n_distinct(
        patient_id[
          time_block == 24 &
            is.na(censored_reason) &
            live_discharge == FALSE &
            death_or_hospice_by_28d == 0L
        ],
        na.rm = TRUE
      ),
      
      # Clones who die/hospice after 1) triaged to compatible locations in respective arms,
      # e.g., for icu arm, die/hospice after triaging to icu or developed icu indication 
      # (NOTE: die/hospice in ed does not count), or 2) discharged alive from ed/icu/imc
      # In both cases, clones contribute to risk set until terminal event (die/hospice or discharge), 
      # but don't make it to hour 24, so they get a separate category.
      everyone_else = assigned -
        censored_to_icu -
        censored_to_imc -
        censored_to_ward -
        censored_still_ed_24 -
        remained_adherent_at_24,
      
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      arm = dplyr::if_else(icu_arm == 0, "IMC", "ICU")
    ) %>%
    dplyr::select(-icu_arm) %>%
    tidyr::pivot_longer(
      -arm,
      names_to = "stage",
      values_to = "n_patients"
    )
)

# CONSORT: Follow-up — same final analytic cohort
cohort_counts <- dplyr::bind_rows(
  cohort_counts,
  analytic_df %>%
    dplyr::group_by(patient_id, icu_arm) %>%
    dplyr::filter(
      any(time_block == 24 & is.na(censored_reason) &
            !live_discharge & death_or_hospice_by_28d == 0, na.rm = TRUE),
      time_block <= MAX_FU
    ) %>%
    dplyr::summarise(
      event = any(death_or_hospice_by_28d == 1, na.rm = TRUE),
      discharge = any(live_discharge, na.rm = TRUE),
      day28 = any(time_block == MAX_FU),
      .groups = "drop"
    ) %>%
    dplyr::summarise(
      followup_total = dplyr::n(),
      events = sum(event),
      competing_event_discharge = sum(!event & discharge),
      administrative_censoring_day28 = sum(!event & !discharge & day28),
      .by = icu_arm
    ) %>%
    dplyr::mutate(arm = dplyr::if_else(icu_arm == 0, "IMC", "ICU")) %>%
    dplyr::select(-icu_arm) %>%
    tidyr::pivot_longer(-arm, names_to = "stage", values_to = "n_patients")
)

cohort_counts %>% print(n=Inf)

readr::write_csv(
  cohort_counts,
  file.path(project_location, paste0(site, "_project_output"), "cohort_counts.csv")
)

## ----End adding CONSORT diagram steps-----------------------------------------

#'
##----Table of Unadjusted Outcomes in the 'As Triaged' Group--------------------
to_tab <- c(
    'death_or_hospice_by_28d', 
    'in_hosp_death', 
    'hospice_discharge',
    'intubation_death_day7',
    'organ_support_day7',
    'organ_support_48hours',
    'resp_support_free_days28',
    'icu_days',
    'imc_days',
    'icu_or_imc_days',
    'any_1yr_admit',
    'prior_1yr_admissions'
    )

factors_tab <- c(
    'death_or_hospice_by_28d', 
    'in_hosp_death', 
    'hospice_discharge',
    'intubation_death_day7',
    'organ_support_day7',
    'organ_support_48hours',
    'prior_1yr_admissions', 
    'any_1yr_admit'
)

nonnorm_tab <- c(
   'resp_support_free_days28',
    'icu_days',
    'imc_days',
    'icu_or_imc_days'
)

tab_dat <- analytic_df |>
  mutate(
    death_or_hospice_by_28d=any(death_or_hospice_by_28d==1), .by='hospital_block_id'
  ) |>
  filter(dplyr::row_number()==1, .by=hospital_block_id)

table <- CreateTableOne(vars=to_tab, factorVars = factors_tab, data=tab_dat, strata = 'triage_outcome', addOverall=T)
table_excel <- print(table, printToggle = FALSE, nonormal=nonnorm_tab)
write.csv(table_excel, file=paste0(project_location, '/', site, '_project_output/table_unadjusted_outcomes.csv'))

table_list <- tab_decomp(table)
write_csv(table_list$continuous, paste0(project_location, '/', site, '_project_output/', site, '_table_unad_outcomes_cont_by_exposure_triage.csv'))
write_csv(table_list$categorical, paste0(project_location, '/', site, '_project_output/', site, '_table_unad_outcomes_by_exposure_triage.csv'))
rm(tab_dat)

#'
##----DEFINE Outcomes and Covariates
outcomes_vector <- c( 
    'death_or_hospice_by_28d', 
    'in_hosp_death', 
    'hospice_discharge',
    'intubation_death_day7',
    'organ_support_day7',
    'organ_support_48hours',
    'resp_support_free_days28',
    'icu_days',
    'imc_days',
    'icu_or_imc_days',
    'prior_1yr_admissions')

covariates <- c("icu_arm", "time_block", "time_block2", "age", "year", "bmi", "first_hospital_id" , "first_hospital_type", "albumin_baseline",          
  "device_category_baseline", "pulmonary_vasc", "renal_failure", "liver_disease", "metastatic_cancer", "lung_disease",
  "elixhauser_index", "code_status_category_baseline", "avg_temp_baseline", "avg_map_baseline",         
  "avg_hr_baseline", "avg_rr_baseline", "avg_sodium_baseline", "avg_potassium_baseline", "avg_wbc_baseline", "avg_bicarb_baseline",         
  "avg_lactate_baseline", "avg_pco2_baseline", "avg_ph_baseline", "avg_sf_raw_baseline",  "avg_pf_baseline",             
  "sofa_brain_baseline", "sofa_liver_baseline", "sofa_coagulation_baseline", "sofa_kidney_baseline", 
  "antihypertensive_drip_baseline")

##Strategy for Primary Outcome and Other Time-to_event Outcomes
#Fit a Discrete Hazrard weighted Binary Pooled Logistic Regession
#For Free Day Outcomes, Use Last Block and Ordinal Logistic Regression
#Run All Models Once for Point Estimate and Then...
#Run All Models Within Each Boostrap for Standard Errors

# 1. Helper: build analysis slices & event indicators -------------------------
analytic_df <- analytic_df |>
  mutate(time_block2=time_block^2) #Flexible Time Covirate

#Function to Make Datasets for Analysis
prepare_outcome_slices <- function(df, max_fu = MAX_FU, outcomes = outcomes_vector, covars = covariates) {
  df <- df |>
    dplyr::mutate(
      icu_arm_f = factor(icu_arm, levels = c(0L, 1L), labels = c("IMC", "ICU")),
      death_time = dplyr::if_else(
        in_hosp_death == 1L,
        final_discharge_dttm,
        as.POSIXct(NA, tz = tz(final_discharge_dttm))
      ),
      death_28d = dplyr::if_else(
        death_or_hospice_by_28d == 1L & hospice_discharge == 0L,
        1L, 0L
      ),
      time_imv_death = pmin(death_time, first_imv_dttm, na.rm = TRUE),
      organ_support_death_time = pmin(
        death_time, first_imv_dttm, first_vasoactive_dttm, first_crrt_dttm,
        na.rm = TRUE
      )
    ) 

  # Discrete-hazard 28-day mortality / hospice (pooled logistic)
  df_28d <- df |>
    dplyr::filter(time_block > 2, time_block <= max_fu) 

  # Discrete-hazard 7-day IMV/death & organ support/death
  df_7d <- df |>
    dplyr::filter(time_block > 2, time_block <= 7 * 24) |>
    dplyr::mutate(
      imv_death_7d = dplyr::if_else(
        time_imv_death >= block_start & time_imv_death < block_end,
        1L, 0L, missing = 0L
      ),
      organ_support_7d = dplyr::if_else(
        organ_support_death_time >= block_start & organ_support_death_time < block_end,
        1L, 0L, missing = 0L
      )
    )

  # Discrete-hazard 48-hour IMV/death & organ support/death
  df_48h <- df |>
    dplyr::filter(time_block > 2, time_block <= 2 * 24) |>
    dplyr::mutate(
      imv_death_48h = dplyr::if_else(
        time_imv_death >= block_start & time_imv_death < block_end,
        1L, 0L, missing = 0L
      ),
      organ_support_48h = dplyr::if_else(
        organ_support_death_time >= block_start & organ_support_death_time < block_end,
        1L, 0L, missing = 0L
      )
    )

  # Final-population baseline slice (for ordinal free days / NCO)
  df_base <- df |>
    dplyr::mutate(
      final_ipcw_weight = trimmed_block_ipcw[dplyr::n()],
      .by = c(hospital_block_id, icu_arm)
    ) |>
    dplyr::filter(
      time_block == 2,
      (icu_arm == 0 & triage_outcome %in% c("In IMC at 24 Hours", "ICU indication in ED")) |
        (icu_arm == 1 & triage_outcome %in% c("In ICU at 24 Hours", "ICU indication in ED"))
    ) |>
    dplyr::mutate(
      resp_support_free_days28_ord = ordered(resp_support_free_days28)
    )

  list(df_28d = df_28d, df_7d = df_7d, df_48h = df_48h, df_base = df_base)
}

#'
## Compute Discrete Hazard Model with Standardized (i.e., G-computation) causal contrasts
#We do this Using G-Computation/Standardization
# See: Noah Greifer: https://ngreifer.github.io/WeightIt/articles/estimating-effects.html
# Justification for Using Fixed Weights with SuperLeaner and then bootstrap: PMID28219110

fit_discrete_hazard_gcomp <- function(
    fit_df,
    outcome,
    covars,
    time_grid,
    weight_col = "trimmed_block_ipcw",
    keep_fit = FALSE
) {
  # Validate and prepare the time grid
  time_grid <- sort(unique(time_grid))
  if (length(time_grid) == 0L || all(is.na(time_grid))) {
    stop("`time_grid` must contain at least one non-missing time point.")
  }
  time_grid <- time_grid[!is.na(time_grid)]

  required_cols <- unique(c(
    outcome, covars, "hospital_block_id", "icu_arm",
    "time_block", "time_block2", weight_col
  ))
  missing_cols <- setdiff(required_cols, names(fit_df))
  if (length(missing_cols) > 0L) {
    stop("Missing required columns in `fit_df`: ",
         paste(missing_cols, collapse = ", "))
  }

  # Fit weighted pooled logistic model
  rhs <- paste(unique(covars), collapse = " + ")
  fml <- stats::as.formula(paste(outcome, "~", rhs))

  fit <- stats::glm(
    formula = fml,
    data = fit_df,
    family = stats::binomial(link = "logit"),
    weights = fit_df[[weight_col]]
  )

  # One baseline row per hospital_block_id, matching the original function
  min_t <- min(fit_df$time_block, na.rm = TRUE)

  base_df <- fit_df |>
    dplyr::filter(.data$time_block == min_t) |>
    dplyr::arrange(.data$hospital_block_id, .data$icu_arm) |>
    dplyr::distinct(.data$hospital_block_id, .keep_all = TRUE)

  if (nrow(base_df) == 0L) {
    stop("No baseline rows found at the minimum `time_block`.")
  }

  # Set treatment and time to zero to get each patient's baseline linear
  # predictor. This fast calculation requires additive treatment/time terms:
  # no treatment-by-time or other interactions involving these variables.
  base_df$icu_arm <- 0L
  base_df$time_block <- 0
  base_df$time_block2 <- 0

  eta0 <- as.numeric(stats::predict(fit, newdata = base_df, type = "link"))

  # Retrieve coefficients, treating aliased/unavailable coefficients as zero.
  coefs <- stats::coef(fit)
  get_coef <- function(name) {
    value <- coefs[name]
    if (length(value) == 0L || is.na(value)) 0 else unname(value)
  }

  beta_arm <- get_coef("icu_arm")
  beta_t1  <- get_coef("time_block")
  beta_t2  <- get_coef("time_block2")

  # Accumulate individual survival over the requested time intervals
  t_eff <- beta_t1 * time_grid + beta_t2 * time_grid^2

  surv_imc <- numeric(length(time_grid))
  surv_icu <- numeric(length(time_grid))

  s0 <- rep(1, length(eta0))
  s1 <- rep(1, length(eta0))

  for (j in seq_along(time_grid)) {
    s0 <- s0 * (1 - stats::plogis(eta0 + t_eff[j]))
    s1 <- s1 * (1 - stats::plogis(eta0 + beta_arm + t_eff[j]))

    surv_imc[j] <- mean(s0, na.rm = TRUE)
    surv_icu[j] <- mean(s1, na.rm = TRUE)
  }

  curves <- tibble::tibble(
    outcome = outcome,
    time_block = time_grid,
    surv_imc = surv_imc,
    surv_icu = surv_icu,
    risk_imc = 1 - surv_imc,
    risk_icu = 1 - surv_icu
  ) |>
    dplyr::mutate(
      rd_risk = risk_icu - risk_imc,
      rr_risk = dplyr::if_else(
        risk_imc > 0,
        risk_icu / risk_imc,
        NA_real_
      )
    )

  horizon_idx <- which.max(curves$time_block)
  horizon_row <- curves[horizon_idx, ]

  horizon_summary <- tibble::tibble(
    outcome = outcome,
    horizon_time_block = horizon_row$time_block,
    surv_imc = horizon_row$surv_imc,
    surv_icu = horizon_row$surv_icu,
    risk_imc = horizon_row$risk_imc,
    risk_icu = horizon_row$risk_icu,
    rd_risk = horizon_row$rd_risk,
    rr_risk = horizon_row$rr_risk
  )

  out <- list(
    horizon_summary = horizon_summary,
    curves = curves
  )

  if (keep_fit) {
    out$fit <- fit
  }

  out
}

#Audit the Sample Size for Each Model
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
    dropped_patients = raw_patients - kept_patients
  )
}

#This is sthe Specifications for the Pooled Hazard Models Horizon and Outcomes
outcome_specs <- tibble::tribble(
  ~outcome,                   ~horizon_hours,    ~df_name,
  "death_or_hospice_by_28d",  24L * 28L,         "df_28d",
  "death_28d",                24L * 28L,         "df_28d",
  "imv_death_7d",             24L * 7L,          "df_7d",
  "organ_support_7d",         24L * 7L,          "df_7d",
  "imv_death_48h",            48L,               "df_48h",
  "organ_support_48h",        48L,               "df_48h"
)

#'
##----Primary Approach Using Multiple Imputation with Chained Equations
#Point Estimates from 10 imputed datasets
#Boostrapping with Boot MI (~2 imputed datasets which each get a bootstrap replicate)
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

point_horizon_tbl_mice <- point_horizon_raw |>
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

point_curves_tbl_mice <- point_curves_raw |>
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
cc_audit_after_mice <- purrr::imap_dfr(mi_runs[[1]]$fits, function(fit, nm) {
  df_name <- outcome_specs$df_name[match(nm, outcome_specs$outcome)]
  audit_glm_complete_case(
    fit = fit,
    raw_df = mi_runs[[1]]$dfs[[df_name]],
    patient_col = "hospital_block_id",
    cluster_col = "hospital_block_id"
  ) |>
    dplyr::mutate(outcome = nm, .before = 1)
})

write_csv(point_horizon_tbl_mice, paste0(project_location, site, '_project_output/', site, '_point_horizon_tbl_mice.csv'))
write_csv(point_curves_tbl_mice, paste0(project_location, site, '_project_output/', site, '_point_curves_tbl_mice.csv'))
write_csv(cc_audit_after_mice, paste0(project_location, '/', site, '_project_output/complete_case_audit_mice.csv'))


#------------------------------------------------------------------
### Boostrapped Standard Errors and Confidence Intervals
#------------------------------------------------------------------
data.table::setDTthreads(1L)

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
  n_t <- length(t_eff)
  surv_imc <- numeric(n_t)
  surv_icu <- numeric(n_t)
  s0 <- rep(1, length(eta0))
  s1 <- rep(1, length(eta0))
  for (j in seq_along(t_eff)) {
    tj <- t_eff[j]

    s0 <- s0 * (1 - stats::plogis(eta0 + tj))
    s1 <- s1 * (1 - stats::plogis(eta0 + beta_arm + tj))
    surv_imc[j] <- mean(s0, na.rm = TRUE)
    surv_icu[j] <- mean(s1, na.rm = TRUE)
}

  risk_imc <- 1 - surv_imc
  risk_icu <- 1 - surv_icu

  tibble::tibble(
    outcome = outcome,
    horizon_time_block = max(time_grid),
    time_block = time_grid,
    surv_imc = surv_imc,
    surv_icu = surv_icu,
    risk_imc = risk_imc,
    risk_icu = risk_icu,
    rd_risk  = risk_icu - risk_imc,
    rr_risk  = dplyr::if_else(risk_imc > 0, risk_icu / risk_imc, NA_real_)
  )
}


# ------------------------------------------------------------------
# 2. One Boot-MI replicate function
# ------------------------------------------------------------------
log_dir <- file.path(project_location, "log")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
log_file <- file.path(log_dir, "boot_mi_progress.log")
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
      rr_risk  = dplyr::if_else(mean(risk_imc) > 0, mean(risk_icu) / mean(risk_imc), NA_real_),
      .by = c(outcome, time_block)
    )

  # Inside run_one_boot_mi(b), right before returning:
  cat(sprintf("[%s] finished boot %d\n", Sys.time(), b),
      file = log_file, append = TRUE)

  if (b == B_BOOT) {
  cat(sprintf("[%s] bootstrapping is finished\n", Sys.time()),
      file = log_file, append = TRUE)
}
  out
}

# ------------------------------------------------------------------
# 3. Execute in parallel with reproducible L'Ecuyer-CMRG streams
# ------------------------------------------------------------------
RNGkind("L'Ecuyer-CMRG")
set.seed(BOOT_SEED)
RNGkind("L'Ecuyer-CMRG")
seed <- 32284
set.seed(seed)

# Set Up Parallel Processing
max_workers <- as.integer(Sys.getenv("MAX_WORKERS", "6"))
available <- parallelly::availableCores()
n_workers <- min(max_workers, max(1L, available - 1L))

if (available <= 1L) {
  future::plan(future::sequential)
  n_workers <- 1L
} else {
  parallel_plan <- future::plan(future::multisession, workers = n_workers)
}

message(sprintf(
  "available_cores=%d | n_workers=%d | nbrOfWorkers=%d",
  available, n_workers, future::nbrOfWorkers()
))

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

# ------------------------------------------------------------------
# 4. Summarize bootstrap SEs & 95% CIs and join onto point estimates
# ------------------------------------------------------------------
boot_summary_curves <- boot_horizon_raw |>
  dplyr::summarise(
    B_ok = dplyr::n_distinct(boot_id),

    se_surv_imc = stats::sd(surv_imc, na.rm = TRUE),
    se_surv_icu = stats::sd(surv_icu, na.rm = TRUE),
    se_risk_imc = stats::sd(risk_imc, na.rm = TRUE),
    se_risk_icu = stats::sd(risk_icu, na.rm = TRUE),
    se_rd_risk  = stats::sd(rd_risk, na.rm = TRUE),
    se_log_rr   = stats::sd(
      log(rr_risk[is.finite(rr_risk) & rr_risk > 0]),
      na.rm = TRUE
    ),

    surv_imc_lci_pct = stats::quantile(surv_imc, 0.025, na.rm = TRUE, names = FALSE),
    surv_imc_uci_pct = stats::quantile(surv_imc, 0.975, na.rm = TRUE, names = FALSE),
    surv_icu_lci_pct = stats::quantile(surv_icu, 0.025, na.rm = TRUE, names = FALSE),
    surv_icu_uci_pct = stats::quantile(surv_icu, 0.975, na.rm = TRUE, names = FALSE),
    risk_imc_lci_pct = stats::quantile(risk_imc, 0.025, na.rm = TRUE, names = FALSE),
    risk_imc_uci_pct = stats::quantile(risk_imc, 0.975, na.rm = TRUE, names = FALSE),
    risk_icu_lci_pct = stats::quantile(risk_icu, 0.025, na.rm = TRUE, names = FALSE),
    risk_icu_uci_pct = stats::quantile(risk_icu, 0.975, na.rm = TRUE, names = FALSE),
    rd_lci_pct = stats::quantile(rd_risk, 0.025, na.rm = TRUE, names = FALSE),
    rd_uci_pct = stats::quantile(rd_risk, 0.975, na.rm = TRUE, names = FALSE),
    rr_lci_pct = stats::quantile(rr_risk, 0.025, na.rm = TRUE, names = FALSE),
    rr_uci_pct = stats::quantile(rr_risk, 0.975, na.rm = TRUE, names = FALSE),
    .by = c(outcome, time_block)
  )

final_time_block_risks <- point_curves_tbl_mice |>
  dplyr::left_join(
    boot_summary_curves,
    by = c("outcome", "time_block")
  )

out_dir <- file.path(project_location, paste0(site, "_project_output"))

saveRDS(
  boot_horizon_raw,
  file.path(out_dir, paste0(site, "_boot_mi_raw.rds"))
)

readr::write_csv(
  final_time_block_risks,
  file.path(out_dir, paste0(site, "_final_curves_boot_mi.csv"))
)

final_horizon_boot_mi <- final_time_block_risks |>
  dplyr::filter(time_block == max(time_block), .by = outcome)

readr::write_csv(
  final_horizon_boot_mi,
  file.path(out_dir, paste0(site, "_final_horizon_boot_mi.csv"))
)
#'
##----SENSITIVITY APPROACH-Commplete Cases_____________________________________

# Run to Get Point estimates (Later will Need to Boostrap for Standard Errors)
outcome_dfs <- prepare_outcome_slices(analytic_df)
point_runs <- purrr::pmap(outcome_specs, function(outcome, horizon_hours, df_name) {
  fit_df <- outcome_dfs[[df_name]]
  time_grid <- sort(unique(fit_df$time_block))
  time_grid <- time_grid[time_grid <= horizon_hours]

  fit_discrete_hazard_gcomp(
    fit_df = fit_df,
    outcome = outcome,
    covars = covariates,
    time_grid = time_grid,
    weight_col = "trimmed_block_ipcw",
    keep_fit=T
  )
}) |>
  rlang::set_names(outcome_specs$outcome)

point_horizon_tbl_comp_case <- purrr::map_dfr(point_runs, "horizon_summary")
point_curves_tbl_comp_case  <- purrr::map_dfr(point_runs, "curves")
point_fits_comp_case <- purrr::map(point_runs, "fit")

write_csv(point_horizon_tbl_comp_case, paste0(project_location, site, '_project_output/', site, '_point_horizon_tbl_comp_case.csv'))
write_csv(point_curves_tbl_comp_case, paste0(project_location, site, '_project_output/', site, '_point_curves_tbl_comp_case.csv'))

cc_audit_complete_cases <- purrr::imap_dfr(point_fits_comp_case, function(fit, nm) {
  df_name <- outcome_specs$df_name[match(nm, outcome_specs$outcome)]
  audit_glm_complete_case(
    fit = fit,
    raw_df = outcome_dfs[[df_name]],
    patient_col = "hospital_block_id",   # swap to patient_id if you have a separate column
    cluster_col = "hospital_block_id"
  ) |>
    dplyr::mutate(outcome = nm, .before = 1)
})


write_csv(cc_audit_complete_cases, paste0(project_location, '/', site, '_project_output/complete_case_audit.csv'))

# ---- Bootstrap complete-case sensitivity analysis ---------------------------

patient_col <- "hospital_block_id"

# Sample patient clusters with replacement. Give each draw a new ID so repeated
# draws of the same original patient remain distinct in the bootstrap sample.
resample_clusters <- function(df, patient_col) {
  ids <- unique(df[[patient_col]])
  sampled_ids <- sample(ids, size = length(ids), replace = TRUE)

  purrr::map2_dfr(sampled_ids, seq_along(sampled_ids), function(id, draw) {
    out <- df[df[[patient_col]] == id, , drop = FALSE]
    out[[patient_col]] <- paste0("boot_", draw)
    out
  })
}

log_dir <- file.path(project_location, "log")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
log_file <- file.path(log_dir, "boot_progress_complete_case.log")
unlink(log_file)

run_cc_bootstrap <- function(b) {
  Sys.setenv(
  OPENBLAS_NUM_THREADS = "1",
  OMP_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1"
)
  data.table::setDTthreads(1L)
    cat(sprintf("[%s] started boot %d\n", Sys.time(), b),
      file = log_file, append = TRUE)
  tryCatch({
    boot_df <- resample_clusters(analytic_df, patient_col)
    boot_outcome_dfs <- prepare_outcome_slices(boot_df)

    purrr::pmap_dfr(
      outcome_specs,
      function(outcome, horizon_hours, df_name) {
        fit_df <- boot_outcome_dfs[[df_name]]
        time_grid <- sort(unique(fit_df$time_block))
        time_grid <- time_grid[time_grid <= horizon_hours]

        result <- fit_discrete_hazard_gcomp(
          fit_df = fit_df,
          outcome = outcome,
          covars = covariates,
          time_grid = time_grid,
          weight_col = "trimmed_block_ipcw",
          keep_fit = FALSE
        )

        result$horizon_summary
      }
    ) |>
      dplyr::mutate(boot = b, .before = 1)

         cat(sprintf("[%s] finished boot %d\n", Sys.time(), b),
        file = log_file, append = TRUE)

    result
  }, error = function(e) {
    message(sprintf(
      "Complete-case bootstrap replicate %d failed: %s",
      b, conditionMessage(e)
    ))
    NULL
  })
}

# Use the parallel plan you configured earlier. Do not reset it to sequential
# until future_lapply() has returned.
boot_cc_list <- future.apply::future_lapply(
  X = seq_len(B_BOOT),
  FUN = run_cc_bootstrap,
  future.seed = TRUE
)

boot_cc_results <- dplyr::bind_rows(boot_cc_list)

boot_cc_ci <- boot_cc_results |>
  dplyr::group_by(outcome) |>
  dplyr::summarise(
    B_ok = dplyr::n_distinct(boot),
    surv_imc_lci = quantile(surv_imc, 0.025, na.rm = TRUE),
    surv_imc_uci = quantile(surv_imc, 0.975, na.rm = TRUE),
    surv_icu_lci = quantile(surv_icu, 0.025, na.rm = TRUE),
    surv_icu_uci = quantile(surv_icu, 0.975, na.rm = TRUE),
    risk_imc_lci = quantile(risk_imc, 0.025, na.rm = TRUE),
    risk_imc_uci = quantile(risk_imc, 0.975, na.rm = TRUE),
    risk_icu_lci = quantile(risk_icu, 0.025, na.rm = TRUE),
    risk_icu_uci = quantile(risk_icu, 0.975, na.rm = TRUE),
    rd_risk_lci = quantile(rd_risk, 0.025, na.rm = TRUE),
    rd_risk_uci = quantile(rd_risk, 0.975, na.rm = TRUE),
    rr_risk_lci = quantile(rr_risk, 0.025, na.rm = TRUE),
    rr_risk_uci = quantile(rr_risk, 0.975, na.rm = TRUE),
    .groups = "drop"
  )

final_cc_horizon <- point_horizon_tbl_comp_case |>
  dplyr::left_join(boot_cc_ci, by = "outcome")

out_dir <- file.path(project_location, paste0(site, "_project_output"))
readr::write_csv(
  boot_cc_results,
  file.path(out_dir, "boot_ci_results_complete_case.csv")
)
readr::write_csv(
  final_cc_horizon,
  file.path(out_dir, paste0(site, "_complete_case_horizon_boot_ci.csv"))
)

#SAVE ANALYTIC DATSET
write_csv(analytic_df, paste0(project_location, '/private_tables/analyzed_df.csv'))

future::plan(future::sequential)

#Turn Data Table Threads Back to Default
data.table::setDTthreads(0L)


#Close Log File
cat(sprintf("[%s] Analysis finished\n", Sys.time()),
    file = run_log_file, append = TRUE)

