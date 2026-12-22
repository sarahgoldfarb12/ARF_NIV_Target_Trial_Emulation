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
                  "mice"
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

outcome_dfs <- prepare_outcome_slices(analytic_df)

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
    keep_fit=FALSE
) {

  #Build Model Formula
  rhs <- paste(unique(covars), collapse = " + ")
  fml <- stats::as.formula(paste0(outcome, " ~ ", rhs))

  fit <- stats::glm(
    formula = fml,
    data = fit_df,
    family = stats::binomial(link = "logit"),
    weights = fit_df[[weight_col]]
  )

  # 2. Standardized g-computation survival & cumulative risk curves
  base_df <- fit_df |>
    dplyr::filter(time_block == min(time_block, na.rm = TRUE)) |>
    dplyr::arrange(hospital_block_id, icu_arm) |>
    dplyr::distinct(hospital_block_id, .keep_all = TRUE) |>
    dplyr::select(dplyr::all_of(unique(c(covars, "hospital_block_id", weight_col)))) |>
    dplyr::select(-dplyr::any_of(c("icu_arm", "time_block", "time_block2", weight_col)))

  grid <- tidyr::crossing(
    base_df,
    time_block = sort(unique(time_grid))
  ) |>
    dplyr::mutate(time_block2 = time_block^2)

  h0 <- stats::predict(fit, newdata = dplyr::mutate(grid, icu_arm = 0L), type = "response")
  h1 <- stats::predict(fit, newdata = dplyr::mutate(grid, icu_arm = 1L), type = "response")

  curves <- grid |>
    dplyr::mutate(
      outcome = outcome,
      h0 = h0,
      h1 = h1
    ) |>
    dplyr::arrange(hospital_block_id, time_block) |>
    dplyr::mutate(
      s0_i = cumprod(1 - h0),
      s1_i = cumprod(1 - h1),
      .by = hospital_block_id
    ) |>
    dplyr::summarise(
      outcome = dplyr::first(outcome),
      surv_imc = mean(s0_i, na.rm = TRUE),
      surv_icu = mean(s1_i, na.rm = TRUE),
      risk_imc = 1 - surv_imc,
      risk_icu = 1 - surv_icu,
      rd_risk = risk_icu - risk_imc,
      rr_risk = risk_icu / risk_imc,
      .by = c(outcome, time_block)
    )

  horizon_t <- max(curves$time_block)
  horizon_row <- curves |> dplyr::filter(time_block == horizon_t)

  horizon_summary <- tibble::tibble(
    outcome = outcome,
    horizon_time_block = horizon_t,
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

outcome_specs <- tibble::tribble(
  ~outcome,                   ~horizon_hours,    ~df_name,
  "death_or_hospice_by_28d",  24L * 28L,         "df_28d",
  "death_28d",                24L * 28L,         "df_28d",
  "imv_death_7d",             24L * 7L,          "df_7d",
  "organ_support_7d",         24L * 7L,          "df_7d",
  "imv_death_48h",            48L,               "df_48h",
  "organ_support_48h",        48L,               "df_48h"
)

# Run to Get Point estimates (Later will Need to Boostrap for Standard Errors)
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

cc_audit_complete_cases <- purrr::imap_dfr(point_fits, function(fit, nm) {
  df_name <- outcome_specs$df_name[match(nm, outcome_specs$outcome)]
  audit_glm_complete_case(
    fit = fit,
    raw_df = outcome_dfs[[df_name]],
    patient_col = "hospital_block_id",   # swap to patient_id if you have a separate column
    cluster_col = "hospital_block_id"
  ) |>
    dplyr::mutate(outcome = nm, .before = 1)
})



outcome_formula <- stats::reformulate(
  termlabels = covariates,
  response = "death_or_hospice_by_28d" #This is at the Block Level, those discharged alive and not to hospice before day 28 are assumed alive at day 28 and get 0 (never have event)
)

#Run Each Model
message("Outcome model training started at ", format(Sys.time(), "%H:%M:%S"))
timing <- system.time({
  outcome_fit <- glm(
    formula = outcome_formula,
    data = analytic_df,
    weights = analytic_df$trimmed_block_ipcw,
    family = binomial(link = "logit"), 
    na.action = na.exclude #Complete Case Outcome Model as Primary Approach
  )
})
message(sprintf("Outcome model training finished in %.2f minutes.", timing[["elapsed"]] / 60))


#Predict the probability of death/hospice for a given clone during a given period
#Do wee need to do this Using G-Computation (marginalization)?
# See: Noah Greifer: https://ngreifer.github.io/WeightIt/articles/estimating-effects.html
# Use avg_comparisons from marginaleffects packagep <- predictions
# Justification for Using Fixed Weights with SuperLeaner and then bootstrap: PMID28219110


#Need a Grid of Baseline Variables for ICU arm1 and ICU arm0 across every time_block and time_block2...
baseline_df <- analytic_df |>
  filter(time_block == min(time_block)) |>
  distinct(hospital_block_id, .keep_all = TRUE) |>
  select(all_of(c(covariates, 'hospital_block_id', 'trimmed_block_ipcw'))) 


gcomp_grid <- datagrid(
  newdata = baseline_df,
  icu_arm = c(0, 1),
  time_block = sort(unique(analytic_df$time_block)),
  time_block2 = NaN,
  grid_type = "counterfactual"
) |>
  mutate(time_block2 = time_block^2)

  # 3. Predict conditional hazards h_i(t) using marginaleffects::predictions()
# (vcov = FALSE speeds up computation; use a cluster bootstrap for valid CIs)
hazard_preds <- predictions(
  outcome_fit,
  newdata = gcomp_grid,
  type = "response",
  vcov = FALSE
)

# 4. Compute individual survival S_i(t), then average cumulative risk across baseline patients
cum_risk <- hazard_preds |>
    arrange(hospital_block_id, icu_arm, time_block) |>
    mutate(
      surv_i = cumprod(1 - estimate),
      risk_i = 1 - surv_i,
      .by = c(hospital_block_id, icu_arm)
    ) |>
    summarise(
      risk = mean(risk_i, na.rm = TRUE), #Does this have to be a weighted mean?
      surv = mean(surv_i, na.rm = TRUE),
      .by = c(icu_arm, time_block)
    )

  cum_risk_weighted <- hazard_preds |>
    arrange(hospital_block_id, icu_arm, time_block) |>
    mutate(
      surv_i = cumprod(1 - estimate),
      risk_i = 1 - surv_i,
      .by = c(hospital_block_id, icu_arm)
    ) |>
    summarise(
      risk = weighted.mean(risk_i, na.rm = TRUE, w=trimmed_block_ipcw), #Does this have to be a weighted mean?
      surv = weighted.mean(surv_i, na.rm = TRUE, w=trimmed_block_ipcw),
      .by = c(icu_arm, time_block)
    )

    'standardized_contrast <- function(fit, data, clone_var = "clone") {
  dE <- data; dN <- data
  dE[[clone_var]] <- factor("E", levels = levels(data[[clone_var]]))
  dN[[clone_var]] <- factor("N", levels = levels(data[[clone_var]]))
  pred_E <- predict(fit, newdata = dE, type = "response")
  pred_N <- predict(fit, newdata = dN, type = "response")
  c(E = weighted.mean(pred_E, w = data$IPCW, na.rm = TRUE),
    N = weighted.mean(pred_N, w = data$IPCW, na.rm = TRUE))
}'

# 5. Get end-of-follow-up risk difference (Arm 1 vs Arm 0)
final_risk <- cum_risk_weighted |>
  filter(time_block == max(time_block))

risk_0 <- final_risk$risk[final_risk$icu_arm == 0]
risk_1 <- final_risk$risk[final_risk$icu_arm == 1]

risk_diff <- risk_1 - risk_0
rr <- risk_1 / risk_0

print(risk_diff)
print(rr)

# Clean summary table of the contrast
contrast_summary <- data.frame(
  time_block = max(final_risk$time_block, na.rm = TRUE),
  risk_arm_1 = risk_1,
  risk_arm_0 = risk_0,
  risk_diff = risk_diff,
  risk_ratio = rr
)


write_csv(analytic_df, paste0(project_location, '/private_tables/analyzed_df.csv'))
write_csv(contrast_summary, paste0(project_location, '/', site, '_project_output/contrast_summary.csv'))


#Estimate the overall probability of death/hospice during a given period and the overall probability of discharge (alive) during the given period
cum_incidence_tab <- analytic_df %>%
  dplyr::group_by(icu_arm, time_block) %>%
  dplyr::summarise(
    # Overall prob of death/hospice
    block_prob_death_hospice =
      sum(trimmed_block_ipcw * p_hat, na.rm=T) / sum(trimmed_block_ipcw, na.rm=T),
    # Overall prob of discharge (alive); NOTE: this is simply a proportion because we don't know the individual's prob. of alive discharge at 
    # any given period (our glm is binary)
    block_prob_live_discharge =
      sum(trimmed_block_ipcw * live_discharge, na.rm=T) / sum(trimmed_block_ipcw, na.rm=T),
    .groups = "drop"
  ) %>%
  dplyr::arrange(icu_arm, time_block)

#Estimate the probability of still being alive and hospitalized through a given period
cum_incidence_tab <- cum_incidence_tab %>% 
  dplyr::group_by(icu_arm) %>%
  dplyr::arrange(time_block, .by_group = TRUE) %>%
  dplyr::mutate(
    block_prob_remain_in_last_riskset = 1 - block_prob_death_hospice - block_prob_live_discharge, 
    block_prob_remain_thru_current_riskset = dplyr::lag(cumprod(block_prob_remain_in_last_riskset), default = 1) 
  ) %>%
  dplyr::ungroup() 

#Estimate cumulative incidence throughout study follow-up
cum_incidence_tab <- cum_incidence_tab %>% 
  dplyr::group_by(icu_arm) %>%   
  dplyr::arrange(time_block, .by_group = TRUE) %>%
  dplyr::mutate(
    incidence = block_prob_remain_thru_current_riskset * block_prob_death_hospice * 100,
    cum_incidence = round(cumsum(incidence), 6) 
  ) %>%
  dplyr::ungroup() 
  
#Pull cumulative incidence at day 28
cum_incidence_day28 <- cum_incidence_tab %>%
  dplyr::filter(time_block == 672) %>%
  dplyr::select(icu_arm, cum_incidence)

## ----Prepare bootstrapping for confidence interval----------------------------

#Random seed and repetition count
set.seed(3953)
B <- 500

#Modularize the bootstrapped reptitions
estimate_day28 <- function(analytic_df) {
  
  outcome_fit <- glm(
    formula = outcome_formula,
    data = analytic_df,
    weights = trimmed_block_ipcw,
    family = binomial(link = "logit"),
    na.action = na.exclude #Complete Case Outcome Model as Primary Approach

  )
  
  #Predict the probability of death/hospice for a given clone during a given period
  analytic_df$p_hat <- predict(
    outcome_fit,
    newdata = analytic_df,
    type = "response"
  )
  
  #Estimate the overall probability of death/hospice during a given period
  cum_incidence_tab <- analytic_df %>% 
    dplyr::group_by(icu_arm, time_block) %>% 
    dplyr::summarise(
      block_prob_death_hospice = (sum(trimmed_block_ipcw * p_hat, na.rm=T) / sum(trimmed_block_ipcw, na.rm=T)),
      .groups = "drop"
    ) %>% 
    dplyr::arrange(icu_arm, time_block)
  
  #Estimate the probability of death/hospice and discharge alive during each period
  cum_incidence_tab <- analytic_df %>%
    dplyr::group_by(icu_arm, time_block) %>%
    dplyr::summarise(
      block_prob_death_hospice =
        sum(trimmed_block_ipcw * p_hat, na.rm=T) / sum(trimmed_block_ipcw, na.rm=T),
      
      block_prob_live_discharge =
        sum(trimmed_block_ipcw * live_discharge, na.rm=T) / sum(trimmed_block_ipcw, na.rm=T),
      
      .groups = "drop"
    ) %>%
    dplyr::arrange(icu_arm, time_block)
  
  #Estimate the probability of still being alive and hospitalized through a given period
  cum_incidence_tab <- cum_incidence_tab %>% 
    dplyr::group_by(icu_arm) %>%
    dplyr::arrange(time_block, .by_group = TRUE) %>%
    dplyr::mutate(
      block_prob_remain_in_last_riskset =
        1 - block_prob_death_hospice - block_prob_live_discharge,
      
      block_prob_remain_thru_current_riskset =
        dplyr::lag(
          cumprod(block_prob_remain_in_last_riskset),
          default = 1
        )
    ) %>%
    dplyr::ungroup()
  
  #Estimate cumulative incidence throughout study follow-up
  cum_incidence_tab <- cum_incidence_tab %>% 
    dplyr::group_by(icu_arm) %>%   
    dplyr::arrange(time_block, .by_group = TRUE) %>%
    dplyr::mutate(
      incidence =
        block_prob_remain_thru_current_riskset *
        block_prob_death_hospice * 100,
      
      cum_incidence = round(cumsum(incidence), 6)
    ) %>%
    dplyr::ungroup()
  
  #Pull cumulative incidence at day 28
  cum_incidence_day28 <- cum_incidence_tab %>%
    dplyr::filter(time_block == 672) %>%
    dplyr::select(icu_arm, cum_incidence)
  
  return(cum_incidence_day28)
}

#Create a copy of the source
analytic_df_boot <- analytic_df

rows_by_id <- split(
  seq_len(nrow(analytic_df_boot)),
  analytic_df_boot$hospital_block_id
)


#Get the unique encounter IDs
ids <- names(rows_by_id)

#Create an empty results table
boot_results <- data.frame(
  repetition = seq_len(B),
  imc_cum_incidence_pct = NA_real_,
  icu_cum_incidence_pct = NA_real_,
  rd_pct = NA_real_
)

## ----Bootstrapping for confidence interval------------------------------------

message(
  "Bootstrap started at ",
  format(Sys.time(), "%H:%M:%S"),
  " for ", B, " samples"
)

timing <- system.time({
  # A while loop that automatically skips a failed glm refit with a time limit of 
  # 70 hours (exits loop and then save results in case session terminates while the 
  # loop is still running [though it shouldnt take this long?])
  b <- 0L
  deadline <- Sys.time() + 70 * 3600
  
  while (b < B && Sys.time() < deadline) {
    b <- b + 1L
    
    message("Bootstrap ", b, " of ", B)
    
    # Sample patients with replacement
    sampled_ids <- sample(
      ids,
      size = length(ids),
      replace = TRUE
    )
    
    # Get their row numbers
    sampled_rows <- unlist(
      rows_by_id[sampled_ids],
      use.names = FALSE
    )
    
    # Create this bootstrap dataset
    boot_df <- analytic_df_boot[sampled_rows, , drop = FALSE]
    
    # Refit and calculate cumulative incidence using your code
    result <- try(estimate_day28(boot_df), silent = TRUE)
    if (inherits(result, "try-error")) {
      message("Skipping failed bootstrap ", b)
      next
    }
    
    # Store each arm's 28-day risk
    boot_results$imc_cum_incidence_pct[b] <- result$cum_incidence[result$icu_arm == 0]
    
    boot_results$icu_cum_incidence_pct[b] <- result$cum_incidence[result$icu_arm == 1]
   
    # Store ICU minus IMC risk difference
    boot_results$rd_pct[b] <-
      boot_results$icu_cum_incidence_pct[b] - boot_results$imc_cum_incidence_pct[b]
  }
})

message(sprintf(
  "Bootstrap finished in %.2f minutes.",
  timing[["elapsed"]] / 60
))

#Show all bootstrap estimates
print(boot_results)

write_csv(
  boot_results,
  paste0(project_location, '/', site, "_project_output/outcome_bootstrap_results.csv"))

#Bootstrap risk CI 95%  
sapply(
  boot_results[c(
    "imc_cum_incidence_pct",
    "icu_cum_incidence_pct",
    "rd_pct"
  )],
  quantile,
  probs = c(0.025, 0.975),
  na.rm = TRUE
)