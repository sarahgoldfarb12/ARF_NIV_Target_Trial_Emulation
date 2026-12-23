#' ---

#' title: "IMC_ICU_ARF_TargetTrialEmulation_Analysis"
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
                  "comorbidity",
                  "WeightIt",
                  "future",
                  "ranger",
                  "lightgbm",
                  "polspline",
                  "cobalt"
                  )
    install_if_missing <- function(package) {
      if (!require(package, character.only = TRUE)) {
        install.packages(package, dependencies = TRUE)
        library(package, character.only = TRUE)
      }
    }
    
    sapply(packages, install_if_missing)
    rm(packages, install_if_missing)

  if (!requireNamespace("tlverse", quietly = TRUE)) {
    if (!requireNamespace("devtools", quietly = TRUE)) {
      install.packages("devtools")
    } 
    devtools::install_github("tlverse/tlverse")
   }

  library(tlverse)
  library(sl3)
##--- 

##-----Specific Xgboost Version-------------------------------------------------
# ----- Version-Adaptive Specific XGBoost Setup --------------------------------
    target_xgb_ver <- "1.7.11.1"
    r_ver <- as.character(getRversion())
    
    xgb_lib <- path.expand(file.path("~/R-libs", paste0("R-", r_ver, "-xgb17")))
    dir.create(xgb_lib, recursive = TRUE, showWarnings = FALSE)
    .libPaths(c(xgb_lib, .libPaths()))
    
    #Check existing installation directly
    has_required_version <- file.exists(
      file.path(xgb_lib, "xgboost", "DESCRIPTION")
    ) && packageVersion("xgboost", lib.loc = xgb_lib) == target_xgb_ver
    
    #Install only if the required version is unavailable
    if (!has_required_version) {
      
      if (!requireNamespace("remotes", quietly = TRUE)) {
        install.packages("remotes", lib = xgb_lib, repos = "https://cloud.r-project.org")
      }
      
      remotes::install_version(
        "xgboost",
        version = target_xgb_ver,
        lib = xgb_lib,
        repos = "https://cloud.r-project.org",
        dependencies = TRUE,
        upgrade = "never"
      )
    }
    
    #Load and verify
    library(xgboost, lib.loc = xgb_lib)
    stopifnot(getNamespaceVersion("xgboost") == target_xgb_ver)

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
}

#' 
#' #Analytic Plan
#' - Primary Approach: Clone Censor Weighting Using Super Learner to Calculate Censoring Weights Based on Pre Triage Trajectory
## ----Format Assembled DF for Clone Censor Weighting---------------------------
final_cohort <- as.data.table(raw_dfs$no_pandemic_one_encounter_per_patient) 
prior_admits <- as.data.table(raw_dfs$hospital_block_key) |>
   filter(dplyr::row_number()==1, .by=hospital_block_id) |>
   select(hospital_block_id, prior_1yr_admissions)

censor_df <- as.data.table(raw_dfs$assembled_df) %>% 
  #Bring in Needed Data from Final Cohort 
  left_join(
    final_cohort %>% select(-c(patient_id, first_trach_dttm, t_0, first_imv_dttm, first_vasoactive_time, first_vasoactive_name, first_vasoactive_dose,
                               first_vasoactive_unit, first_crrt_mode, first_crrt_dttm))
  ) |>
  left_join(
    prior_admits, by="hospital_block_id") |>
  mutate(
    out_of_ed = fifelse(unit_location != 'ed' & !is.na(unit_location), 1, 0L),
    is_first_non_ed = as.integer(dplyr::row_number() == which(out_of_ed == 1)[1]),
    last_block_was_ed = fifelse(
      last(unit_location[!is.na(unit_location)]) == "ed", 1L, NA_real_),
    in_ed_at_24hours = fifelse(unit_location=='ed' & time_block>=24, 1L, 0L),
    first_icu_indication=coalesce(first_imv_dttm, first_vasoactive_dttm), #For Purposes of this Analysis Assume This is Just Vasopressors and IMV
    #Identify Patients That Develop an ICU Indication While Still in ED (IMV, Vasopressors)
    icu_indication_censor=fifelse(
      out_of_ed==0L & first_icu_indication<=block_end & 
        first_icu_indication<=time_to_treatment, 1L, NA_real_ #NOte time_to_treatment here is ED triage time
    ),
    temp=fifelse(icu_indication_censor==1L & time_block<=24, time_block, NA_real_),
    icu_indication_censor_block=ifelse(is.finite(min(temp, na.rm = TRUE)), min(temp, na.rm = TRUE), NA_real_),
    icu_indication_in_ed=fifelse((!is.na(icu_indication_censor_block) & icu_indication_censor_block<=24), 1L, 0L, 0L),
    .by = hospital_block_id
  ) |>
  tidytable::fill(triage_location, in_ed_at_24hours, icu_indication_in_ed, last_block_was_ed, .direction=c('downup'), .by = hospital_block_id) |>
  mutate(
    #Possible Outcomes from ED: Still in ED at Hour 24, In ICU at end Hour 24, In IMC at Hour 24, Developed an ICU indication in ED, Died in ED
    triage_outcome=fcase(
      in_ed_at_24hours==1, 'In ED at 24 Hours',
      icu_indication_in_ed==1, 'ICU indication in ED',
      last_block_was_ed==1 & max(time_block)<24, 'Left ED/Hospital Within 24 Hours',
      in_ed_at_24hours==0 & triage_location=='icu', 'In ICU at 24 Hours',
      in_ed_at_24hours==0 & triage_location=='stepdown', 'In IMC at 24 Hours',
      in_ed_at_24hours==0 & triage_location=='ward', 'In Ward at 24 Hours'),
    #Identify Which Block This Outcome Occurred In
    triage_block=fcase(
      in_ed_at_24hours==1 & icu_indication_in_ed==0, 24,
      icu_indication_in_ed==1, icu_indication_censor_block,
      is_first_non_ed==1, time_block),
      .by = hospital_block_id
    ) |>
  tidytable::fill(triage_location, in_ed_at_24hours, triage_outcome, triage_block, .direction=c('downup'), .by = hospital_block_id) |>
  select(-temp) 

## ----Define Baseline Variables for Outcome Analysis-------
## ----Need to Define the Baseline Versions of the Time Varying Variables
baseline_vars <- c(
 #Code status and respiratory device
  "code_status_category", 
  "device_category",     
  
  #Vitals
  "avg_temp", 
  "avg_map",  
  "avg_hr",   
  "avg_rr",
  
  #Labs 
  "avg_sodium",    
  "avg_potassium", 
  "avg_wbc",       
  "avg_bicarb",    
  "avg_lactate_raw",   
  "avg_lactate",   
  "avg_pco2_raw",     
  "avg_pco2",
  "avg_ph_raw",       
  "avg_ph",
  "avg_sf_raw",
  "avg_sf",       
  "avg_pf_raw",
  "avg_pf",        
  
  #SOFA
  "sofa_brain",      
  "sofa_liver",      
  "sofa_coagulation", 
  "sofa_kidney",      
  
  #Medication
  "antihypertensive_drip", 
  "naloxone"
)

baselines <- censor_df |>
  filter(time_block == 0) |>
  select(all_of("hospital_block_id"), all_of(baseline_vars)) |>
  distinct(hospital_block_id, .keep_all = TRUE) |>
  rename_with(~ paste0(.x, "_baseline"), all_of(baseline_vars))

censor_df <- censor_df |>
  left_join(baselines, by = "hospital_block_id") |>
  filter(time_block>=2) |>
  mutate(
    year=as.factor(year)
  )

## ----Faceted grids of covariate distributions --------------------------------

#Predictors
#These are the Covariates Outlined in the DAG
predictor_names <- c(
  #Fixed covariates
  "age", "year", "bmi", "albumin_baseline",
  "first_hospital_id", "first_hospital_type",
  "first_niv_device",
  "pulmonary_vasc", "renal_failure", "liver_disease", "metastatic_cancer", "lung_disease",
  "elixhauser_index", 
  
  #Time since baseline
  "time_block",
  
  #Code status and respiratory device
  "code_status_category", "code_status_category_lag1", "code_status_category_lag2",
  "device_category",      "device_category_lag1",      "device_category_lag2",
  
  #Vitals
  "avg_temp", "avg_temp_lag1", "avg_temp_lag2",
  "avg_map",  "avg_map_lag1",  "avg_map_lag2",
  "avg_hr",   "avg_hr_lag1",   "avg_hr_lag2",
  "avg_rr",   "avg_rr_lag1",   "avg_rr_lag2",
  
  #Labs 
  "avg_sodium",    "avg_sodium_lag1",    "avg_sodium_lag2", 
  "avg_potassium", "avg_potassium_lag1", "avg_potassium_lag2",
  "avg_wbc",       "avg_wbc_lag1",       "avg_wbc_lag2",
  "avg_bicarb",    "avg_bicarb_lag1",    "avg_bicarb_lag2",
  "avg_lactate",   "avg_lactate_lag1",   "avg_lactate_lag2",
  "avg_pco2",      "avg_pco2_lag1",      "avg_pco2_lag2",
  "avg_ph",        "avg_ph_lag1",        "avg_ph_lag2",
  "avg_sf_raw",    "avg_sf_raw_lag1",    "avg_sf_raw_lag2",
  "avg_pf",        "avg_pf_lag1",        "avg_pf_lag2", 
  
  #SOFA
  "sofa_brain",       "sofa_brain_lag1",       "sofa_brain_lag2",
  "sofa_liver",       "sofa_liver_lag1",       "sofa_liver_lag2",
  "sofa_coagulation", "sofa_coagulation_lag1", "sofa_coagulation_lag2",
  "sofa_kidney",      "sofa_kidney_lag1",      "sofa_kidney_lag2",
  
  #Medication
  "antihypertensive_drip", "antihypertensive_drip_lag1", "antihypertensive_drip_lag2")
  #"naloxone",              "naloxone_lag1",              "naloxone_lag2" #Only 7 Patients in Each Group; Will Exclude


#Define output directories
output_dir <- file.path(project_location, paste0(site, "_project_output"))
graph_dir <- file.path(output_dir, "graphs")

dir.create(graph_dir, recursive = TRUE, showWarnings = FALSE)

#All predictors except time block itself
covariates <- setdiff(predictor_names, "time_block")

#Fixed covariates
fixed_vars <- c(
  "age", "year", "bmi",
  "first_hospital_id", "first_hospital_type", "first_niv_device",
  "pulmonary_vasc", "renal_failure", "liver_disease",
  "metastatic_cancer", "lung_disease", "elixhauser_index"
)

#Continuous covariates including their lagged versions
continuous_vars <- covariates[
  sub("_lag[12]$", "", covariates) %in% c(
    "age", "bmi", "elixhauser_index",
    "avg_temp", "avg_map", "avg_hr", "avg_rr",
    "avg_sodium", "avg_potassium", "avg_wbc",
    "avg_bicarb", "avg_sf_raw"
  )
]

#Categorical covariates
categorical_vars <- setdiff(covariates, continuous_vars)

#Create a separate dataset for distribution checks
#Include all available patient-blocks through hour 24 before cloning
distribution_df <- censor_df %>%
  dplyr::ungroup() %>%
  dplyr::filter(time_block >= 2, time_block <= 24) %>%
  dplyr::select(patient_id, time_block, dplyr::all_of(covariates)) %>%
  dplyr::arrange(patient_id, time_block)

#Create empty lists for storing summary tables
continuous_tables <- list()
categorical_tables <- list()

#Save all distribution plots into one PDF
pdf(
  file.path(graph_dir, "covariate_distributions.pdf"),
  width = 14,
  height = 11
)

#Loop through all covariates
for (var in covariates) {
  
  #Extract current covariate
  temp_df <- distribution_df %>%
    dplyr::transmute(
      patient_id,
      period = as.character(time_block),
      value = .data[[var]]
    )
  
  #Overall distribution
  #Fixed covariates: one observation per patient
  #Varying covariates: all patient-blocks
  overall_df <- temp_df
  
  if (var %in% fixed_vars) {
    overall_df <- overall_df %>%
      dplyr::distinct(patient_id, .keep_all = TRUE)
  }
  
  overall_df <- overall_df %>%
    dplyr::mutate(period = "Overall")
  
  #Combine overall and block-specific observations
  temp_df <- dplyr::bind_rows(overall_df, temp_df) %>%
    dplyr::mutate(
      period = factor(
        period,
        levels = c("Overall", as.character(seq(2, 24, 2)))
      )
    )
  
  #Continuous covariates
  if (var %in% continuous_vars) {
    
    #Summary statistics
    continuous_tables[[var]] <- temp_df %>%
      dplyr::group_by(period) %>%
      dplyr::summarise(
        covariate = var,
        total_n = dplyr::n(),
        missing_n = sum(is.na(value)),
        missing_pct = round(mean(is.na(value)) * 100, 2),
        mean = round(mean(value, na.rm = TRUE), 2),
        sd = round(sd(value, na.rm = TRUE), 2),
        min = round(quantile(value, 0, na.rm = TRUE), 2),
        q1 = round(quantile(value, 0.25, na.rm = TRUE), 2),
        median = round(median(value, na.rm = TRUE), 2),
        q3 = round(quantile(value, 0.75, na.rm = TRUE), 2),
        max = round(quantile(value, 1, na.rm = TRUE), 2),
        .groups = "drop"
      )
    
    #Histogram showing percentage of nonmissing observations
    plot_df <- temp_df %>%
      dplyr::group_by(period) %>%
      dplyr::mutate(
        plot_weight = 100 / max(1, sum(!is.na(value)))
      ) %>%
      dplyr::ungroup()
    
    p <- ggplot(plot_df, aes(x = value, weight = plot_weight)) +
      geom_histogram(
        bins = 30,
        fill = "steelblue",
        color = "white",
        na.rm = TRUE
      ) +
      facet_wrap(~period, ncol = 4, drop = FALSE) +
      labs(
        title = paste("Distribution of", var),
        x = var,
        y = "Percentage (%)"
      ) +
      theme_bw()
    
  } else {
    
    #Categorical covariates
    #Include missing values as a separate category
    categorical_tables[[var]] <- temp_df %>%
      dplyr::mutate(
        category = dplyr::coalesce(as.character(value), "Missing")
      ) %>%
      dplyr::count(period, category, name = "n") %>%
      dplyr::group_by(period) %>%
      dplyr::mutate(
        covariate = var,
        total_n = sum(n),
        pct = round(100 * n / total_n, 2)
      ) %>%
      dplyr::ungroup()
    
    #Bar plot showing percentage of each category
    p <- ggplot(
      categorical_tables[[var]],
      aes(x = category, y = pct)
    ) +
      geom_col(fill = "steelblue") +
      facet_wrap(~period, ncol = 4, drop = FALSE) +
      labs(
        title = paste("Distribution of", var),
        x = var,
        y = "Percentage (%)"
      ) +
      theme_bw() +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1)
      )
  }
  
  print(p)
}

dev.off()

#Combine continuous covariate summary tables
continuous_distribution <- dplyr::bind_rows(continuous_tables) %>%
  dplyr::relocate(covariate, period)

#Combine categorical covariate summary tables
categorical_distribution <- dplyr::bind_rows(categorical_tables) %>%
  dplyr::relocate(covariate, period, category, total_n, n, pct)

#Save summary tables
readr::write_csv(
  continuous_distribution,
  file.path(output_dir, "continuous_covariate_distributions.csv")
)

readr::write_csv(
  categorical_distribution,
  file.path(output_dir, "categorical_covariate_distributions.csv")
)

## ----End Faceted grids of covariate distributions ----------------------------


## ----Create Cloned Datasets---------------------------

clone0 <- copy(censor_df)[, icu_arm:=0]
clone1 <- copy(censor_df)[, icu_arm:=1]

# Check the number of clones in each arm
temp0 <- length(clone0$time_block[which(clone0$time_block==2)])
temp1 <- length(clone1$time_block[which(clone1$time_block==2)])

n_events0 <- clone0 %>%
  summarise(n_events = sum(death_or_hospice_by_28d == 1, na.rm = TRUE), 
            .by = hospital_block_id)
n_events1 <- clone1 %>%
  summarise(n_events = sum(death_or_hospice_by_28d == 1, na.rm = TRUE), 
            .by = hospital_block_id)


#Keep Track of Clone Data for Diagnostics
clone_diagnostics <- data.frame(
  clone = c('clone0', 'clone1'),
  description = c('Not ICU', 'ICU'),
  n_clones_prior_censoring = c(temp0, temp1),
  n_events_per_arm = c(sum(n_events0$n_events, na.rm=T), sum(n_events1$n_events, na.rm=T))
)

#Censor Clones When They Are No Longer Adherent to The Strategies of:
#--clone0=imc by end of 24 hours OR if develops an ICU indication prior to triage censor
clone0 <- clone0 |>
  #Censor if in ICU before hour 24 (for IMC clone); Unless they had an ICU indication
  mutate(
    first_censored=fcase(
      time_block>=24 & in_ed_at_24hours==1, 1L,
      (icu_arm==0 & triage_location!='stepdown' & is_first_non_ed==1 & icu_indication_in_ed==0L), 1L,
      default = 0L),
    censored_reason=fcase(
      first_censored==1L & in_ed_at_24hours==1, 'Still in ED at 24 Hours',
      first_censored==1L & out_of_ed==1 & triage_location=='icu', 'To ICU',
      first_censored==1L & out_of_ed==1 & triage_location=='ward', 'To Ward'
      ),
    censored=cummax(first_censored), 
    temp_censor=cumsum(censored),
    .by = hospital_block_id
  ) |>
  filter(
    temp_censor<=1, 
    .by = hospital_block_id
  ) |>
  select(-temp_censor) |>
  #Create a Block Status Indicating of Clone is Adherent
  tidytable::fill(censored_reason, .direction='down', .by=hospital_block_id) |>
  mutate(
    block_status=fcase(
      time_block>=icu_indication_censor_block, 'icu_indication_in_ed',
      time_block>=triage_block & !is.na(censored_reason), censored_reason,
      time_block<=triage_block & is.na(censored_reason), 'following_strategy')) |>
  tidytable::fill(block_status, .direction='down', .by=hospital_block_id) |>
  #Meeting an ICU indication is not a censoring event
  mutate(
    censored=fifelse(
      block_status=='icu_indication_in_ed', 0L, censored
    )
  )
  
#--clone1=icu by end of 24 hours OR if develops an ICU indication prior to triage censor
clone1 <- clone1 |>
  #Censor if in stepdown before hour 24
  mutate(
    first_censored=fcase(
      time_block>=24 & in_ed_at_24hours==1, 1L,
      (icu_arm==1 & triage_location!='icu' & is_first_non_ed==1), 1L,
      default = 0L),
    censored_reason=fcase(
      first_censored==1L & in_ed_at_24hours==1, 'Still in ED at 24 Hours',
      first_censored==1L & out_of_ed==1 & triage_location=='stepdown', 'To IMC',
      first_censored==1L & out_of_ed==1 & triage_location=='ward', 'To Ward'),
    censored=cummax(first_censored), 
    temp_censor=cumsum(censored),
    .by = hospital_block_id
  ) |>
 filter(
    temp_censor<=1, 
    .by = hospital_block_id
  ) |>
  select(-temp_censor) |>
  #Create a Block Status Indicating of Clone is Adherent
  tidytable::fill(censored_reason, .direction='down', .by=hospital_block_id) |>
  mutate(
    block_status=fcase(
      time_block>=icu_indication_censor_block, 'icu_indication_in_ed',
      time_block>=triage_block & !is.na(censored_reason), censored_reason,
      time_block<=triage_block & is.na(censored_reason), 'following_strategy')) |>
  tidytable::fill(block_status, .direction='down', .by=hospital_block_id)  |>
#Meeting an ICU indication is not a censoring event
  mutate(
    censored=fifelse(
      block_status=='icu_indication_in_ed', 0L, censored
    )
  )

#Deal With THose that Leave ED Within 24 Hours
both.arms <- rbind(clone0,clone1) |>
  mutate(
    block_status=fcase(
      !is.na(block_status), block_status,
      last_block_was_ed==1 & time_block==max(time_block, na.rm=T), 'Left ED/Hospital Within 24 Hours', 
      default='following_strategy'),
    censored=fifelse(
      last_block_was_ed==1 & time_block==max(time_block, na.rm=T), 1L, censored),
    .by=hospital_block_id
  )

#' 
## ----Plot Censoring-----------------------------------------------------------
table(both.arms$icu_arm, both.arms$block_status, useNA="always")

# Prep data for plotting
plot.counts <- both.arms |>
  dplyr::count(time_block, block_status, icu_arm, name = "total_count")
plot.counts$arm_name <- ifelse(plot.counts$icu_arm==0, "Triage to IMC", "Triage to ICU")

# Create plot
cens_plot <- ggplot(data=plot.counts %>% filter(time_block<=24), aes(x=time_block, y=total_count, fill = as.factor(block_status))) +
  geom_bar(position="stack", stat="identity") +
  xlab("Hours from Time Zero") + 
  scale_x_continuous(breaks=c(2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24)) +
  ylab("Number of individuals") + 
  scale_y_continuous(breaks=c(0, 2000, 4000, 6000, 8000, 10000, 12000)) + 
  scale_fill_manual(values = c("#878787", "#14B5D0", "#E8A33D", "#800000", "royalblue", "purple", "black")) + # set colors
  theme_minimal() +
  theme(axis.text = element_text(size=10), 
        legend.position = "bottom",
        axis.line = element_line(colour = "black"),
        legend.title = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.minor.y = element_blank(),
        panel.grid.major.y = element_blank())+
  facet_wrap(~arm_name, scales = "free")
cens_plot

ggsave(
  filename=paste0(site,'_clone_censoring_counts.pdf'),
  plot=last_plot(),
  device=cairo_pdf,
  width = 8,
  height = 5,
  units ='in',
  path = paste0(project_location, '/', site, '_project_output/graphs/'))
ggsave(
  filename=paste0(site, '_clone_censoring_counts.svg'),
  plot=last_plot(),
  device=cairo_ps,
  width = 8,
  height = 5,
  units ='in',
  path = paste0(project_location, '/', site, '_project_output/graphs/'))


#----Generate Table and Plot for General Triage Outcomes
#First Create Temporary Data SEt with Time blocks 2-24 with censoring outcomes
triage_outcome_df <- censor_df |>
  mutate(
    block_status=fcase(
      triage_block==time_block, triage_outcome,
      time_block<triage_block, 'In ED Awaiting Triage Outcome',
      time_block=max(time_block) & triage_outcome=='Left ED/Hospital Within 24 Hours', triage_outcome),
    .by=hospital_block_id) |>
  filter(time_block<=triage_block | is.na(triage_block))

triage_outcome_plot <- triage_outcome_df |>
  dplyr::count(time_block, block_status, name = "total_count")

triage_plot <- ggplot(data=triage_outcome_plot %>% filter(time_block<=24), aes(x=time_block, y=total_count, fill =   as.factor(block_status))) +
  geom_bar(position="stack", stat="identity") +
  xlab("Hours from Time Zero") + 
  scale_x_continuous(breaks=c(2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24)) +
  ylab("Number of individuals") + 
  scale_y_continuous(breaks=seq(0, 4000, by=500)) + 
  scale_fill_viridis_d() + # set colors
  theme_minimal() +
  theme(axis.text = element_text(size=10), 
        legend.position = "bottom",
        axis.line = element_line(colour = "black"),
        legend.title = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.minor.y = element_blank(),
        panel.grid.major.y = element_blank())

ggsave(
  filename=paste0(site,'_triage_outcome_counts.pdf'),
  plot=last_plot(),
  device=cairo_pdf,
  width = 8,
  height = 5,
  units ='in',
  path = paste0(project_location, '/', site, '_project_output/graphs/'))
ggsave(
  filename=paste0(site, '_triage_outcome_counts.svg'),
  plot=last_plot(),
  device=cairo_ps,
  width = 8,
  height = 5,
  units ='in',
  path = paste0(project_location, '/', site, '_project_output/graphs/'))

#' 
#' 
#' 
## ----Triage Locations------------------------------------------
#Triage Locations (Actual Names)
to_tab <- c(
  'triage_location_raw'
)
factor_vars <- c(
  'triage_location_raw'
)

#Data to Enter are 1 Row Per Patient
tab_dat <- censor_df |>
  filter(dplyr::row_number()==1, .by=hospital_block_id)

tab_triage <- CreateTableOne(vars=to_tab, factorVars = factor_vars, data=tab_dat, strata = 'triage_outcome', addOverall=T)
tab_excel <- print(tab_triage, printToggle = FALSE, nonormal=nonnorm)
write.csv(tab_excel, file=paste0(project_location, '/', site, '_project_output/triage_locations_raw_table.csv'))

#' 
#' 
## ----Table One For Paper------------------------------------------------------
to_tab <- c(
  "age", "year", "bmi",
  "first_hospital_id", "first_hospital_type",
  "first_niv_device",
  "ed_hours",
  "pulmonary_vasc", "renal_failure", "liver_disease", "metastatic_cancer", "lung_disease",
  "elixhauser_index", "elixhauser_count", "albumin_baseline",
  
  #Code status and respiratory device
  "code_status_category_baseline", 
  "device_category_baseline",      
  
  #Vitals
  "avg_temp_baseline", 
  "avg_map_baseline",  
  "avg_hr_baseline", 
  "avg_rr_baseline",  
  #Labs 
  "avg_sodium_baseline",    
  "avg_potassium_baseline",
  "avg_wbc_baseline",       
  "avg_bicarb_baseline",  
  "avg_lactate_raw_baseline",     
  "avg_lactate_baseline",   
  "avg_pco2_raw_baseline",   
  "avg_pco2_baseline",   
  "avg_ph_raw_baseline",    
  "avg_ph_baseline",    
  "avg_sf_raw_baseline",       
  "avg_sf_baseline",       
  "avg_pf_baseline",  
  "avg_pf_raw_baseline",  
  
  #SOFA
  "sofa_brain_baseline",    
  "sofa_liver_baseline",     
  "sofa_coagulation_baseline", 
  "sofa_kidney_baseline",     
  
  #Medication
  "antihypertensive_drip_baseline", 
  "naloxone_baseline",
  #Outcomes
  "discharge_category"
)
factors_tab <- c(
  "year",
  "first_hospital_id", "first_hospital_type",
  "first_niv_device",
  "pulmonary_vasc", "renal_failure", "liver_disease", "metastatic_cancer", "lung_disease",
  
  #Code status and respiratory device
  "code_status_category_baseline", 
  "device_category_baseline",      
   
  #Labs    
  "avg_lactate_baseline",   
  "avg_pco2_baseline",     
  "avg_ph_baseline",        
  "avg_sf_baseline", 
  "avg_pf_baseline",      
  
  #SOFA
  "sofa_brain_baseline",    
  "sofa_liver_baseline",     
  "sofa_coagulation_baseline", 
  "sofa_kidney_baseline",     
  
  #Medication
  "antihypertensive_drip_baseline", 
  "naloxone_baseline",

  #Outcomes
  "discharge_category"
)

nonnorm = c(
  "age", "bmi", "ed_hours",
  "elixhauser_index", "elixhauser_count",
  #Vitals
  "avg_temp_baseline", 
  "avg_map_baseline",  
  "avg_hr_baseline", 
  "avg_rr_baseline",  
  #Labs 
  "avg_sodium_baseline",    
  "avg_potassium_baseline",
  "avg_wbc_baseline",       
  "avg_bicarb_baseline",  
  "avg_lactate_raw_baseline",     
  "avg_pco2_raw_baseline",     
  "avg_ph_raw_baseline",     
  "avg_sf_raw_baseline",           
  "avg_pf_raw_baseline"
)

tab_dat <- censor_df |>
  filter(dplyr::row_number()==1, .by=hospital_block_id)

table1 <- CreateTableOne(vars=to_tab, factorVars = factors_tab, data=tab_dat, strata = 'triage_outcome', addOverall=T)
table1_excel <- print(table1, printToggle = FALSE, nonormal=nonnorm)
write.csv(table1_excel, file=paste0(project_location, '/', site, '_project_output/table_1_by_triage.csv'))

table1_list <- tab_decomp(table1)
write_csv(table1_list$continuous, paste0(project_location, '/', site, '_project_output/', site, '_table1_cont_by_exposure_triage.csv'))
write_csv(table1_list$categorical, paste0(project_location, '/', site, '_project_output/', site, '_table1_cat_by_exposure_triage.csv'))


tab_dat <- censor_df |>
  filter(dplyr::row_number()==1,
        triage_outcome %in% c('In ICU at 24 Hours','In IMC at 24 Hours'),
   .by=hospital_block_id)

table1 <- CreateTableOne(vars=to_tab, factorVars = factors_tab, data=tab_dat, strata = 'triage_outcome', addOverall=T)
table1_excel <- print(table1, printToggle = FALSE, nonormal=nonnorm)
write.csv(table1_excel, file=paste0(project_location, '/', site, '_project_output/table_1_by_icu_imc.csv'))

table1_list <- tab_decomp(table1)
write_csv(table1_list$continuous, paste0(project_location, '/', site, '_project_output/', site, '_table1_cont_by_exposure_icu_imc.csv'))
write_csv(table1_list$categorical, paste0(project_location, '/', site, '_project_output/', site, '_table1_cat_by_exposure_icu_imc.csv'))

#' 
## ----Impute SOFA scores as Normal if Missing---------------------------------------
sofa_cols <- grep("sofa", names(censor_df), value = TRUE, ignore.case = TRUE)

both.arms <- both.arms |>
  mutate(
    across(
      all_of(sofa_cols),
      \(x) if_else(as.character(x) %in% 'not measured/unavailable', "0", as.character(x))
    )
  )
#' 
#' 
#' 
## ----Calculate Censoring Weights - 1st With Ensemble Method-------------------
#Only Need to Calculate Weights Through Triage Block
calc_weights <- both.arms |>
  filter(icu_arm==1,
         #  Excludes those who leave ED before hour 24  
         time_block<=triage_block) |>
  #These are the 5 Mutually Exclusive Classes at the End of Each Block
  mutate(
    adherence_cat=fcase(
      icu_indication_censor==1, 'icu_indication',
      unit_location=='ed', 'still_in_ed',
      unit_location=='icu', 'to_icu',
      unit_location=='stepdown', 'to_imc',
      unit_location=='ward', 'to_ward'
    )
  )
event_levels <- c(
  "icu_indication", "still_in_ed", "to_icu", "to_imc", "to_ward"
)

calc_weights$adherence_cat <- factor(
  calc_weights$adherence_cat,
  levels = event_levels
)

#Pt Row count before filling with median
nrow(calc_weights)

#triage event count before filling with median
calc_weights %>%
  dplyr::group_by(hospital_block_id) %>%
  dplyr::slice_max(time_block, n = 1, with_ties = FALSE) %>%
  dplyr::ungroup() %>%
  dplyr::count(adherence_cat, name = "n_patients", .drop = FALSE) %>%
  dplyr::mutate(adherence_cat = as.character(adherence_cat)) %>%
  tibble::add_row(adherence_cat = "Total", n_patients = sum(.$n_patients))

#Missingness: Define What a Complete Case Analysis Would Entail
complete <- complete.cases(dplyr::select(calc_weights, dplyr::all_of(predictor_names)))
df <- tibble::tibble(
  total_patients = dplyr::n_distinct(calc_weights$hospital_block_id),
  total_blocks = length(complete),
  blocks_with_missing = sum(!complete),
  pct_blocks_missing = round(100 * mean(!complete), 1),
  complete_blocks = sum(complete),
  patients_lost_entirely = dplyr::n_distinct(calc_weights$patient_id) -
    dplyr::n_distinct(calc_weights$patient_id[complete])
)
print(df)
#Save
write_csv(df, paste0(project_location, '/', site, '_project_output/complete_cases_for_ccw.csv'))

n_missing <- colSums(is.na(dplyr::select(calc_weights, dplyr::all_of(predictor_names))))
sort(n_missing[n_missing > 0], decreasing = TRUE)

tibble::tibble(
  total_blocks = length(complete),
  blocks_with_missing = sum(!complete),
  pct_blocks_missing = round(100 * mean(!complete), 1),
  complete_blocks = sum(complete),
  patients_lost_entirely = dplyr::n_distinct(calc_weights$patient_id) -
    dplyr::n_distinct(calc_weights$patient_id[complete])
)

med_vars <- c(
  "antihypertensive_drip", "antihypertensive_drip_lag1", "antihypertensive_drip_lag2",
  "naloxone", "naloxone_lag1", "naloxone_lag2"
)

#Standardize binary indicators
as_binary <- function(x) {
  value <- tolower(trimws(as.character(x)))
  codes <- c("false" = 0L, "true" = 1L, "0" = 0L, "1" = 1L,
             "no" = 0L, "yes" = 1L)
  
  unknown <- setdiff(unique(value[!is.na(value)]), names(codes))
  if (length(unknown)) {
    stop("Unexpected medication value: ", paste(unknown, collapse = ", "))
  }
  
  #  Maps values to codes (0L, 1L) that sl3 can understand; unname removes the labels from results
  unname(codes[value])
}

#Convert all logical predictors to 0L, 1L for SL3
calc_weights <- calc_weights |>
  dplyr::mutate(dplyr::across(dplyr::all_of(med_vars), as_binary))

## ----Calculate Censoring Weights - Using SuperLearner Ensemble Method---------
# Single-threaded math inside each worker
Sys.setenv(
  OPENBLAS_NUM_THREADS = "1",
  OMP_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1"
)

#Set Seed for Reproducability
RNGkind("L'Ecuyer-CMRG")
seed <- 32284
set.seed(seed)
# 1. Cap workers to avoid heavy RAM/CPU thrashing on large core counts

on.exit(future::plan(future::sequential), add = TRUE)

slurm_cpus <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK")))
detected_cores <- if (!is.na(slurm_cpus) && slurm_cpus > 0L) {
  slurm_cpus
} else {
  parallelly::availableCores()
}

n_workers <- max(1L, min(6L, detected_cores - 1L))
future::plan(future::multisession, workers = n_workers)

message(sprintf(
  "detected_cores=%d | SLURM_CPUS_PER_TASK='%s' | n_workers=%d | nbrOfWorkers=%d",
  detected_cores, Sys.getenv("SLURM_CPUS_PER_TASK"), n_workers, future::nbrOfWorkers()
))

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
lrnr_rf           <- make_learner(Lrnr_ranger, num.trees = 300, min.node.size = 15, num.threads = 1, seed = seed)
lrnr_xgb_shallow  <- make_learner(Lrnr_xgboost, nrounds = 150, max_depth = 3, eta = 0.05, tree_method = "hist", seed = seed, nthread=1)
lrnr_xgb_deep <- make_learner(Lrnr_xgboost, nrounds = 150, max_depth = 6, eta = 0.03, min_child_weight = 15,
  subsample = 0.8,
  colsample_bytree = 0.8,
  tree_method = "hist",
  nthread = 1,
  seed = seed
)
#lrnr_polspline    <- make_learner(Lrnr_polspline)
lrnr_mean         <- make_learner(Lrnr_mean)

stack <- sl3::Stack$new(
  lrnr_glmnet_lasso,
  lrnr_glmnet_enet,
  lrnr_glmnet_ridge,
  lrnr_rf,
  lrnr_xgb_shallow,
  lrnr_xgb_deep,
  #lrnr_polspline,
  lrnr_mean
)

# 4. Train the Super Learner
sl_multiclass <- Lrnr_sl$new(learners = stack)

message("Superlearner training started at ", format(Sys.time(), "%H:%M:%S"))
timing <- system.time({
     sl_fit <- sl_multiclass$train(task)
})
message(sprintf("Superlearner training finished in %.2f minutes.", timing[["elapsed"]] / 60))

# Shut down workers immediately to free RAM/CPU for the rest of the script
future::plan(future::sequential)

sl_fit_object <- sl_fit$fit_object
'saveRDS(sl_fit_object, file = paste0(project_location, "/private_tables/sl_fit.rds"), compress = "xz")'

sl_fit_coefficients <- data.frame(sl_fit$coefficients) |>
  rownames_to_column(var = "learner") |>
  rename(coefficient = sl_fit.coefficients)
write_csv(sl_fit_coefficients, paste0(project_location, '/', site, '_project_output/sl_fit_coefficients.csv'))

cv_risk_tbl <- sl_fit$cv_risk(eval_fun = loss_loglik_multinomial)
print(cv_risk_tbl)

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
    discrete_sl <- cv_risk_tbl[which.min(NLL)]
 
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
  #Add to CV Table
  summary_txt <- sprintf(
  "Discrete SL (%s) [CV]: %.6f (SE = %.6f)\nEnsemble SL (solnp) [OOF]: %.6f (SE = %.6f)\nGain (Discrete - Ensemble): %.6f (%.2f SEs)",
  discrete_sl$learner, discrete_sl$NLL, discrete_sl$se, oof_ens_nll, oof_ens_se, diff_nll, rel_se)
  cv_risk_tbl <- data.frame(cv_risk_tbl) |>
    mutate(
    value_add = if_else(
      dplyr::row_number() == dplyr::n(),
      summary_txt,
      NA_character_
    )
  )
  
write_csv(cv_risk_tbl, paste0(project_location, '/', site, '_project_output/cv_risk_table.csv'))

#' 
#' 
## ----Calculation of Non-Eligible Weights for Those that Develop ICU Indication in the ED----
raw_probs <- calc_weights |>
  left_join(predictions_with_ids, by=c('hospital_block_id', 'time_block')) |>
  select(hospital_block_id, time_block, icu_indication_probs=icu_indication, 
         still_in_ed_probs=still_in_ed, to_icu_probs=to_icu,
         to_imc_probs=to_imc, to_ward_probs=to_ward) 

#Outcome Only Multinomial Model for Numerator
numerator_fit <- nnet::multinom(adherence_cat ~ time_block , data=calc_weights)
new_data <- calc_weights |>
  dplyr::distinct(time_block) |>
  dplyr::arrange(time_block)

num_probs <- predict(
  numerator_fit,
  newdata = new_data,
  type = "probs"
)

num_probs <- cbind(new_data, as.data.frame(num_probs)) %>% 
  dplyr::rename_with(~ paste0("marginal_", .x), -time_block)

##Describe and Visualize Spread of Probabilities
# Keep the probability columns in one place
prob_cols <- c(
  "icu_indication_probs",
  "still_in_ed_probs",
  "to_icu_probs",
  "to_imc_probs",
  "to_ward_probs"
)

# Convert to long format so each probability type can be plotted
probs_long <- raw_probs %>%
  pivot_longer(
    cols = all_of(prob_cols),
    names_to = "probability",
    values_to = "value"
  )

# Overall histograms: one panel per probability type
ggplot(probs_long, aes(x = value)) +
  geom_histogram(bins = 40, color = "white") +
  facet_wrap(~ probability, scales = "free_y") +
  labs(
    title = "Overall distribution of probabilities",
    x = "Probability",
    y = "Count"
  ) +
  theme_minimal()
ggsave(
  plot = last_plot(),
  file=paste0(project_location, '/', site, '_project_output/graphs/overall_sl_probability_distributions.pdf')
)

# Histograms by time_block: rows are probability types, columns are time blocks
ggplot(probs_long, aes(x = value)) +
  geom_histogram(bins = 40, fill = "black", color = "black") +
  facet_grid(probability ~ time_block, scales = "free_y") +
  scale_x_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.25)
  ) +
  labs(
    title = "Probability distributions by time block",
    x = "Probability",
    y = "Count"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 5.5)
  )
ggsave(
  plot = last_plot(),
  file=paste0(project_location, '/', site, '_project_output/graphs/overall_sl_probability_distributions_by_block.pdf')
)

#Look at Marginal Probabilities by Time Block
marginal_long <- num_probs %>%
  pivot_longer(
    cols = starts_with("marginal_"),
    names_to = "probability",
    values_to = "value"
  ) %>%
  mutate(
    probability = recode(
      probability,
      marginal_still_in_ed    = "Still in ED",
      marginal_to_icu         = "To ICU",
      marginal_to_imc         = "To IMC",
      marginal_to_ward        = "To ward",
      time_blockmarginal_icu_indication = "ICU indication",
    )
  )

ggplot(marginal_long, aes(x = factor(time_block), y = value, fill = probability)) +
  geom_col() +
  labs(
    title = "Marginal probabilities by time block",
    x = "Time block",
    y = "Probability",
    fill = "Outcome"
  ) +
  theme_minimal() 
ggsave(
  plot = last_plot(),
  file=paste0(project_location, '/', site, '_project_output/graphs/marginal_probabilities_by_block.pdf')
)

##Join with Both Arms to Calculate Weights for Each Clone
both.arms_sl_weights <- both.arms |>
  select(hospital_block_id, time_block, icu_arm,  unit_location, block_status) |>
  left_join(raw_probs, by=c('hospital_block_id', 'time_block')) |>
  left_join(calc_weights %>% select(hospital_block_id, time_block, adherence_cat), 
            by=c('hospital_block_id', 'time_block')) |>
  mutate(
    block_weight_denom=fcase(
      icu_arm==0 & time_block<24, to_imc_probs + still_in_ed_probs + icu_indication_probs,
      icu_arm==0 & time_block==24, to_imc_probs + icu_indication_probs,
      icu_arm==1 & time_block<24, to_icu_probs + still_in_ed_probs + icu_indication_probs,
      icu_arm==1 & time_block==24, to_icu_probs + icu_indication_probs
    )
  ) |>
  left_join(num_probs, by = "time_block") %>% 
  mutate(block_weight_num=fcase(
    icu_arm==0 & time_block<24, marginal_to_imc + marginal_still_in_ed + marginal_icu_indication,
    icu_arm==0 & time_block==24, marginal_to_imc + marginal_icu_indication,
    icu_arm==1 & time_block<24, marginal_to_icu + marginal_still_in_ed + marginal_icu_indication,
    icu_arm==1 & time_block==24, marginal_to_icu + marginal_icu_indication
  )) %>% 
  dplyr::select(
    -(icu_indication_probs:to_ward_probs),
    -(marginal_icu_indication:marginal_to_ward)
  )

#' 
## ----Calculate the Weights to be Used in the Outcome Model--------------------
#These are the cumulative product of inverse probability of censoring weights and weights for those that are removed because they are ineligible 

both.arms_sl_weights <- both.arms_sl_weights %>% 
  dplyr::group_by(hospital_block_id, icu_arm) %>%
  dplyr::arrange(time_block, .by_group = TRUE) %>%
  #  See Yicheng's slide deck 
  dplyr::mutate(block_ipcw = cumprod(block_weight_num/block_weight_denom)) %>% 
  tidyr::fill(block_ipcw, .direction = "down") %>% 
  dplyr::ungroup()

write_csv(both.arms_sl_weights, paste0(project_location, '/private_tables/both.arms_sl_weights.csv'))
#Uncomment below to see how the stabilized IPCWs update for two randomly select patients for each adh. category
'set.seed(2049)

sampled_patients_2 <- both.arms_sl_weights %>%
  dplyr::filter(icu_arm == 1, !is.na(adherence_cat)) %>%
  dplyr::anti_join(sampled_patients, by = "hospital_block_id") %>%
  dplyr::group_by(hospital_block_id) %>%
  dplyr::slice_max(time_block, n = 1, with_ties = FALSE) %>%
  dplyr::ungroup() %>%
  dplyr::select(hospital_block_id, final_category = adherence_cat) %>%
  dplyr::group_by(final_category) %>%
  dplyr::slice_sample(n = 2) %>%
  dplyr::ungroup()

both.arms_sl_weights %>%
  dplyr::inner_join(sampled_patients_2, by = "hospital_block_id") %>%
  dplyr::arrange(final_category, hospital_block_id, icu_arm, time_block) %>%
  dplyr::select(final_category, hospital_block_id, icu_arm, time_block,
                unit_location, block_status, adherence_cat,
                block_weight_num, block_weight_denom, block_ipcw) %>%
  tibble::as_tibble() %>%
  print(n = Inf, width = Inf)'

## ----Join with other fixed and time varying covariates------------------------

analytic_df <- both.arms %>%
  dplyr::semi_join(calc_weights, by = "hospital_block_id") %>%
  dplyr::left_join(
    both.arms_sl_weights %>%
      dplyr::select(hospital_block_id, icu_arm, time_block, adherence_cat, block_ipcw),
    by = c("hospital_block_id", "icu_arm", "time_block"),
    relationship = "one-to-one"
  ) %>%
  dplyr::ungroup()

#'

#'
## ----Weight Diagnostics and Balance Statistics--------------------
## Weight Distribution and Effective Sample Sizes
weight_distribution <- analytic_df |>
   filter(time_block<=24)

wt_plot <- ggplot(weight_distribution, aes(x = block_ipcw)) +
  geom_histogram(bins = 50, boundary = 0) +
  labs(
    title = "Distribution of Weights (time_block <= 24)",
    x = "Weight",
    y = "Count"
  ) +
  theme_bw()
ggsave(
  filename = file.path(paste0(project_location, '/', site, '_project_output/graphs/raw_weight_plot.pdf')) ,
  plot = last_plot()
)

weight_tbl <- weight_distribution |>
  group_by(time_block) |>
  summarise(
    n = n(),
    mean_w = mean(block_ipcw, na.rm = TRUE),
    median_w = median(block_ipcw, na.rm = TRUE),
    p25_w = quantile(block_ipcw, 0.25, na.rm = TRUE),
    p75_w = quantile(block_ipcw, 0.75, na.rm = TRUE),
    max_w = max(block_ipcw, na.rm = TRUE),
    ess = round((sum(block_ipcw, na.rm = TRUE)^2) / sum(block_ipcw^2, na.rm = TRUE), 0),
    .groups = "drop"
  )
write_csv(weight_tbl, paste0(project_location, '/', site, '_project_output/raw_ipcw_table.csv'))


#Winsorize Weights to the 1st and 99th percentiles
probs <- c(0.01, 0.99)
bounds <- quantile(analytic_df$block_ipcw, probs = probs, na.rm = TRUE, names = FALSE)

analytic_df <- analytic_df |>
  mutate(
    trimmed_block_ipcw = pmin(pmax(block_ipcw, bounds[1]), bounds[2])
  )

wt_plot <- ggplot(analytic_df %>% filter(time_block<=24), aes(x = trimmed_block_ipcw)) +
  geom_histogram(bins = 50, boundary = 0) +
  labs(
    title = "Distribution of Weights (time_block <= 24)",
    x = "Weight",
    y = "Count"
  ) +
  theme_bw()

ggsave(
  filename = file.path(paste0(project_location, '/', site, '_project_output/graphs/trimmed_weight_plot.pdf')) ,
  plot = last_plot()
)

weight_tbl <- analytic_df |>
  filter(time_block<=24) |>
  group_by(time_block) |>
  summarise(
    n = n(),
    mean_w = mean(trimmed_block_ipcw, na.rm = TRUE),
    median_w = median(trimmed_block_ipcw, na.rm = TRUE),
    p25_w = quantile(trimmed_block_ipcw, 0.25, na.rm = TRUE),
    p75_w = quantile(trimmed_block_ipcw, 0.75, na.rm = TRUE),
    max_w = max(trimmed_block_ipcw, na.rm = TRUE),
    ess = round((sum(trimmed_block_ipcw, na.rm = TRUE)^2) / sum(trimmed_block_ipcw^2, na.rm = TRUE), 0),
    .groups = "drop"
  )
write_csv(weight_tbl, paste0(project_location, '/', site, '_project_output/trimmed_ipcw_table.csv'))

#For This we Want the Weight for 1 Clone for Each Patient
#Only Need to Include Blocks Up Until Triage (when Weight is then Frozen [as are covariates])
#For the example where both clones are censored or both clones are included we will discard for now
balance_data <- analytic_df %>%
  mutate(
    final_ipcw_weight=trimmed_block_ipcw[n()], .by=c('hospital_block_id', 'icu_arm'
    )
  ) |>
  filter(
    !is.na(icu_arm),
      time_block>=2 & time_block<=24
  ) %>%
  mutate(
    icu_arm = as.integer(icu_arm),
    unit_location = factor(unit_location)
  )

# Compare covariate balance between arms before and after applying IPCW
balance_vars <- c(
  "age", "year", "bmi", "first_hospital_id" , "first_hospital_type",           
  "device_category_baseline", "pulmonary_vasc", "renal_failure", "liver_disease", "metastatic_cancer", "lung_disease",
  "elixhauser_index", "code_status_category_baseline", "avg_temp_baseline", "avg_map_baseline",         
  "avg_hr_baseline", "avg_rr_baseline", "avg_sodium_baseline", "avg_potassium_baseline", "avg_wbc_baseline", "avg_bicarb_baseline",         
  "avg_lactate_baseline", "avg_pco2_baseline", "avg_ph_baseline", "avg_sf_raw_baseline",  "avg_pf_baseline",             
  "sofa_brain_baseline", "sofa_liver_baseline", "sofa_coagulation_baseline", "sofa_kidney_baseline", 
  "antihypertensive_drip_baseline"          
)

bal <- bal.tab(
  reformulate(balance_vars, response = "icu_arm"),
  data = balance_data,
  weights = balance_data$trimmed_block_ipcw,
  method = "weighting",
  estimand = "ATE",
  un = TRUE,
  s.d.denom = "pooled"
)
# Balance diagnostics
print(bal)
fwrite(bal$Balance, file = paste0(project_location, '/', site, "_project_output/balance_table_all_blocks.csv"), row.names = TRUE)

# Love plot: absolute standardized mean differences
love_plot <- love.plot(
  bal,
  stats = "mean.diffs",
  abs = TRUE,
  thresholds = c(m = 0.1),
  var.order = "unadjusted",
  title = "Covariate balance before and after IPCW"
)

out_dir <- file.path(project_location, paste0(site, "_project_output"), "graphs")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

ggsave(
  filename = file.path(out_dir, "love_plot_all_blocks.pdf"),
  plot = love_plot,
  width = 8,
  height = 14
)

#- Balance Data Focused on Those Who Adhered (Per Protocol) and All Block
balance_data <- analytic_df %>%
  mutate(
    final_ipcw_weight=trimmed_block_ipcw[n()], .by=c('hospital_block_id', 'icu_arm'
    )
  ) |>
  filter(
    !is.na(icu_arm),
    triage_outcome %in% c('In IMC at 24 Hours', 'In ICU at 24 Hours', 'ICU indication in ED'),
   time_block>=2 & time_block<=24
  ) %>%
  mutate(
    icu_arm = as.integer(icu_arm),
    unit_location = factor(unit_location)
  )

bal <- bal.tab(
  reformulate(balance_vars, response = "icu_arm"),
  data = balance_data,
  weights = balance_data$trimmed_block_ipcw,
  method = "weighting",
  estimand = "ATE",
  un = TRUE,
  s.d.denom = "pooled"
)
# Balance diagnostics
print(bal)
fwrite(bal$Balance, file = paste0(project_location, '/', site, "_project_output/balance_table_all_blocks_study_pop.csv"), row.names = TRUE)

# Love plot: absolute standardized mean differences
love_plot <- love.plot(
  bal,
  stats = "mean.diffs",
  abs = TRUE,
  thresholds = c(m = 0.1),
  var.order = "unadjusted",
  title = "Covariate balance before and after IPCW"
)

out_dir <- file.path(project_location, paste0(site, "_project_output"), "graphs")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

ggsave(
  filename = file.path(out_dir, "love_plot_all_blocks_study_pop.pdf"),
  plot = love_plot,
  width = 8,
  height = 14
)

#- Balance Data Focused on Those Who Adhered (Per Protocol)
balance_data <- analytic_df %>%
  filter(
    !is.na(icu_arm),
    !is.na(triage_block),
    triage_outcome %in% c("In IMC at 24 Hours", "In ICU at 24 Hours", "ICU indication in ED")
  ) %>%
  arrange(hospital_block_id, icu_arm, time_block) %>%
  mutate(
    .row_in_enc = dplyr::row_number(),
    .triage_pos = {
      matches <- which(time_block <= triage_block)
      if (length(matches) == 0L) NA_integer_ else max(matches)
    },
    .keep_row = !is.na(.triage_pos) & .row_in_enc <= (.triage_pos + 1L),
    .by = hospital_block_id
  ) %>%
  filter(.keep_row, time_block >= 2) %>%
  mutate(
    final_ipcw_weight = trimmed_block_ipcw[n()],
    .by = c(hospital_block_id, icu_arm)
  ) %>%
  mutate(
    icu_arm = as.integer(icu_arm),
    unit_location = factor(unit_location)
  ) %>%
  select(-c(.row_in_enc, .triage_pos, .keep_row))

bal <- bal.tab(
  reformulate(balance_vars, response = "icu_arm"),
  data = balance_data,
  weights = balance_data$final_ipcw_weight,
  method = "weighting",
  estimand = "ATE",
  un = TRUE,
  s.d.denom = "pooled"
)
# Balance diagnostics
print(bal)
fwrite(bal$Balance, file = paste0(project_location, '/', site, "_project_output/balance_table_final_block_study_pop.csv"), row.names = TRUE)

# Love plot: absolute standardized mean differences
love_plot <- love.plot(
  bal,
  stats = "mean.diffs",
  abs = TRUE,
  thresholds = c(m = 0.1),
  var.order = "unadjusted",
  title = "Covariate balance before and after IPCW"
)

out_dir <- file.path(project_location, paste0(site, "_project_output"), "graphs")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

ggsave(
  filename = file.path(out_dir, "love_plot_final_block_study_pop.pdf"),
  plot = love_plot,
  width = 8,
  height = 14
)

#'
## ----Save the Analytic DF-----------------------------------------------------
write_csv(analytic_df, paste0(project_location, '/private_tables/analytic_df.csv'))

