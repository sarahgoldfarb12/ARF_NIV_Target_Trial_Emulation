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

# Automatically resolve the active R version (e.g., "4.5.3") and architecture
r_ver <- paste0(R.version$major, ".", R.version$minor)
xgb_lib <- path.expand(file.path("~/R-libs", paste0("R-", r_ver, "-", R.version$platform, "-xgb17")))

dir.create(xgb_lib, recursive = TRUE, showWarnings = FALSE)

# Prepend xgb_lib cleanly without creating duplicate entries if re-run
.libPaths(unique(c(xgb_lib, .libPaths())))

# Check strictly inside xgb_lib (not the rest of .libPaths)
installed <- installed.packages(lib.loc = xgb_lib)
has_required_version <- any(
  installed[, "Package"] == "xgboost" &
    installed[, "Version"] == target_xgb_ver
)

if (!has_required_version) {
  # Install remotes into your standard user library (second entry in .libPaths)
  user_lib <- .libPaths()[min(2L, length(.libPaths()))]
  if (!requireNamespace("remotes", quietly = TRUE)) {
    install.packages("remotes", lib = user_lib, repos = "https://r-project.org")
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

# Unload if a different version was already loaded in the current session
if ("xgboost" %in% loadedNamespaces() &&
    as.character(packageVersion("xgboost")) != target_xgb_ver) {
  unloadNamespace("xgboost")
}

library(xgboost, lib.loc = xgb_lib)
stopifnot(packageVersion("xgboost") == target_xgb_ver)
packageVersion("xgboost")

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

# Add cohort count 
cohort_counts <- read_csv(
  file.path(project_location, paste0(site, "_project_output"), "cohort_counts_00.csv"),
  show_col_types = FALSE
)

#' 
#' #Analytic Plan
#' - Primary Approach: Clone Censor Weighting Using Super Learner to Calculate Censoring Weights Based on Pre Triage Trajectory
## ----Format Assembled DF for Clone Censor Weighting---------------------------
final_cohort <- as.data.table(raw_dfs$no_pandemic_one_encounter_per_patient)

censor_df <- as.data.table(raw_dfs$assembled_df) %>%
  #Bring in Needed Data from Final Cohort 
  left_join(
    final_cohort %>% select(-c(patient_id, first_trach_dttm, t_0, first_imv_dttm, first_vasoactive_time, first_vasoactive_name, first_vasoactive_dose,
                               first_vasoactive_unit, first_crrt_mode, first_crrt_dttm))
  ) |>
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
  filter(time_block!=0)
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
## ----Censoring Mechanisms as a Table------------------------------------------
#Create Table for Triage Outcomes (this will define study population)
to_tab <- c(
  'age',
  'first_hospital_id',
  #'triage_location_raw',
  'first_niv_device',
  'code_status_t0',
  'triage_block',
  'year',
  'discharge_category',
  'ed_hours'
)
factor_vars <- c(
  'first_hospital_id',
  #'triage_location_raw',
  'first_niv_device',
  'code_status_t0',
  'triage_block',
  'year',
  'discharge_category'
)
nonnorm <- c(
  'age',
  'ed_hours'
)

#Data to Enter are 1 Row Per Patient
tab_dat <- censor_df |>
  filter(dplyr::row_number()==1, .by=hospital_block_id)

tab_triage <- CreateTableOne(vars=to_tab, factorVars = factor_vars, data=tab_dat, strata = 'triage_outcome', addOverall=T)
tab_excel <- print(tab_triage, printToggle = FALSE, nonormal=nonnorm)
write.csv(tab_excel, file=paste0(project_location, '/', site, '_project_output/triage_outcome_table.csv'))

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
  "elixhauser_index", "elixhauser_count",
  
  #Code status and respiratory device
  "code_status_category_baseline", 
  "device_category_baseline",      
  
  #Vitals
  "avg_temp_baseline", 
  "avg_map_baseline",  
  "avg_hr_baseline",   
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
  
  #SOFA
  "sofa_brain_baseline",    
  "sofa_liver_baseline",     
  "sofa_coagulation_baseline", 
  "sofa_kidney_baseline",     
  
  #Medication
  "antihypertensive_drip_baseline", 
  "naloxone_baseline"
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
  
  #SOFA
  "sofa_brain_baseline",    
  "sofa_liver_baseline",     
  "sofa_coagulation_baseline", 
  "sofa_kidney_baseline",     
  
  #Medication
  "antihypertensive_drip_baseline", 
  "naloxone_baseline"
)

nonnorm = c(
  "age", "bmi", "ed_hours",
  "elixhauser_index", "elixhauser_count",
  #Vitals
  "avg_temp_baseline", 
  "avg_map_baseline",  
  "avg_hr_baseline",   
  #Labs 
  "avg_sodium_baseline",    
  "avg_potassium_baseline",
  "avg_wbc_baseline",       
  "avg_bicarb_baseline",  
  "avg_lactate_raw_baseline",     
  "avg_pco2_raw_baseline",     
  "avg_ph_raw_baseline",     
  "avg_sf_raw_baseline",           
  "avg_pf_baseline"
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
## ----Covariate and Outcome Relationship---------------------------------------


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

#Predictors
#These are the Covariates Outlined in the DAG
predictor_names <- c(
  #Fixed covariates
  "age", "year", "bmi",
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
  
  #Labs 
  "avg_sodium",    "avg_sodium_lag1",    "avg_sodium_lag2",
  "avg_potassium", "avg_potassium_lag1", "avg_potassium_lag2",
  "avg_wbc",       "avg_wbc_lag1",       "avg_wbc_lag2",
  "avg_bicarb",    "avg_bicarb_lag1",    "avg_bicarb_lag2",
  "avg_lactate",   "avg_lactate_lag1",   "avg_lactate_lag2",
  "avg_pco2",      "avg_pco2_lag1",      "avg_pco2_lag2",
  "avg_ph",        "avg_ph_lag1",        "avg_ph_lag2",
  "avg_sf",        "avg_sf_lag1",        "avg_sf_lag2",
  "avg_pf",        "avg_pf_lag1",        "avg_pf_lag2",
  
  #SOFA
  "sofa_brain",       "sofa_brain_lag1",       "sofa_brain_lag2",
  "sofa_liver",       "sofa_liver_lag1",       "sofa_liver_lag2",
  "sofa_coagulation", "sofa_coagulation_lag1", "sofa_coagulation_lag2",
  "sofa_kidney",      "sofa_kidney_lag1",      "sofa_kidney_lag2",
  
  #Medication
  "antihypertensive_drip", "antihypertensive_drip_lag1", "antihypertensive_drip_lag2",
  "naloxone",              "naloxone_lag1",              "naloxone_lag2"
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
#Set Seed for Reproducability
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
lrnr_rpart        <- make_learner(Lrnr_rpart)
lrnr_xgb_shallow  <- make_learner(Lrnr_xgboost, nrounds = 150, max_depth = 3, eta = 0.05, tree_method = "hist")
lrnr_polspline    <- make_learner(Lrnr_polspline)
lrnr_mean         <- make_learner(Lrnr_mean)

stack <- sl3::Stack$new(
  lrnr_glmnet_lasso,
  lrnr_glmnet_enet,
  lrnr_glmnet_ridge,
  lrnr_rf,
  lrnr_xgb_shallow,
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
write_csv(cv_risk_tbl, paste0(project_location, '/', site, '_project_output/cv_risk_table.csv'))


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
#For This we Want the Weight for 1 Clone for Each Patient - Generally the Clone that Was Included in ICU vs IMC comparison
#For the example where both clones are censored or both clones are included we will discard for now
balance_data <- analytic_df %>%
  mutate(
    final_ipcw_weight=block_ipcw[n()], .by=c('hospital_block_id', 'icu_arm'
    )
  ) |>
  filter(
    !is.na(icu_arm)
    #triage_outcome %in% c('In IMC at 24 Hours', 'In ICU at 24 Hours'),
   #time_block==2
  ) %>%
  mutate(
    icu_arm = as.integer(icu_arm),
    unit_location = factor(unit_location)
  )

# Compare covariate balance between arms before and after applying IPCW
bal <- bal.tab(
  reformulate(predictor_names, response = "icu_arm"),
  data = balance_data,
  weights = balance_data$block_ipcw,
  method = "weighting",
  estimand = "ATE",
  un = TRUE,
  s.d.denom = "pooled"
)

# Balance diagnostics
print(bal)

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
  height = 6
)
## ----Fit a pooled logistic regression-----------------------------------------

outcome_formula <- stats::reformulate(
  termlabels = c("icu_arm", "factor(time_block)", setdiff(predictor_names, "time_block")),
  response = "death_or_hospice_by_28d"
)

message("Outcome model training started at ", format(Sys.time(), "%H:%M:%S"))
timing <- system.time({
  outcome_fit <- glm(
    formula = outcome_formula,
    data = analytic_df,
    weights = analytic_df$block_ipcw,
    family = binomial(link = "logit")
  )
})
message(sprintf("Outcome model training finished in %.2f minutes.", timing[["elapsed"]] / 60))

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

#Predict the probability of death/hospice for a given clone during a given period
analytic_df$p_hat <- predict(
  outcome_fit,
  newdata = analytic_df,
  type = "response"
)

write_csv(analytic_df, paste0(project_location, '/private_tables/analytic_df.csv'))

#Estimate the overall probability of death/hospice during a given period
cum_incidence_tab <- analytic_df %>% 
  dplyr::group_by(icu_arm, time_block) %>% 
  dplyr::summarise(
    block_prob_death_hospice = (sum(block_ipcw * p_hat) / sum(block_ipcw)),
    .groups = "drop"
  ) %>% 
  dplyr::arrange(icu_arm, time_block)

#Estimate the overall probability of death/hospice during a given period and the overall probability of discharge (alive) during the given period
cum_incidence_tab <- analytic_df %>%
  dplyr::group_by(icu_arm, time_block) %>%
  dplyr::summarise(
    # Overall prob of death/hospice
    block_prob_death_hospice =
      sum(block_ipcw * p_hat) / sum(block_ipcw),
    # Overall prob of discharge (alive); NOTE: this is simply a proportion because we don't know the individual's prob. of alive discharge at 
    # any given period (our glm is binary)
    block_prob_live_discharge =
      sum(block_ipcw * live_discharge) / sum(block_ipcw),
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
B <- 200

#Modularize the bootstrapped reptitions
estimate_day28 <- function(analytic_df) {
  
  outcome_fit <- glm(
    formula = outcome_formula,
    data = analytic_df,
    weights = block_ipcw,
    family = binomial(link = "logit")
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
      block_prob_death_hospice = (sum(block_ipcw * p_hat) / sum(block_ipcw)),
      .groups = "drop"
    ) %>% 
    dplyr::arrange(icu_arm, time_block)
  
  #Estimate the probability of death/hospice and discharge alive during each period
  cum_incidence_tab <- analytic_df %>%
    dplyr::group_by(icu_arm, time_block) %>%
    dplyr::summarise(
      block_prob_death_hospice =
        sum(block_ipcw * p_hat) / sum(block_ipcw),
      
      block_prob_live_discharge =
        sum(block_ipcw * live_discharge) / sum(block_ipcw),
      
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

readr::write_csv(
  boot_results,
  file.path(project_location, paste0(site, "_project_output"), "outcome_bootstrap_results.csv")
)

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