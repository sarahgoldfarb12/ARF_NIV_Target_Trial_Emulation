library(dplyr)
library(readr)

# ----------------- Import saved assembled_df
project_root <- rprojroot::find_root(rprojroot::has_dir("config"))
config <- yaml::read_yaml(file.path(project_root, "config", "config.yaml"))

assembled_df <- read_csv(
  file.path(config$project_location, "private_tables", "assembled_df.csv"),
  col_types = cols(.default = col_character())
)

# ----------------- Keep time_block == 0: ONLY checks missingness in block 0
block0 <- assembled_df %>%
  filter(time_block == "0")

#Check Patient-level percentages require one row per patient.
n_unique_pts = length(unique(block0$patient_id))
stopifnot(n_unique_pts == dim(block0)[1])

#Original covariates only
varying_cols <-  c("unit_location" , "code_status_category", 
                  "device_category", "avg_temp", "avg_map", "avg_hr", "avg_rr", "avg_sodium", "avg_potassium", 
                  "avg_wbc",  "avg_bicarb",  "avg_lactate",   "avg_pco2",  "avg_ph", "avg_sf", "avg_sf_raw",                
                  "avg_pf", "sofa_brain", "sofa_liver", "sofa_coagulation", "sofa_kidney", "antihypertensive_drip", "naloxone")    
fixed_cols <- names(select(block0, year:elixhauser_count))

# ----------------- Variable types
binary_cols <- c(
  "antihypertensive_drip", "naloxone",
  "pulmonary_vasc", "renal_failure",
  "liver_disease", "metastatic_cancer"
)

categorical_cols <- c(
  "unit_location", "code_status_category", "device_category",
  "sofa_brain", "sofa_liver", "sofa_coagulation", "sofa_kidney",
  "discharge_category",
  "year", "albumin_baseline"
)

# ----------------- Identify missing values
# Includes NA, NaN, blanks, and "not measured".
# Zero and FALSE are not missing.
missing_flags <- block0 %>%
  select(all_of(c(fixed_cols, varying_cols))) %>%
  mutate(across(
    everything(),
    ~ is.na(.x) |
      tolower(trimws(.x)) %in% c("", "na", "n/a", "nan", "<na>", "null",
                                 "na_character_", "na_real_", "na_integer_", "na_complex_",
                                 "missing", "not measured", "not recorded",
                                 "not available", "unavailable")
  ))

# ----------------- Missingness by covariate
missingness_block0 <- tibble(
  variable = names(missing_flags),
  
  covariate_type = if_else(
    variable %in% fixed_cols, "fixed", "varying"
  ),
  
  variable_type = case_when(
    variable %in% binary_cols ~ "binary",
    variable %in% categorical_cols ~ "categorical",
    variable %in% c("admission_dttm", "discharge_dttm") ~ "datetime",
    variable == "elixhauser_count" ~ "count",
    variable == "elixhauser_index" ~ "numeric score",
    TRUE ~ "continuous"
  ),
  
  n_patients = nrow(block0),
  missing_n = colSums(missing_flags),
  missing_pct = round(100 * colMeans(missing_flags), 2)
) %>%
  arrange(desc(covariate_type), desc(missing_pct), variable)

print(missingness_block0, n = Inf)
write_csv(missingness_block0, paste0(project_location, '/', site, '_project_output/missingness_block_0.csv'))

# ----------------- Patient count by number of missing covariates
missingness_per_patient <- tibble(
  n_missing_vars = rowSums(missing_flags)
) %>%
  count(n_missing_vars, name = "n_patients") %>%
  tidyr::complete(n_missing_vars = 0:10, fill = list(n_patients = 0)) %>%
  arrange(n_missing_vars) %>% 
  mutate(pct_patients = round(100*n_patients/dim(block0)[1], 2))

print(missingness_per_patient, n = Inf)

# ----------------- Patient count by number of missing covariates, excluding top 5 sources (vars) of missingness
top5_missing_vars <- names(sort(colSums(missing_flags), decreasing = TRUE))[1:5]

missingness_per_patient_excluding_top5_missing_vars <- tibble(
  n_missing_vars = rowSums(
    select(missing_flags, -all_of(top5_missing_vars))
  )
) %>%
  count(n_missing_vars, name = "n_patients") %>%
  tidyr::complete(n_missing_vars = 0:10, fill = list(n_patients = 0)) %>%
  arrange(n_missing_vars) %>% 
  mutate(pct_patients = round(100*n_patients/dim(missing_flags)[1], 2))

print(top5_missing_vars)
print(missingness_per_patient_excluding_top5_missing_vars, n = Inf)

# ----------------- Missingness across ALL blocks (grain: person period, NOT patient)
missing_flags_all <- assembled_df %>%
  select(all_of(c(fixed_cols, varying_cols))) %>%
  mutate(across(
    everything(),
    ~ is.na(.x) | tolower(trimws(.x)) %in% c("", "na", "n/a", "nan", "<na>", "null",
                                               "na_character_", "na_real_", "na_integer_", "na_complex_",
                                               "missing", "not measured", "not recorded",
                                               "not available", "unavailable")
  ))

missingness_all_blocks <- tibble(
  variable = names(missing_flags_all),
  
  covariate_type = if_else(
    variable %in% fixed_cols, "fixed", "varying"
  ),
  
  variable_type = case_when(
    variable %in% binary_cols ~ "binary",
    variable %in% c(categorical_cols, "avg_pf", "avg_lactate",
                    "avg_sf", "avg_ph", "avg_pco2") ~ "categorical",
    variable %in% c("admission_dttm", "discharge_dttm") ~ "datetime",
    variable == "elixhauser_count" ~ "count",
    variable == "elixhauser_index" ~ "numeric score",
    TRUE ~ "continuous"
  ),
  
  n_rows = nrow(assembled_df),
  missing_n = colSums(missing_flags_all),
  missing_pct = round(100 * colMeans(missing_flags_all), 2)
) %>%
  arrange(desc(covariate_type), desc(missing_pct), variable)

print(missingness_all_blocks, n = Inf)
write_csv(missingness_all_blocks, paste0(project_location, '/', site, '_project_output/missingness_all_blocks.csv'))


# ----------------- Residual missingness by missingness type (all blocks missing or some missing) on the patient level

missing_vars <- c(
  "avg_wbc", "avg_potassium", "avg_bicarb",
  "avg_temp", "avg_map", "avg_rr"
)

# Count missing time blocks separately for each patient and variable
patient_missingness <- assembled_df %>%
  select(patient_id, all_of(missing_vars)) %>%
  tidyr::pivot_longer(
    cols = all_of(missing_vars),
    names_to = "variable",
    values_to = "value"
  ) %>%
  group_by(patient_id, variable) %>%
  summarise(
    n_blocks = n(),
    n_missing = sum(is.na(value)),
    .groups = "drop"
  )

# Restrict the denominator to patients with any missingness
missing_pattern_summary <- patient_missingness %>%
  filter(n_missing > 0) %>%
  group_by(variable) %>%
  summarise(
    patients_with_missing = n(),
    all_missing_n = sum(n_missing == n_blocks),
    some_missing_n = sum(n_missing < n_blocks),
    all_missing_pct = round(
      100 * all_missing_n / patients_with_missing, 2
    ),
    some_missing_pct = round(
      100 * some_missing_n / patients_with_missing, 2
    ),
    .groups = "drop"
  )

n_patients <- n_distinct(assembled_df$patient_id)

missing_pattern_summary <- missing_pattern_summary %>%
  mutate(
    total_patients = n_patients,
    all_missing_pct = round(
      100 * all_missing_n / total_patients, 2
    ),
    some_missing_pct = round(
      100 * some_missing_n / total_patients, 2
    )
  )

missing_pattern_summary
