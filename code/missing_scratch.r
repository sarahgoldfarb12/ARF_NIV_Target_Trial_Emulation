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

covariates <- c("icu_arm", "time_block", "age", "year", "bmi", "first_hospital_id" , "first_hospital_type", "albumin_baseline",          
  "device_category_baseline", "pulmonary_vasc", "renal_failure", "liver_disease", "metastatic_cancer", "lung_disease",
  "elixhauser_index", "code_status_category_baseline", "avg_temp_baseline", "avg_map_baseline",         
  "avg_hr_baseline", "avg_rr_baseline", "avg_sodium_baseline", "avg_potassium_baseline", "avg_wbc_baseline", "avg_bicarb_baseline",         
  "avg_lactate_baseline", "avg_pco2_baseline", "avg_ph_baseline", "avg_sf_raw_baseline",  "avg_pf_baseline",             
  "sofa_brain_baseline", "sofa_liver_baseline", "sofa_coagulation_baseline", "sofa_kidney_baseline", 
  "antihypertensive_drip_baseline")


test_analytic_df <- read_csv('/projects/CLIF-analysis/ARF_NIV_Target_Trial_Emulation/private_tables/analytic_df.csv')


test <- test_analytic_df |> select(c(outcomes_vector, covariates, 'trimmed_block_ipcw', 'hospital_block_id', 't_0', 'hospitalization_id')) |> 
filter(time_block==2, 
icu_arm==0) |>
  mutate(any_missing = if_any(everything(), is.na),
  hospitalization_id=format(hospitalization_id, scientific=F))

missing <- test |>
  filter(any_missing==T) 