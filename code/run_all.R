# run_all.R
# Runs 01_script.R through 05_script.R sequentially and saves output to log/
## ----Install Packages---------------------------------------------------------
packages <- c(
                  "yaml"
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

# Find project root
project_root <- normalizePath(getwd())
    
    # Read YAML config
config <- yaml::read_yaml(file.path(project_root, "config", "config.yaml"))
project_location <- config$project_location
site <- config$institution

log_dir <- file.path(paste0(project_location, 'log'))
if (!dir.exists(log_dir)) {
  dir.create(log_dir, recursive = TRUE)
}

log_file <- file.path(
  log_dir,
  sprintf("run_all_%s_%s.log", site, format(Sys.time(), "%Y%m%d_%H%M%S"))
)

log_con <- file(log_file, open = "wt")
sink(log_con, split = TRUE)
sink(log_con, type = "message")

on.exit({
  sink(type = "message")
  sink()
  close(log_con)
}, add = TRUE)

scripts <- c(
  "00_cohort_selection.R",
  "01_capacity_ratio.R",
  "02_cohort_discretized.R",
  "03_missingness_analysis.R",
  "04_ccw_analysis_working_SL3.R",
  "05_outcome_analysis.R"
)
code_dir <- file.path(paste0(project_location, 'code'))
script_paths <- file.path(code_dir, scripts)

message("=== Pipeline started at ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " ===")
message("Site: ", site)
message("Code directory: ", code_dir)
message("Log file: ", log_file)

for (i in seq_along(scripts)) {
  scr_name <- scripts[i]
  scr_path <- script_paths[i]

  if (!file.exists(scr_path)) {
    stop("Missing script: ", scr_path, call. = FALSE)
  }

  message("\n--- Starting ", scr_name, " at ", format(Sys.time(), "%H:%M:%S"), " ---")
  t0 <- proc.time()

  # Use chdir = TRUE so relative paths inside each script resolve cleanly
  source(
    scr_path,
    local = .GlobalEnv,
    chdir = TRUE,
    echo = TRUE,
    max.deparse.length = 120
  )

  elapsed_min <- (proc.time() - t0)[["elapsed"]] / 60
  message(sprintf("--- Finished %s in %.2f minutes ---", scr_name, elapsed_min))
}

message("\n=== Pipeline completed successfully at ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " ===")