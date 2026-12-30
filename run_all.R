if (!file.exists("meps_files.csv") || !dir.exists("R")) {
  stop("Please open meps-antibiotic-acquisition.Rproj first, so that the project ",
       "folder is the working directory, and then run this file again.", call. = FALSE)
}

# Packages ----
needed <- c("data.table", "haven", "survey")
missing_packages <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages) > 0) {
  message("Installing R packages: ", paste(missing_packages, collapse = ", "))
  install.packages(missing_packages, repos = "https://cloud.r-project.org")
}

start_time <- Sys.time()

# Analysis ----
source("R/00_settings_and_functions.R")
source("R/01_download_data.R")
source("R/02_build_analysis_file.R")
source("R/03_main_analysis.R")
source("R/04_sensitivity_analyses.R")
source("R/05_tables.R")

# Key results ----
t1 <- table_1
key <- function(row_label, per) t1[row == row_label & period == per, display]
cat("\n================ KEY RESULTS (compare with Table 1) ================\n")
cat(sprintf("Study sample: %s adults, %s person-years\n",
            format(sample_counts[measure == "adults", value], big.mark = ","),
            format(sample_counts[measure == "person_years", value], big.mark = ",")))
cat("Adults acquiring a linked systemic antibiotic, weighted % (95% CI)\n")
rows <- c("Cold or URI (J00, J06)" = "Cold or URI (J00, J06)", "Common cold (J00)" = "  Common cold (J00)",
          "Acute URI, multiple or unspecified sites (J06)" = "  Acute URI (J06)",
          "Bronchitis (J20, J40)" = "Bronchitis (J20, J40)", "Acute bronchitis, J20 only" = "  J20 only",
          "Bronchitis not specified, any J40 record" = "  Any J40 record")
for (r in names(rows)) {
  cat(sprintf("  %-23s 2018-2019: %-20s 2021-2024: %-20s change: %s\n", rows[[r]],
              key(r, "pre"), key(r, "post"), key(r, "post-pre")))
}
cat(sprintf("Difference in change, cold or URI minus bronchitis: %s percentage points\n",
            key("Difference in change, cold or URI minus bronchitis", "post-pre")))
cat(sprintf("Adjusted odds ratio, 2021-2024 vs 2018-2019: cold or URI %s; bronchitis %s\n",
            key("Cold or URI (J00, J06)", "adjusted odds ratio"), key("Bronchitis (J20, J40)", "adjusted odds ratio")))
cat(sprintf("Ratio of odds ratios, bronchitis to cold or URI: %s\n",
            key("Ratio of odds ratios, bronchitis to cold or URI", "adjusted odds ratio")))
cat("====================================================================\n")

# Check against expected output ----
source("R/06_compare_with_expected.R")
cat(sprintf("Run time: %.1f minutes\n", as.numeric(difftime(Sys.time(), start_time, units = "mins"))))
