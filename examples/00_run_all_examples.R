#' =============================================================================
#' GLmom Package - Run All Examples
#' =============================================================================
#' This script runs all GLmom package examples sequentially.
#' Each example can also be run independently.
#'
#' Examples:
#'   01_stationary_gev.R     - Stationary GEV estimation with glme.gev()
#'   02_nonstationary_gev11.R - Non-stationary GEV11 with glme.gev11()
#'   03_model_averaging.R    - Model averaging with ma.gev()
#'   04_compatibility_functions.R - nsgev() and gado.prop_11()
#'   05_magev_diagnostics.R  - MAGEV diagnostic plots and new datasets
#'   06_endpoint_sensitivity.R - Return levels near a finite endpoint
#'   07_validation_refit.R   - Omit one loss or repeat the fits
#'   08_root_sensitivity.R   - Generate and refit at alternative roots
#'   09_regression_average.R - Quantile averaging with common slopes
#'   10_paired_changes.R     - Compare changes on common samples
#'
#' Usage:
#'   source("00_run_all_examples.R")
#'
#' Or run individual examples:
#'   source("01_stationary_gev.R")
#' =============================================================================

cat("
================================================================================
                    GLmom Package - Complete Examples
================================================================================

This script runs all examples for the GLmom R package.
Package: GLmom - Generalized L-Moment Estimation for Extreme Value Distributions

References:
- Shin et al. (2026). HSJ, 71(16), 3586-3604 (GLME)
- Shin et al. (2025). JKSS, 54, 947-970 (NSGEV)
- Shin et al. (2026). SERA, 40(2), 47 (MAGEV)

================================================================================
")

# Check if GLmom is installed
if (!requireNamespace("GLmom", quietly = TRUE)) {
  stop("GLmom package is not installed. Please install it first:\n",
       "  remotes::install_github('sygstat/GLmom')")
}

# source() supplies an ofile frame. At top level Rscript uses --file.
script_dir <- local({
  files <- unlist(lapply(sys.frames(), function(x) x$ofile), use.names = FALSE)
  if (!length(files)) files <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  if (length(files)) dirname(normalizePath(files[length(files)])) else getwd()
})

# List of example scripts
examples <- c(
  "01_stationary_gev.R",
  "02_nonstationary_gev11.R",
  "03_model_averaging.R",
  "04_compatibility_functions.R",
  "05_magev_diagnostics.R"
)
if (utils::packageVersion("GLmom") >= "2.5.0") {
  examples <- c(examples, "06_endpoint_sensitivity.R")
} else {
  message("Example 6 requires GLmom 2.5.0 or later.")
}
if (utils::packageVersion("GLmom") >= "2.3.0") {
  examples <- c(examples, "07_validation_refit.R")
} else {
  message("Example 7 uses the validation diagnostics in GLmom 2.3.0 or later.")
}

if (utils::packageVersion("GLmom") >= "2.8.0") {
  examples <- c(examples, "08_root_sensitivity.R")
}

if (utils::packageVersion("GLmom") >= "2.9.0") {
  examples <- c(examples, "09_regression_average.R")
}

if (utils::packageVersion("GLmom") >= "2.10.0") {
  examples <- c(examples, "10_paired_changes.R")
}

# Run each example
failures <- character()
for (ex in examples) {
  cat("\n")
  cat(rep("=", 80), "\n", sep = "")
  cat("Running:", ex, "\n")
  cat(rep("=", 80), "\n", sep = "")

  ex_path <- file.path(script_dir, ex)
  if (file.exists(ex_path)) {
    result <- tryCatch(source(ex_path, local = new.env(parent = environment())),
                       error = identity)
    if (inherits(result, "error")) {
      message(ex, " failed. ", conditionMessage(result))
      failures <- c(failures, ex)
    }
  } else {
    message("File not found. ", ex_path)
    failures <- c(failures, ex)
  }
  cat("\n")
}
if (length(failures)) stop("Failed examples. ", paste(failures, collapse = ", "))

cat("
================================================================================
                         All Examples Completed
================================================================================

For more information:
- Package documentation: help(package = 'GLmom')
- GitHub: https://github.com/sygstat/GLmom
- Contact: syg.stat@etri.re.kr

================================================================================
")
