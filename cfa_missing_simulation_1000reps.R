################################################################################
# Monte Carlo simulation: Missing-data handling in confirmatory factor analysis
#
# Design
#   Population model : 3 correlated factors, 3 continuous indicators each (y1-y9)
#                      loadings = .60, factor variances = 1, factor correlations = .30,
#                      residual variances = 1 - .60^2 = .64, indicator means = 0
#   Sample size      : n = 500
#   Mechanisms       : MCAR, MAR, MNAR (imposed separately on y1, y4, y7)
#   Proportions      : .05, .10, .20, .30, .40 of each target indicator
#   Methods          : listwise deletion, mean imputation, FIML,
#                      multiple imputation (mice "norm", m = 20, maxit = 20)
#   Replications     : 1,000 (one complete data set per replication is reused
#                      across all 15 mechanism-by-proportion conditions)
#   Reference        : the CFA model is also fitted to each complete data set
#                      (method = "complete_data") before missingness is imposed
#
# Reproducibility
#   All random numbers depend only on the replication number:
#     complete data      : set.seed(base_seed + r)
#     condition k        : set.seed(base_seed + 1000 * r + 10 * k)
#     mice               : seed = base_seed + 1000 * r + 10 * k + 1
#   Results therefore do not depend on how replications are split across
#   computers or cores. The published results were produced on two computers
#   (replications 1-500 and 501-1000) with the settings below.
#
# Changes relative to the code that produced the published results
#   1. The convergence check for multiple imputation was corrected. lavaan.mi
#      stores one logical vector per imputation (converged, SE, Heywood.lv,
#      Heywood.ov); the original helper misread this structure and recorded
#      0 for every multiple-imputation analysis. Estimates and fit indices
#      were not affected.
#   2. SRMR without the mean structure (srmr_bentler_nomean) is now saved.
#      lavaan adds a mean structure under FIML, so the default SRMR for FIML
#      includes mean residuals; srmr_nomean makes SRMR comparable across methods.
#   3. The complete-data reference fit is saved.
#   None of these changes alters the random-number sequence, so estimates
#   and fit indices reproduce the published results exactly.
#
# Usage
#   source("cfa_missing_simulation.R")
#   Set replication_start / replication_end in CONFIG. A test run with
#   replications 1-10 takes a few minutes; the full run takes many hours.
#   The run can be interrupted and restarted: finished replications are kept.
################################################################################

# =============================================================================
# 0. Packages
# =============================================================================
required_packages <- c("lavaan", "lavaan.mi", "mice", "parallel")
missing_pkgs <- required_packages[!vapply(required_packages, requireNamespace,
                                          logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop("Please install: ", paste(missing_pkgs, collapse = ", "))
}
suppressPackageStartupMessages({
  library(lavaan)
  library(lavaan.mi)
  library(mice)
  library(parallel)
})

# =============================================================================
# 1. Configuration
# =============================================================================
CONFIG <- list(
  n_obs              = 500,
  loading_value      = 0.6,
  latent_correlation = 0.3,
  replications       = 1000,
  mechanisms         = c("MCAR", "MAR", "MNAR"),
  missing_rates      = c(0.05, 0.10, 0.20, 0.30, 0.40),
  strength           = 1,                       # kappa in w_i = exp(kappa * z_i)
  target_vars        = c("y1", "y4", "y7"),
  mi_m               = 20,
  mi_maxit           = 20,
  mi_method          = "norm",
  base_seed          = 20230418,
  replication_start  = 1,
  replication_end    = 1000,                    # full study: replications 1-1000
  n_cores            = 1,                       # > 1 runs replications in parallel
  output_dir         = "simulation_output",
  published_results  = NULL                     # optional path to the published
                                                # results CSV for verification
)

# =============================================================================
# 2. Population and analysis models
# =============================================================================
build_population_model <- function(loading, latent_cor, residual_var) {
  paste0(
    "F1 =~ ", loading, "*y1 + ", loading, "*y2 + ", loading, "*y3\n",
    "F2 =~ ", loading, "*y4 + ", loading, "*y5 + ", loading, "*y6\n",
    "F3 =~ ", loading, "*y7 + ", loading, "*y8 + ", loading, "*y9\n",
    "F1 ~~ 1*F1\nF2 ~~ 1*F2\nF3 ~~ 1*F3\n",
    "F1 ~~ ", latent_cor, "*F2\n",
    "F1 ~~ ", latent_cor, "*F3\n",
    "F2 ~~ ", latent_cor, "*F3\n",
    paste0("y", 1:9, " ~~ ", residual_var, "*y", 1:9, collapse = "\n")
  )
}

ANALYSIS_MODEL <- "
F1 =~ y1 + y2 + y3
F2 =~ y4 + y5 + y6
F3 =~ y7 + y8 + y9
"

POPULATION_MODEL <- build_population_model(
  loading      = CONFIG$loading_value,
  latent_cor   = CONFIG$latent_correlation,
  residual_var = 1 - CONFIG$loading_value^2
)

# =============================================================================
# 3. Missing-data mechanisms
# =============================================================================
z_standardize <- function(x) {
  s <- stats::sd(x)
  if (is.na(s) || s == 0) return(rep(0, length(x)))
  as.numeric((x - mean(x)) / s)
}

# Fixed-count, probability-weighted sampling without replacement.
# Weights w_i = exp(kappa * z_i); rows are drawn sequentially, so the draw
# probability at each step is w_i / sum of the weights of rows not yet drawn.
weighted_missing_indices <- function(score, missing_rate, strength = 1) {
  n <- length(score)
  n_missing <- round(n * missing_rate)
  if (n_missing == 0) return(integer(0))
  if (n_missing >= n) return(seq_len(n))
  w <- exp(strength * z_standardize(score))
  w[!is.finite(w)] <- 1
  w[w <= 0] <- .Machine$double.eps
  sample(seq_len(n), size = n_missing, replace = FALSE, prob = w)
}

make_mcar <- function(data, missing_rate, target_vars) {
  out <- data
  n_missing <- round(nrow(data) * missing_rate)
  for (v in target_vars) {
    out[sample(seq_len(nrow(data)), size = n_missing, replace = FALSE), v] <- NA
  }
  out
}

# MAR: missingness in a target indicator depends on the mean of the two
# fully observed indicators of the same factor.
make_mar <- function(data, missing_rate, strength, target_vars,
                     driver_map = list(y1 = c("y2", "y3"),
                                       y4 = c("y5", "y6"),
                                       y7 = c("y8", "y9"))) {
  out <- data
  for (v in target_vars) {
    driver <- rowMeans(data[, driver_map[[v]], drop = FALSE])
    out[weighted_missing_indices(driver, missing_rate, strength), v] <- NA
  }
  out
}

# MNAR (self-masking): missingness depends on the target value itself.
make_mnar <- function(data, missing_rate, strength, target_vars) {
  out <- data
  for (v in target_vars) {
    out[weighted_missing_indices(data[[v]], missing_rate, strength), v] <- NA
  }
  out
}

apply_missing_mechanism <- function(data, mechanism, missing_rate,
                                    strength, target_vars) {
  switch(toupper(mechanism),
         MCAR = make_mcar(data, missing_rate, target_vars),
         MAR  = make_mar(data, missing_rate, strength, target_vars),
         MNAR = make_mnar(data, missing_rate, strength, target_vars),
         stop("Unknown mechanism: ", mechanism))
}

# =============================================================================
# 4. Handling methods
# =============================================================================
mean_impute_targets <- function(data, target_vars) {
  out <- data
  for (v in target_vars) {
    out[[v]][is.na(out[[v]])] <- mean(out[[v]], na.rm = TRUE)
  }
  out
}

fit_listwise <- function(data, model) {
  lavaan::cfa(model, data = data, std.lv = TRUE, missing = "listwise")
}
fit_mean_imputation <- function(data, model, target_vars) {
  lavaan::cfa(model, data = mean_impute_targets(data, target_vars), std.lv = TRUE)
}
fit_fiml <- function(data, model) {
  lavaan::cfa(model, data = data, std.lv = TRUE, missing = "fiml")
}
fit_multiple_imputation <- function(data, model, target_vars, m, maxit,
                                    seed, imputation_method) {
  method_vector <- setNames(rep("", ncol(data)), names(data))
  method_vector[target_vars] <- imputation_method
  predictor_matrix <- mice::make.predictorMatrix(data)
  diag(predictor_matrix) <- 0
  imp <- mice::mice(data, m = m, maxit = maxit, method = method_vector,
                    predictorMatrix = predictor_matrix,
                    printFlag = FALSE, seed = seed)
  lavaan.mi::cfa.mi(model, data = imp, std.lv = TRUE)
}

# =============================================================================
# 5. Output extraction
# =============================================================================
MI_OMIT <- c("no.conv", "no.se")

extract_fit_indices <- function(fit) {
  measures <- c("chisq", "df", "pvalue", "cfi", "tli", "rmsea", "srmr")
  is_mi <- inherits(fit, "lavaan.mi")
  fm <- if (is_mi) {
    lavaan::fitMeasures(fit, fit.measures = measures, omit.imps = MI_OMIT)
  } else {
    lavaan::fitMeasures(fit, fit.measures = measures)
  }
  fm <- setNames(as.numeric(fm[measures]), measures)
  srmr_nomean <- tryCatch({
    v <- if (is_mi) {
      lavaan::fitMeasures(fit, fit.measures = "srmr_bentler_nomean",
                          omit.imps = MI_OMIT)
    } else {
      lavaan::fitMeasures(fit, fit.measures = "srmr_bentler_nomean")
    }
    as.numeric(v[1])
  }, error = function(e) NA_real_)
  # Without a mean structure the two SRMR versions are identical.
  if (is.na(srmr_nomean)) srmr_nomean <- fm[["srmr"]]
  c(fm, srmr_nomean = srmr_nomean)
}

extract_parameter_table <- function(fit) {
  if (inherits(fit, "lavaan.mi")) {
    lavaan.mi::parameterEstimates.mi(fit, standardized = TRUE, ci = FALSE,
                                     asymptotic = TRUE, omit.imps = MI_OMIT)
  } else {
    lavaan::parameterEstimates(fit, standardized = TRUE, ci = FALSE)
  }
}

# Per-replication error summaries across the K parameters of one class.
# Bias, MAE and RMSE across replications are computed in the analysis script
# (RMSE as the square root of the mean of the squared per-replication values).
error_summaries <- function(estimates, true_value) {
  e <- estimates - true_value
  e <- e[is.finite(e)]
  if (length(e) == 0) return(c(bias = NA_real_, mae = NA_real_, rms = NA_real_))
  c(bias = mean(e), mae = mean(abs(e)), rms = sqrt(mean(e^2)))
}

detect_heywood_case <- function(pt) {
  variance_rows <- pt$op == "~~" & pt$lhs == pt$rhs
  loading_rows  <- pt$op == "=~"
  as.integer(any(pt$est[variance_rows] < 0, na.rm = TRUE) ||
             any(abs(pt$std.all[loading_rows]) > 1, na.rm = TRUE))
}

# lavaan.mi: @convergence is a list with one logical vector per imputation:
# (1) converged, (2) SEs computed, (3) Psi non-positive-definite,
# (4) Theta non-positive-definite.
mi_convergence_status <- function(fit) {
  cv <- do.call(rbind, fit@convergence)
  list(n_imp_converged    = sum(cv[, 1]),
       all_converged      = all(cv[, 1]),
       all_se             = all(cv[, 2]),
       any_npd_imputation = as.integer(any(cv[, 3] | cv[, 4])))
}

estimation_status <- function(fit, pt) {
  heywood <- detect_heywood_case(pt)
  if (inherits(fit, "lavaan.mi")) {
    s <- mi_convergence_status(fit)
    return(list(
      converged          = as.integer(s$all_converged),
      admissible         = as.integer(s$all_converged && s$all_se && heywood == 0L),
      heywood_case       = heywood,
      n_imp_converged    = s$n_imp_converged,
      any_npd_imputation = s$any_npd_imputation))
  }
  converged  <- isTRUE(tryCatch(lavaan::lavInspect(fit, "converged"),
                                error = function(e) FALSE))
  post_check <- isTRUE(tryCatch(lavaan::lavInspect(fit, "post.check"),
                                error = function(e) FALSE))
  list(converged = as.integer(converged),
       admissible = as.integer(converged && post_check && heywood == 0L),
       heywood_case = heywood,
       n_imp_converged = NA_integer_,
       any_npd_imputation = NA_integer_)
}

RESULT_COLUMNS <- c(
  "replication", "mechanism", "missing_rate", "method", "n_used",
  "chisq", "df", "pvalue", "cfi", "tli", "rmsea", "srmr", "srmr_nomean",
  "converged", "admissible", "heywood_case", "n_imp_converged",
  "any_npd_imputation",
  "loading_bias", "loading_mae", "loading_rms",
  "latent_cor_bias", "latent_cor_mae", "latent_cor_rms")

result_row <- function(fit, replication, mechanism, missing_rate,
                       method, n_used) {
  fi <- extract_fit_indices(fit)
  pt <- extract_parameter_table(fit)
  st <- estimation_status(fit, pt)
  ld <- error_summaries(pt$est[pt$op == "=~"], 0.6)
  lc <- error_summaries(pt$est[pt$op == "~~" &
                               pt$lhs %in% c("F1", "F2", "F3") &
                               pt$rhs %in% c("F1", "F2", "F3") &
                               pt$lhs != pt$rhs], 0.3)
  data.frame(
    replication = replication, mechanism = mechanism,
    missing_rate = missing_rate, method = method, n_used = n_used,
    chisq = fi[["chisq"]], df = fi[["df"]], pvalue = fi[["pvalue"]],
    cfi = fi[["cfi"]], tli = fi[["tli"]], rmsea = fi[["rmsea"]],
    srmr = fi[["srmr"]], srmr_nomean = fi[["srmr_nomean"]],
    converged = st$converged, admissible = st$admissible,
    heywood_case = st$heywood_case, n_imp_converged = st$n_imp_converged,
    any_npd_imputation = st$any_npd_imputation,
    loading_bias = ld[["bias"]], loading_mae = ld[["mae"]],
    loading_rms = ld[["rms"]],
    latent_cor_bias = lc[["bias"]], latent_cor_mae = lc[["mae"]],
    latent_cor_rms = lc[["rms"]])
}

failed_row <- function(replication, mechanism, missing_rate, method, n_used) {
  row <- as.data.frame(setNames(as.list(rep(NA, length(RESULT_COLUMNS))),
                                RESULT_COLUMNS))
  row$replication <- replication; row$mechanism <- mechanism
  row$missing_rate <- missing_rate; row$method <- method
  row$n_used <- n_used; row$converged <- 0L; row$admissible <- 0L
  row
}

# =============================================================================
# 6. One condition and one replication
# =============================================================================
condition_seed <- function(base_seed, replication, condition_index) {
  as.integer(base_seed + replication * 1000 + condition_index * 10)
}

run_one_condition <- function(complete_data, replication, mechanism,
                              missing_rate, config) {
  incomplete <- apply_missing_mechanism(complete_data, mechanism, missing_rate,
                                        config$strength, config$target_vars)
  n_cc <- sum(stats::complete.cases(incomplete))
  n_all <- nrow(incomplete)
  mi_seed <- condition_seed(config$base_seed, replication,
                            config$.condition_index) + 1L
  runners <- list(
    listwise_deletion = list(n = n_cc, f = function()
      fit_listwise(incomplete, ANALYSIS_MODEL)),
    mean_imputation = list(n = n_all, f = function()
      fit_mean_imputation(incomplete, ANALYSIS_MODEL, config$target_vars)),
    fiml = list(n = n_all, f = function()
      fit_fiml(incomplete, ANALYSIS_MODEL)),
    multiple_imputation = list(n = n_all, f = function()
      fit_multiple_imputation(incomplete, ANALYSIS_MODEL, config$target_vars,
                              config$mi_m, config$mi_maxit, mi_seed,
                              config$mi_method)))
  rows <- lapply(names(runners), function(method) {
    out <- tryCatch({
      fit <- runners[[method]]$f()
      result_row(fit, replication, mechanism, missing_rate, method,
                 runners[[method]]$n)
    }, error = function(e) NULL)
    if (is.null(out)) {
      out <- failed_row(replication, mechanism, missing_rate, method,
                        runners[[method]]$n)
    }
    out
  })
  do.call(rbind, rows)
}

run_one_replication <- function(replication, config, condition_grid, rep_dir) {
  rep_file <- file.path(rep_dir, sprintf("rep_%05d.csv", replication))
  if (file.exists(rep_file)) return(invisible(rep_file))

  set.seed(config$base_seed + replication)
  complete_data <- lavaan::simulateData(POPULATION_MODEL,
                                        sample.nobs = config$n_obs,
                                        meanstructure = FALSE)

  # Complete-data reference (uses no random numbers).
  reference <- tryCatch(
    result_row(lavaan::cfa(ANALYSIS_MODEL, data = complete_data, std.lv = TRUE),
               replication, "NONE", 0, "complete_data", nrow(complete_data)),
    error = function(e) failed_row(replication, "NONE", 0, "complete_data",
                                   nrow(complete_data)))

  rows <- vector("list", nrow(condition_grid))
  for (k in seq_len(nrow(condition_grid))) {
    set.seed(condition_seed(config$base_seed, replication, k))
    config$.condition_index <- k
    rows[[k]] <- run_one_condition(complete_data, replication,
                                   condition_grid$mechanism[k],
                                   condition_grid$missing_rate[k], config)
  }
  out <- do.call(rbind, c(list(reference), rows))
  tmp <- paste0(rep_file, ".tmp")
  utils::write.csv(out, tmp, row.names = FALSE)
  file.rename(tmp, rep_file)
  invisible(rep_file)
}

# =============================================================================
# 7. Run, combine, and verify
# =============================================================================
run_simulation <- function(config = CONFIG) {
  rep_dir <- file.path(config$output_dir, "per_replication")
  dir.create(rep_dir, recursive = TRUE, showWarnings = FALSE)

  # Same ordering as the original code: mechanism varies fastest.
  condition_grid <- expand.grid(mechanism = config$mechanisms,
                                missing_rate = config$missing_rates,
                                KEEP.OUT.ATTRS = FALSE,
                                stringsAsFactors = FALSE)
  reps <- seq.int(config$replication_start, config$replication_end)

  if (config$n_cores > 1) {
    cl <- parallel::makePSOCKcluster(config$n_cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterEvalQ(cl, suppressPackageStartupMessages({
      library(lavaan); library(lavaan.mi); library(mice)
    }))
    parallel::clusterExport(cl, ls(globalenv()), envir = globalenv())
    parallel::parLapplyLB(cl, reps, run_one_replication, config = config,
                          condition_grid = condition_grid, rep_dir = rep_dir)
  } else {
    for (r in reps) {
      message("Replication ", r)
      run_one_replication(r, config, condition_grid, rep_dir)
    }
  }

  files <- sort(list.files(rep_dir, pattern = "^rep_[0-9]+\\.csv$",
                           full.names = TRUE))
  results <- do.call(rbind, lapply(files, utils::read.csv))
  utils::write.csv(results, file.path(config$output_dir,
                                      "simulation_results.csv"),
                   row.names = FALSE)
  writeLines(utils::capture.output(utils::sessionInfo()),
             file.path(config$output_dir, "session_info.txt"))
  message("Saved ", nrow(results), " rows from ", length(files),
          " replications.")
  invisible(results)
}

# Compares the new run with the published results for the replications they
# share. Differences should be zero (up to numerical precision) for all fit
# indices and parameter summaries.
verify_against_published <- function(results, published_csv) {
  pub <- utils::read.csv(published_csv)
  key <- c("replication", "mechanism", "missing_rate", "method")
  pub$missing_rate <- round(pub$missing_rate, 2)
  results$missing_rate <- round(results$missing_rate, 2)
  m <- merge(results, pub, by = key, suffixes = c("_new", "_pub"))
  checks <- c(chisq = "chisq", cfi = "cfi", rmsea = "rmsea", srmr = "srmr",
              loading_bias = "loading_bias_mean")
  out <- vapply(names(checks), function(v) {
    max(abs(m[[paste0(v, if (v == "loading_bias") "" else "_new")]] -
            m[[if (v == "loading_bias") checks[[v]] else paste0(v, "_pub")]]),
        na.rm = TRUE)
  }, numeric(1))
  message("Rows compared: ", nrow(m))
  print(out)
  invisible(out)
}

results <- run_simulation(CONFIG)
if (!is.null(CONFIG$published_results)) {
  verify_against_published(results, CONFIG$published_results)
}
