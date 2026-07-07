
# IPTW BOOT STRAP SAMPLING TO GENERATE 95%CI ------------------------------


## ============================
## PARALLEL BOOTSTRAP (Windows-safe, sends only indices)
## ============================

## ---- Reset session ----
rm(list = ls()); gc(); cat("\014")

## ---- Libraries ----
library(dplyr)
library(boot)
library(readr)      # write_csv
library(writexl)    # write_xlsx
library(parallel)

## ---- User inputs ----
populations <- list(
  A = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population AN",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population AN"
  ),
  B = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population BN2",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population BN2"
  ),  

  
  B2 = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population BN",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population BN"
  ),
  C = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population CN",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population CN"
  ),
  
C2 = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population CN2",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population CN2"
  ),
  D = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population AN2",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population AN2"
  ))
  #E = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population BR2",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population BR2"
  ),
  C3 = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population AR2",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population AR2"
  )
  
)


# Core variables
outcome_var   <- "MACE_Death"        # binary 0/1
followup_var  <- "follow_up_time"    # person-time
treatment_var <- "Treatment"         # "DPP4" or "GLP1"
treat_levels  <- c("DPP4", "GLP1")   # DPP4 is reference

# Boot settings
B <- 1000
set.seed(20250812)

# Covariate file
path_covariates <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/variable_groups3.rds"



## ---- Helpers ----

# IR metrics (per 1000 PY), DPP4 is reference
compute_ir_metrics <- function(data, weight) {
  d <- data %>%
    mutate(.w = weight) %>%
    group_by(.data[[treatment_var]]) %>%
    summarise(
      events_w = sum(.data[[outcome_var]]  * .w, na.rm = TRUE),
      py_w     = sum(.data[[followup_var]] * .w, na.rm = TRUE),
      .groups  = "drop"
    )
  
  if (!all(treat_levels %in% d[[treatment_var]])) {
    return(c(IR_DPP4 = NA_real_, IR_GLP1 = NA_real_, IRD = NA_real_, IRR = NA_real_))
  }
  
  d <- d[match(treat_levels, d[[treatment_var]]), ]
  ir_dpp4 <- ifelse(d$py_w[1] > 0, d$events_w[1] / d$py_w[1] * 1000, NA_real_)
  ir_glp1 <- ifelse(d$py_w[2] > 0, d$events_w[2] / d$py_w[2] * 1000, NA_real_)
  
  irr <- ifelse(!is.na(ir_glp1) && !is.na(ir_dpp4) && ir_dpp4 > 0, ir_glp1 / ir_dpp4, NA_real_)
  ird <- ifelse(!is.na(ir_glp1) && !is.na(ir_dpp4), ir_glp1 - ir_dpp4, NA_real_)
  
  c(IR_DPP4 = ir_dpp4, IR_GLP1 = ir_glp1, IRD = ird, IRR = irr)
}

# Fast-ish PS fit: try fastglm if available; else glm.fit
fit_ps_and_predict <- function(d, covars_use) {
  x <- model.matrix(reformulate(covars_use), data = d)  # adds intercept
  y <- d$trt_dummy
  
  if (requireNamespace("fastglm", quietly = TRUE)) {
    m <- fastglm::fastglm(x, y, family = binomial())
    eta <- as.vector(x %*% m$coefficients)  # linear predictor
  } else {
    m <- stats::glm.fit(x = x, y = y, family = binomial())
    eta <- as.vector(x %*% m$coefficients)
  }
  stats::plogis(eta)  # convert logit to prob
}

# Bootstrap statistic: fit PS -> IPTW -> SIPTW -> truncations, return metrics
boot_stat <- function(data, indices, covars_all) {
  d <- data[indices, , drop = FALSE]
  
  covars_use <- covars_all[covars_all %in% names(d)]
  if (!length(covars_use)) stop("No covariates available in bootstrap sample.")
  
  # PS -> IPTW
  ps   <- fit_ps_and_predict(d, covars_use)                      # P(T=1|X)
  iptw <- ifelse(d$trt_dummy == 1, 1 / ps, 1 / (1 - ps))
  
  # Stabilized IPTW (ATE)
  p_t1  <- mean(d$trt_dummy == 1, na.rm = TRUE)
  siptw <- ifelse(d$trt_dummy == 1, iptw * p_t1, iptw * (1 - p_t1))
  
  # Truncations
  p1  <- quantile(siptw, 0.01, na.rm = TRUE)
  p99 <- quantile(siptw, 0.99, na.rm = TRUE)
  siptw_trunc_1_99 <- pmin(pmax(siptw, p1), p99)
  siptw_trunc30    <- pmin(siptw, 30)
  
  # Return concatenated metrics (DPP4 ref) for each weight set
  c(
    compute_ir_metrics(d, siptw),
    compute_ir_metrics(d, siptw_trunc_1_99),
    compute_ir_metrics(d, siptw_trunc30)
  )
}

# Percentile CI helper
percentile_ci <- function(boot_obj, idx, conf = 0.95) {
  ci <- try(boot.ci(boot_obj, type = "perc", conf = conf, index = idx), silent = TRUE)
  if (inherits(ci, "try-error") || is.null(ci) || is.null(ci$percent)) return(c(NA_real_, NA_real_))
  c(ci$percent[4], ci$percent[5])  # LCL, UCL
}

## ---- MAIN: loop A/B/C with PSOCK cluster per population ----
for (pop in names(populations)) {
  message("\n--- Population ", pop, " ---")
  
  path_data    <- populations[[pop]]$path_data
  path_results <- populations[[pop]]$path_results
  
  out_dir <- file.path(path_results, "New_CI_incidence_rate_results")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  
  cohort_path <- file.path(path_data, "Final_cohort.rds")
  if (!file.exists(cohort_path)) {
    warning("Missing cohort for Population ", pop, ": ", cohort_path)
    next
  }
  cohort <- readRDS(cohort_path)
  
  # Treatment coding (DPP4 ref) and trt_dummy
  cohort[[treatment_var]] <- factor(as.character(cohort[[treatment_var]]),
                                    levels = treat_levels)
  cohort$trt_dummy <- ifelse(cohort[[treatment_var]] == "GLP1", 1,
                             ifelse(cohort[[treatment_var]] == "DPP4", 0, NA))
  stopifnot(all(!is.na(cohort$trt_dummy)))
  
  # Check core columns
  needed <- c(outcome_var, followup_var, treatment_var)
  miss <- setdiff(needed, names(cohort))
  if (length(miss)) stop("Population ", pop, " missing: ", paste(miss, collapse = ", "))
  
  # Covariate list from var_groups (no splines)
  var_groups <- readRDS(path_covariates)
  baseline_covariates <- var_groups$baseline_covariates
  medications <- var_groups$medications[!var_groups$medications %in% "SGLT2"]  # exclude SGLT2
  comorbidities <- var_groups$comorbidities
  
  all_covariates <- c(baseline_covariates, medications, comorbidities)
  all_covariates <- all_covariates[all_covariates %in% names(cohort)]
  if (!length(all_covariates)) stop("No matching covariates found in ", pop, ".")
  
  # ---- Point estimates (no resampling) ----
  point_est <- boot_stat(cohort, seq_len(nrow(cohort)), all_covariates)
  
  # ---- Parallel boot (Windows-safe: export cohort once; send only indices) ----
  n_cores <- max(1L, parallel::detectCores() - 1L)
  cl <- parallel::makeCluster(n_cores, type = "PSOCK")
  
  # Load packages & export big objects/functions to workers ONCE
  parallel::clusterEvalQ(cl, { library(dplyr) })
  parallel::clusterExport(
    cl,
    varlist = c("cohort",                       # big data lives on workers
                "all_covariates",
                "outcome_var","followup_var","treatment_var","treat_levels",
                "compute_ir_metrics","fit_ps_and_predict","boot_stat"),
    envir = environment()
  )
  
  # Wrapper that uses global 'cohort' on the worker; boot passes only indices
  boot_stat_global <- function(dummy, indices) {
    boot_stat(cohort, indices, all_covariates)
  }
  
  set.seed(20250812)
  boot_obj <- boot(
    data      = seq_len(nrow(cohort)),  # only a small vector of row ids
    statistic = boot_stat_global,       # uses worker's global 'cohort'
    R         = B,
    parallel  = "snow",
    ncpus     = n_cores,
    cl        = cl
  )
  parallel::stopCluster(cl)
  
  # ---- Assemble results ----
  stat_names <- c(
    paste0(c("IR_DPP4","IR_GLP1","IRD","IRR"), "_siptw"),
    paste0(c("IR_DPP4","IR_GLP1","IRD","IRR"), "_siptw_trunc_1_99"),
    paste0(c("IR_DPP4","IR_GLP1","IRD","IRR"), "_siptw_trunc30")
  )
  
  res <- data.frame(
    Metric   = stat_names,
    Estimate = as.numeric(point_est),
    LCL      = NA_real_,
    UCL      = NA_real_
  )
  
  for (j in seq_along(stat_names)) {
    ci <- percentile_ci(boot_obj, j, conf = 0.95)
    res$LCL[j] <- ci[1]; res$UCL[j] <- ci[2]
  }
  
  # Save combined + split-per-weight
  write_csv(res, file.path(out_dir, "bootstrap_IR_IRD_IRR_all_weights.csv"))
  try(writexl::write_xlsx(res, file.path(out_dir, "bootstrap_IR_IRD_IRR_all_weights.xlsx")), silent = TRUE)
  
  idx <- list(siptw = 1:4, siptw_trunc_1_99 = 5:8, siptw_trunc30 = 9:12)
  for (nm in names(idx)) {
    sub <- res[idx[[nm]], , drop = FALSE]
    write_csv(sub,  file.path(out_dir, paste0("bootstrap_", nm, ".csv")))
    try(writexl::write_xlsx(sub, file.path(out_dir, paste0("bootstrap_", nm, ".xlsx"))), silent = TRUE)
  }
}


# Path to your log file
log_file <- file.path(out_dir, "bootstrap_results_log.txt")

# 1) Log the bootstrap results table
cat("===== BOOTSTRAP RESULTS =====\n", file = log_file, append = TRUE)
write.table(res, file = log_file, append = TRUE, sep = "\t", row.names = FALSE, col.names = TRUE)

# 2) Log explanation of Estimate, LCL, UCL
cat("\n\n===== EXPLANATION =====\n", file = log_file, append = TRUE)
cat(
  "Estimate: The point estimate calculated from the full dataset without resampling.\n",
  "For IR metrics, this is the weighted incidence rate (per 1,000 PY) for the specified group.\n",
  "For IRD, it is the rate difference (IR_GLP1 - IR_DPP4).\n",
  "For IRR, it is the rate ratio (IR_GLP1 / IR_DPP4).\n\n",
  
  "LCL (Lower Confidence Limit) and UCL (Upper Confidence Limit):\n",
  "Derived using the percentile bootstrap method with B resamples.\n",
  "Steps:\n",
  "1. Resample the dataset B times with replacement.\n",
  "2. Recalculate the metric for each bootstrap sample.\n",
  "3. Collect all bootstrap estimates into a distribution.\n",
  "4. LCL = 2.5th percentile of the bootstrap distribution.\n",
  "5. UCL = 97.5th percentile of the bootstrap distribution.\n\n",
  
  "Interpretation:\n",
  "- For IRD, if the CI crosses 0, there is no statistically significant difference.\n",
  "- For IRR, if the CI crosses 1, there is no statistically significant relative risk difference.\n",
  file = log_file, append = TRUE, sep = ""
)

## ============================
## UNWEIGHTED IR / IRD / IRR (per 1,000 PY)
## Parallel bootstrap on Windows (PSOCK; send only indices)
## ============================

## ---- Reset session (optional) ----
rm(list = ls()); gc(); cat("\014")

## ---- Libraries ----
library(dplyr)
library(boot)
library(readr)      # write_csv
library(writexl)    # write_xlsx
library(parallel)

## ---- User inputs ----
populations <- list(
  A = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population A",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population A"
  ),
  B = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population B",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population B"
  ),
  C = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population C",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population C"
  )
)

# Core variables (DPP4 is reference)
outcome_var   <- "MACE_Death"        # 0/1 event
followup_var  <- "follow_up_time"    # person-time
treatment_var <- "Treatment"         # "DPP4" or "GLP1"
treat_levels  <- c("DPP4", "GLP1")

# Bootstrap settings
B <- 1000
set.seed(20250812)

## ---- Helpers ----

# Compute UNWEIGHTED IR metrics (per 1000 PY) with DPP4 as reference
compute_ir_unw <- function(data) {
  d <- data %>%
    group_by(.data[[treatment_var]]) %>%
    summarise(
      events = sum(.data[[outcome_var]],  na.rm = TRUE),
      py     = sum(.data[[followup_var]], na.rm = TRUE),
      .groups = "drop"
    )
  
  if (!all(treat_levels %in% d[[treatment_var]])) {
    return(c(IR_DPP4 = NA_real_, IR_GLP1 = NA_real_, IRD = NA_real_, IRR = NA_real_))
  }
  
  d <- d[match(treat_levels, d[[treatment_var]]), ]
  ir_dpp4 <- ifelse(d$py[1] > 0, d$events[1] / d$py[1] * 1000, NA_real_)
  ir_glp1 <- ifelse(d$py[2] > 0, d$events[2] / d$py[2] * 1000, NA_real_)
  
  irr <- ifelse(!is.na(ir_glp1) && !is.na(ir_dpp4) && ir_dpp4 > 0, ir_glp1 / ir_dpp4, NA_real_)
  ird <- ifelse(!is.na(ir_glp1) && !is.na(ir_dpp4), ir_glp1 - ir_dpp4, NA_real_)
  
  c(IR_DPP4 = ir_dpp4, IR_GLP1 = ir_glp1, IRD = ird, IRR = irr)
}

# Percentile CI helper (returns c(LCL, UCL))
pct_ci <- function(obj, idx, conf = 0.95) {
  ci <- try(boot.ci(obj, type = "perc", conf = conf, index = idx), silent = TRUE)
  if (inherits(ci, "try-error") || is.null(ci) || is.null(ci$percent)) return(c(NA_real_, NA_real_))
  c(ci$percent[4], ci$percent[5])
}

## ---- Main loop over populations ----
for (pop in names(populations)) {
  message("\n--- Population ", pop, " ---")
  
  path_data    <- populations[[pop]]$path_data
  path_results <- populations[[pop]]$path_results
  
  # Output folder
  out_dir <- file.path(path_results, "CI_incidence_rate_results")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  
  # Load cohort
  cohort_path <- file.path(path_data, "Final_cohort.rds")
  if (!file.exists(cohort_path)) {
    warning("Missing cohort for Population ", pop, ": ", cohort_path)
    next
  }
  cohort <- readRDS(cohort_path)
  
  # Ensure treatment factor has DPP4 as reference level
  cohort[[treatment_var]] <- factor(as.character(cohort[[treatment_var]]),
                                    levels = treat_levels)
  
  # Sanity check for required columns
  needed <- c(outcome_var, followup_var, treatment_var)
  miss <- setdiff(needed, names(cohort))
  if (length(miss)) {
    warning("Population ", pop, " missing columns: ", paste(miss, collapse = ", "))
    next
  }
  
  ## ---- Point estimates (no resampling) ----
  point_est <- compute_ir_unw(cohort)
  
  ## ---- Parallel bootstrap (Windows-safe: export cohort once; send only indices) ----
  n_cores <- max(1L, parallel::detectCores() - 1L)
  cl <- parallel::makeCluster(n_cores, type = "PSOCK")
  
  # Load needed pkgs & export objects to workers
  parallel::clusterEvalQ(cl, { library(dplyr) })
  parallel::clusterExport(
    cl,
    varlist = c("cohort", "compute_ir_unw",
                "treatment_var","treat_levels","outcome_var","followup_var"),
    envir = environment()
  )
  
  # Wrapper used by boot(): workers receive only row indices; cohort lives on workers
  boot_unw_stat <- function(dummy, idx) compute_ir_unw(cohort[idx, , drop = FALSE])
  
  set.seed(20250812)
  boot_unw <- boot(
    data      = seq_len(nrow(cohort)),  # small: just indices
    statistic = boot_unw_stat,
    R         = B,
    parallel  = "snow",
    ncpus     = n_cores,
    cl        = cl
  )
  parallel::stopCluster(cl)
  
  ## ---- Assemble results table ----
  metric_names <- c("IR_DPP4_unweighted", "IR_GLP1_unweighted", "IRD_unweighted", "IRR_unweighted")
  res_unw <- data.frame(
    Metric   = metric_names,
    Estimate = as.numeric(point_est),
    LCL      = NA_real_,
    UCL      = NA_real_
  )
  
  for (k in seq_along(metric_names)) {
    ci <- pct_ci(boot_unw, k, conf = 0.95)
    res_unw$LCL[k] <- ci[1]; res_unw$UCL[k] <- ci[2]
  }
  
  ## ---- Save results ----
  write_csv(res_unw, file.path(out_dir, "bootstrap_IR_IRD_IRR_UNWEIGHTED.csv"))
  try(writexl::write_xlsx(res_unw, file.path(out_dir, "bootstrap_IR_IRD_IRR_UNWEIGHTED.xlsx")), silent = TRUE)
  
  ## ---- Append to log with explanation ----
  log_file <- file.path(out_dir, "bootstrap_results_log.txt")
  cat("\n===== UNWEIGHTED BOOTSTRAP RESULTS =====\n", file = log_file, append = TRUE)
  write.table(res_unw, file = log_file, append = TRUE, sep = "\t", row.names = FALSE, col.names = TRUE)
  cat(
    "\nExplanation (unweighted):\n",
    "- 'Estimate' is the point estimate from the original cohort without weights.\n",
    "- CIs use percentile bootstrap with B resamples.\n",
    "  Steps: resample rows with replacement B times; recompute the metric each time;\n",
    "  LCL = 2.5th percentile, UCL = 97.5th percentile of the bootstrap distribution.\n",
    "- IRs are per 1,000 person-years; IRD = IR_GLP1 - IR_DPP4; IRR = IR_GLP1 / IR_DPP4.\n\n",
    file = log_file, append = TRUE, sep = ""
  )
}




## ============================================================
## Two-step IOSW -> IPTW bootstrap (upper-cap 30 only)
## Windows-safe: export trimmed data once; fallback to sequential if needed
## Saves ONLY incidence results + CIs (no data files)
## DPP4 is reference; IR per 1,000 PY
## ============================================================

## ---- Reset session (optional) ----
rm(list = ls()); gc(); cat("\014")

## ---- Libraries ----
library(dplyr)
library(boot)
library(readr)
library(writexl)
library(parallel)

## ---- User inputs ----
populations <- list(
  A = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population A_CR2",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population A_CR2"
  ))

  #E = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population A_CR",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population A_CR"
  ),
  E2 = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population B_CR",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population B_CR"
  ))
  
  #A2 = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population A_BR2",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population A_BR2"
  ),
  
  G = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population A_CR2",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population A_CR2"
  ),
  D = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population B_CR",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population B_CR"
  ),
  
  
  D2 = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population B_C",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population B_C"
  )
)

# Core variables
outcome_var   <- "MACE_Death"        # 0/1
followup_var  <- "follow_up_time"    # person-time
treatment_var <- "Treatment"         # "DPP4" or "GLP1"
treat_levels  <- c("DPP4", "GLP1")   # DPP4 is reference

# Bootstrap settings
B <- 1000
set.seed(20250812)

# Covariate groups file (your latest)
path_covariates <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/variable_groups3.rds"

## ---- Helpers ----

# IR metrics in study pop (S==1), per 1000 PY, DPP4 reference
compute_ir_metrics_study <- function(subdata, weight_vec) {
  d <- subdata %>%
    mutate(.w = weight_vec) %>%
    group_by(.data[[treatment_var]]) %>%
    summarise(
      events_w = sum(.data[[outcome_var]]  * .w, na.rm = TRUE),
      py_w     = sum(.data[[followup_var]] * .w, na.rm = TRUE),
      .groups  = "drop"
    )
  if (!all(treat_levels %in% d[[treatment_var]])) {
    return(c(IR_DPP4 = NA_real_, IR_GLP1 = NA_real_, IRD = NA_real_, IRR = NA_real_))
  }
  d <- d[match(treat_levels, d[[treatment_var]]), ]
  ir_dpp4 <- ifelse(d$py_w[1] > 0, d$events_w[1] / d$py_w[1] * 1000, NA_real_)
  ir_glp1 <- ifelse(d$py_w[2] > 0, d$events_w[2] / d$py_w[2] * 1000, NA_real_)
  irr <- ifelse(!is.na(ir_glp1) && !is.na(ir_dpp4) && ir_dpp4 > 0, ir_glp1 / ir_dpp4, NA_real_)
  ird <- ifelse(!is.na(ir_glp1) && !is.na(ir_dpp4), ir_glp1 - ir_dpp4, NA_real_)
  c(IR_DPP4 = ir_dpp4, IR_GLP1 = ir_glp1, IRD = ird, IRR = irr)
}

# Fit treatment PS WITH given IOSW weights; return SIPTW and cap-30 version
fit_tps_make_siptw <- function(subdata, covars, iosw_weight_vec) {
  covars_use <- covars[covars %in% names(subdata)]
  if (!length(covars_use)) stop("No PS covariates present in subdata.")
  ps_formula <- reformulate(termlabels = covars_use, response = "trt_dummy")
  
  # Weighted treatment PS
  ps_fit <- glm(ps_formula, family = binomial(), data = subdata, weights = iosw_weight_vec)
  p_treat <- as.vector(predict(ps_fit, type = "response"))
  
  # Unstabilized IPTW
  iptw <- ifelse(subdata$trt_dummy == 1, 1 / p_treat, 1 / (1 - p_treat))
  
  # Stabilize by marginal P(T=1) using IOSW weights
  pn_trt <- as.vector(predict(glm(trt_dummy ~ 1, family = binomial(),
                                  data = subdata, weights = iosw_weight_vec),
                              type = "response"))
  siptw <- ifelse(subdata$trt_dummy == 1, iptw * pn_trt, iptw * (1 - pn_trt))
  
  # Only upper cap 30
  siptw_trunc_30 <- pmin(siptw, 30)
  
  list(siptw = siptw, siptw_trunc_30 = siptw_trunc_30)
}

# Percentile CI helper (95% by default)
percentile_ci <- function(boot_obj, idx, conf = 0.95) {
  ci <- try(boot.ci(boot_obj, type = "perc", conf = conf, index = idx), silent = TRUE)
  if (inherits(ci, "try-error") || is.null(ci) || is.null(ci$percent)) return(c(NA_real_, NA_real_))
  c(ci$percent[4], ci$percent[5])  # LCL, UCL
}

# The bootstrap statistic:
#  - Selection model S~X -> IOSW & SIOSW (ONLY upper-cap 30 for SIOSW)
#  - In S==1, PS weighted by IOSW variants -> IPTW -> SIPTW (ONLY cap30)
#  - Compute IR/IRD/IRR for four SIPTW variants + two IOSW-only variants
boot_stat_iosw_twostep <- function(data, indices, iptw_covariates) {
  d <- data[indices, , drop = FALSE]
  
  # Ensure binary ints for GLMs
  d$S <- as.integer(d$S)
  
  ## 1) Selection model: S ~ X --> IOSW & SIOSW
  sel_covars <- iptw_covariates[iptw_covariates %in% names(d)]
  if (!length(sel_covars)) stop("No selection covariates present in bootstrap sample.")
  selection_formula <- reformulate(termlabels = sel_covars, response = "S")
  selection_model   <- glm(selection_formula, family = binomial(), data = d)
  ps_sel <- as.vector(predict(selection_model, type = "response"))
  
  # IOSW (S==1: (1-ps)/ps ; S==0: 0) ; "all" versions: S==0 -> 1
  d$iosw     <- ifelse(d$S == 1, (1 - ps_sel) / ps_sel, 0)
  d$iosw_all <- ifelse(d$S == 1, (1 - ps_sel) / ps_sel, 1)
  
  # Stabilize by marginal odds of S
  marg_ps <- as.vector(predict(glm(S ~ 1, family = binomial(), data = d), type = "response"))
  odds_s  <- marg_ps / (1 - marg_ps)
  
  d$siosw     <- ifelse(d$S == 1, odds_s * d$iosw, 0)
  d$siosw_all <- ifelse(d$S == 1, odds_s * d$iosw, 1)
  
  # ONLY upper-cap 30 for SIOSW
  d$siosw_trunc_30 <- d$siosw
  d$siosw_trunc_30[d$S == 1 & d$siosw > 30] <- 30
  
  d$siosw_all_trunc_30 <- ifelse(d$S == 1, d$siosw_trunc_30, 1)
  
  ## 2) Treatment PS in S==1 with IOSW variants as regression weights
  d$trt_dummy <- ifelse(d[[treatment_var]] == "GLP1", 1,
                        ifelse(d[[treatment_var]] == "DPP4", 0, NA_integer_))
  d$trt_dummy <- as.integer(d$trt_dummy)
  
  sub <- d %>% filter(S == 1)
  stopifnot(nrow(sub) > 0)
  
  iosw_weights <- c("siosw_all", "siosw_trunc_30", "siosw_all_trunc_30") # bases for PS
  
  # For each IOSW base: compute SIPTW (+ cap-30)
  siptw_bag <- list()
  for (w in iosw_weights) {
    iosw_vec <- sub[[w]]
    tmp <- fit_tps_make_siptw(sub, iptw_covariates, iosw_vec)
    siptw_bag[[w]] <- tmp
  }
  
  ## 3) Final weights to evaluate IR/IRD/IRR (S==1 only)
  eval_weights <- list(
    siptw_siosw_all               = siptw_bag[["siosw_all"]]$siptw,
    siptw_siosw_trunc_30          = siptw_bag[["siosw_trunc_30"]]$siptw,
    siptw_siosw_all_trunc_30      = siptw_bag[["siosw_all"]]$siptw_trunc_30,
    siptw_siosw_trunc_30_trunc_30 = siptw_bag[["siosw_trunc_30"]]$siptw_trunc_30,
    siosw_all                     = sub$siosw,            # IOSW-only
    siosw_trunc_30                = sub$siosw_trunc_30    # IOSW-only
  )
  
  # Concatenate metrics (IR_DPP4, IR_GLP1, IRD, IRR) for each weight
  out_vec <- c()
  for (nm in names(eval_weights)) {
    met <- compute_ir_metrics_study(sub, eval_weights[[nm]])
    out_vec <- c(out_vec, met)
  }
  out_vec
}

## ---- MAIN: loop A/B/C with PSOCK (export trimmed data; fallback to sequential) ----
for (pop in names(populations)) {
  message("\n--- Population ", pop, " ---")
  
  path_data    <- populations[[pop]]$path_data
  path_results <- populations[[pop]]$path_results
  
  out_dir <- file.path(path_results, "CI_incidence_rate_results_IOSW_two_step_cap30")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  
  # Load cohort
  cohort_path <- file.path(path_data, "Final_cohort.rds")
  if (!file.exists(cohort_path)) {
    warning("Missing cohort for Population ", pop, ": ", cohort_path)
    next
  }
  cohort <- readRDS(cohort_path)
  
  # Ensure treatment factor has DPP4 as reference
  cohort[[treatment_var]] <- factor(as.character(cohort[[treatment_var]]),
                                    levels = treat_levels)
  
  # Sanity check
  needed <- c("S", outcome_var, followup_var, treatment_var)
  miss <- setdiff(needed, names(cohort))
  if (length(miss)) {
    warning("Population ", pop, " missing columns: ", paste(miss, collapse = ", "))
    next
  }
  
  # Build covariate list (baseline + meds minus SGLT2 + comorbidities), keep those present
  var_groups <- readRDS(path_covariates)
  baseline_covariates <- var_groups$baseline_covariates
  medications <- var_groups$medications[!var_groups$medications %in% "SGLT2"]
  comorbidities <- var_groups$comorbidities
  all_covariates <- c(baseline_covariates, medications, comorbidities)
  iptw_covariates <- all_covariates[all_covariates %in% names(cohort)]
  if (!length(iptw_covariates)) {
    warning("No matching covariates found in ", pop, ". Skipping.")
    next
  }
  
  ## -- Point estimates (no resampling) --
  point_est <- boot_stat_iosw_twostep(cohort, seq_len(nrow(cohort)), iptw_covariates)
  
  ## -- Prepare trimmed data for parallel export --
  need_cols <- unique(c("S", outcome_var, followup_var, treatment_var, iptw_covariates))
  cohort_min <- cohort[, need_cols, drop = FALSE]
  if (!is.integer(cohort_min$S)) cohort_min$S <- as.integer(cohort_min$S)
  for (cc in names(cohort_min)) {
    if (is.factor(cohort_min[[cc]])) cohort_min[[cc]] <- droplevels(cohort_min[[cc]])
  }
  
  ## -- Try PSOCK parallel; fallback to sequential on error --
  boot_obj <- NULL
  try({
    n_cores <- min(max(1L, parallel::detectCores() - 1L), 6L)  # cap cores to be gentle
    cl <- parallel::makeCluster(n_cores, type = "PSOCK")
    on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)
    
    parallel::clusterEvalQ(cl, { library(dplyr) })
    parallel::clusterExport(
      cl,
      varlist = c("cohort_min",
                  "boot_stat_iosw_twostep", "compute_ir_metrics_study", "fit_tps_make_siptw",
                  "percentile_ci", "iptw_covariates",
                  "outcome_var", "followup_var", "treatment_var", "treat_levels"),
      envir = environment()
    )
    
    set.seed(20250812)
    boot_obj <- boot::boot(
      data      = seq_len(nrow(cohort_min)),   # just indices
      statistic = function(dummy, idx) {
        boot_stat_iosw_twostep(cohort_min, idx, iptw_covariates)
      },
      R         = B,
      parallel  = "snow",
      ncpus     = n_cores,
      cl        = cl
    )
  }, silent = TRUE)
  
  if (is.null(boot_obj)) {
    message("Parallel failed or unavailable; running sequential for ", pop, " …")
    set.seed(20250812)
    boot_obj <- boot::boot(
      data      = seq_len(nrow(cohort_min)),
      statistic = function(dummy, idx) {
        boot_stat_iosw_twostep(cohort_min, idx, iptw_covariates)
      },
      R         = B,
      parallel  = "no"
    )
  }
  
  ## -- Assemble results table --
  weight_names <- c(
    "siptw_siosw_all",
    "siptw_siosw_trunc_30",
    "siptw_siosw_all_trunc_30",
    "siptw_siosw_trunc_30_trunc_30",
    "siosw_all",
    "siosw_trunc_30"
  )
  stat_names <- as.vector(t(outer(
    weight_names,
    c("IR_DPP4", "IR_GLP1", "IRD", "IRR"),
    FUN = function(w, m) paste0(m, "_", w)
  )))
  
  res <- data.frame(
    Metric   = stat_names,
    Estimate = as.numeric(point_est),
    LCL      = NA_real_,
    UCL      = NA_real_
  )
  
  for (j in seq_along(stat_names)) {
    ci <- percentile_ci(boot_obj, j, conf = 0.95)
    res$LCL[j] <- ci[1]; res$UCL[j] <- ci[2]
  }
  
  ## -- Save results ONLY (no cohort files) --
  write_csv(res, file.path(out_dir, "bootstrap_IR_IRD_IRR_IOSW_two_step_cap30.csv"))
  try(writexl::write_xlsx(res, file.path(out_dir, "bootstrap_IR_IRD_IRR_IOSW_two_step_cap30.xlsx")), silent = TRUE)
  
  # Short log
  log_file <- file.path(out_dir, "bootstrap_results_log.txt")
  cat("\n===== IOSW two-step bootstrap (cap30) RESULTS: Population ", pop, " =====\n",
      file = log_file, append = TRUE)
  write.table(res, file = log_file, append = TRUE, sep = "\t", row.names = FALSE, col.names = TRUE)
  cat(
    "\nNotes:\n",
    "- Only upper-cap 30 applied to SIOSW and SIPTW (no 1st/99th truncation).\n",
    "- Treatment PS fitted within S==1 using IOSW variants as regression weights.\n",
    "- Metrics per 1,000 PY; IRD = IR_GLP1 - IR_DPP4; IRR = IR_GLP1 / IR_DPP4.\n\n",
    file = log_file, append = TRUE, sep = ""
  )
}


# OUTCOME MODELING 95% CI -------------------------------------------------
## ============================================================
## G-computation (NB log-link, glmmTMB) — Bootstrap IR/IRD/IRR
## Uses existing S (S==1 source, S==0 target). NO row dropping.
## Output: ligistic_bootstrap/bootstrap_gcompNB_IR_IRD_IRR.(csv/xlsx)
## ============================================================

rm(list = ls()); gc(); cat("\014")

library(dplyr)
library(glmmTMB)
library(boot)
library(readr)
library(writexl)

## ---- User inputs ----
populations <- list(
  A = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population A_BR",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population A_BR"
  ),
  D = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population B_CR",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population B_CR"
  ),
  E = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population A_CR",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population A_CR"
  ),
  E2 = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population B_CR2",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population B_CR2"
  ),
  G = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population A_CR2",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population A_CR2"
  ),
  
  B = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population B_C2",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population B_C2"
  ),
  C = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population A_C2",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population A_C2"
  )
  
  )

# Variables (match your data)
Y            <- "MACE_Death"
A            <- "Treatment"           # levels: DPP4, GLP1
time_var     <- "follow_up_time"
treat_levels <- c("DPP4","GLP1")      # DPP4 reference

# Bootstrap settings
B <- 1000
set.seed(20250812)

# Covariates file and construction
path_covariates <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/variable_groups3.rds"
var_groups <- readRDS(path_covariates)
baseline_covariates <- var_groups$baseline_covariates
medications         <- var_groups$medications[!var_groups$medications %in% "SGLT2"]  # exclude SGLT2
comorbidities       <- var_groups$comorbidities
Xs_all              <- c(baseline_covariates, medications, comorbidities)

## ---- Helpers ----

# Compute IR/IRD/IRR per 1000 PY given mu1 (GLP1) and mu0 (DPP4)
.compute_ir_from_mu <- function(mu1, mu0, t1, t0, per_unit = 1000) {
  rate1_i <- (mu1 / t1) * per_unit
  rate0_i <- (mu0 / t0) * per_unit
  IR1 <- mean(rate1_i, na.rm = TRUE)  # GLP1
  IR0 <- mean(rate0_i, na.rm = TRUE)  # DPP4
  IRD <- IR1 - IR0
  IRR <- IR1 / IR0
  c(IR_DPP4 = IR0, IR_GLP1 = IR1, IRD = IRD, IRR = IRR)
}

# One g-computation fit → IRs (NO row dropping; guard time with epsilon)
gcomp_nb_once <- function(source, target, Y, A, Xs, time_var, per_unit = 1000) {
  # Factor order and epsilon for time (no dropping)
  source[[A]] <- factor(as.character(source[[A]]), levels = treat_levels)
  target[[A]] <- factor(as.character(target[[A]]), levels = treat_levels)
  
  eps <- 1e-8
  source[[time_var]] <- ifelse(source[[time_var]] <= 0 | is.na(source[[time_var]]), eps, source[[time_var]])
  target[[time_var]] <- ifelse(target[[time_var]] <= 0 | is.na(target[[time_var]]), eps, target[[time_var]])
  
  # Keep only covariates that exist (no dropping of rows)
  Xs_use <- Xs[Xs %in% names(source)]
  if (!length(Xs_use)) stop("No covariates available in SOURCE for g-comp.")
  
  f_core <- as.formula(
    paste0(Y, " ~ ", paste(c(A, Xs_use), collapse = " + "),
           " + offset(log(", time_var, "))")
  )
  
  fit <- glmmTMB::glmmTMB(
    f_core,
    data    = source,
    family  = glmmTMB::nbinom2(link = "log"),
    control = glmmTMBControl(optCtrl = list(iter.max = 1000, eval.max = 1000))
  )
  
  t1 <- target; t1[[A]] <- factor("GLP1", levels = treat_levels)
  t0 <- target; t0[[A]] <- factor("DPP4", levels = treat_levels)
  
  mu1 <- as.numeric(predict(fit, newdata = t1, type = "response", allow.new.levels = TRUE))
  mu0 <- as.numeric(predict(fit, newdata = t0, type = "response", allow.new.levels = TRUE))
  
  .compute_ir_from_mu(mu1, mu0, t1[[time_var]], t0[[time_var]], per_unit = per_unit)
}

# Robust treatment presence check in S==1 (no factor/numeric confusion)
has_both_treatments <- function(src_vec) {
  v <- as.character(src_vec)
  any(v == "DPP4") && any(v == "GLP1")
}

# Bootstrap statistic; stratified resampling by S; NO row drops
boot_stat_gcomp <- function(data, idx, Y, A, Xs, time_var, per_unit = 1000) {
  d <- data[idx, , drop = FALSE]
  source <- d[d$S == 1, , drop = FALSE]
  target <- d[d$S == 0, , drop = FALSE]
  if (nrow(source) == 0 || nrow(target) == 0) {
    return(c(IR_DPP4 = NA_real_, IR_GLP1 = NA_real_, IRD = NA_real_, IRR = NA_real_))
  }
  if (!has_both_treatments(source[[A]])) {
    return(c(IR_DPP4 = NA_real_, IR_GLP1 = NA_real_, IRD = NA_real_, IRR = NA_real_))
  }
  out <- try(gcomp_nb_once(source, target, Y, A, Xs, time_var, per_unit = per_unit), silent = TRUE)
  if (inherits(out, "try-error")) {
    c(IR_DPP4 = NA_real_, IR_GLP1 = NA_real_, IRD = NA_real_, IRR = NA_real_)
  } else out
}

# Percentile CI
percentile_ci <- function(boot_obj, idx, conf = 0.95) {
  ci <- try(boot.ci(boot_obj, type = "perc", conf = conf, index = idx), silent = TRUE)
  if (inherits(ci, "try-error") || is.null(ci) || is.null(ci$percent)) return(c(NA_real_, NA_real_))
  c(ci$percent[4], ci$percent[5])  # LCL, UCL
}

## ---- MAIN loop: A/B/C ----
for (pop in names(populations)) {
  message("\n--- Population ", pop, " ---")
  
  path_data    <- populations[[pop]]$path_data
  path_results <- populations[[pop]]$path_results
  out_dir <- file.path(path_results, "ligistic_bootstrap")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  
  cohort_path <- file.path(path_data, "Final_cohort.rds")
  if (!file.exists(cohort_path)) {
    warning("Missing cohort for Population ", pop, ": ", cohort_path)
    next
  }
  cohort <- readRDS(cohort_path)
  
  # Build Xs from your groups; keep only those columns that exist
  Xs <- Xs_all[Xs_all %in% names(cohort)]
  
  # Guard columns exist; DO NOT drop rows
  need <- unique(c("S", Y, A, time_var, Xs))
  miss <- setdiff(need, names(cohort))
  if (length(miss)) {
    warning("Population ", pop, " missing columns: ", paste(miss, collapse = ", "))
    next
  }
  
  # Treatment factor order (do not touch S)
  cohort[[A]] <- factor(as.character(cohort[[A]]), levels = treat_levels)
  
  # Keep only needed columns (no row drop)
  dat <- cohort[, need, drop = FALSE]
  
  # Log S counts and treatment counts in S==1
  n_S1 <- sum(dat$S == 1, na.rm = TRUE)
  n_S0 <- sum(dat$S == 0, na.rm = TRUE)
  message(sprintf("S counts — S==1: %d, S==0: %d", n_S1, n_S0))
  
  src_t <- dat[dat$S == 1, A, drop = TRUE]
  tbl_src <- table(as.character(src_t))
  message(sprintf("Source (S==1) treatment counts: DPP4=%d, GLP1=%d",
                  unname(tbl_src["DPP4"]), unname(tbl_src["GLP1"])))
  
  if (!has_both_treatments(src_t)) {
    warning(sprintf("Population %s: source (S==1) does not contain BOTH DPP4 and GLP1; skipping.", pop))
    next
  }
  
  ## ---- Point estimate ----
  source0 <- dat[dat$S == 1, , drop = FALSE]
  target0 <- dat[dat$S == 0, , drop = FALSE]
  point <- gcomp_nb_once(source0, target0, Y, A, Xs, time_var, per_unit = 1000)
  
  ## ---- Bootstrap (stratified by S), sequential ----
  set.seed(20250812)
  boot_obj <- boot::boot(
    data      = dat,
    statistic = function(d, idx) boot_stat_gcomp(d, idx, Y, A, Xs, time_var, per_unit = 1000),
    R         = B,
    strata    = dat$S,
    parallel  = "no"
  )
  
  ## ---- Results table ----
  metric_names <- c("IR_DPP4_gcompNB", "IR_GLP1_gcompNB", "IRD_gcompNB", "IRR_gcompNB")
  res <- data.frame(
    Metric   = metric_names,
    Estimate = as.numeric(point),
    LCL      = NA_real_,
    UCL      = NA_real_
  )
  for (k in seq_along(metric_names)) {
    ci <- percentile_ci(boot_obj, k, conf = 0.95)
    res$LCL[k] <- ci[1]; res$UCL[k] <- ci[2]
  }
  
  ## ---- Save ----
  write_csv(res, file.path(out_dir, "bootstrap_gcompNB_IR_IRD_IRR.csv"))
  try(writexl::write_xlsx(res, file.path(out_dir, "bootstrap_gcompNB_IR_IRD_IRR.xlsx")), silent = TRUE)
  
  # Log
  log_file <- file.path(out_dir, "bootstrap_gcompNB_log.txt")
  cat("\n===== G-COMP NB (glmmTMB) RESULTS: Population ", pop, " =====\n", file = log_file, append = TRUE)
  cat(sprintf("S counts — S==1: %d, S==0: %d\n", n_S1, n_S0), file = log_file, append = TRUE)
  cat(sprintf("Source treatment counts: %s\n", paste(capture.output(print(tbl_src)), collapse=" ")),
      file = log_file, append = TRUE)
  write.table(res, file = log_file, append = TRUE, sep = "\t", row.names = FALSE, col.names = TRUE)
  cat("\nNotes: No rows were dropped; follow_up_time guarded with epsilon only.\n\n",
      file = log_file, append = TRUE)
}



# Super learner boot strap ------------------------------------------------

## ------------------------- Setup & Libraries -------------------------
suppressPackageStartupMessages({
  library(SuperLearner)
  library(MASS)        # glm.nb
  library(glmmTMB)     # fallback NB
  library(readr)       # write_csv
  library(writexl)     # write_xlsx
  library(openxlsx)
  library(parallel)
})

## ------------------------- User Inputs -------------------------------
#populations <- list(
  A = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population A_B2",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population A_B2"
  ))
#,
  B = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population B_C2",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population B_C2"
  ),
  C = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population A_C2",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population A_C2"
  ),
  
  D = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population B_CR",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population B_CR"
  ),
  E = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population A_CR",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population A_CR"
  ),
  E2 = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population B_CR2",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population B_CR2"
  ),
  G = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population A_CR2",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population A_CR2"
  )
)
# Common covariates file
path_covariates <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/variable_groups3.rds"




## ---- Minimal libraries ----
suppressPackageStartupMessages({
  library(SuperLearner)
  library(MASS)        # glm.nb
  library(readr)       # write_csv
  library(writexl)     # write_xlsx
})

## ---- Analysis parameters ----
Y        <- "MACE_Death"
A        <- "Treatment"           # DPP4 / GLP1
time_var <- "follow_up_time"
per_unit <- 1000
B_boot   <- 300                   # start smaller to ensure it runs cleanly
V_CV     <- 3
SEED     <- 20250812
set.seed(SEED)

## ---- Helpers ----
chr_to_fac <- function(df, vars){
  for (v in vars) if (is.character(df[[v]])) df[[v]] <- factor(df[[v]])
  df
}

# Time-weighted marginal IRs (per 1000 PY)
ir_from_mu <- function(mu1, mu0, tvec, per_unit = 1000) {
  IR1 <- (sum(mu1, na.rm = TRUE) / sum(tvec, na.rm = TRUE)) * per_unit
  IR0 <- (sum(mu0, na.rm = TRUE) / sum(tvec, na.rm = TRUE)) * per_unit
  c(IR_DPP4 = IR0, IR_GLP1 = IR1, IRD = IR1 - IR0, IRR = IR1 / IR0)
}

## ---- Lean, offset-aware learners (no glmmTMB) ----
SL.glmnb.with_logtime <- function(Y, X, newX, family, obsWeights = NULL, id = NULL, ...) {
  if (!"log_time" %in% names(X)) stop("X must include 'log_time'.")
  rhs <- setdiff(names(X), "log_time")
  f   <- as.formula(paste("Y ~", if (length(rhs)) paste(rhs, collapse = " + ") else "1",
                          "+ offset(log_time)"))
  dat <- data.frame(Y = Y, X)
  fit <- tryCatch(
    MASS::glm.nb(f, data = dat, weights = obsWeights, control = glm.control(maxit = 50)),
    error = function(e) glm(f, data = dat, family = quasipoisson(), weights = obsWeights)
  )
  pred <- as.numeric(predict(fit, newdata = data.frame(newX), type = "response"))
  out  <- list(pred = pred, fit = list(object = fit))
  class(out$fit) <- "SL.glmnb.with_logtime"
  out
}
predict.SL.glmnb.with_logtime <- function(object, newdata, ...) {
  predict(object$object, newdata = data.frame(newdata), type = "response")
}

SL.qpois.with_logtime <- function(Y, X, newX, family, obsWeights = NULL, id = NULL, ...) {
  if (!"log_time" %in% names(X)) stop("X must include 'log_time'.")
  f   <- as.formula("Y ~ . - log_time + offset(log_time)")
  dat <- data.frame(Y = Y, X)
  fit <- glm(f, data = dat, family = quasipoisson(), weights = obsWeights)
  pred <- as.numeric(predict(fit, newdata = data.frame(newX), type = "response"))
  out  <- list(pred = pred, fit = list(object = fit)); class(out$fit) <- "SL.qpois.with_logtime"; out
}
predict.SL.qpois.with_logtime <- function(object, newdata, ...) {
  predict(object$object, newdata = data.frame(newdata), type = "response")
}

SL.pois.with_logtime <- function(Y, X, newX, family, obsWeights = NULL, id = NULL, ...) {
  if (!"log_time" %in% names(X)) stop("X must include 'log_time'.")
  f   <- as.formula("Y ~ . - log_time + offset(log_time)")
  dat <- data.frame(Y = Y, X)
  fit <- glm(f, data = dat, family = poisson(), weights = obsWeights)
  pred <- as.numeric(predict(fit, newdata = data.frame(newX), type = "response"))
  out  <- list(pred = pred, fit = list(object = fit)); class(out$fit) <- "SL.pois.with_logtime"; out
}
predict.SL.pois.with_logtime <- function(object, newdata, ...) {
  predict(object$object, newdata = data.frame(newdata), type = "response")
}

## ---- One-model SL g-comp (sequential) ----
gcomp_SL_IR_one_model <- function(source, target, Y, A, Xs, time_var,
                                  SL.lib = c("SL.glmnb.with_logtime",
                                             "SL.qpois.with_logtime",
                                             "SL.pois.with_logtime"),
                                  per_unit = 1000, V = 3) {
  
  stopifnot(all(c(Y, A, Xs, time_var) %in% names(source)))
  stopifnot(all(c(A, Xs, time_var) %in% names(target)))
  
  source[[A]] <- factor(source[[A]], levels = c("DPP4","GLP1"))
  target[[A]] <- factor(target[[A]], levels = levels(source[[A]]))
  eps <- 1e-8
  source[[time_var]] <- pmax(source[[time_var]], eps)
  target[[time_var]] <- pmax(target[[time_var]], eps)
  
  X_source <- chr_to_fac(source[, c(A, Xs), drop = FALSE], c(A, Xs))
  X_target <- chr_to_fac(target[, c(A, Xs), drop = FALSE], c(A, Xs))
  X_source$log_time <- log(source[[time_var]])
  X_target$log_time <- log(target[[time_var]])
  
  sl_fit <- SuperLearner::SuperLearner(
    Y          = source[[Y]],
    X          = X_source,
    family     = gaussian(),
    SL.library = SL.lib,
    method     = "method.NNLS",
    cvControl  = list(V = V, stratifyCV = TRUE)
  )
  
  X_t1 <- X_target; X_t1[[A]] <- factor("GLP1", levels = levels(source[[A]]))
  X_t0 <- X_target; X_t0[[A]] <- factor("DPP4", levels = levels(source[[A]]))
  
  mu1 <- as.numeric(SuperLearner::predict.SuperLearner(sl_fit, newdata = X_t1)$pred)
  mu0 <- as.numeric(SuperLearner::predict.SuperLearner(sl_fit, newdata = X_t0)$pred)
  
  irs <- ir_from_mu(mu1, mu0, tvec = target[[time_var]], per_unit = per_unit)
  list(results = data.frame(Metric = names(irs), Estimate = unname(irs)),
       fit = sl_fit)
}

## ---- Sequential, stratified bootstrap (no cluster) ----
run_bootstrap_SL_seq <- function(dat, Y, A, Xs, time_var,
                                 B = 300, per_unit = 1000, V = 3, seed = 1,
                                 progress_every = 25) {
  set.seed(seed)
  dat[[A]] <- factor(dat[[A]], levels = c("DPP4","GLP1"))
  idx_S1 <- which(dat$S == 1); n1 <- length(idx_S1)
  idx_S0 <- which(dat$S == 0); n0 <- length(idx_S0)
  
  Tmat <- matrix(NA_real_, nrow = B, ncol = 4)
  colnames(Tmat) <- c("IR_DPP4","IR_GLP1","IRD","IRR")
  
  for (b in seq_len(B)) {
    i1 <- sample(idx_S1, n1, replace = TRUE)
    i0 <- sample(idx_S0, n0, replace = TRUE)
    d  <- dat[c(i1, i0), , drop = FALSE]
    src <- d[d$S == 1, , drop = FALSE]
    tgt <- d[d$S == 0, , drop = FALSE]
    v <- as.character(src[[A]])
    if (any(v == "DPP4") && any(v == "GLP1")) {
      out <- try(
        gcomp_SL_IR_one_model(src, tgt, Y = Y, A = A, Xs = Xs,
                              time_var = time_var, per_unit = per_unit, V = V),
        silent = TRUE
      )
      if (!inherits(out, "try-error")) {
        Tmat[b, ] <- as.numeric(out$results$Estimate[match(colnames(Tmat), out$results$Metric)])
      }
    }
    if (b %% progress_every == 0) {
      cat(sprintf("... bootstrap %d/%d done\n", b, B))
      gc()
    }
  }
  
  Tmat <- Tmat[stats::complete.cases(Tmat), , drop = FALSE]
  
  # Point estimate on original sample
  src0 <- dat[dat$S == 1, , drop = FALSE]
  tgt0 <- dat[dat$S == 0, , drop = FALSE]
  pe   <- gcomp_SL_IR_one_model(src0, tgt0, Y, A, Xs, time_var, per_unit = per_unit, V = V)
  point <- pe$results$Estimate[match(colnames(Tmat), pe$results$Metric)]
  
  qs <- function(colname) stats::quantile(Tmat[, colname], probs = c(0.025, 0.975), na.rm = TRUE)
  ci_IR0 <- if (nrow(Tmat)) qs("IR_DPP4") else c(NA, NA)
  ci_IR1 <- if (nrow(Tmat)) qs("IR_GLP1") else c(NA, NA)
  ci_IRD <- if (nrow(Tmat)) qs("IRD")     else c(NA, NA)
  ci_IRR <- if (nrow(Tmat)) qs("IRR")     else c(NA, NA)
  
  res <- data.frame(
    Metric   = c("IR_DPP4_gcompSL", "IR_GLP1_gcompSL", "IRD_gcompSL", "IRR_gcompSL"),
    Estimate = as.numeric(point),
    LCL      = c(ci_IR0[1], ci_IR1[1], ci_IRD[1], ci_IRR[1]),
    UCL      = c(ci_IR0[2], ci_IR1[2], ci_IRD[2], ci_IRR[2])
  )
  list(res = res, replicates = Tmat, fit = pe$fit)
}

## ---- MAIN LOOP: A / B / C (sequential bootstrap) ----
var_groups <- readRDS(path_covariates)
baseline_covariates <- var_groups$baseline_covariates
medications         <- var_groups$medications[!var_groups$medications %in% "SGLT2"]
comorbidities       <- var_groups$comorbidities
Xs_all              <- c(baseline_covariates, medications, comorbidities)

for (pop in names(populations)) {
  message("\n================ POPULATION ", pop, " ================")
  path_data    <- populations[[pop]]$path_data
  path_results <- populations[[pop]]$path_results
  out_dir <- file.path(path_results, "superlearner_bootstrap_fast")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  cohort_path <- file.path(path_data, "Final_cohort.rds")
  if (!file.exists(cohort_path)) {
    warning("[", pop, "] Missing cohort: ", cohort_path)
    next
  }
  
  cohort <- readRDS(cohort_path)
  need <- unique(c("S", Y, A, time_var, Xs_all))
  miss <- setdiff(need, names(cohort))
  if (length(miss)) {
    warning("[", pop, "] Missing columns: ", paste(miss, collapse = ", "))
    next
  }
  
  dat <- cohort[, need, drop = FALSE]
  dat[[time_var]] <- pmax(dat[[time_var]], 1e-8)
  
  n_S1 <- sum(dat$S == 1, na.rm = TRUE)
  n_S0 <- sum(dat$S == 0, na.rm = TRUE)
  message(sprintf("[%s] S counts — S==1: %d, S==0: %d", pop, n_S1, n_S0))
  
  src_t <- as.character(dat[dat$S == 1, A, drop = TRUE])
  tbl_src <- table(src_t)
  message(sprintf("[%s] Source treatment counts: DPP4=%d, GLP1=%d",
                  pop, unname(tbl_src["DPP4"]), unname(tbl_src["GLP1"])))
  if (!(any(src_t == "DPP4") && any(src_t == "GLP1"))) {
    warning("[", pop, "] Source lacks BOTH DPP4 and GLP1; skipping.")
    next
  }
  
  out <- run_bootstrap_SL_seq(
    dat     = dat,
    Y       = Y,
    A       = A,
    Xs      = Xs_all[Xs_all %in% names(dat)],
    time_var= time_var,
    B       = B_boot,
    per_unit= per_unit,
    V       = V_CV,
    seed    = SEED
  )
  
  csv_path  <- file.path(out_dir, "gcompSL_IR_IRD_IRR.csv")
  xlsx_path <- file.path(out_dir, "gcompSL_IR_IRD_IRR.xlsx")
  rds_path  <- file.path(out_dir, "bootstrap_replicates.rds")  # RDS (smaller & faster than CSV)
  log_path  <- file.path(out_dir, "gcompSL_bootstrap_log.txt")
  
  readr::write_csv(out$res, csv_path)
  writexl::write_xlsx(out$res, xlsx_path)
  saveRDS(out$replicates, rds_path)
  
  cat("\n===== SuperLearner g-comp (rate scale) RESULTS: Population ", pop, " =====\n",
      file = log_path, append = TRUE)
  cat(sprintf("S counts — S==1: %d, S==0: %d\n", n_S1, n_S0),
      file = log_path, append = TRUE)
  cat(sprintf("Source treatment counts: %s\n", paste(capture.output(print(tbl_src)), collapse=" ")),
      file = log_path, append = TRUE)
  cat("\nSummary table:\n", file = log_path, append = TRUE)
  suppressWarnings(utils::write.table(out$res, file = log_path, append = TRUE,
                                      sep = "\t", row.names = FALSE, col.names = TRUE))
  if (!is.null(out$fit$coef)) {
    cat("\nSuperLearner meta-weights:\n", file = log_path, append = TRUE)
    utils::write.table(t(round(out$fit$coef, 4)), file = log_path, append = TRUE,
                       sep = "\t", row.names = FALSE, col.names = TRUE)
  }
  cat("\nNotes: Sequential bootstrap (no cluster). Learners: glm.nb, quasi-Poisson, Poisson. ",
      "Time-weighted IRs. V=", V_CV, "; B=", B_boot, ".\n\n", sep = "",
      file = log_path, append = TRUE)
  
  message(sprintf("[%s] ✅ Saved: %s, %s, %s", pop, csv_path, xlsx_path, log_path))
}





