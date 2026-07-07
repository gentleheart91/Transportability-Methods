# Load packages
library(tidyverse)
library(cobalt)
library(MASS)
library(magrittr)
library(broom)
library(writexl)
library(WeightIt)
library(dplyr)
library(data.table)
library(MatchIt)
library(ggplot2)
library(glmmTMB)
library(openxlsx)
library(SuperLearner)
library(dbarts)

# Population A to B -------------------------------------------------------


# Paths
path_data     <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population A_B"
path_covariates <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/variable_groups3.rds"
path_results  <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population A_B"
out_dir       <- file.path(path_results, "LOgistic_gcomp_transport")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Data + covariates
cohort     <- readRDS(file.path(path_data, "Final_cohort.rds"))
var_groups <- readRDS(path_covariates)

baseline_covariates <- var_groups$baseline_covariates
medications         <- var_groups$medications[!var_groups$medications %in% "SGLT2"]
comorbidities       <- var_groups$comorbidities

# Define variables for the model
Y  <- "MACE_Death"
A  <- "Treatment"
Xs <- c(baseline_covariates, medications, comorbidities)

# Selection flag
cohort <- cohort %>% mutate(S = if_else(Population == "B", 0, 1))

# Split
source <- subset(cohort, S == 1)
target <- subset(cohort, S == 0)

# --- NB (glmmTMB) g-computation function (as we finalized) ---
gcomp_nb_glmmTMB_IR <- function(source, target, Y, A, Xs, time_var,
                                save_path = NULL, per_unit = 1) {
  
  stopifnot(all(c(Y, A, Xs, time_var) %in% names(source)))
  stopifnot(all(c(A, Xs, time_var) %in% names(target)))
  
  # Harmonize treatment levels
  source[[A]] <- factor(source[[A]], levels = c("DPP4","GLP1"))
  target[[A]] <- factor(target[[A]], levels = levels(source[[A]]))
  
  # Guard time
  eps <- 1e-8
  source[[time_var]] <- pmax(source[[time_var]], eps)
  target[[time_var]] <- pmax(target[[time_var]], eps)
  
  # Formula with offset
  f_core <- as.formula(paste(
    Y, "~", paste(c(A, Xs), collapse = " + "),
    "+ offset(log(", time_var, "))"
  ))
  
  # Fit NB (stable, no theta.ml warnings)
  fit <- glmmTMB(f_core, data = source, family = nbinom2(link = "log"),
                 control = glmmTMBControl(optCtrl = list(iter.max = 1000, eval.max = 1000)))
  
  # Counterfactual target datasets
  t1 <- target; t1[[A]] <- factor("GLP1", levels = levels(source[[A]]))
  t0 <- target; t0[[A]] <- factor("DPP4", levels = levels(source[[A]]))
  
  # Predict expected counts -> rates -> scale (e.g., per 1000 PY)
  mu1 <- predict(fit, newdata = t1, type = "response")
  mu0 <- predict(fit, newdata = t0, type = "response")
  
  rate1_i <- (mu1 / t1[["follow_up_time"]]) * per_unit
  rate0_i <- (mu0 / t0[["follow_up_time"]]) * per_unit
  
  IR1 <- mean(rate1_i, na.rm = TRUE)
  IR0 <- mean(rate0_i, na.rm = TRUE)
  IRD <- IR1 - IR0
  IRR <- IR1 / IR0
  
  res <- data.frame(Model = "NegBin (glmmTMB, g-comp)", IR1 = IR1, IR0 = IR0, IRD = IRD, IRR = IRR)
  
  if (!is.null(save_path)) openxlsx::write.xlsx(res, save_path, rowNames = FALSE)
  
  list(results = res, fit = fit)
}

# Run (per 1000 person-years)
res_IR_nb_1000 <- gcomp_nb_glmmTMB_IR(
  source, target,
  Y = Y, A = A, Xs = Xs,
  time_var = "follow_up_time",
  save_path = file.path(out_dir, "gcomp_incidence_rates_NB_glmmTMB_per1000.xlsx"),
  per_unit = 1000
)
print(res_IR_nb_1000$results)

# Save single table to Excel (duplicate save ok if you want a second filename)
save_path <- file.path(out_dir, "gcomp_IR_glmmTMB_results.xlsx")
openxlsx::write.xlsx(res_IR_nb_1000$results, save_path, rowNames = FALSE)


saveRDS(cohort, file = file.path(path_data, "Final_cohort.rds"))

# ============================
# Model Diagnostics 
# ============================


# Use the model you already fitted
fit_nb <- res_IR_nb_1000$fit

# Make sure we have these available
stopifnot(exists("source"), exists("target"))
time_var <- "follow_up_time"   # as used before
Y        <- "MACE_Death"       # as used before
out_dir  <- if (exists("out_dir")) out_dir else getwd()
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Pearson dispersion (≈1 good; NB allows >1 but this checks residual fit)
pearson_res   <- residuals(fit_nb, type = "pearson")
n_obs         <- nobs(fit_nb)
p_fixed       <- length(fixef(fit_nb)$cond)
df_res        <- n_obs - p_fixed
pearson_disp  <- sum(pearson_res^2, na.rm = TRUE) / df_res

# McFadden pseudo-R² (requires fitting a null/offset-only model; main model not refit)
f_null <- as.formula(paste0(Y, " ~ 1 + offset(log(", time_var, "))"))
fit_null <- glmmTMB(
  f_null, data = source, family = nbinom2(link = "log"),
  control = glmmTMBControl(optCtrl = list(iter.max = 1000, eval.max = 1000))
)
ll_full <- as.numeric(logLik(fit_nb))
ll_null <- as.numeric(logLik(fit_null))
r2_mcf  <- 1 - (ll_full / ll_null)

# 3) Residuals vs fitted plot
fitted_vals <- fitted(fit_nb, type = "response")
res_df <- data.frame(fitted = fitted_vals, pearson_res = pearson_res)
p_res <- ggplot(res_df, aes(x = fitted, y = pearson_res)) +
  geom_point(alpha = 0.3, size = 1) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(title = "Pearson Residuals vs Fitted (NB glmmTMB)",
       x = "Fitted expected counts", y = "Pearson residuals") +
  theme_minimal()
ggsave(file.path(out_dir, "diagnostics_residuals_vs_fitted.png"),
       p_res, width = 7, height = 5, dpi = 300, bg = "white")

# Calibration by predicted-rate quintile (in source)
rate_pred <- fitted_vals / pmax(source[[time_var]], 1e-8)
rate_obs  <- source[[Y]] / pmax(source[[time_var]], 1e-8)
q <- quantile(rate_pred, probs = seq(0,1,0.2), na.rm = TRUE)
grp <- cut(rate_pred, breaks = unique(q), include.lowest = TRUE, labels = FALSE)
calib <- aggregate(
  cbind(obs = rate_obs, pred = rate_pred),
  by = list(quintile = grp),
  FUN = function(z) c(mean = mean(z, na.rm=TRUE))
)
calib$obs_mean  <- sapply(calib$obs,  `[`, 1); calib$obs <- NULL
calib$pred_mean <- sapply(calib$pred, `[`, 1); calib$pred <- NULL
write.csv(calib, file.path(out_dir, "diagnostics_calibration_quintiles.csv"), row.names = FALSE)

p_cal <- ggplot(calib, aes(x = pred_mean, y = obs_mean)) +
  geom_point(size = 2) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  labs(title = "Calibration by Predicted-Rate Quintile (Source, NB glmmTMB)",
       x = "Mean predicted rate", y = "Mean observed rate") +
  theme_minimal()
ggsave(file.path(out_dir, "diagnostics_calibration_quintiles.png"),
       p_cal, width = 6, height = 5, dpi = 300, bg = "white")

# 5) VIF/collinearity if 'performance' is installed—uses existing fit
vif_path <- NA
if (requireNamespace("performance", quietly = TRUE)) {
  vif_tbl <- performance::check_collinearity(fit_nb)
  vif_path <- file.path(out_dir, "diagnostics_vif.csv")
  write.csv(as.data.frame(vif_tbl), vif_path, row.names = FALSE)
}

# Save a compact summary table
diag_tbl <- data.frame(
  Model              = "NegBin (glmmTMB, existing fit)",
  AIC                = AIC(fit_nb),
  LogLik             = ll_full,
  DF_Residual        = df_res,
  Pearson_Dispersion = pearson_disp,
  McFadden_R2        = r2_mcf,
  stringsAsFactors   = FALSE
)
write.csv(diag_tbl, file.path(out_dir, "diagnostics_summary.csv"), row.names = FALSE)

# Append to your log file
log_file <- file.path(out_dir, "diagnostics_log.txt")
cat("\n=== Outcome Model Diagnostics (NB glmmTMB; existing fit) ===\n", file = log_file, append = TRUE)
cat(sprintf("AIC: %.2f | LogLik: %.2f | DF_resid: %d\n", AIC(fit_nb), ll_full, df_res),
    file = log_file, append = TRUE)
cat(sprintf("Pearson dispersion: %.3f (≈1 indicates adequate residual variance fit)\n", pearson_disp),
    file = log_file, append = TRUE)
cat(sprintf("McFadden pseudo-R²: %.3f (higher = better fit vs null)\n", r2_mcf),
    file = log_file, append = TRUE)
if (!is.na(vif_path)) {
  cat("Collinearity (VIF) saved to: ", vif_path, "\n", file = log_file, append = TRUE)
} else {
  cat("VIFs not computed (package 'performance' not installed).\n", file = log_file, append = TRUE)
}
cat("Saved plots: diagnostics_residuals_vs_fitted.png, diagnostics_calibration_quintiles.png\n",
    file = log_file, append = TRUE)

message("✅ Diagnostics complete. Files written to: ", out_dir)


# --- NB (glmmTMB) g-computation function (as we finalized) ---
gcomp_nb_glmmTMB_IR_twomodel <- function(source, target, Y, A, Xs, time_var,
                                         save_path = NULL, per_unit = 1) {
  
  stopifnot(all(c(Y, A, Xs, time_var) %in% names(source)))
  stopifnot(all(c(A, Xs, time_var) %in% names(target)))
  
  # Harmonize treatment levels
  source[[A]] <- factor(source[[A]], levels = c("DPP4","GLP1"))
  target[[A]] <- factor(target[[A]], levels = levels(source[[A]]))
  
  # Guard time
  eps <- 1e-8
  source[[time_var]] <- pmax(source[[time_var]], eps)
  target[[time_var]] <- pmax(target[[time_var]], eps)
  
  # Split source by observed treatment
  src_DPP4 <- source %>% 
    dplyr::filter(Treatment== "DPP4")
  src_GLP1 <- source %>% 
    dplyr::filter(!Treatment== "DPP4")
  
  # Formula with offset
  f_core <- as.formula(paste(
    Y, "~", paste( Xs, collapse = " + "),
    "+ offset(log(", time_var, "))"
  ))
  
  # Fit NB in each arm
  fit_DPP4 <- glmmTMB(
    f_core, data = src_DPP4, family = nbinom2(link = "log"),
    control = glmmTMBControl(optCtrl = list(iter.max = 1000, eval.max = 1000))
  )
  fit_GLP1 <- glmmTMB(
    f_core, data = src_GLP1, family = nbinom2(link = "log"),
    control = glmmTMBControl(optCtrl = list(iter.max = 1000, eval.max = 1000))
  )
  
  # Predict expected counts -> rates -> scale (e.g., per 1000 PY)
  mu1 <- predict( fit_GLP1, newdata = target_noy, type = "response")
  mu0 <- predict(fit_DPP4, newdata = target_noy, type = "response")
  
  
  rate1_i <- (mu1 /  target[["follow_up_time"]]) * per_unit
  rate0_i <- (mu0 /  target[["follow_up_time"]]) * per_unit
  
  IR1 <- mean(rate1_i, na.rm = TRUE)
  IR0 <- mean(rate0_i, na.rm = TRUE)
  IRD <- IR1 - IR0
  IRR <- IR1 / IR0
  
  res <- data.frame(
    Model = "NegBin (glmmTMB, two-model g-comp)",
    IR1 = IR1, IR0 = IR0, IRD = IRD, IRR = IRR
  )
  
  if (!is.null(save_path)) openxlsx::write.xlsx(res, save_path, rowNames = FALSE)
  
  list(results = res, fit_DPP4 = fit_DPP4, fit_GLP1 = fit_GLP1)
}

# Run (per 1000 person-years)
res_IR_nb_10002 <- gcomp_nb_glmmTMB_IR_twomodel(
  source, target,
  Y = Y, A = A, Xs = Xs,
  time_var = "follow_up_time",
  save_path = file.path(out_dir, "gcomp_incidence_rates_NB_glmmTMB_per1000.xlsx"),
  per_unit = 1000
)
print(res_IR_nb_10002$results)

# Population A to C -------------------------------------------------------



# Paths
path_data     <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population A_C"
path_covariates <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/variable_groups3.rds"
path_results  <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population A_C"
out_dir       <- file.path(path_results, "LOgistic_gcomp_transport")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Data + covariates
cohort     <- readRDS(file.path(path_data, "Final_cohort.rds"))
var_groups <- readRDS(path_covariates)

baseline_covariates <- var_groups$baseline_covariates
medications         <- var_groups$medications[!var_groups$medications %in% "SGLT2"]
comorbidities       <- var_groups$comorbidities

# Define variables for the model
Y  <- "MACE_Death"
A  <- "Treatment"
Xs <- c(baseline_covariates, medications, comorbidities)

# Selection flag
cohort <- cohort %>% mutate(S = if_else(Population == "C", 0, 1))

# Split
source <- subset(cohort, S == 1)
target <- subset(cohort, S == 0)

# --- NB (glmmTMB) g-computation function (as we finalized) ---
gcomp_nb_glmmTMB_IR <- function(source, target, Y, A, Xs, time_var,
                                save_path = NULL, per_unit = 1) {
  
  stopifnot(all(c(Y, A, Xs, time_var) %in% names(source)))
  stopifnot(all(c(A, Xs, time_var) %in% names(target)))
  
  # Harmonize treatment levels
  source[[A]] <- factor(source[[A]], levels = c("DPP4","GLP1"))
  target[[A]] <- factor(target[[A]], levels = levels(source[[A]]))
  
  # Guard time
  eps <- 1e-8
  source[[time_var]] <- pmax(source[[time_var]], eps)
  target[[time_var]] <- pmax(target[[time_var]], eps)
  
  # Formula with offset
  f_core <- as.formula(paste(
    Y, "~", paste(c(A, Xs), collapse = " + "),
    "+ offset(log(", time_var, "))"
  ))
  
  # Fit NB (stable, no theta.ml warnings)
  fit <- glmmTMB(f_core, data = source, family = nbinom2(link = "log"),
                 control = glmmTMBControl(optCtrl = list(iter.max = 1000, eval.max = 1000)))
  
  # Counterfactual target datasets
  t1 <- target; t1[[A]] <- factor("GLP1", levels = levels(source[[A]]))
  t0 <- target; t0[[A]] <- factor("DPP4", levels = levels(source[[A]]))
  
  # Predict expected counts -> rates -> scale (e.g., per 1000 PY)
  mu1 <- predict(fit, newdata = t1, type = "response")
  mu0 <- predict(fit, newdata = t0, type = "response")
  
  rate1_i <- (mu1 / t1[["follow_up_time"]]) * per_unit
  rate0_i <- (mu0 / t0[["follow_up_time"]]) * per_unit
  
  IR1 <- mean(rate1_i, na.rm = TRUE)
  IR0 <- mean(rate0_i, na.rm = TRUE)
  IRD <- IR1 - IR0
  IRR <- IR1 / IR0
  
  res <- data.frame(Model = "NegBin (glmmTMB, g-comp)", IR1 = IR1, IR0 = IR0, IRD = IRD, IRR = IRR)
  
  if (!is.null(save_path)) openxlsx::write.xlsx(res, save_path, rowNames = FALSE)
  
  list(results = res, fit = fit)
}

# Run (per 1000 person-years)
res_IR_nb_1000 <- gcomp_nb_glmmTMB_IR(
  source, target,
  Y = Y, A = A, Xs = Xs,
  time_var = "follow_up_time",
  save_path = file.path(out_dir, "gcomp_incidence_rates_NB_glmmTMB_per1000.xlsx"),
  per_unit = 1000
)
print(res_IR_nb_1000$results)

# Save single table to Excel (duplicate save ok if you want a second filename)
save_path <- file.path(out_dir, "gcomp_IR_glmmTMB_results2.xlsx")
openxlsx::write.xlsx(res_IR_nb_10002$results, save_path, rowNames = FALSE)


saveRDS(cohort, file = file.path(path_data, "Final_cohort.rds"))

# Path to your existing text file
explanation_file <- file.path(out_dir, "gcomp_model_notes.txt")

# Text to append
explanation_text <- "
--- Variable Recategorization & Removal Notes ---

During model fitting, several warnings related to non-positive-definite Hessian matrices were observed.
Investigation revealed that certain covariates were extremely sparse (very few '1' cases compared to '0'),
leading to instability in model estimation.

Actions taken:
1. **Collapsing Age Groups**:
   - Original age groups included a small '18–24' category.
   - This was combined with '25–34' into a single '18–34' group (new variable: Age_group2) to ensure adequate counts.

2. **Deprivation Index**:
   - Original variable had a small 'Unknown' category.
   - 'Unknown' values were replaced with the median category (5), and the variable was recoded as an ordered factor from 1 to 10.

3. **Removed Sparse Covariates**:
   - The following variables had extremely low counts in the '1' category and were excluded from the model:
       * Cirrhosis
       * Dialysis
       * Atherosclerosis
       * Aortic_aneurysm_and_dissection
       * Transient_ischemic_attack
       * Alpha_glucosidase_inhibitors

Rationale:
- Sparse predictors can cause estimation instability and convergence warnings in generalized linear models,
  especially with Negative Binomial models.
- Collapsing and recoding categories improved numerical stability without materially changing effect estimates:
     * With warnings: IRR ≈ 1.068962
     * Without warnings: IRR ≈ 1.068473
- This indicates that the model results are robust to these adjustments, but numerical stability is improved.

------------------------------------------------
"

# Append or overwrite the file
write(explanation_text, file = explanation_file, append = TRUE)  # append = FALSE to overwrite

cat("Meglitinides and Suicidal_ideations was also removed for thesame reason.\n", file = explanation_file, append = TRUE)


# second method -----------------------------------------------------------

# --- NB (glmmTMB) g-computation function (as we finalized) ---
gcomp_nb_glmmTMB_IR_twomodel <- function(source, target, Y, A, Xs, time_var,
                                         save_path = NULL, per_unit = 1) {
  
  stopifnot(all(c(Y, A, Xs, time_var) %in% names(source)))
  stopifnot(all(c(A, Xs, time_var) %in% names(target)))
  
  # Harmonize treatment levels
  source[[A]] <- factor(source[[A]], levels = c("DPP4","GLP1"))
  target[[A]] <- factor(target[[A]], levels = levels(source[[A]]))
  
  # Guard time
  eps <- 1e-8
  source[[time_var]] <- pmax(source[[time_var]], eps)
  target[[time_var]] <- pmax(target[[time_var]], eps)
  
  # Split source by observed treatment
  src_DPP4 <- source %>% 
    dplyr::filter(Treatment== "DPP4")
  src_GLP1 <- source %>% 
    dplyr::filter(!Treatment== "DPP4")
  
  # Formula with offset
  f_core <- as.formula(paste(
    Y, "~", paste( Xs, collapse = " + "),
    "+ offset(log(", time_var, "))"
  ))
  
  # Fit NB in each arm
  fit_DPP4 <- glmmTMB(
    f_core, data = src_DPP4, family = nbinom2(link = "log"),
    control = glmmTMBControl(optCtrl = list(iter.max = 1000, eval.max = 1000))
  )
  fit_GLP1 <- glmmTMB(
    f_core, data = src_GLP1, family = nbinom2(link = "log"),
    control = glmmTMBControl(optCtrl = list(iter.max = 1000, eval.max = 1000))
  )
  
  # Predict expected counts -> rates -> scale (e.g., per 1000 PY)
  mu1 <- predict( fit_GLP1, newdata = target_noy, type = "response")
  mu0 <- predict(fit_DPP4, newdata = target_noy, type = "response")
  
  
  rate1_i <- (mu1 /  target[["follow_up_time"]]) * per_unit
  rate0_i <- (mu0 /  target[["follow_up_time"]]) * per_unit
  
  IR1 <- mean(rate1_i, na.rm = TRUE)
  IR0 <- mean(rate0_i, na.rm = TRUE)
  IRD <- IR1 - IR0
  IRR <- IR1 / IR0
  
  res <- data.frame(
    Model = "NegBin (glmmTMB, two-model g-comp)",
    IR1 = IR1, IR0 = IR0, IRD = IRD, IRR = IRR
  )
  
  if (!is.null(save_path)) openxlsx::write.xlsx(res, save_path, rowNames = FALSE)
  
  list(results = res, fit_DPP4 = fit_DPP4, fit_GLP1 = fit_GLP1)
}

# Run (per 1000 person-years)
res_IR_nb_10002 <- gcomp_nb_glmmTMB_IR_twomodel(
  source, target,
  Y = Y, A = A, Xs = Xs,
  time_var = "follow_up_time",
  save_path = file.path(out_dir, "gcomp_incidence_rates_NB_glmmTMB_per1000.xlsx"),
  per_unit = 1000
)
print(res_IR_nb_10002$results)


# Population B to C -------------------------------------------------------


# Paths
path_data     <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population B_C"
path_covariates <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/variable_groups3.rds"
path_results  <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population B_C"
out_dir       <- file.path(path_results, "LOgistic_gcomp_transport")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Data + covariates
cohort     <- readRDS(file.path(path_data, "Final_cohort.rds"))
var_groups <- readRDS(path_covariates)

baseline_covariates <- var_groups$baseline_covariates
medications         <- var_groups$medications[!var_groups$medications %in% "SGLT2"]
comorbidities       <- var_groups$comorbidities

# Define variables for the model
Y  <- "MACE_Death"
A  <- "Treatment"
Xs <- c(baseline_covariates, medications, comorbidities)

# Selection flag
cohort <- cohort %>% mutate(S = if_else(Population == "C", 0, 1))

# Split
source <- subset(cohort, S == 1)
target <- subset(cohort, S == 0)

# --- NB (glmmTMB) g-computation function (as we finalized) ---
gcomp_nb_glmmTMB_IR <- function(source, target, Y, A, Xs, time_var,
                                save_path = NULL, per_unit = 1) {
  
  stopifnot(all(c(Y, A, Xs, time_var) %in% names(source)))
  stopifnot(all(c(A, Xs, time_var) %in% names(target)))
  
  # Harmonize treatment levels
  source[[A]] <- factor(source[[A]], levels = c("DPP4","GLP1"))
  target[[A]] <- factor(target[[A]], levels = levels(source[[A]]))
  
  # Guard time
  eps <- 1e-8
  source[[time_var]] <- pmax(source[[time_var]], eps)
  target[[time_var]] <- pmax(target[[time_var]], eps)
  
  # Formula with offset
  f_core <- as.formula(paste(
    Y, "~", paste(c(A, Xs), collapse = " + "),
    "+ offset(log(", time_var, "))"
  ))
  
  # Fit NB (stable, no theta.ml warnings)
  fit <- glmmTMB(f_core, data = source, family = nbinom2(link = "log"),
                 control = glmmTMBControl(optCtrl = list(iter.max = 1000, eval.max = 1000)))
  
  # Counterfactual target datasets
  t1 <- target; t1[[A]] <- factor("GLP1", levels = levels(source[[A]]))
  t0 <- target; t0[[A]] <- factor("DPP4", levels = levels(source[[A]]))
  
  # Predict expected counts -> rates -> scale (e.g., per 1000 PY)
  mu1 <- predict(fit, newdata = t1, type = "response")
  mu0 <- predict(fit, newdata = t0, type = "response")
  
  
  rate1_i <- (mu1 / t1[["follow_up_time"]]) * per_unit
  rate0_i <- (mu0 / t0[["follow_up_time"]]) * per_unit
  
  IR1 <- mean(rate1_i, na.rm = TRUE)
  IR0 <- mean(rate0_i, na.rm = TRUE)
  IRD <- IR1 - IR0
  IRR <- IR1 / IR0
  
  res <- data.frame(Model = "NegBin (glmmTMB, g-comp)", IR1 = IR1, IR0 = IR0, IRD = IRD, IRR = IRR)
  
  if (!is.null(save_path)) openxlsx::write.xlsx(res, save_path, rowNames = FALSE)
  
  list(results = res, fit = fit)
}

# Run (per 1000 person-years)
res_IR_nb_1000 <- gcomp_nb_glmmTMB_IR(
  source, target,
  Y = Y, A = A, Xs = Xs,
  time_var = "follow_up_time",
  save_path = file.path(out_dir, "gcomp_incidence_rates_NB_glmmTMB_per1000.xlsx"),
  per_unit = 1000
)
print(res_IR_nb_1000$results)

# Save single table to Excel (duplicate save ok if you want a second filename)
save_path <- file.path(out_dir, "gcomp_IR_glmmTMB_results.xlsx")
openxlsx::write.xlsx(res_IR_nb_1000$results, save_path, rowNames = FALSE)


saveRDS(cohort, file = file.path(path_data, "Final_cohort.rds"))



# Second method -----------------------------------------------------------


# ============================================================
# Logistic g-computation with SEPARATE models by treatment arm
# ============================================================



# Data + covariates
cohort     <- readRDS(file.path(path_data, "Final_cohort.rds"))
var_groups <- readRDS(path_covariates)

baseline_covariates <- var_groups$baseline_covariates
medications         <- var_groups$medications[!var_groups$medications %in% "SGLT2"]
comorbidities       <- var_groups$comorbidities

# Define variables for the model
Y  <- "MACE_Death"
A  <- "Treatment"
Xs <- c(baseline_covariates, medications, comorbidities)

# Selection flag
cohort <- cohort %>% mutate(S = if_else(Population == "C", 0, 1))

# Split
source <- subset(cohort, S == 1)
target <- subset(cohort, S == 0)

# --- NB (glmmTMB) g-computation function (as we finalized) ---
gcomp_nb_glmmTMB_IR_twomodel <- function(source, target, Y, A, Xs, time_var,
                                save_path = NULL, per_unit = 1) {
  
  stopifnot(all(c(Y, A, Xs, time_var) %in% names(source)))
  stopifnot(all(c(A, Xs, time_var) %in% names(target)))
  
  # Harmonize treatment levels
  source[[A]] <- factor(source[[A]], levels = c("DPP4","GLP1"))
  target[[A]] <- factor(target[[A]], levels = levels(source[[A]]))
  
  # Guard time
  eps <- 1e-8
  source[[time_var]] <- pmax(source[[time_var]], eps)
  target[[time_var]] <- pmax(target[[time_var]], eps)
  
  # Split source by observed treatment
  src_DPP4 <- source %>% 
    dplyr::filter(Treatment== "DPP4")
  src_GLP1 <- source %>% 
    dplyr::filter(!Treatment== "DPP4")
  
  # Formula with offset
  f_core <- as.formula(paste(
    Y, "~", paste( Xs, collapse = " + "),
    "+ offset(log(", time_var, "))"
  ))
  
  # Fit NB in each arm
  fit_DPP4 <- glmmTMB(
    f_core, data = src_DPP4, family = nbinom2(link = "log"),
    control = glmmTMBControl(optCtrl = list(iter.max = 1000, eval.max = 1000))
  )
  fit_GLP1 <- glmmTMB(
    f_core, data = src_GLP1, family = nbinom2(link = "log"),
    control = glmmTMBControl(optCtrl = list(iter.max = 1000, eval.max = 1000))
  )
  
  # Predict expected counts -> rates -> scale (e.g., per 1000 PY)
  mu1 <- predict( fit_GLP1, newdata = target_noy, type = "response")
  mu0 <- predict(fit_DPP4, newdata = target_noy, type = "response")
  
  
  rate1_i <- (mu1 /  target[["follow_up_time"]]) * per_unit
  rate0_i <- (mu0 /  target[["follow_up_time"]]) * per_unit
  
  IR1 <- mean(rate1_i, na.rm = TRUE)
  IR0 <- mean(rate0_i, na.rm = TRUE)
  IRD <- IR1 - IR0
  IRR <- IR1 / IR0
  
  res <- data.frame(
    Model = "NegBin (glmmTMB, two-model g-comp)",
    IR1 = IR1, IR0 = IR0, IRD = IRD, IRR = IRR
  )
  
  if (!is.null(save_path)) openxlsx::write.xlsx(res, save_path, rowNames = FALSE)
  
  list(results = res, fit_DPP4 = fit_DPP4, fit_GLP1 = fit_GLP1)
}

# Run (per 1000 person-years)
res_IR_nb_10002 <- gcomp_nb_glmmTMB_IR_twomodel(
  source, target,
  Y = Y, A = A, Xs = Xs,
  time_var = "follow_up_time",
  save_path = file.path(out_dir, "gcomp_incidence_rates_NB_glmmTMB_per1000.xlsx"),
  per_unit = 1000
)
print(res_IR_nb_10002$results)

# Save single table to Excel (duplicate save ok if you want a second filename)
save_path <- file.path(out_dir, "gcomp_IR_glmmTMB_results.xlsx")
openxlsx::write.xlsx(res_IR_nb_1000$results, save_path, rowNames = FALSE)


saveRDS(cohort, file = file.path(path_data, "Final_cohort.rds"))


 


# ============================
# Model Diagnostics 
# ============================


# Use the model you already fitted
fit_nb <- res_IR_nb_1000$fit

# Make sure we have these available
stopifnot(exists("source"), exists("target"))
time_var <- "follow_up_time"   # as used before
Y        <- "MACE_Death"       # as used before
out_dir  <- if (exists("out_dir")) out_dir else getwd()
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Pearson dispersion (≈1 good; NB allows >1 but this checks residual fit)
pearson_res   <- residuals(fit_nb, type = "pearson")
n_obs         <- nobs(fit_nb)
p_fixed       <- length(fixef(fit_nb)$cond)
df_res        <- n_obs - p_fixed
pearson_disp  <- sum(pearson_res^2, na.rm = TRUE) / df_res

# McFadden pseudo-R² (requires fitting a null/offset-only model; main model not refit)
f_null <- as.formula(paste0(Y, " ~ 1 + offset(log(", time_var, "))"))
fit_null <- glmmTMB(
  f_null, data = source, family = nbinom2(link = "log"),
  control = glmmTMBControl(optCtrl = list(iter.max = 1000, eval.max = 1000))
)
ll_full <- as.numeric(logLik(fit_nb))
ll_null <- as.numeric(logLik(fit_null))
r2_mcf  <- 1 - (ll_full / ll_null)

# 3) Residuals vs fitted plot
fitted_vals <- fitted(fit_nb, type = "response")
res_df <- data.frame(fitted = fitted_vals, pearson_res = pearson_res)
p_res <- ggplot(res_df, aes(x = fitted, y = pearson_res)) +
  geom_point(alpha = 0.3, size = 1) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(title = "Pearson Residuals vs Fitted (NB glmmTMB)",
       x = "Fitted expected counts", y = "Pearson residuals") +
  theme_minimal()
ggsave(file.path(out_dir, "diagnostics_residuals_vs_fitted.png"),
       p_res, width = 7, height = 5, dpi = 300, bg = "white")

# Calibration by predicted-rate quintile (in source)
rate_pred <- fitted_vals / pmax(source[[time_var]], 1e-8)
rate_obs  <- source[[Y]] / pmax(source[[time_var]], 1e-8)
q <- quantile(rate_pred, probs = seq(0,1,0.2), na.rm = TRUE)
grp <- cut(rate_pred, breaks = unique(q), include.lowest = TRUE, labels = FALSE)
calib <- aggregate(
  cbind(obs = rate_obs, pred = rate_pred),
  by = list(quintile = grp),
  FUN = function(z) c(mean = mean(z, na.rm=TRUE))
)
calib$obs_mean  <- sapply(calib$obs,  `[`, 1); calib$obs <- NULL
calib$pred_mean <- sapply(calib$pred, `[`, 1); calib$pred <- NULL
write.csv(calib, file.path(out_dir, "diagnostics_calibration_quintiles.csv"), row.names = FALSE)

p_cal <- ggplot(calib, aes(x = pred_mean, y = obs_mean)) +
  geom_point(size = 2) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  labs(title = "Calibration by Predicted-Rate Quintile (Source, NB glmmTMB)",
       x = "Mean predicted rate", y = "Mean observed rate") +
  theme_minimal()
ggsave(file.path(out_dir, "diagnostics_calibration_quintiles.png"),
       p_cal, width = 6, height = 5, dpi = 300, bg = "white")

# 5) VIF/collinearity if 'performance' is installed—uses existing fit
vif_path <- NA
if (requireNamespace("performance", quietly = TRUE)) {
  vif_tbl <- performance::check_collinearity(fit_nb)
  vif_path <- file.path(out_dir, "diagnostics_vif.csv")
  write.csv(as.data.frame(vif_tbl), vif_path, row.names = FALSE)
}

# Save a compact summary table
diag_tbl <- data.frame(
  Model              = "NegBin (glmmTMB, existing fit)",
  AIC                = AIC(fit_nb),
  LogLik             = ll_full,
  DF_Residual        = df_res,
  Pearson_Dispersion = pearson_disp,
  McFadden_R2        = r2_mcf,
  stringsAsFactors   = FALSE
)
write.csv(diag_tbl, file.path(out_dir, "diagnostics_summary.csv"), row.names = FALSE)

# Append to your log file
log_file <- file.path(out_dir, "diagnostics_log.txt")
cat("\n=== Outcome Model Diagnostics (NB glmmTMB; existing fit) ===\n", file = log_file, append = TRUE)
cat(sprintf("AIC: %.2f | LogLik: %.2f | DF_resid: %d\n", AIC(fit_nb), ll_full, df_res),
    file = log_file, append = TRUE)
cat(sprintf("Pearson dispersion: %.3f (≈1 indicates adequate residual variance fit)\n", pearson_disp),
    file = log_file, append = TRUE)
cat(sprintf("McFadden pseudo-R²: %.3f (higher = better fit vs null)\n", r2_mcf),
    file = log_file, append = TRUE)
if (!is.na(vif_path)) {
  cat("Collinearity (VIF) saved to: ", vif_path, "\n", file = log_file, append = TRUE)
} else {
  cat("VIFs not computed (package 'performance' not installed).\n", file = log_file, append = TRUE)
}
cat("Saved plots: diagnostics_residuals_vs_fitted.png, diagnostics_calibration_quintiles.png\n",
    file = log_file, append = TRUE)

message("✅ Diagnostics complete. Files written to: ", out_dir)



# Diagnosing convergence problem ------------------------------------------


# 1a) Poisson fit to inspect aliases/collinearity
f_core <- as.formula(paste(
  Y, "~", paste(c(A, Xs), collapse = " + "),
  "+ offset(log(follow_up_time))"
))
glm_p <- glm(f_core, data = source, family = poisson())

# Check for aliased (redundant) coefficients
print(alias(glm_p))  # non-empty -> drop aliased terms

# Optional: variance inflation factors (needs car)
# install.packages("car")
# car::vif(glm(Y ~ ., data=model.frame(glm_p)))  # high VIFs -> collinearity

a <- alias(glm_p)
a$Complete

#Check factor sparsity:
facs <- names(source)[sapply(source, is.factor)]
lapply(source[, facs, drop=FALSE], table)

## 1 — Define rare variable threshold (example: < 0.5% in S=1)
threshold <- 0.005 * nrow(source)  # change 0.005 to 0.01 for 1%

## 2 — Find factor/binary variables with rare levels
rare_vars <- names(source)[
  sapply(source, function(x) {
    is.factor(x) && min(table(x)) < threshold
  })
]

## 3 — Show rare vars and their counts
rare_var_tables <- lapply(src_DPP4[rare_vars], table)
rare_var_tables

## 4 — Save the list so it can be used in every analysis
saveRDS(rare_vars, file = file.path(path_data, "rare_predictors_S1.rds"))




# Super learner algorithm -------------------------------------------------

# Paths
path_data     <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population A_B"
path_covariates <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/variable_groups3.rds"
path_results  <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population A_B"
out_dir       <- file.path(path_results, "SuperL_gcomp_transport")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Data + covariates
cohort     <- readRDS(file.path(path_data, "Final_cohort.rds"))
var_groups <- readRDS(path_covariates)

baseline_covariates <- var_groups$baseline_covariates
medications         <- var_groups$medications[!var_groups$medications %in% "SGLT2"]
comorbidities       <- var_groups$comorbidities

# Split
source <- subset(cohort, S == 1)
target <- subset(cohort, S == 0)

# Define variables for the model
Y  <- "MACE_Death"
A  <- "Treatment"
Xs <- c(baseline_covariates, medications, comorbidities)


# ---- glmmTMB-based learner  (uses offset = log_time) ----
SL.glmmTMB.nb.with_logtime <- function(Y, X, newX, family, obsWeights=NULL, id=NULL, ...) {
  if (!"log_time" %in% names(X)) stop("X must include 'log_time' (log follow-up time).")
  # Build formula: use offset(log_time), and don't double-include it on RHS
  rhs <- setdiff(names(X), "log_time")
  f   <- as.formula(paste("Y ~", if (length(rhs)) paste(rhs, collapse = " + ") else "1",
                          "+ offset(log_time)"))
  dat <- data.frame(Y = Y, X)
  
  fit <- tryCatch(
    glmmTMB(f, data = dat, family = nbinom2(link = "log"),
            control = glmmTMBControl(optCtrl = list(iter.max = 1000, eval.max = 1000))),
    error = function(e) NULL
  )
  
  if (is.null(fit)) {
    # Robust fallback: quasi-Poisson
    fit <- glm(f, data = dat, family = quasipoisson(), weights = obsWeights)
  }
  
  pred <- as.numeric(predict(fit, newdata = data.frame(newX), type = "response"))
  out <- list(pred = pred, fit = list(object = fit))
  class(out$fit) <- "SL.glmmTMB.nb.with_logtime"
  out
}
predict.SL.glmmTMB.nb.with_logtime <- function(object, newdata, ...) {
  predict(object$object, newdata = data.frame(newdata), type = "response")
}

SL.qpois.with_logtime <- function(Y, X, newX, family, obsWeights = NULL, id = NULL, ...) {
  if (!"log_time" %in% names(X)) stop("X must include a 'log_time' column (log follow-up time).")
  f <- as.formula("Y ~ . - log_time + offset(log_time)")
  dat <- data.frame(Y = Y, X)
  fit <- glm(f, data = dat, family = quasipoisson(), weights = obsWeights)
  pred <- as.numeric(predict(fit, newdata = data.frame(newX), type = "response"))
  out <- list(pred = pred, fit = list(object = fit))
  class(out$fit) <- "SL.qpois.with_logtime"
  out
}
predict.SL.qpois.with_logtime <- function(object, newdata, ...) {
  predict(object$object, newdata = data.frame(newdata), type = "response")
}

SL.pois.with_logtime <- function(Y, X, newX, family, obsWeights = NULL, id = NULL, ...) {
  if (!"log_time" %in% names(X)) stop("X must include a 'log_time' column (log follow-up time).")
  f <- as.formula("Y ~ . - log_time + offset(log_time)")
  dat <- data.frame(Y = Y, X)
  fit <- glm(f, data = dat, family = poisson(), weights = obsWeights)
  pred <- as.numeric(predict(fit, newdata = data.frame(newX), type = "response"))
  out <- list(pred = pred, fit = list(object = fit))
  class(out$fit) <- "SL.pois.with_logtime"
  out
}
predict.SL.pois.with_logtime <- function(object, newdata, ...) {
  predict(object$object, newdata = data.frame(newdata), type = "response")
}

# Utility: coerce character vars to factor
chr_to_fac <- function(df, vars){
  for (v in vars) if (is.character(df[[v]])) df[[v]] <- factor(df[[v]])
  df
}

# ---- One-model Super Learner g-computation on the RATE scale (per 1000 PY) ----
gcomp_SL_IR_one_model <- function(source, target, Y, A, Xs, time_var,
                                  SL.lib = c("SL.nb.with_logtime",
                                             "SL.qpois.with_logtime",
                                             "SL.pois.with_logtime"),
                                  per_unit = 1000, save_path = NULL) {
  
  stopifnot(all(c(Y, A, Xs, time_var) %in% names(source)))
  stopifnot(all(c(A, Xs, time_var) %in% names(target)))
  
  # Harmonize treatment levels + guard time
  source[[A]] <- factor(source[[A]], levels = c("DPP4","GLP1"))
  target[[A]] <- factor(target[[A]], levels = levels(source[[A]]))
  eps <- 1e-8
  source[[time_var]] <- pmax(source[[time_var]], eps)
  target[[time_var]] <- pmax(target[[time_var]], eps)
  
  # Design matrices (Treatment + covariates) + add log_time column
  X_source <- chr_to_fac(source[, c(A, Xs), drop = FALSE], c(A, Xs))
  X_target <- chr_to_fac(target[, c(A, Xs), drop = FALSE], c(A, Xs))
  X_source$log_time <- log(source[[time_var]])
  X_target$log_time <- log(target[[time_var]])
  
  # Fit Super Learner (no 'offset=' argument here)
  sl_fit <- SuperLearner(
    Y          = source[[Y]],
    X          = X_source,
    family     = gaussian(),               # our custom learners specify their own GLM family
    SL.library = SL.lib,
    cvControl  = list(V = 5)
  )
  
  # Counterfactual target design: set everyone to GLP1 or DPP4
  X_t1 <- X_target; X_t1[[A]] <- factor("GLP1", levels = levels(source[[A]]))
  X_t0 <- X_target; X_t0[[A]] <- factor("DPP4", levels = levels(source[[A]]))
  
  # Predict expected counts; convert to rates per `per_unit`
  mu1 <- predict(sl_fit, newdata = X_t1)$pred
  mu0 <- predict(sl_fit, newdata = X_t0)$pred
  
  rate1 <- (mu1 / target[[time_var]]) * per_unit
  rate0 <- (mu0 / target[[time_var]]) * per_unit
  
  IR1 <- mean(rate1, na.rm = TRUE)
  IR0 <- mean(rate0, na.rm = TRUE)
  IRD <- IR1 - IR0
  IRR <- IR1 / IR0
  
  res <- data.frame(Model = "SuperLearner (one-model, NB-friendly g-comp)",
                    IR1 = IR1, IR0 = IR0, IRD = IRD, IRR = IRR)
  
  if (!is.null(save_path)) openxlsx::write.xlsx(res, save_path, rowNames = FALSE)
  list(results = res, fit = sl_fit)
}

res_SL_one <- gcomp_SL_IR_one_model(
  source, target,
  Y = Y, A = A, Xs = Xs,
  time_var = "follow_up_time",
  SL.lib   = c("SL.glmmTMB.nb.with_logtime",  # << new stable NB learner
               "SL.qpois.with_logtime",
               "SL.pois.with_logtime"),
  per_unit = 1000,
  save_path = file.path(out_dir, "gcomp_incidence_rates_SL_oneModel_per1000.xlsx")
)

print(res_SL_one$results)

# (Optional) see which learners SL used
if (!is.null(res_SL_one$fit$coef)) {
  cat("\nSuperLearner meta-weights:\n")
  print(round(res_SL_one$fit$coef, 4))
}

# Show the cross-validated risk for each learner
res_SL_one$fit$cvRisk

# save the SL fit
saveRDS(res_SL_one, file.path(out_dir, "SL_oneModel_nbFriendly_fit.rds"))



# superlearner A to C -----------------------------------------------------


# Paths
path_data     <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population A_C"
path_covariates <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/variable_groups3.rds"
path_results  <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population A_C"
out_dir       <- file.path(path_results, "SuperL_gcomp_transport")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Data + covariates
cohort     <- readRDS(file.path(path_data, "Final_cohort.rds"))
var_groups <- readRDS(path_covariates)

baseline_covariates <- var_groups$baseline_covariates
medications         <- var_groups$medications[!var_groups$medications %in% "SGLT2"]
comorbidities       <- var_groups$comorbidities

# Split
source <- subset(cohort, S == 1)
target <- subset(cohort, S == 0)

# Define variables for the model
Y  <- "MACE_Death"
A  <- "Treatment"
Xs <- c(baseline_covariates, medications, comorbidities)


# ---- glmmTMB-based learner  (uses offset = log_time) ----
SL.glmmTMB.nb.with_logtime <- function(Y, X, newX, family, obsWeights=NULL, id=NULL, ...) {
  if (!"log_time" %in% names(X)) stop("X must include 'log_time' (log follow-up time).")
  # Build formula: use offset(log_time), and don't double-include it on RHS
  rhs <- setdiff(names(X), "log_time")
  f   <- as.formula(paste("Y ~", if (length(rhs)) paste(rhs, collapse = " + ") else "1",
                          "+ offset(log_time)"))
  dat <- data.frame(Y = Y, X)
  
  fit <- tryCatch(
    glmmTMB(f, data = dat, family = nbinom2(link = "log"),
            control = glmmTMBControl(optCtrl = list(iter.max = 1000, eval.max = 1000))),
    error = function(e) NULL
  )
  
  if (is.null(fit)) {
    # Robust fallback: quasi-Poisson
    fit <- glm(f, data = dat, family = quasipoisson(), weights = obsWeights)
  }
  
  pred <- as.numeric(predict(fit, newdata = data.frame(newX), type = "response"))
  out <- list(pred = pred, fit = list(object = fit))
  class(out$fit) <- "SL.glmmTMB.nb.with_logtime"
  out
}
predict.SL.glmmTMB.nb.with_logtime <- function(object, newdata, ...) {
  predict(object$object, newdata = data.frame(newdata), type = "response")
}

SL.qpois.with_logtime <- function(Y, X, newX, family, obsWeights = NULL, id = NULL, ...) {
  if (!"log_time" %in% names(X)) stop("X must include a 'log_time' column (log follow-up time).")
  f <- as.formula("Y ~ . - log_time + offset(log_time)")
  dat <- data.frame(Y = Y, X)
  fit <- glm(f, data = dat, family = quasipoisson(), weights = obsWeights)
  pred <- as.numeric(predict(fit, newdata = data.frame(newX), type = "response"))
  out <- list(pred = pred, fit = list(object = fit))
  class(out$fit) <- "SL.qpois.with_logtime"
  out
}
predict.SL.qpois.with_logtime <- function(object, newdata, ...) {
  predict(object$object, newdata = data.frame(newdata), type = "response")
}

SL.pois.with_logtime <- function(Y, X, newX, family, obsWeights = NULL, id = NULL, ...) {
  if (!"log_time" %in% names(X)) stop("X must include a 'log_time' column (log follow-up time).")
  f <- as.formula("Y ~ . - log_time + offset(log_time)")
  dat <- data.frame(Y = Y, X)
  fit <- glm(f, data = dat, family = poisson(), weights = obsWeights)
  pred <- as.numeric(predict(fit, newdata = data.frame(newX), type = "response"))
  out <- list(pred = pred, fit = list(object = fit))
  class(out$fit) <- "SL.pois.with_logtime"
  out
}
predict.SL.pois.with_logtime <- function(object, newdata, ...) {
  predict(object$object, newdata = data.frame(newdata), type = "response")
}

# Utility: coerce character vars to factor
chr_to_fac <- function(df, vars){
  for (v in vars) if (is.character(df[[v]])) df[[v]] <- factor(df[[v]])
  df
}

# ---- One-model Super Learner g-computation on the RATE scale (per 1000 PY) ----
gcomp_SL_IR_one_model <- function(source, target, Y, A, Xs, time_var,
                                  SL.lib = c("SL.nb.with_logtime",
                                             "SL.qpois.with_logtime",
                                             "SL.pois.with_logtime"),
                                  per_unit = 1000, save_path = NULL) {
  
  stopifnot(all(c(Y, A, Xs, time_var) %in% names(source)))
  stopifnot(all(c(A, Xs, time_var) %in% names(target)))
  
  # Harmonize treatment levels + guard time
  source[[A]] <- factor(source[[A]], levels = c("DPP4","GLP1"))
  target[[A]] <- factor(target[[A]], levels = levels(source[[A]]))
  eps <- 1e-8
  source[[time_var]] <- pmax(source[[time_var]], eps)
  target[[time_var]] <- pmax(target[[time_var]], eps)
  
  # Design matrices (Treatment + covariates) + add log_time column
  X_source <- chr_to_fac(source[, c(A, Xs), drop = FALSE], c(A, Xs))
  X_target <- chr_to_fac(target[, c(A, Xs), drop = FALSE], c(A, Xs))
  X_source$log_time <- log(source[[time_var]])
  X_target$log_time <- log(target[[time_var]])
  
  # Fit Super Learner (no 'offset=' argument here)
  sl_fit <- SuperLearner(
    Y          = source[[Y]],
    X          = X_source,
    family     = gaussian(),               # our custom learners specify their own GLM family
    SL.library = SL.lib,
    cvControl  = list(V = 5)
  )
  
  # Counterfactual target design: set everyone to GLP1 or DPP4
  X_t1 <- X_target; X_t1[[A]] <- factor("GLP1", levels = levels(source[[A]]))
  X_t0 <- X_target; X_t0[[A]] <- factor("DPP4", levels = levels(source[[A]]))
  
  # Predict expected counts; convert to rates per `per_unit`
  mu1 <- predict(sl_fit, newdata = X_t1)$pred
  mu0 <- predict(sl_fit, newdata = X_t0)$pred
  
  rate1 <- (mu1 / target[[time_var]]) * per_unit
  rate0 <- (mu0 / target[[time_var]]) * per_unit
  
  IR1 <- mean(rate1, na.rm = TRUE)
  IR0 <- mean(rate0, na.rm = TRUE)
  IRD <- IR1 - IR0
  IRR <- IR1 / IR0
  
  res <- data.frame(Model = "SuperLearner (one-model, NB-friendly g-comp)",
                    IR1 = IR1, IR0 = IR0, IRD = IRD, IRR = IRR)
  
  if (!is.null(save_path)) openxlsx::write.xlsx(res, save_path, rowNames = FALSE)
  list(results = res, fit = sl_fit)
}

res_SL_one <- gcomp_SL_IR_one_model(
  source, target,
  Y = Y, A = A, Xs = Xs,
  time_var = "follow_up_time",
  SL.lib   = c("SL.glmmTMB.nb.with_logtime",  # << new stable NB learner
               "SL.qpois.with_logtime",
               "SL.pois.with_logtime"),
  per_unit = 1000,
  save_path = file.path(out_dir, "gcomp_incidence_rates_SL_oneModel_per1000.xlsx")
)

print(res_SL_one$results)

# (Optional) see which learners SL used
if (!is.null(res_SL_one$fit$coef)) {
  cat("\nSuperLearner meta-weights:\n")
  print(round(res_SL_one$fit$coef, 4))
}

# Show the cross-validated risk for each learner
res_SL_one$fit$cvRisk

# save the SL fit
saveRDS(res_SL_one, file.path(out_dir, "SL_oneModel_nbFriendly_fit.rds"))




# super Learner B to C ----------------------------------------------------

path_data     <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population B_C"
path_covariates <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/variable_groups3.rds"
path_results  <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population B_C"
out_dir       <- file.path(path_results, "SuperL_gcomp_transport")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Data + covariates
cohort     <- readRDS(file.path(path_data, "Final_cohort.rds"))
var_groups <- readRDS(path_covariates)

baseline_covariates <- var_groups$baseline_covariates
medications         <- var_groups$medications[!var_groups$medications %in% "SGLT2"]
comorbidities       <- var_groups$comorbidities

# Split
source <- subset(cohort, S == 1)
target <- subset(cohort, S == 0)

# Define variables for the model
Y  <- "MACE_Death"
A  <- "Treatment"
Xs <- c(baseline_covariates, medications, comorbidities)


# ---- glmmTMB-based learner  (uses offset = log_time) ----
SL.glmmTMB.nb.with_logtime <- function(Y, X, newX, family, obsWeights=NULL, id=NULL, ...) {
  if (!"log_time" %in% names(X)) stop("X must include 'log_time' (log follow-up time).")
  # Build formula: use offset(log_time), and don't double-include it on RHS
  rhs <- setdiff(names(X), "log_time")
  f   <- as.formula(paste("Y ~", if (length(rhs)) paste(rhs, collapse = " + ") else "1",
                          "+ offset(log_time)"))
  dat <- data.frame(Y = Y, X)
  
  fit <- tryCatch(
    glmmTMB(f, data = dat, family = nbinom2(link = "log"),
            control = glmmTMBControl(optCtrl = list(iter.max = 1000, eval.max = 1000))),
    error = function(e) NULL
  )
  
  if (is.null(fit)) {
    # Robust fallback: quasi-Poisson
    fit <- glm(f, data = dat, family = quasipoisson(), weights = obsWeights)
  }
  
  pred <- as.numeric(predict(fit, newdata = data.frame(newX), type = "response"))
  out <- list(pred = pred, fit = list(object = fit))
  class(out$fit) <- "SL.glmmTMB.nb.with_logtime"
  out
}
predict.SL.glmmTMB.nb.with_logtime <- function(object, newdata, ...) {
  predict(object$object, newdata = data.frame(newdata), type = "response")
}

SL.qpois.with_logtime <- function(Y, X, newX, family, obsWeights = NULL, id = NULL, ...) {
  if (!"log_time" %in% names(X)) stop("X must include a 'log_time' column (log follow-up time).")
  f <- as.formula("Y ~ . - log_time + offset(log_time)")
  dat <- data.frame(Y = Y, X)
  fit <- glm(f, data = dat, family = quasipoisson(), weights = obsWeights)
  pred <- as.numeric(predict(fit, newdata = data.frame(newX), type = "response"))
  out <- list(pred = pred, fit = list(object = fit))
  class(out$fit) <- "SL.qpois.with_logtime"
  out
}
predict.SL.qpois.with_logtime <- function(object, newdata, ...) {
  predict(object$object, newdata = data.frame(newdata), type = "response")
}

SL.pois.with_logtime <- function(Y, X, newX, family, obsWeights = NULL, id = NULL, ...) {
  if (!"log_time" %in% names(X)) stop("X must include a 'log_time' column (log follow-up time).")
  f <- as.formula("Y ~ . - log_time + offset(log_time)")
  dat <- data.frame(Y = Y, X)
  fit <- glm(f, data = dat, family = poisson(), weights = obsWeights)
  pred <- as.numeric(predict(fit, newdata = data.frame(newX), type = "response"))
  out <- list(pred = pred, fit = list(object = fit))
  class(out$fit) <- "SL.pois.with_logtime"
  out
}
predict.SL.pois.with_logtime <- function(object, newdata, ...) {
  predict(object$object, newdata = data.frame(newdata), type = "response")
}

# Utility: coerce character vars to factor
chr_to_fac <- function(df, vars){
  for (v in vars) if (is.character(df[[v]])) df[[v]] <- factor(df[[v]])
  df
}

# ---- One-model Super Learner g-computation on the RATE scale (per 1000 PY) ----
gcomp_SL_IR_one_model <- function(source, target, Y, A, Xs, time_var,
                                  SL.lib = c("SL.nb.with_logtime",
                                             "SL.qpois.with_logtime",
                                             "SL.pois.with_logtime"),
                                  per_unit = 1000, save_path = NULL) {
  
  stopifnot(all(c(Y, A, Xs, time_var) %in% names(source)))
  stopifnot(all(c(A, Xs, time_var) %in% names(target)))
  
  # Harmonize treatment levels + guard time
  source[[A]] <- factor(source[[A]], levels = c("DPP4","GLP1"))
  target[[A]] <- factor(target[[A]], levels = levels(source[[A]]))
  eps <- 1e-8
  source[[time_var]] <- pmax(source[[time_var]], eps)
  target[[time_var]] <- pmax(target[[time_var]], eps)
  
  # Design matrices (Treatment + covariates) + add log_time column
  X_source <- chr_to_fac(source[, c(A, Xs), drop = FALSE], c(A, Xs))
  X_target <- chr_to_fac(target[, c(A, Xs), drop = FALSE], c(A, Xs))
  X_source$log_time <- log(source[[time_var]])
  X_target$log_time <- log(target[[time_var]])
  
  # Fit Super Learner (no 'offset=' argument here)
  sl_fit <- SuperLearner(
    Y          = source[[Y]],
    X          = X_source,
    family     = gaussian(),               # our custom learners specify their own GLM family
    SL.library = SL.lib,
    cvControl  = list(V = 5)
  )
  
  # Counterfactual target design: set everyone to GLP1 or DPP4
  X_t1 <- X_target; X_t1[[A]] <- factor("GLP1", levels = levels(source[[A]]))
  X_t0 <- X_target; X_t0[[A]] <- factor("DPP4", levels = levels(source[[A]]))
  
  # Predict expected counts; convert to rates per `per_unit`
  mu1 <- predict(sl_fit, newdata = X_t1)$pred
  mu0 <- predict(sl_fit, newdata = X_t0)$pred
  
  rate1 <- (mu1 / target[[time_var]]) * per_unit
  rate0 <- (mu0 / target[[time_var]]) * per_unit
  
  IR1 <- mean(rate1, na.rm = TRUE)
  IR0 <- mean(rate0, na.rm = TRUE)
  IRD <- IR1 - IR0
  IRR <- IR1 / IR0
  
  res <- data.frame(Model = "SuperLearner (one-model, NB-friendly g-comp)",
                    IR1 = IR1, IR0 = IR0, IRD = IRD, IRR = IRR)
  
  if (!is.null(save_path)) openxlsx::write.xlsx(res, save_path, rowNames = FALSE)
  list(results = res, fit = sl_fit)
}

res_SL_one <- gcomp_SL_IR_one_model(
  source, target,
  Y = Y, A = A, Xs = Xs,
  time_var = "follow_up_time",
  SL.lib   = c("SL.glmmTMB.nb.with_logtime",  # << new stable NB learner
               "SL.qpois.with_logtime",
               "SL.pois.with_logtime"),
  per_unit = 1000,
  save_path = file.path(out_dir, "gcomp_incidence_rates_SL_oneModel_per1000.xlsx")
)

print(res_SL_one$results)

# (Optional) see which learners SL used
if (!is.null(res_SL_one$fit$coef)) {
  cat("\nSuperLearner meta-weights:\n")
  print(round(res_SL_one$fit$coef, 4))
}

# Show the cross-validated risk for each learner
res_SL_one$fit$cvRisk

# save the SL fit
saveRDS(res_SL_one, file.path(out_dir, "SL_oneModel_nbFriendly_fit.rds"))


# Outcome modelling using BAART -------------------------------------------



# A to B ------------------------------------------------------------------

path_data     <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population A_B"
path_covariates <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/variable_groups3.rds"
path_results  <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population A_B"
out_dir       <- file.path(path_results, "BAART_gcomp_transport_New3")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Data + covariates
cohort     <- readRDS(file.path(path_data, "Final_cohort.rds"))
var_groups <- readRDS(path_covariates)

baseline_covariates <- var_groups$baseline_covariates
medications         <- var_groups$medications[!var_groups$medications %in% "SGLT2"]
comorbidities       <- var_groups$comorbidities

# Split
source <- subset(cohort, S == 1)
target <- subset(cohort, S == 0)

# Define variables for the model
Y  <- "MACE_Death"
A  <- "Treatment"
Xs <- c(baseline_covariates, medications, comorbidities)

# --- BART for log-rate (robust to overdispersion), one-model g-computation ---
# Uses dbarts::wbart on log( (Y + cc) / time ), predicts counterfactuals in target,
# back-transforms to get IR per 1000 PY, with posterior 95% CIs.


gcomp_BART_lograte_one_model <- function(source, target, Y, A, Xs, time_var,
                                         per_unit = 1000,
                                         cc = 1e-1,                  # continuity correction
                                         ntree = 200, nskip = 2000, ndpost = 2000,
                                         seed = 42,
                                         save_path = NULL) {
  stopifnot(all(c(Y, A, Xs, time_var) %in% names(source)))
  stopifnot(all(c(A, Xs, time_var) %in% names(target)))
  set.seed(seed)
  
  # 1) Harmonize treatment and guard time
  source[[A]] <- factor(source[[A]], levels = c("DPP4","GLP1"))
  target[[A]] <- factor(target[[A]], levels = levels(source[[A]]))
  eps <- 1e-8
  source[[time_var]] <- pmax(source[[time_var]], eps)
  target[[time_var]] <- pmax(target[[time_var]], eps)
  
  # 2) Build factor-based design frames (A + Xs)
  D_source <- source[, c(A, Xs), drop = FALSE]
  D_target <- target[, c(A, Xs), drop = FALSE]
  
  # 3) Convert *after* factor levels are set, to keep consistent numeric coding
  make_numeric <- function(df) {
    df[] <- lapply(df, function(col) {
      if (is.factor(col) || is.character(col)) as.numeric(as.factor(col)) else col
    })
    df
  }
  X_source <- make_numeric(D_source)
  
  # 4) Response: log-rate = log((Y + cc)/time)
  z_source <- log((source[[Y]] + cc) / source[[time_var]])
  
  # 5) Fit BART on log-rate (Gaussian)
  fit <- dbarts::bart(
    x.train   = X_source,
    y.train   = z_source,
    ntree     = ntree,
    nskip     = nskip,
    ndpost    = ndpost,
    keeptrees = TRUE,
    verbose   = FALSE
  )
  
  # 6) Build counterfactual *factor* targets, then convert consistently to numeric
  t1_fac <- D_target; t1_fac[[A]] <- factor("GLP1", levels = levels(source[[A]]))
  t0_fac <- D_target; t0_fac[[A]] <- factor("DPP4", levels = levels(source[[A]]))
  
  X_t1 <- make_numeric(t1_fac)
  X_t0 <- make_numeric(t0_fac)
  
  # 7) Posterior draws for log-rate in target under each arm
  z1_draws <- predict(fit, newdata = X_t1)  # ndpost x n_target
  z0_draws <- predict(fit, newdata = X_t0)
  
  if (is.vector(z1_draws)) z1_draws <- matrix(z1_draws, nrow = ndpost)
  if (is.vector(z0_draws)) z0_draws <- matrix(z0_draws, nrow = ndpost)
  
  # 8) Convert each draw to rates per `per_unit`
  rate1_draws <- exp(z1_draws) * per_unit
  rate0_draws <- exp(z0_draws) * per_unit
  
  mc_error <- function(x) {
    sd(x, na.rm = TRUE) / sqrt(length(x))
  }
  
  mc_errors <- data.frame(
    MC_error_IR1 = mc_error(IR1_draw),
    MC_error_IR0 = mc_error(IR0_draw),
    MC_error_IRD = mc_error(IRD_draw),
    MC_error_IRR = mc_error(IRR_draw)
  )
  
  # 9) Average across individuals within each draw
  IR1_draw <- rowMeans(rate1_draws, na.rm = TRUE)
  IR0_draw <- rowMeans(rate0_draws, na.rm = TRUE)
  IRD_draw <- IR1_draw - IR0_draw
  IRR_draw <- IR1_draw / IR0_draw
  
  # 10) Point estimates and 95% CIs
  q2 <- function(x) quantile(x, c(0.025, 0.975), na.rm = TRUE)
  out <- data.frame(
    Model = "BART (log-rate, one-model g-comp)",
    IR1   = mean(IR1_draw), IR1_L = q2(IR1_draw)[1], IR1_U = q2(IR1_draw)[2],
    IR0   = mean(IR0_draw), IR0_L = q2(IR0_draw)[1], IR0_U = q2(IR0_draw)[2],
    IRD   = mean(IRD_draw), IRD_L = q2(IRD_draw)[1], IRD_U = q2(IRD_draw)[2],
    IRR   = mean(IRR_draw), IRR_L = q2(IRR_draw)[1], IRR_U = q2(IRR_draw)[2]
  )
  
  if (!is.null(save_path)) openxlsx::write.xlsx(out, save_path, rowNames = FALSE)
  
  list(results = out, fit = fit,
       draws = list(IR1 = IR1_draw, IR0 = IR0_draw, IRD = IRD_draw, IRR = IRR_draw))
}

# ---------- RUN (per 1000 PY) ----------
res_BART_lograte <- gcomp_BART_lograte_one_model(
  source, target,
  Y = "MACE_Death", A = "Treatment", Xs = Xs,
  time_var = "follow_up_time",
  per_unit = 1000,
  save_path = file.path(out_dir, "gcomp_incidence_rates_BART_logRate_per1000.xlsx")
)

print(res_BART_lograte$results)




gcomp_BART_lograte_one_model <- function(source, target, Y, A, Xs, time_var,
                                         per_unit = 1000,
                                         cc = 1e-1,
                                         ntree = 200, nskip = 2000, ndpost = 2000,
                                         seed = 42,
                                         save_path = NULL) {
  stopifnot(all(c(Y, A, Xs, time_var) %in% names(source)))
  stopifnot(all(c(A, Xs, time_var) %in% names(target)))
  set.seed(seed)
  
  # Harmonize treatment and guard time
  source[[A]] <- factor(source[[A]], levels = c("DPP4", "GLP1"))
  target[[A]] <- factor(target[[A]], levels = levels(source[[A]]))
  eps <- 1e-8
  source[[time_var]] <- pmax(source[[time_var]], eps)
  target[[time_var]] <- pmax(target[[time_var]], eps)
  
  # Design frames
  D_source <- source[, c(A, Xs), drop = FALSE]
  D_target <- target[, c(A, Xs), drop = FALSE]
  
  # Numeric covariate conversion
  make_numeric <- function(df) {
    df[] <- lapply(df, function(col) {
      if (is.factor(col) || is.character(col)) as.numeric(as.factor(col)) else col
    })
    df
  }
  X_source <- make_numeric(D_source)
  
  # Log-rate outcome
  z_source <- log((source[[Y]] + cc) / source[[time_var]])
  
  # Fit BART Gaussian
  fit <- dbarts::bart(
    x.train   = X_source,
    y.train   = z_source,
    ntree     = ntree,
    nskip     = nskip,
    ndpost    = ndpost,
    keeptrees = TRUE,
    verbose   = FALSE
  )
  
  # Counterfactual predictions
  t1_fac <- D_target; t1_fac[[A]] <- factor("GLP1", levels = levels(source[[A]]))
  t0_fac <- D_target; t0_fac[[A]] <- factor("DPP4", levels = levels(source[[A]]))
  
  X_t1 <- make_numeric(t1_fac)
  X_t0 <- make_numeric(t0_fac)
  z1_draws <- predict(fit, newdata = X_t1)
  z0_draws <- predict(fit, newdata = X_t0)
  
  if (is.vector(z1_draws)) z1_draws <- matrix(z1_draws, nrow = ndpost)
  if (is.vector(z0_draws)) z0_draws <- matrix(z0_draws, nrow = ndpost)
  rate1_draws <- exp(z1_draws) * per_unit
  rate0_draws <- exp(z0_draws) * per_unit
  IR1_draw <- rowMeans(rate1_draws, na.rm = TRUE)
  IR0_draw <- rowMeans(rate0_draws, na.rm = TRUE)
  IRD_draw <- IR1_draw - IR0_draw
  IRR_draw <- IR1_draw / IR0_draw
  
  # MC error function
  mc_error <- function(x) {
    sd(x, na.rm = TRUE) / sqrt(length(x))
  }
  
  # Output data frame (add MC error columns)
  q2 <- function(x) quantile(x, c(0.025, 0.975), na.rm = TRUE)
  out <- data.frame(
    Model = "BART (log-rate, one-model g-comp)",
    IR1   = mean(IR1_draw), IR1_L = q2(IR1_draw)[1], IR1_U = q2(IR1_draw)[2], MC_error_IR1 = mc_error(IR1_draw),
    IR0   = mean(IR0_draw), IR0_L = q2(IR0_draw)[1], IR0_U = q2(IR0_draw)[2], MC_error_IR0 = mc_error(IR0_draw),
    IRD   = mean(IRD_draw), IRD_L = q2(IRD_draw)[1], IRD_U = q2(IRD_draw)[2], MC_error_IRD = mc_error(IRD_draw),
    IRR   = mean(IRR_draw), IRR_L = q2(IRR_draw)[1], IRR_U = q2(IRR_draw)[2], MC_error_IRR = mc_error(IRR_draw)
  )
  
  if (!is.null(save_path)) openxlsx::write.xlsx(out, save_path, rowNames = FALSE)
  
  list(results = out, fit = fit,
       draws = list(IR1 = IR1_draw, IR0 = IR0_draw, IRD = IRD_draw, IRR = IRR_draw),
       mc_errors = list(
         MC_error_IR1 = mc_error(IR1_draw),
         MC_error_IR0 = mc_error(IR0_draw),
         MC_error_IRD = mc_error(IRD_draw),
         MC_error_IRR = mc_error(IRR_draw)
       )
  )
}

# A to C ------------------------------------------------------------------

path_data     <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population A_C"
path_covariates <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/variable_groups3.rds"
path_results  <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population A_C"
out_dir       <- file.path(path_results, "BAART_gcomp_transport3")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Data + covariates
cohort     <- readRDS(file.path(path_data, "Final_cohort.rds"))
var_groups <- readRDS(path_covariates)

baseline_covariates <- var_groups$baseline_covariates
medications         <- var_groups$medications[!var_groups$medications %in% "SGLT2"]
comorbidities       <- var_groups$comorbidities

# Split
source <- subset(cohort, S == 1)
target <- subset(cohort, S == 0)

# Define variables for the model
Y  <- "MACE_Death"
A  <- "Treatment"
Xs <- c(baseline_covariates, medications, comorbidities)

# --- BART for log-rate (robust to overdispersion), one-model g-computation ---
# Uses dbarts::wbart on log( (Y + cc) / time ), predicts counterfactuals in target,
# back-transforms to get IR per 1000 PY, with posterior 95% CIs.



gcomp_BART_lograte_one_model <- function(source, target, Y, A, Xs, time_var,
                                         per_unit = 1000,
                                         cc = 1e-1,                  # continuity correction
                                         ntree = 200, nskip = 2000, ndpost = 2000,
                                         seed = 42,
                                         save_path = NULL) {
  stopifnot(all(c(Y, A, Xs, time_var) %in% names(source)))
  stopifnot(all(c(A, Xs, time_var) %in% names(target)))
  set.seed(seed)
  
  # 1) Harmonize treatment and guard time
  source[[A]] <- factor(source[[A]], levels = c("DPP4","GLP1"))
  target[[A]] <- factor(target[[A]], levels = levels(source[[A]]))
  eps <- 1e-8
  source[[time_var]] <- pmax(source[[time_var]], eps)
  target[[time_var]] <- pmax(target[[time_var]], eps)
  
  # 2) Build factor-based design frames (A + Xs)
  D_source <- source[, c(A, Xs), drop = FALSE]
  D_target <- target[, c(A, Xs), drop = FALSE]
  
  # 3) Convert *after* factor levels are set, to keep consistent numeric coding
  make_numeric <- function(df) {
    df[] <- lapply(df, function(col) {
      if (is.factor(col) || is.character(col)) as.numeric(as.factor(col)) else col
    })
    df
  }
  X_source <- make_numeric(D_source)
  
  # 4) Response: log-rate = log((Y + cc)/time)
  z_source <- log((source[[Y]] + cc) / source[[time_var]])
  
  # 5) Fit BART on log-rate (Gaussian)
  fit <- dbarts::bart(
    x.train   = X_source,
    y.train   = z_source,
    ntree     = ntree,
    nskip     = nskip,
    ndpost    = ndpost,
    keeptrees = TRUE,
    verbose   = FALSE
  )
  
  # 6) Build counterfactual *factor* targets, then convert consistently to numeric
  t1_fac <- D_target; t1_fac[[A]] <- factor("GLP1", levels = levels(source[[A]]))
  t0_fac <- D_target; t0_fac[[A]] <- factor("DPP4", levels = levels(source[[A]]))
  
  X_t1 <- make_numeric(t1_fac)
  X_t0 <- make_numeric(t0_fac)
  
  # 7) Posterior draws for log-rate in target under each arm
  z1_draws <- predict(fit, newdata = X_t1)  # ndpost x n_target
  z0_draws <- predict(fit, newdata = X_t0)
  
  if (is.vector(z1_draws)) z1_draws <- matrix(z1_draws, nrow = ndpost)
  if (is.vector(z0_draws)) z0_draws <- matrix(z0_draws, nrow = ndpost)
  
  # 8) Convert each draw to rates per `per_unit`
  rate1_draws <- exp(z1_draws) * per_unit
  rate0_draws <- exp(z0_draws) * per_unit
  
  # 9) Average across individuals within each draw
  IR1_draw <- rowMeans(rate1_draws, na.rm = TRUE)
  IR0_draw <- rowMeans(rate0_draws, na.rm = TRUE)
  IRD_draw <- IR1_draw - IR0_draw
  IRR_draw <- IR1_draw / IR0_draw
  
  # 10) Point estimates and 95% CIs
  q2 <- function(x) quantile(x, c(0.025, 0.975), na.rm = TRUE)
  out <- data.frame(
    Model = "BART (log-rate, one-model g-comp)",
    IR1   = mean(IR1_draw), IR1_L = q2(IR1_draw)[1], IR1_U = q2(IR1_draw)[2],
    IR0   = mean(IR0_draw), IR0_L = q2(IR0_draw)[1], IR0_U = q2(IR0_draw)[2],
    IRD   = mean(IRD_draw), IRD_L = q2(IRD_draw)[1], IRD_U = q2(IRD_draw)[2],
    IRR   = mean(IRR_draw), IRR_L = q2(IRR_draw)[1], IRR_U = q2(IRR_draw)[2]
  )
  
  if (!is.null(save_path)) openxlsx::write.xlsx(out, save_path, rowNames = FALSE)
  
  list(results = out, fit = fit,
       draws = list(IR1 = IR1_draw, IR0 = IR0_draw, IRD = IRD_draw, IRR = IRR_draw))
}

# ---------- RUN (per 1000 PY) ----------
res_BART_lograte <- gcomp_BART_lograte_one_model(
  source, target,
  Y = "MACE_Death", A = "Treatment", Xs = Xs,
  time_var = "follow_up_time",
  per_unit = 1000,
  save_path = file.path(out_dir, "gcomp_incidence_rates_BART_logRate_per1000.xlsx")
)




# ---------- RUN (per 1000 PY) ----------
res_BART_lograte <- gcomp_BART_lograte_one_model(
  source, target,
  Y = "MACE_Death", A = "Treatment", Xs = Xs,
  time_var = "follow_up_time",
  per_unit = 1000,
  save_path = file.path(out_dir, "gcomp_incidence_rates_BART_logRate_per1000.xlsx")
)

print(res_BART_lograte$results)




gcomp_BART_lograte_one_model <- function(source, target, Y, A, Xs, time_var,
                                         per_unit = 1000,
                                         cc = 1e-1,
                                         ntree = 200, nskip = 2000, ndpost = 2000,
                                         seed = 42,
                                         save_path = NULL) {
  stopifnot(all(c(Y, A, Xs, time_var) %in% names(source)))
  stopifnot(all(c(A, Xs, time_var) %in% names(target)))
  set.seed(seed)
  
  # Harmonize treatment and guard time
  source[[A]] <- factor(source[[A]], levels = c("DPP4", "GLP1"))
  target[[A]] <- factor(target[[A]], levels = levels(source[[A]]))
  eps <- 1e-8
  source[[time_var]] <- pmax(source[[time_var]], eps)
  target[[time_var]] <- pmax(target[[time_var]], eps)
  
  # Design frames
  D_source <- source[, c(A, Xs), drop = FALSE]
  D_target <- target[, c(A, Xs), drop = FALSE]
  
  # Numeric covariate conversion
  make_numeric <- function(df) {
    df[] <- lapply(df, function(col) {
      if (is.factor(col) || is.character(col)) as.numeric(as.factor(col)) else col
    })
    df
  }
  X_source <- make_numeric(D_source)
  
  # Log-rate outcome
  z_source <- log((source[[Y]] + cc) / source[[time_var]])
  
  # Fit BART Gaussian
  fit <- dbarts::bart(
    x.train   = X_source,
    y.train   = z_source,
    ntree     = ntree,
    nskip     = nskip,
    ndpost    = ndpost,
    keeptrees = TRUE,
    verbose   = FALSE
  )
  
  # Counterfactual predictions
  t1_fac <- D_target; t1_fac[[A]] <- factor("GLP1", levels = levels(source[[A]]))
  t0_fac <- D_target; t0_fac[[A]] <- factor("DPP4", levels = levels(source[[A]]))
  
  X_t1 <- make_numeric(t1_fac)
  X_t0 <- make_numeric(t0_fac)
  z1_draws <- predict(fit, newdata = X_t1)
  z0_draws <- predict(fit, newdata = X_t0)
  
  if (is.vector(z1_draws)) z1_draws <- matrix(z1_draws, nrow = ndpost)
  if (is.vector(z0_draws)) z0_draws <- matrix(z0_draws, nrow = ndpost)
  rate1_draws <- exp(z1_draws) * per_unit
  rate0_draws <- exp(z0_draws) * per_unit
  IR1_draw <- rowMeans(rate1_draws, na.rm = TRUE)
  IR0_draw <- rowMeans(rate0_draws, na.rm = TRUE)
  IRD_draw <- IR1_draw - IR0_draw
  IRR_draw <- IR1_draw / IR0_draw
  
  # MC error function
  mc_error <- function(x) {
    sd(x, na.rm = TRUE) / sqrt(length(x))
  }
  
  # Output data frame (add MC error columns)
  q2 <- function(x) quantile(x, c(0.025, 0.975), na.rm = TRUE)
  out <- data.frame(
    Model = "BART (log-rate, one-model g-comp)",
    IR1   = mean(IR1_draw), IR1_L = q2(IR1_draw)[1], IR1_U = q2(IR1_draw)[2], MC_error_IR1 = mc_error(IR1_draw),
    IR0   = mean(IR0_draw), IR0_L = q2(IR0_draw)[1], IR0_U = q2(IR0_draw)[2], MC_error_IR0 = mc_error(IR0_draw),
    IRD   = mean(IRD_draw), IRD_L = q2(IRD_draw)[1], IRD_U = q2(IRD_draw)[2], MC_error_IRD = mc_error(IRD_draw),
    IRR   = mean(IRR_draw), IRR_L = q2(IRR_draw)[1], IRR_U = q2(IRR_draw)[2], MC_error_IRR = mc_error(IRR_draw)
  )
  
  if (!is.null(save_path)) openxlsx::write.xlsx(out, save_path, rowNames = FALSE)
  
  list(results = out, fit = fit,
       draws = list(IR1 = IR1_draw, IR0 = IR0_draw, IRD = IRD_draw, IRR = IRR_draw),
       mc_errors = list(
         MC_error_IR1 = mc_error(IR1_draw),
         MC_error_IR0 = mc_error(IR0_draw),
         MC_error_IRD = mc_error(IRD_draw),
         MC_error_IRR = mc_error(IRR_draw)
       )
  )
}

# ---------- RUN (per 1000 PY) ----------
res_BART_lograte <- gcomp_BART_lograte_one_model(
  source, target,
  Y = "MACE_Death", A = "Treatment", Xs = Xs,
  time_var = "follow_up_time",
  per_unit = 1000,
  save_path = file.path(out_dir, "gcomp_incidence_rates_BART_logRate_per1000.xlsx")
)


print(res_BART_lograte$results)

# B to C ------------------------------------------------------------------

path_data     <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population B_C"
path_covariates <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/variable_groups3.rds"
path_results  <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population B_C"
out_dir       <- file.path(path_results, "BAART_gcomp_transport_new3")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Data + covariates
cohort     <- readRDS(file.path(path_data, "Final_cohort.rds"))
var_groups <- readRDS(path_covariates)

baseline_covariates <- var_groups$baseline_covariates
medications         <- var_groups$medications[!var_groups$medications %in% "SGLT2"]
comorbidities       <- var_groups$comorbidities

# Split
source <- subset(cohort, S == 1)
target <- subset(cohort, S == 0)

# Define variables for the model
Y  <- "MACE_Death"
A  <- "Treatment"
Xs <- c(baseline_covariates, medications, comorbidities)




# --- BART for log-rate (robust to overdispersion), one-model g-computation ---
# Uses dbarts::wbart on log( (Y + cc) / time ), predicts counterfactuals in target,
# back-transforms to get IR per 1000 PY, with posterior 95% CIs.



gcomp_BART_lograte_one_model <- function(source, target, Y, A, Xs, time_var,
                                         per_unit = 1000,
                                         cc = 1e-1,                  # continuity correction
                                         ntree = 200, nskip = 2000, ndpost = 2000,
                                         seed = 42,
                                         save_path = NULL) {
  stopifnot(all(c(Y, A, Xs, time_var) %in% names(source)))
  stopifnot(all(c(A, Xs, time_var) %in% names(target)))
  set.seed(seed)
  
  # 1) Harmonize treatment and guard time
  source[[A]] <- factor(source[[A]], levels = c("DPP4","GLP1"))
  target[[A]] <- factor(target[[A]], levels = levels(source[[A]]))
  eps <- 1e-8
  source[[time_var]] <- pmax(source[[time_var]], eps)
  target[[time_var]] <- pmax(target[[time_var]], eps)
  
  # 2) Build factor-based design frames (A + Xs)
  D_source <- source[, c(A, Xs), drop = FALSE]
  D_target <- target[, c(A, Xs), drop = FALSE]
  
  # 3) Convert *after* factor levels are set, to keep consistent numeric coding
  make_numeric <- function(df) {
    df[] <- lapply(df, function(col) {
      if (is.factor(col) || is.character(col)) as.numeric(as.factor(col)) else col
    })
    df
  }
  X_source <- make_numeric(D_source)
  
  # 4) Response: log-rate = log((Y + cc)/time)
  z_source <- log((source[[Y]] + cc) / source[[time_var]])
  
  # 5) Fit BART on log-rate (Gaussian)
  fit <- dbarts::bart(
    x.train   = X_source,
    y.train   = z_source,
    ntree     = ntree,
    nskip     = nskip,
    ndpost    = ndpost,
    keeptrees = TRUE,
    verbose   = FALSE
  )
  
  # 6) Build counterfactual *factor* targets, then convert consistently to numeric
  t1_fac <- D_target; t1_fac[[A]] <- factor("GLP1", levels = levels(source[[A]]))
  t0_fac <- D_target; t0_fac[[A]] <- factor("DPP4", levels = levels(source[[A]]))
  
  X_t1 <- make_numeric(t1_fac)
  X_t0 <- make_numeric(t0_fac)
  
  # 7) Posterior draws for log-rate in target under each arm
  z1_draws <- predict(fit, newdata = X_t1)  # ndpost x n_target
  z0_draws <- predict(fit, newdata = X_t0)
  
  if (is.vector(z1_draws)) z1_draws <- matrix(z1_draws, nrow = ndpost)
  if (is.vector(z0_draws)) z0_draws <- matrix(z0_draws, nrow = ndpost)
  
  # 8) Convert each draw to rates per `per_unit`
  rate1_draws <- exp(z1_draws) * per_unit
  rate0_draws <- exp(z0_draws) * per_unit
  
  # 9) Average across individuals within each draw
  IR1_draw <- rowMeans(rate1_draws, na.rm = TRUE)
  IR0_draw <- rowMeans(rate0_draws, na.rm = TRUE)
  IRD_draw <- IR1_draw - IR0_draw
  IRR_draw <- IR1_draw / IR0_draw
  
  # 10) Point estimates and 95% CIs
  q2 <- function(x) quantile(x, c(0.025, 0.975), na.rm = TRUE)
  out <- data.frame(
    Model = "BART (log-rate, one-model g-comp)",
    IR1   = mean(IR1_draw), IR1_L = q2(IR1_draw)[1], IR1_U = q2(IR1_draw)[2],
    IR0   = mean(IR0_draw), IR0_L = q2(IR0_draw)[1], IR0_U = q2(IR0_draw)[2],
    IRD   = mean(IRD_draw), IRD_L = q2(IRD_draw)[1], IRD_U = q2(IRD_draw)[2],
    IRR   = mean(IRR_draw), IRR_L = q2(IRR_draw)[1], IRR_U = q2(IRR_draw)[2]
  )
  
  if (!is.null(save_path)) openxlsx::write.xlsx(out, save_path, rowNames = FALSE)
  
  list(results = out, fit = fit,
       draws = list(IR1 = IR1_draw, IR0 = IR0_draw, IRD = IRD_draw, IRR = IRR_draw))
}

# ---------- RUN (per 1000 PY) ----------
res_BART_lograte <- gcomp_BART_lograte_one_model(
  source, target,
  Y = "MACE_Death", A = "Treatment", Xs = Xs,
  time_var = "follow_up_time",
  per_unit = 1000,
  save_path = file.path(out_dir, "gcomp_incidence_rates_BART_logRate_per1000.xlsx")
)

print(res_BART_lograte$results)




# Restricted Population ---------------------------------------------------

populations <- list(
  A = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population A_B2",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population A_B2"
  ))
  #B = list(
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




# ============================================================
# Function: BART g-computation for log-rate outcome
# ============================================================
gcomp_BART_lograte_one_model <- function(source, target, Y, A, Xs, time_var,
                                         per_unit = 1000,
                                         cc = 1e-1,                  # continuity correction
                                         ntree = 200, nskip = 2000, ndpost = 2000,
                                         seed = 42,
                                         save_path = NULL) {
  stopifnot(all(c(Y, A, Xs, time_var) %in% names(source)))
  stopifnot(all(c(A, Xs, time_var) %in% names(target)))
  set.seed(seed)
  
  # Harmonize treatment and guard time
  source[[A]] <- factor(source[[A]], levels = c("DPP4", "GLP1"))
  target[[A]] <- factor(target[[A]], levels = levels(source[[A]]))
  eps <- 1e-8
  source[[time_var]] <- pmax(source[[time_var]], eps)
  target[[time_var]] <- pmax(target[[time_var]], eps)
  
  # Design frames
  D_source <- source[, c(A, Xs), drop = FALSE]
  D_target <- target[, c(A, Xs), drop = FALSE]
  
  # Convert factors to numeric
  make_numeric <- function(df) {
    df[] <- lapply(df, function(col) {
      if (is.factor(col) || is.character(col)) as.numeric(as.factor(col)) else col
    })
    df
  }
  X_source <- make_numeric(D_source)
  
  # Log-rate outcome
  z_source <- log((source[[Y]] + cc) / source[[time_var]])
  
  # Fit BART (Gaussian)
  fit <- dbarts::bart(
    x.train   = X_source,
    y.train   = z_source,
    ntree     = ntree,
    nskip     = nskip,
    ndpost    = ndpost,
    keeptrees = TRUE,
    verbose   = FALSE
  )
  
  # Counterfactual predictions
  t1_fac <- D_target; t1_fac[[A]] <- factor("GLP1", levels = levels(source[[A]]))
  t0_fac <- D_target; t0_fac[[A]] <- factor("DPP4", levels = levels(source[[A]]))
  
  X_t1 <- make_numeric(t1_fac)
  X_t0 <- make_numeric(t0_fac)
  z1_draws <- predict(fit, newdata = X_t1)
  z0_draws <- predict(fit, newdata = X_t0)
  
  if (is.vector(z1_draws)) z1_draws <- matrix(z1_draws, nrow = ndpost)
  if (is.vector(z0_draws)) z0_draws <- matrix(z0_draws, nrow = ndpost)
  rate1_draws <- exp(z1_draws) * per_unit
  rate0_draws <- exp(z0_draws) * per_unit
  IR1_draw <- rowMeans(rate1_draws, na.rm = TRUE)
  IR0_draw <- rowMeans(rate0_draws, na.rm = TRUE)
  IRD_draw <- IR1_draw - IR0_draw
  IRR_draw <- IR1_draw / IR0_draw
  
  # MC error function
  mc_error <- function(x) {
    sd(x, na.rm = TRUE) / sqrt(length(x))
  }
  
  # Summary output
  q2 <- function(x) quantile(x, c(0.025, 0.975), na.rm = TRUE)
  out <- data.frame(
    Model = "BART (log-rate, one-model g-comp)",
    IR1   = mean(IR1_draw), IR1_L = q2(IR1_draw)[1], IR1_U = q2(IR1_draw)[2], MC_error_IR1 = mc_error(IR1_draw),
    IR0   = mean(IR0_draw), IR0_L = q2(IR0_draw)[1], IR0_U = q2(IR0_draw)[2], MC_error_IR0 = mc_error(IR0_draw),
    IRD   = mean(IRD_draw), IRD_L = q2(IRD_draw)[1], IRD_U = q2(IRD_draw)[2], MC_error_IRD = mc_error(IRD_draw),
    IRR   = mean(IRR_draw), IRR_L = q2(IRR_draw)[1], IRR_U = q2(IRR_draw)[2], MC_error_IRR = mc_error(IRR_draw)
  )
  
  if (!is.null(save_path)) openxlsx::write.xlsx(out, save_path, rowNames = FALSE)
  
  list(results = out, fit = fit,
       draws = list(IR1 = IR1_draw, IR0 = IR0_draw, IRD = IRD_draw, IRR = IRR_draw),
       mc_errors = list(
         MC_error_IR1 = mc_error(IR1_draw),
         MC_error_IR0 = mc_error(IR0_draw),
         MC_error_IRD = mc_error(IRD_draw),
         MC_error_IRR = mc_error(IRR_draw)
       )
  )
}

# ============================================================
# LOOP through each population
# ============================================================

# your population list must exist:
# populations <- list(A = list(path_data=..., path_results=...), ...)

path_covariates <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/variable_groups3.rds"

for (pop in names(populations)) {
  message("\n================ POPULATION ", pop, " ================")
  
  # Paths
  path_data    <- populations[[pop]]$path_data
  path_results <- populations[[pop]]$path_results
  out_dir      <- file.path(path_results, "BAART_gcomp_transport3")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  # Load data
  cohort     <- readRDS(file.path(path_data, "Final_cohort.rds"))
  var_groups <- readRDS(path_covariates)
  
  baseline_covariates <- var_groups$baseline_covariates
  medications         <- var_groups$medications[!var_groups$medications %in% "SGLT2"]
  comorbidities       <- var_groups$comorbidities
  Xs <- c(baseline_covariates, medications, comorbidities)
  
  # Split data
  source <- subset(cohort, S == 1)
  target <- subset(cohort, S == 0)
  
  # Run model
  message("Running BART model for Population ", pop, " ...")
  res_BART_lograte <- gcomp_BART_lograte_one_model(
    source = source,
    target = target,
    Y = "MACE_Death",
    A = "Treatment",
    Xs = Xs,
    time_var = "follow_up_time",
    per_unit = 1000,
    save_path = file.path(out_dir, paste0("gcomp_incidence_rates_BART_logRate_per1000_", pop, ".xlsx"))
  )
  
  print(res_BART_lograte$results)
  
  # Optional: save a CSV summary
  write.csv(res_BART_lograte$results,
            file.path(out_dir, paste0("BART_results_summary_", pop, ".csv")),
            row.names = FALSE)
  
  message("✅ Completed Population ", pop)
}





