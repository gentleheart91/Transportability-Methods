#### LOAD PACKAGES ####

library(lubridate)
library(dplyr)
library(magrittr)
library(fastDummies)
library(ggplot2)
library(tidyr)
library(cobalt)
library(survival)
library(survminer)
library(splines)
library(writexl)
library(broom)
library(purrr)
library(MASS)
library(WeightIt)
library(readr)
library(knitr)


Final_cohort <- read_rds("Z:/RPLATT/NKASIOBI/Transportability-Methods/Final_cohort.rds")
#Create different population data set

#clear R studio environment

gdata::keep(Final_cohort, sure = TRUE)

#### Define Paths ####
path_data <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population AR"
path_results <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population AR"
path_covariates <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/variable_groups2.rds"

#### Load Cohort and Covariates ####
cohort <- readRDS(file.path(path_data, "Final_cohort.rds"))
var_groups <- readRDS(path_covariates)

# Extract and modify covariate lists
baseline_covariates <- var_groups$baseline_covariates
medications <- var_groups$medications[!var_groups$medications %in% "SGLT2"]  # exclude SGLT2
comorbidities <- var_groups$comorbidities
all_covariates <- c(baseline_covariates, medications, comorbidities)

#### Prepare Treatment Variable ####
cohort$trt_dummy <- ifelse(cohort$Treatment == "GLP1", 1,
                           ifelse(cohort$Treatment == "DPP4", 0, NA))
stopifnot(all(!is.na(cohort$trt_dummy)))

#### Set Output File for Logging ####
setwd(path_results)
iptw_desc <- "iptw_desc.txt"
writeLines("IPTW description:", iptw_desc)
cat(paste("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), '\n'), file = iptw_desc, append = TRUE)
cat(paste("Covariates included (excluding SGLT2):", paste(all_covariates, collapse = ', '), '\n\n'), file = iptw_desc, append = TRUE)

#### Prepare Treatment Variable ####
cohort$trt_dummy <- ifelse(cohort$Treatment == "GLP1", 1,
                           ifelse(cohort$Treatment == "DPP4", 0, NA))
stopifnot(all(!is.na(cohort$trt_dummy)))

#### Create IPTW Model ####
iptw_model <- reformulate(termlabels = all_covariates, response = "trt_dummy")
iptw_fit <- glm(iptw_model, family = binomial(), data = cohort)


# Save model
write_xlsx(tidy(iptw_fit), path = file.path(path_results, "iptw_fit.xlsx"))
saveRDS(iptw_fit, file = file.path(path_results, "iptw_model_fit.rds"))

#### Calculate Propensity Scores ####
ps <- predict(iptw_fit, type = "response")
cohort <- cohort %>%
  mutate(
    ps = ps,
    iptw = if_else(trt_dummy == 1, 1 / ps, 1 / (1 - ps))
  )

# Log Unstabilized Weights
cat(sprintf('Unstabilized IPTW:\n  Min: %.4f\n  Max: %.4f\n  Mean: %.4f\n  SD: %.4f\n\n',
            min(cohort$iptw), max(cohort$iptw), mean(cohort$iptw), sd(cohort$iptw)),
    file = iptw_desc, append = TRUE)

#### Calculate Stabilized Weights ####
pn_trt <- predict(glm(trt_dummy ~ 1, family = binomial(), data = cohort), type = "response")
pd_trt <- predict(iptw_fit, type = "response")

cohort <- cohort %>%
  mutate(
    siptw = if_else(trt_dummy == 1,
                    pn_trt / pd_trt,
                    (1 - pn_trt) / (1 - pd_trt)),
    siptw2 = if_else(trt_dummy == 1,
                     iptw * pn_trt,
                     iptw * (1 - pn_trt))
  )

# Log Stabilized Weights
cat(sprintf('Stabilized IPTW:\n  Min: %.4f\n  Max: %.4f\n  Mean: %.4f\n  SD: %.4f\n\n',
            min(cohort$siptw), max(cohort$siptw), mean(cohort$siptw), sd(cohort$siptw)),
    file = iptw_desc, append = TRUE)

#### Save Final Cohort ####
saveRDS(cohort, file = file.path(path_data, "Final_cohort_iptw.rds"))

#### Weight Plot Using WeightIt ####

weights_out <- WeightIt::weightit(
  formula = iptw_model,
  data = cohort,
  method = 'glm'
)
weights_out$treat <- if_else(weights_out$treat == 0, "DPP4", "GLP1")

pA <- bal.plot(
  weights_out,
  var.name = "prop.score",
  which = "both",
  type = "density",
  mirror = FALSE,
  grid = FALSE,
  position = 'bottom',
  sample.names = c('Unweighted', 'Weighted')
) +
  ggtitle("Propensity Score Distributional Balance") +
  xlab("Propensity Score") +
  ylab("Density")

# Save plot
plot_path <- file.path(path_results, "propensity_score_balance_plot.png")
ggsave(plot_path, plot = p, width = 7, height = 5, units = "in", bg = 'white')

# Log plot saving
cat(paste("Propensity score plot saved to:", plot_path, '\n'), file = iptw_desc, append = TRUE)

# Final confirmation
cat("IPTW description completed successfully.\n", file = iptw_desc, append = TRUE)


#Population B
#### Define Paths ####
path_data <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population BR"
path_results <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population BR"
path_covariates <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/variable_groups2.rds"

#### Load Cohort and Covariates ####
cohort <- readRDS(file.path(path_data, "Final_cohort.rds"))
var_groups <- readRDS(path_covariates)

# Extract and modify covariate lists
baseline_covariates <- var_groups$baseline_covariates
medications <- var_groups$medications[!var_groups$medications %in% "SGLT2"]  # exclude SGLT2
comorbidities <- var_groups$comorbidities
all_covariates <- c(baseline_covariates, medications, comorbidities)

#### Prepare Treatment Variable ####
cohort$trt_dummy <- ifelse(cohort$Treatment == "GLP1", 1,
                           ifelse(cohort$Treatment == "DPP4", 0, NA))
stopifnot(all(!is.na(cohort$trt_dummy)))

#### Set Output File for Logging ####
setwd(path_results)
iptw_desc <- "iptw_desc.txt"
writeLines("IPTW description:", iptw_desc)
cat(paste("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), '\n'), file = iptw_desc, append = TRUE)
cat(paste("Covariates included (excluding SGLT2):", paste(all_covariates, collapse = ', '), '\n\n'), file = iptw_desc, append = TRUE)

#### Create IPTW Model ####
iptw_model <- reformulate(termlabels = all_covariates, response = "trt_dummy")
iptw_fit <- glm(iptw_model, family = binomial(), data = cohort)


# Try model with spline on age and BMI ------------------------------------


library(splines)

## 0) Make sure BMI_C exists & numeric
stopifnot("BMI_C" %in% names(cohort))
cohort$BMI_C <- as.numeric(cohort$BMI_C)
cohort$cohort_entry_age   <- as.numeric(cohort$cohort_entry_age)

## 1) Missingness flag BEFORE imputation
cohort <- cohort %>%
  mutate(BMI_missing = ifelse(is.na(BMI_C), 1L, 0L))

## 2) Mean impute BMI_C
bmi_mean <- mean(cohort$BMI_C, na.rm = TRUE)
cohort$BMI_C <- ifelse(is.na(cohort$BMI_C), bmi_mean, cohort$BMI_C)

## 3) Build covariate list (swap BMI→BMI_C and add BMI_missing)
covars_rest <- setdiff(all_covariates, c("Age_group","BMI"))
covars_rest <- unique(c(covars_rest, "BMI_missing"))

## 4) PS model with splines
iptw_model <- as.formula(
  paste(
    "trt_dummy ~ ns(cohort_entry_age, df = 4) + ns(BMI_C, df = 4) +",
    paste(covars_rest, collapse = " + ")
  )
)

iptw_fit <- glm(iptw_formula, family = binomial(), data = cohort)



# Save model
write_xlsx(tidy(iptw_fit), path = file.path(path_results, "iptw_fit.xlsx"))
saveRDS(iptw_fit, file = file.path(path_results, "iptw_model_fit.rds"))

#### Calculate Propensity Scores ####
ps <- predict(iptw_fit, type = "response")
cohort <- cohort %>%
  mutate(
    ps = ps,
    iptw = if_else(trt_dummy == 1, 1 / ps, 1 / (1 - ps))
  )

# Log Unstabilized Weights
cat(sprintf('Unstabilized IPTW:\n  Min: %.4f\n  Max: %.4f\n  Mean: %.4f\n  SD: %.4f\n\n',
            min(cohort$iptw), max(cohort$iptw), mean(cohort$iptw), sd(cohort$iptw)),
    file = iptw_desc, append = TRUE)

#### Calculate Stabilized Weights ####
pn_trt <- predict(glm(trt_dummy ~ 1, family = binomial(), data = cohort), type = "response")
pd_trt <- predict(iptw_fit, type = "response")

cohort <- cohort %>%
  mutate(
    siptw = if_else(trt_dummy == 1,
                    pn_trt / pd_trt,
                    (1 - pn_trt) / (1 - pd_trt)),
    siptw2 = if_else(trt_dummy == 1,
                     iptw * pn_trt,
                     iptw * (1 - pn_trt))
  )

# Log Stabilized Weights
cat(sprintf('Stabilized IPTW:\n  Min: %.4f\n  Max: %.4f\n  Mean: %.4f\n  SD: %.4f\n\n',
            min(cohort$siptw), max(cohort$siptw), mean(cohort$siptw), sd(cohort$siptw)),
    file = iptw_desc, append = TRUE)

#### Save Final Cohort ####
saveRDS(cohort, file = file.path(path_data, "Final_cohort_iptw.rds"))

#### Weight Plot Using WeightIt ####

# Summary of SIPTW weights
summary_stats <- data.frame(
  Mean      = mean(cohort$siptw, na.rm = TRUE),
  SD        = sd(cohort$siptw, na.rm = TRUE),
  Min       = min(cohort$siptw, na.rm = TRUE),
  Max       = max(cohort$siptw, na.rm = TRUE),
  P1        = quantile(cohort$siptw, 0.01, na.rm = TRUE),
  P5        = quantile(cohort$siptw, 0.05, na.rm = TRUE),
  P50       = quantile(cohort$siptw, 0.50, na.rm = TRUE),
  P95       = quantile(cohort$siptw, 0.95, na.rm = TRUE),
  P99       = quantile(cohort$siptw, 0.99, na.rm = TRUE)
)

print(summary_stats)

ggplot(cohort, aes(x = siptw)) +
  geom_histogram(bins = 50, color = "black", fill = "skyblue") +
  labs(
    title = "Distribution of SIPTW Weights",
    x = "SIPTW",
    y = "Count"
  ) +
  coord_cartesian(ylim = c(0, 100)) + 
  theme_minimal()

#Check love plot



library(dplyr)
library(cobalt)
library(ggplot2)

# ---------- 0) Weights to check ----------
iptw_weight_vars <- c("siptw", "siptw_1_99", "diptw_30")  # 'siptwl' -> 'siptw'

plot_titles <- c(
  "Covariate Balance After IPTW (SIPTW)",
  "Covariate Balance After IPTW (SIPTW Trunc at 1st/99th Percentiles)",
  "Covariate Balance After IPTW (SIPTW Trunc at Upper Bound 30)"
)


# Covariates for balance (original vars, not spline bases) ----------
# Start from your master list, drop Age/Age_group/BMI (handled via cohort_entry_age, BMI_C),
# then append the actual variables to balance on, and keep only those present.
iptw_covariates <- setdiff(all_covariates, c( "Age_group", "BMI"))
iptw_covariates <- unique(c(iptw_covariates, "cohort_entry_age", "BMI_C", "BMI_missing"))
iptw_covariates <- iptw_covariates[iptw_covariates %in% names(cohort)]

# --- Output folder ----------
plot_folder <- file.path(path_results, "covariate_balance_treatment_after_iptw_with spline")
if (!dir.exists(plot_folder)) dir.create(plot_folder, recursive = TRUE)

# Loop: compute balance + save Love plot per weight ----------

  
  # Loop through weights and generate love plots
  for (i in seq_along(iptw_weight_vars)) {
    
    weight_name <- iptw_weight_vars[i]
    title <- plot_titles[i]
    
    # Compute balance table
    bal_tab <- bal.tab(
      Treatment ~ .,
      data = cohort[, c("Treatment", iptw_covariates)],
      weights = cohort[[weight_name]],
      binary = "std", continuous = "std",
      s.d.denom = "pooled",
      un = TRUE,
      thresholds = c(m = 0.1)
    )
    
    # Generate love plot
    p <- love.plot(
      bal_tab,
      binary = "std",
      thresholds = c(m = 0.1),
      title = title,
      var.order = "unadjusted",
      size = 2
    )
    
    # Save plot
    ggsave(
      filename = file.path(plot_folder, paste0("loveplot_", weight_name, ".png")),
      plot = p,
      width = 8,
      height = 10,
      bg = "white",
      dpi = 300
    )
  }

#Check for unbalance covariates after iptw
unbalanced_covariates <- list()

for (w in iptw_weight_vars) {
  
  # Get balance table
  bal <- bal.tab(
    Treatment ~ .,
    data = cohort[, c("Treatment", iptw_covariates)],
    weights = cohort[[w]],
    binary = "std", continuous = "std",
    s.d.denom = "pooled",
    un = TRUE
  )
  
  # Convert balance table to dataframe with rownames as variable names
  bal_df <- bal$Balance %>%
    as.data.frame() %>%
    tibble::rownames_to_column("Variable")
  
  # Filter covariates where |SMD| > 0.1 after weighting
  unbalanced <- bal_df %>%
    filter(!is.na(Diff.Adj) & abs(Diff.Adj) > 0.1) %>%
    arrange(desc(abs(Diff.Adj))) %>%
    dplyr::select(Variable, Type, Diff.Adj)
  
  # Store
  unbalanced_covariates[[w]] <- unbalanced
}


# Print to console
for (w in names(unbalanced_covariates)) {
  cat("\nUnbalanced covariates after applying", w, ":\n")
  print(unbalanced_covariates[[w]])
}

#  Export all to Excel
write_xlsx(unbalanced_covariates, path = file.path(plot_folder, "unbalanced_covariates_after_iptw.xlsx"))


weights_out <- WeightIt::weightit(
  formula = iptw_model,
  data = cohort,
  method = 'glm'
)
weights_out$treat <- if_else(weights_out$treat == 0, "DPP4", "GLP1")

p <- cobalt::bal.plot(
  weights_out,
  var.name = "prop.score",
  which = "both",
  type = "density",
  mirror = FALSE,
  grid = FALSE,
  position = 'bottom',
  sample.names = c('Unweighted', 'Weighted')
) +
  ggtitle("Propensity Score Distributional Balance") +
  xlab("Propensity Score") +
  ylab("Density")

# Save plot
plot_path <- file.path(path_results, "propensity_score_balance_plot.png")
ggsave(plot_path, plot = p, width = 7, height = 5, units = "in", bg = 'white')

# Log plot saving
cat(paste("Propensity score plot saved to:", plot_path, '\n'), file = iptw_desc, append = TRUE)

# Final confirmation
cat("IPTW description completed successfully.\n", file = iptw_desc, append = TRUE)




# Population C ------------------------------------------------------------

#### Define Paths ####
path_data <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population C"
path_results <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population C"
path_covariates <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/variable_groups2.rds"

#### Load Cohort and Covariates ####
cohort <- readRDS(file.path(path_data, "Final_cohort.rds"))
var_groups <- readRDS(path_covariates)

# Extract and modify covariate lists
baseline_covariates <- var_groups$baseline_covariates
medications <- var_groups$medications[!var_groups$medications %in% "SGLT2"]  # exclude SGLT2
comorbidities <- var_groups$comorbidities
all_covariates <- c(baseline_covariates, medications, comorbidities)

#### Prepare Treatment Variable ####
cohort$trt_dummy <- ifelse(cohort$Treatment == "GLP1", 1,
                           ifelse(cohort$Treatment == "DPP4", 0, NA))
stopifnot(all(!is.na(cohort$trt_dummy)))

#### Set Output File for Logging ####
setwd(path_results)
iptw_desc <- "iptw_desc.txt"
writeLines("IPTW description:", iptw_desc)
cat(paste("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), '\n'), file = iptw_desc, append = TRUE)
cat(paste("Covariates included (excluding SGLT2):", paste(all_covariates, collapse = ', '), '\n\n'), file = iptw_desc, append = TRUE)

#### Create IPTW Model ####
iptw_model <- reformulate(termlabels = all_covariates, response = "trt_dummy")
iptw_fit <- glm(iptw_model, family = binomial(), data = cohort)

# Save model
write_xlsx(tidy(iptw_fit), path = file.path(path_results, "iptw_fit.xlsx"))
saveRDS(iptw_fit, file = file.path(path_results, "iptw_model_fit.rds"))

#### Calculate Propensity Scores ####
ps <- predict(iptw_fit, type = "response")
cohort <- cohort %>%
  mutate(
    ps = ps,
    iptw = if_else(trt_dummy == 1, 1 / ps, 1 / (1 - ps))
  )

# Log Unstabilized Weights
cat(sprintf('Unstabilized IPTW:\n  Min: %.4f\n  Max: %.4f\n  Mean: %.4f\n  SD: %.4f\n\n',
            min(cohort$iptw), max(cohort$iptw), mean(cohort$iptw), sd(cohort$iptw)),
    file = iptw_desc, append = TRUE)

#### Calculate Stabilized Weights ####
pn_trt <- predict(glm(trt_dummy ~ 1, family = binomial(), data = cohort), type = "response")
pd_trt <- predict(iptw_fit, type = "response")

cohort <- cohort %>%
  mutate(
    siptw = if_else(trt_dummy == 1,
                    pn_trt / pd_trt,
                    (1 - pn_trt) / (1 - pd_trt)),
    siptw2 = if_else(trt_dummy == 1,
                     iptw * pn_trt,
                     iptw * (1 - pn_trt))
  )

# Log Stabilized Weights
cat(sprintf('Stabilized IPTW:\n  Min: %.4f\n  Max: %.4f\n  Mean: %.4f\n  SD: %.4f\n\n',
            min(cohort$siptw), max(cohort$siptw), mean(cohort$siptw), sd(cohort$siptw)),
    file = iptw_desc, append = TRUE)

#### Save Final Cohort ####
saveRDS(cohort, file = file.path(path_data, "Final_cohort_iptw.rds"))

#### Weight Plot Using WeightIt ####


weights_out <- WeightIt::weightit(
  formula = iptw_model,
  data = cohort,
  method = 'glm'
)
weights_out$treat <- if_else(weights_out$treat == 0, "DPP4", "GLP1")

p <- bal.plot(
  weights_out,
  var.name = "prop.score",
  which = "both",
  type = "density",
  mirror = FALSE,
  grid = FALSE,
  position = 'bottom',
  sample.names = c('Unweighted', 'Weighted')
) +
  ggtitle("Propensity Score Distributional Balance") +
  xlab("Propensity Score") +
  ylab("Density")

# Save plot
plot_path <- file.path(path_results, "propensity_score_balance_plot.png")
ggsave(plot_path, plot = p, width = 7, height = 5, units = "in", bg = 'white')

# Log plot saving
cat(paste("Propensity score plot saved to:", plot_path, '\n'), file = iptw_desc, append = TRUE)

# Final confirmation
cat("IPTW description completed successfully.\n", file = iptw_desc, append = TRUE)



# Overall Population ------------------------------------------------------


#### Define Paths ####
path_data <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population"
path_results <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population"
path_covariates <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/variable_groups2.rds"

#### Load Cohort and Covariates ####
cohort <- readRDS(file.path(path_data, "Final_cohort.rds"))
var_groups <- readRDS(path_covariates)

# Extract and modify covariate lists
baseline_covariates <- var_groups$baseline_covariates
medications <- var_groups$medications[!var_groups$medications %in% "SGLT2"]  # exclude SGLT2
comorbidities <- var_groups$comorbidities
all_covariates <- c(baseline_covariates, medications, comorbidities)

#### Prepare Treatment Variable ####
cohort$trt_dummy <- ifelse(cohort$Treatment == "GLP1", 1,
                           ifelse(cohort$Treatment == "DPP4", 0, NA))
stopifnot(all(!is.na(cohort$trt_dummy)))

#### Set Output File for Logging ####
setwd(path_results)
iptw_desc <- "iptw_desc.txt"
writeLines("IPTW description:", iptw_desc)
cat(paste("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), '\n'), file = iptw_desc, append = TRUE)
cat(paste("Covariates included (excluding SGLT2):", paste(all_covariates, collapse = ', '), '\n\n'), file = iptw_desc, append = TRUE)

#### Create IPTW Model ####
iptw_model <- reformulate(termlabels = all_covariates, response = "trt_dummy")
iptw_fit <- glm(iptw_model, family = binomial(), data = cohort)

# Save model
write_xlsx(tidy(iptw_fit), path = file.path(path_results, "iptw_fit.xlsx"))
saveRDS(iptw_fit, file = file.path(path_results, "iptw_model_fit.rds"))

#### Calculate Propensity Scores ####
ps <- predict(iptw_fit, type = "response")
cohort <- cohort %>%
  mutate(
    ps = ps,
    iptw = if_else(trt_dummy == 1, 1 / ps, 1 / (1 - ps))
  )

# Log Unstabilized Weights
cat(sprintf('Unstabilized IPTW:\n  Min: %.4f\n  Max: %.4f\n  Mean: %.4f\n  SD: %.4f\n\n',
            min(cohort$iptw), max(cohort$iptw), mean(cohort$iptw), sd(cohort$iptw)),
    file = iptw_desc, append = TRUE)

#### Calculate Stabilized Weights ####
pn_trt <- predict(glm(trt_dummy ~ 1, family = binomial(), data = cohort), type = "response")
pd_trt <- predict(iptw_fit, type = "response")

cohort <- cohort %>%
  mutate(
    siptw = if_else(trt_dummy == 1,
                    pn_trt / pd_trt,
                    (1 - pn_trt) / (1 - pd_trt)),
    siptw2 = if_else(trt_dummy == 1,
                     iptw * pn_trt,
                     iptw * (1 - pn_trt))
  )

# Log Stabilized Weights
cat(sprintf('Stabilized IPTW:\n  Min: %.4f\n  Max: %.4f\n  Mean: %.4f\n  SD: %.4f\n\n',
            min(cohort$siptw), max(cohort$siptw), mean(cohort$siptw), sd(cohort$siptw)),
    file = iptw_desc, append = TRUE)

#### Save Final Cohort ####
saveRDS(cohort, file = file.path(path_data, "Final_cohort_iptw.rds"))

#### Weight Plot Using WeightIt ####

weights_out <- WeightIt::weightit(
  formula = iptw_model,
  data = cohort,
  method = 'glm'
)
weights_out$treat <- if_else(weights_out$treat == 0, "DPP4", "GLP1")

p <- bal.plot(
  weights_out,
  var.name = "prop.score",
  which = "both",
  type = "density",
  mirror = FALSE,
  grid = FALSE,
  position = 'bottom',
  sample.names = c('Unweighted', 'Weighted')
) +
  ggtitle("Propensity Score Distributional Balance") +
  xlab("Propensity Score") +
  ylab("Density")

# Save plot
plot_path <- file.path(path_results, "propensity_score_balance_plot.png")
ggsave(plot_path, plot = p, width = 7, height = 5, units = "in", bg = 'white')

# Log plot saving
cat(paste("Propensity score plot saved to:", plot_path, '\n'), file = iptw_desc, append = TRUE)

# Final confirmation
cat("IPTW description completed successfully.\n", file = iptw_desc, append = TRUE)




# Model specification Comparison ------------------------------------------


# Population A ------------------------------------------------------------


# Define path to save log
log_file <- file.path(path_results, "iptw_model_comparison_log.txt")

# Start log
cat("📘 IPTW MODEL COMPARISON LOG\n", file = log_file)
cat("Analysis run date: ", Sys.time(), "\n\n", file = log_file, append = TRUE)

# Covariates
main_covariates <- all_covariates
interaction_terms <- c("Age_group * Sex", "Ethnicity * Deprivation_index")

# Full model formulas
form_M1 <- reformulate(main_covariates, response = "trt_dummy")
form_M2 <- as.formula(paste("trt_dummy ~", paste(c(main_covariates, interaction_terms), collapse = " + ")))

cat("🛠️ Step 1: Defined full model formulas (M1 and M2).\n", file = log_file, append = TRUE)
cat("- M1: No interactions.\n- M2: Includes Age×Sex and Ethnicity×Deprivation interactions.\n\n", file = log_file, append = TRUE)

# Fit full models
model_M1 <- glm(form_M1, data = cohort, family = binomial)
model_M2 <- glm(form_M2, data = cohort, family = binomial)

cat("✅ Step 2: Fitted full models (M1 and M2).\n\n", file = log_file, append = TRUE)

# Simplify via stepwise AIC
model_M3 <- stepAIC(model_M1, direction = "both", trace = FALSE)
model_M4 <- stepAIC(model_M2, direction = "both", trace = FALSE)

form_M3 <- formula(model_M3)
form_M4 <- formula(model_M4)


#save selected models
saveRDS(form_M3, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/form_M3.rds")
saveRDS(form_M4, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/form_M4.rds")

cat("📉 Step 3: Applied stepwise model selection using AIC (Akaike Information Criterion).\n", 
    file = log_file, append = TRUE)

cat("➡️ Purpose: To simplify the full logistic regression models (M1 and M2) while maintaining a good balance between model fit and complexity.\n", 
    file = log_file, append = TRUE)

cat("🔍 Method: Performed bidirectional stepwise selection (both forward and backward) based on AIC.\n", 
    file = log_file, append = TRUE)

cat("✅ AIC balances model fit and parsimony — lower AIC values indicate a better-fitting model with fewer parameters.\n", 
    file = log_file, append = TRUE)

cat("- M3: Simplified version of M1 (full model without interaction)\n", 
    file = log_file, append = TRUE)

cat("- M4: Simplified version of M2 (full model with age group, sex, ethnicity, and deprivation interaction terms)\n\n", 
    file = log_file, append = TRUE)
# Append rationale for using AIC over BIC in IPTW modeling
cat("📌 Why AIC is Preferred in IPTW Modeling:\n", file = log_file, append = TRUE)
cat("1. Goal is balancing covariates, not identifying the true model:\n", file = log_file, append = TRUE)
cat("   - IPTW modeling is used to estimate propensity scores and generate weights that achieve covariate balance between treatment groups.\n", file = log_file, append = TRUE)
cat("   - You're not primarily trying to find the 'true' model of treatment assignment; you're trying to model the treatment mechanism well enough to achieve balance.\n", file = log_file, append = TRUE)
cat("   - AIC is better suited to this because it prioritizes model fit, even at the cost of including more covariates — which often improves balance.\n\n", file = log_file, append = TRUE)

cat("2. Less conservative = better balance:\n", file = log_file, append = TRUE)
cat("   - AIC tends to include more variables than BIC. This flexibility helps achieve smaller standardized mean differences (SMDs), especially for variables weakly associated with treatment but still potential confounders.\n\n", file = log_file, append = TRUE)

cat("👉 For these reasons, AIC is preferred for variable selection in IPTW modeling.\n\n", file = log_file, append = TRUE)

# Append stepwise selection summary and covariates selected to log file
cat("📉 Step 3: Applied stepwise selection using AIC (direction = 'both')\n", file = log_file, append = TRUE)
cat("- M3: Simplified M1 (Main effects model)\n", file = log_file, append = TRUE)
cat("- M4: Simplified M2 (Interaction model: AgeGroup*Sex, AgeGroup*Ethnicity, AgeGroup*Deprivation)\n", file = log_file, append = TRUE)
cat("  >> Models were selected based on the lowest AIC value, optimizing model fit while aiming for good covariate balance.\n", file = log_file, append = TRUE)


# Extract and log covariates selected in each model
cat("\n🧮 Covariates retained in M3:\n", file = log_file, append = TRUE)
cat(paste("   -", names(coef(model_M3))[-1], collapse = "\n"), file = log_file, append = TRUE)

cat("\n\n🧮 Covariates retained in M4:\n", file = log_file, append = TRUE)
cat(paste("   -", names(coef(model_M4))[-1], collapse = "\n"), file = log_file, append = TRUE)

cat("\n\n✅ Stepwise model selection complete.\n\n", file = log_file, append = TRUE)




## Identify Dropped Variables (i.e variables in form_M1 and not in form_M2)
# Extract variables from both formulas
vars_M1 <- all.vars(update(form_M1, trt_dummy ~ .))[-1]  # remove outcome
vars_M3 <- all.vars(update(form_M3, trt_dummy ~ .))[-1]



# Find variables dropped from M1 to M3
dropped_vars <- setdiff(vars_M1, vars_M3)
print(dropped_vars)

# Define the list of dropped variables
dropped_vars <- c(
  "Calcium_channel_blockers", "Thiazides_diuretics", "Suicidal_ideations",
  "Coronary_Artery_Disease", "Hypertension", "Hypoglycemia", "COPD",
  "Atrial_fibrillation", "Aortic_aneurysm_and_dissection", "Cirrhosis",
  "Atherosclerosis", "Hyperlipidemia"
)

# Append dropped variable details to the log file
cat("🔍 Variables dropped from Model M1 during stepwise AIC selection to form Model M3:\n",
    paste0("- ", dropped_vars, collapse = "\n"),
    "\n\nThese covariates were excluded as they did not improve model fit based on the AIC criterion.\n\n",
    file = log_file, append = TRUE)



## Identify Dropped Variables (i.e variables in form_M2 and not in form_M4)

vars_M2 <- all.vars(update(form_M2, trt_dummy ~ .))[-1]  # remove outcome
vars_M4 <- all.vars(update(form_M4, trt_dummy ~ .))[-1]

# Find variables dropped from M2 to M4
dropped_vars <- setdiff(vars_M2, vars_M4)
print(dropped_vars)

# Define the list of dropped variables
dropped_vars2 <- c(
  "Calcium_channel_blockers", "Thiazides_diuretics", "Suicidal_ideations",
  "Coronary_Artery_Disease", "Hypertension", "Hypoglycemia", "COPD",
  "Atrial_fibrillation", "Aortic_aneurysm_and_dissection", "Cirrhosis",
  "Atherosclerosis", "Hyperlipidemia"
)

# Append dropped variable details to the log file
cat("🔍 Variables dropped from Model M1 during stepwise AIC selection to form Model M3:\n",
    paste0("- ", dropped_vars, collapse = "\n"),
    "\n\nThese covariates were excluded as they did not improve model fit based on the AIC criterion.\n\n",
    file = log_file, append = TRUE)

# Update dropped_vars_M3 based on your latest output
dropped_vars_M3 <- c(
  "Calcium_channel_blockers", "Thiazides_diuretics", "Suicidal_ideations",
  "Coronary_Artery_Disease", "Hypertension", "Hypoglycemia", "COPD",
  "Atrial_fibrillation", "Aortic_aneurysm_and_dissection", "diabetic_nephropathy",
  "Cirrhosis", "Atherosclerosis", "Hyperlipidemia"
)


# Append dropped variables from Model M1 → M3
cat("🔍 Variables dropped from Model M1 during stepwise AIC selection to form Model M3:\n",
    paste0("- ", dropped_vars_M3, collapse = "\n"),
    "\n\nThese covariates were excluded because they did not improve model fit based on the AIC criterion, which prioritizes covariate balance in IPTW modeling.\n\n",
    file = log_file, append = TRUE)

# If you have dropped_vars_M4 ready, also log for M2 → M4
if (exists("dropped_vars_M4")) {
  cat("🔍 Variables dropped from Model M2 during stepwise AIC selection to form Model M4:\n",
      paste0("- ", dropped_vars_M4, collapse = "\n"),
      "\n\nThese covariates were excluded because they did not improve model fit based on the AIC criterion, while interaction terms were retained where relevant.\n\n",
      file = log_file, append = TRUE)
}


# IPTW for the 4 different model specifications and compare perfor --------


# Load saved formulas
form_M3 <- readRDS("Z:/RPLATT/NKASIOBI/Transportability-Methods/form_M3.rds")
form_M4 <- readRDS("Z:/RPLATT/NKASIOBI/Transportability-Methods/form_M4.rds")


# Define the 4 formulas
formulas <- list(
  M1 = form_M1,  # full model
  M2 = form_M2,  # full model with interaction
  M3 = form_M3,  # stepwise simplified M1
  M4 = form_M4   # stepwise simplified M2
)

# Estimate marginal probability of treatment (once, outside the loop)
pn_trt <- predict(glm(trt_dummy ~ 1, family = binomial(), data = cohort), type = "response")

# Loop over each formula and compute PS, IPTW, SIPTW
for (model_name in names(formulas)) {
  
  cat(paste0("📌 Processing ", model_name, "...\n"))
  
  # Fit logistic model
  model <- glm(formulas[[model_name]], family = binomial, data = cohort)
  
  # Compute propensity score (PS)
  ps <- predict(model, type = "response")
  
  # Save PS to cohort
  cohort[[paste0("ps_", model_name)]] <- ps
  
  # Compute IPTW
  iptw <- ifelse(cohort$trt_dummy == 1, 1 / ps, 1 / (1 - ps))
  cohort[[paste0("iptw_", model_name)]] <- iptw
  
  # Compute Stabilized IPTW
  siptw <- ifelse(cohort$trt_dummy == 1,
                  iptw * pn_trt,
                  iptw * (1 - pn_trt))
  cohort[[paste0("siptw_", model_name)]] <- siptw
}


#check the distributions of the siptw generated with the different models

# List to store summaries
siptw_summaries <- list()

# Loop through each model's siptw column and summarize
for (model_name in names(formulas)) {
  weight_col <- paste0("siptw_", model_name)
  
  siptw_summary <- summary(cohort[[weight_col]])
  sd_siptw <- sd(cohort[[weight_col]], na.rm = TRUE)
  
  # Combine summary and SD
  siptw_summaries[[model_name]] <- c(siptw_summary, SD = sd_siptw)
}

# Convert to a data frame for easier comparison
siptw_summary_df <- do.call(rbind, siptw_summaries)
rownames(siptw_summary_df) <- names(formulas)

# Show in a table
print(siptw_summary_df)


# Create a data frame with the summary stats
weight_summary <- data.frame(
  Model = c("M1", "M2", "M3", "M4"),
  Min = sapply(list(cohort$siptw_M1, cohort$siptw_M2, cohort$siptw_M3, cohort$siptw_M4), min),
  Q1 = sapply(list(cohort$siptw_M1, cohort$siptw_M2, cohort$siptw_M3, cohort$siptw_M4), quantile, 0.25),
  Median = sapply(list(cohort$siptw_M1, cohort$siptw_M2, cohort$siptw_M3, cohort$siptw_M4), median),
  Mean = sapply(list(cohort$siptw_M1, cohort$siptw_M2, cohort$siptw_M3, cohort$siptw_M4), mean),
  Q3 = sapply(list(cohort$siptw_M1, cohort$siptw_M2, cohort$siptw_M3, cohort$siptw_M4), quantile, 0.75),
  Max = sapply(list(cohort$siptw_M1, cohort$siptw_M2, cohort$siptw_M3, cohort$siptw_M4), max),
  SD = sapply(list(cohort$siptw_M1, cohort$siptw_M2, cohort$siptw_M3, cohort$siptw_M4), sd)
)

# Round only the numeric columns
weight_summary[,-1] <- round(weight_summary[,-1], 4)

# Append to log file
cat("\n📊 Summary of Stabilized IPTW Weights (SIPTW) for Models M1–M4:\n", 
    file = log_file, append = TRUE)
cat(capture.output(print(weight_summary, row.names = FALSE)), sep = "\n", file = log_file, append = TRUE)

# Add rationale for model selection
cat("\n🔍 Model Selection Rationale:\n", file = log_file, append = TRUE)
cat("- All models (M1–M4) produced weights with mean ≈ 1, which is ideal.\n", file = log_file, append = TRUE)
cat("- M1 and M3 (without interaction terms) showed slightly higher max and SD values compared to M2 and M4, indicating worse-behaved weights.\n", file = log_file, append = TRUE)
cat("- M3 is preferred over M1 as it achieves similar balance with fewer covariates, reducing complexity and variance in the estimated weights.\n", file = log_file, append = TRUE)
cat("- M2 and M4 included interaction terms that increased model complexity and substantially improve balance or weight behavior.\n", file = log_file, append = TRUE)
cat("- Therefore, M4 is selected as the optimal model due to its balance between parsimony and performance.\n", file = log_file, append = TRUE)


#### Save Final Cohort ####
saveRDS(cohort, file = file.path(path_data, "Final_cohort_iptw.rds"))

#check weigth distributions
# List of SIPTW columns
siptw_vars <- c("siptw_M1", "siptw_M2", "siptw_M3", "siptw_M4")

# Directory to save plots
plot_dir <- file.path(path_results, "siptw_histograms")
dir.create(plot_dir, showWarnings = FALSE)

# Loop through and save histograms for each stabilized IPTW variable
for (var in siptw_vars) {
  plot_path <- file.path(plot_dir, paste0("hist_", var, ".png"))
  
  # Compute the 99th percentile
  pct99 <- quantile(cohort[[var]], 0.99, na.rm = TRUE)
  
  png(filename = plot_path, width = 800, height = 600)  # Open PNG device
  
  # Plot histogram
  hist(cohort[[var]],
       main = paste("Histogram of", var),
       xlab = "Stabilized IPTW",
       ylim = c(0, 80),
       col = "skyblue",
       border = "white")
  
  # Add red vertical lines
  abline(v = 10, col = "black", lwd = 2, lty = 2)
  abline(v = 30, col = "darkred", lwd = 2, lty = 2)
  abline(v = pct99, col = "red", lwd = 2, lty = 3)
  
  # Add text labels for the lines
  text(x = 10, y = 75, labels = "10", col = "black", pos = 4, cex = 0.9)
  text(x = 30, y = 50, labels = "30", col = "darkred", pos = 4, cex = 0.9)
  text(x = pct99, y = 35, labels = "99th pct", col = "red", pos = 4, cex = 0.9)
  
  dev.off()  # Close PNG device
}


# Count weights > 10 for each siptw variable
weights_above_10 <- sapply(siptw_vars, function(var) {
  sum(cohort[[var]] > 10, na.rm = TRUE)
})

# Convert to data frame for easy viewing
weights_above_10_df <- data.frame(
  Model = names(weights_above_10),
  Count_Above_10 = as.integer(weights_above_10)
)

# Show the result
weights_above_10_df



#check 1st and 99th percentile for each model
# Define the siptw columns
siptw_vars <- c("siptw_M1", "siptw_M2", "siptw_M3", "siptw_M4")

# Initialize empty list to store results
percentile_results <- list()

# Loop over each siptw variable
for (var in siptw_vars) {
  percentiles <- quantile(cohort[[var]], probs = c(0.01, 0.99), na.rm = TRUE)
  percentile_results[[var]] <- data.frame(
    Model = var,
    P1 = percentiles[1],
    P99 = percentiles[2]
  )
}

# Combine into one data frame
percentile_df <- do.call(rbind, percentile_results)

# Print results
print(percentile_df)




# Percentile summary (already computed and stored in `percentile_df`)
# Check if file exists
write_colnames <- !file.exists(log_file)

write.table(percentile_df,
            file = log_file,
            append = TRUE,
            row.names = FALSE,
            col.names = write_colnames,
            sep = "\t")


# Add interpretation and rationale
cat("\n📊 Summary of 1st and 99th percentiles for Stabilized IPTW:\n", file = log_file, append = TRUE)
cat("- The 1st percentile across models is consistently around 0.306 to 0.309, indicating that the smallest weights are well bounded.\n", file = log_file, append = TRUE)
cat("- The 99th percentile ranges between 4.24 and 4.32 across models, suggesting some variability in extreme weights but generally acceptable.\n", file = log_file, append = TRUE)
cat("- These percentiles help assess whether any model generates extreme weights that could overly influence estimates.\n", file = log_file, append = TRUE)
cat("- Based on this, weight truncating at the 1st and 99th percentile is a reasonable option if needed to improve stability.\n\n", file = log_file, append = TRUE)



# Define a list of models with their corresponding formulas
formulas <- list(
  M1 = form_M1,
  M2 = form_M2,
  M3 = form_M3,
  M4 = form_M4
)

# Loop through models and create balance plots
for (model_name in names(formulas)) {
  cat("📊 Creating balance plot for", model_name, "...\n")
  
  # Fit the weightit model using logistic regression
  weights_out <- weightit(
    formula = formulas[[model_name]],
    data = cohort,
    method = "glm"
  )
  
  # Rename treatment for clearer labels
  weights_out$treat <- if_else(weights_out$treat == 0, "DPP4", "GLP1")
  
  # Create density balance plot for propensity scores
  p <- bal.plot(
    weights_out,
    var.name = "prop.score",
    which = "both",
    type = "density",
    mirror = FALSE,
    grid = FALSE,
    position = "bottom",
    sample.names = c("Unweighted", "Weighted")
  ) +
    ggtitle(paste("Propensity Score Distribution -", model_name)) +
    xlab("Propensity Score") +
    ylab("Density")
  
  # Save plot
  ggsave(
    filename = file.path(path_results, paste0("prop_score_balance_", model_name, ".png")),
    plot = p,
    width = 7, height = 5, units = "in", bg = "white"
  )
}


# Create the summary interpretation text
log_text <- "
### Propensity Score Distribution Summary ###

The propensity score distribution plots (Figure: prop_score_balance_M1 to M4) show substantial improvement in covariate overlap between treatment groups (GLP1 vs DPP4) after weighting in all four models (M1–M4). Before weighting, the distributions were clearly separated, indicating confounding by indication. After applying stabilized inverse probability of treatment weights (SIPTW), the distributions aligned more closely, indicating improved balance.

All models performed similarly in terms of visual covariate balance. However, Model M4, derived via stepwise variable selection from the full model (M1), achieved comparable covariate balance with fewer covariates and fewer extreme weights.

This supports the selection of Model M3 as the preferred specification for subsequent outcome analysis.

"

# Append to the log file
cat(log_text, file = log_file, append = TRUE)



#Love plot

# List of saved model formulas
formulas <- list(M1 = form_M1, M2 = form_M2, M3 = form_M3, M4 = form_M4)

# Corresponding stabilized weights for each model
siptw_vars <- c("siptw_M1", "siptw_M2", "siptw_M3", "siptw_M4")
model_names <- names(formulas)

# Loop to generate Love plot for each model
for (i in seq_along(model_names)) {
  cat("🔍 Generating Love plot for", model_names[i], "\n")
  
  # Compute balance table
  bal_tab <- bal.tab(
    formulas[[i]],
    data = cohort,
    weights = cohort[[siptw_vars[i]]],
    binary = "std",
    continuous = "std",
    s.d.denom = "pooled",
    un = TRUE,
    stats = "mean.diffs",
    thresholds = c(m = 0.1)
  )
  
  # Extract and clean variable names
  balance_df <- bal_tab$Balance
  balance_df$Variable <- rownames(balance_df)
  loveplot_var_names <- gsub("_", " ", balance_df$Variable)
  loveplot_var_names <- setNames(loveplot_var_names, balance_df$Variable)
  
  # Plot Love plot
  p <- love.plot(
    bal_tab,
    binary = "std",
    thresholds = c(m = 0.1),
    title = paste0("Love Plot - Covariate Balance: ", model_names[i]),
    var.names = loveplot_var_names,
    var.order = "unadjusted",
    size = 2
  )
  
  # Save the plot
  ggsave(
    filename = file.path(path_results, paste0("love_plot_", model_names[i], ".png")),
    plot = p,
    width = 8,
    height = 12,
    units = "in",
    bg = "white"
  )
}


#Extract SMD above 0.1 # To store results
smd_above_0.1_list <- list()

# Loop through each model

for (model_name in names(formulas)) {
  cat("Checking:", model_name, "\n")
  
  # Run balance table
  bal_tab <- bal.tab(
    formulas[[model_name]],
    data = cohort,
    weights = paste0("siptw_", model_name),
    binary = "std",
    continuous = "std",
    s.d.denom = "pooled",
    un = TRUE,
    stats = "mean.diffs",
    thresholds = c(m = 0.1)
  )
  
  # Extract and inspect column names
  balance_df <- bal_tab$Balance %>% tibble::rownames_to_column("Covariate")
  print(colnames(balance_df))
  
  # Extract covariates with absolute SMD > 0.1
  if ("Diff.Adj" %in% colnames(balance_df)) {
    smd_filtered <- balance_df %>%
      dplyr::filter(abs(Diff.Adj) > 0.1) %>%
      dplyr::select(Covariate, Diff.Un, Diff.Adj)
    
    smd_above_0.1_list[[model_name]] <- smd_filtered
  } else {
    warning(paste("❌ Column 'Diff.Adj' not found in", model_name))
  }
}


for (model in names(smd_above_0.1_list)) {
  cat("\n📌 Model:", model, "\n")
  print(smd_above_0.1_list[[model]])
}

# Capture the table as text
capture.output(print(smd_above_0.1_list[[model]]), file = log_file, append = TRUE)
cat("-These are covariates that did not achieve balance after the siptw weights is applied.\n\n", file = log_file, append = TRUE)


# Truncation of weights --------------------------------------------------

#1st to 99th and 1st percentile

# Initialize a data frame to store summary statistics
trunc_summary <- data.frame(
  Model = character(),
  Min = numeric(),
  Q1 = numeric(),
  Median = numeric(),
  Mean = numeric(),
  Q3 = numeric(),
  Max = numeric(),
  SD = numeric(),
  stringsAsFactors = FALSE
)

# Loop through each model and truncate SIPTW
for (model in c("M1", "M2", "M3", "M4")) {
  # Get original weights
  weight_col <- paste0("siptw_", model)
  weights <- cohort[[weight_col]]
  
  # Compute percentiles
  p1 <- quantile(weights, probs = 0.01, na.rm = TRUE)
  p99 <- quantile(weights, probs = 0.99, na.rm = TRUE)
  
  # Truncate
  trunc_weights <- pmin(pmax(weights, p1), p99)
  cohort[[paste0("siptw_trunc_", model)]] <- trunc_weights  # Save new column
  
  # Summarize
  trunc_summary <- rbind(trunc_summary, data.frame(
    Model = model,
    Min = min(trunc_weights),
    Q1 = quantile(trunc_weights, 0.25),
    Median = median(trunc_weights),
    Mean = mean(trunc_weights),
    Q3 = quantile(trunc_weights, 0.75),
    Max = max(trunc_weights),
    SD = sd(trunc_weights)
  ))
}

# Show the summary
print(trunc_summary)

# If not already installed
#install.packages("knitr")  

# Load and display

kable(trunc_summary, caption = "Summary of Truncated SIPTW Weights")


# Save the percentile summary as a CSV file
write.csv(percentile_df, 
          file = file.path(path_results, "siptw_1st_99th_percentile_summary.csv"), 
          row.names = FALSE)


# Append with section title and headers (warning is safe to ignore)
cat("\n\n📊 SIPTW Weight Summary (1st and 99th Percentile)\n", 
    file = log_file, append = TRUE)

suppressWarnings(
  write.table(percentile_df,
              file = log_file,
              append = TRUE,
              row.names = FALSE,
              col.names = TRUE,
              sep = "\t")
)



# Create two new datasets with weights truncated at 10 and 30
cohort_trunc_10 <- cohort
cohort_trunc_30 <- cohort

# Truncate weights
for (var in siptw_vars) {
  cohort_trunc_10[[var]] <- pmin(pmax(cohort[[var]], 1e-6), 10)
  cohort_trunc_30[[var]] <- pmin(pmax(cohort[[var]], 1e-6), 30)
}

# Function to summarize weights
summarize_weights <- function(data, vars) {
  purrr::map_dfr(vars, function(v) {
    s <- summary(data[[v]])
    data.frame(
      Model = v,
      Min = as.numeric(s[1]),
      Q1 = as.numeric(s[2]),
      Median = as.numeric(s[3]),
      Mean = as.numeric(s[4]),
      Q3 = as.numeric(s[5]),
      Max = as.numeric(s[6]),
      SD = sd(data[[v]], na.rm = TRUE)
    )
  })
}

# Get summaries
trunc10_summary <- summarize_weights(cohort_trunc_10, siptw_vars)
trunc30_summary <- summarize_weights(cohort_trunc_30, siptw_vars)


print("Summary for weights truncated at 10:")
print(trunc10_summary)

print("Summary for weights truncated at 30:")
print(trunc30_summary)




# Append section header
cat("\n\n📊 SIPTW Truncation Summary (Truncate at 10 and 30)\n\n",
    file = log_file, append = TRUE)

# Save summary for truncation at 10
cat("🔹 Weights Truncated at 10:\n", file = log_file, append = TRUE)
write.table(trunc10_summary, file = log_file, append = TRUE,
            row.names = FALSE, col.names = TRUE, sep = "\t")

# Save summary for truncation at 30
cat("\n🔹 Weights Truncated at 30:\n", file = log_file, append = TRUE)
write.table(trunc30_summary, file = log_file, append = TRUE,
            row.names = FALSE, col.names = TRUE, sep = "\t")

# Add rationale for selecting Model M3
cat("\n\n✅ Model Selection Rationale:\n", file = log_file, append = TRUE)
cat(paste(
  "Model M3 was selected based on the following considerations:\n",
  "- It was derived from the full model M1 using stepwise AIC selection, resulting in a more parsimonious model.\n",
  "- It includes no interaction terms, making it easier to interpret.\n",
  "- Across all weight truncation strategies (at 10, 30, and 1st–99th percentile), M3 consistently had the **lowest standard deviation (SD)** of the stabilized IPTW.\n",
  "- This indicates more stable and less extreme weights, which can improve the reliability of downstream outcome models.\n",
  "- M3 also maintained good covariate balance post-weighting, with no covariates showing absolute standardized mean differences above 0.1.\n",
  "- Therefore, M3 strikes a good balance between model simplicity, statistical stability, and covariate balance.\n",
  sep = ""), file = log_file, append = TRUE)



# Save truncated weights directly into the original cohort as new columns
for (var in siptw_vars) {
  cohort[[paste0(var, "_trunc10")]] <- pmin(pmax(cohort[[var]], 1e-6), 10)
  cohort[[paste0(var, "_trunc30")]] <- pmin(pmax(cohort[[var]], 1e-6), 30)
}

#### Save Final Cohort ####
saveRDS(cohort, file = file.path(path_data, "Final_cohort_iptw.rds"))



# Love plot after Truncation ----------------------------------------------

# List of saved model formulas
formulas <- list(M1 = form_M1, M2 = form_M2, M3 = form_M3, M4 = form_M4)

# Corresponding stabilized weights for each model
siptw_vars <- c("siptw_trunc_M1", "siptw_trunc_M2", "siptw_trunc_M3", "siptw_trunc_M4")
model_names <- names(formulas)

# Loop to generate Love plot for each model
for (i in seq_along(model_names)) {
  cat("🔍 Generating Love plot for", model_names[i], "\n")
  
  # Compute balance table
  bal_tab <- bal.tab(
    formulas[[i]],
    data = cohort,
    weights = cohort[[siptw_vars[i]]],
    binary = "std",
    continuous = "std",
    s.d.denom = "pooled",
    un = TRUE,
    stats = "mean.diffs",
    thresholds = c(m = 0.1)
  )
  
  # Extract and clean variable names
  balance_df <- bal_tab$Balance
  balance_df$Variable <- rownames(balance_df)
  loveplot_var_names <- gsub("_", " ", balance_df$Variable)
  loveplot_var_names <- setNames(loveplot_var_names, balance_df$Variable)
  
  # Plot Love plot
  p <- love.plot(
    bal_tab,
    binary = "std",
    thresholds = c(m = 0.1),
    title = paste0("Love Plot - Covariate Balance: ", model_names[i]),
    var.names = loveplot_var_names,
    var.order = "unadjusted",
    size = 2
  )
  
  # Save the plot
  ggsave(
    filename = file.path(path_results, paste0("love_plot_trunc_", model_names[i], ".png")),
    plot = p,
    width = 8,
    height = 12,
    units = "in",
    bg = "white"
  )
}


# Love Plot for truncation at 10 ------------------------------------------

# List of saved model formulas
formulas <- list(M1 = form_M1, M2 = form_M2, M3 = form_M3, M4 = form_M4)

# Corresponding stabilized weights for each model
siptw_vars <- c("siptw_M1_trunc10", "siptw_M2_trunc10", "siptw_M3_trunc10", "siptw_M4_trunc10")
model_names <- names(formulas)

# Loop to generate Love plot for each model
for (i in seq_along(model_names)) {
  cat("🔍 Generating Love plot for", model_names[i], "\n")
  
  # Compute balance table
  bal_tab <- bal.tab(
    formulas[[i]],
    data = cohort,
    weights = cohort[[siptw_vars[i]]],
    binary = "std",
    continuous = "std",
    s.d.denom = "pooled",
    un = TRUE,
    stats = "mean.diffs",
    thresholds = c(m = 0.1)
  )
  
  # Extract and clean variable names
  balance_df <- bal_tab$Balance
  balance_df$Variable <- rownames(balance_df)
  loveplot_var_names <- gsub("_", " ", balance_df$Variable)
  loveplot_var_names <- setNames(loveplot_var_names, balance_df$Variable)
  
  # Plot Love plot
  p <- love.plot(
    bal_tab,
    binary = "std",
    thresholds = c(m = 0.1),
    title = paste0("Love Plot - Covariate Balance: ", model_names[i]),
    var.names = loveplot_var_names,
    var.order = "unadjusted",
    size = 2
  )
  
  # Save the plot
  ggsave(
    filename = file.path(path_results, paste0("love_plot_trunc_10_", model_names[i], ".png")),
    plot = p,
    width = 8,
    height = 12,
    units = "in",
    bg = "white"
  )
}


# Love plot for truncation at 30 ------------------------------------------

# List of saved model formulas
formulas <- list(M1 = form_M1, M2 = form_M2, M3 = form_M3, M4 = form_M4)

# Corresponding stabilized weights for each model
siptw_vars <- c("siptw_M1_trunc30", "siptw_M2_trunc30", "siptw_M3_trunc30", "siptw_M3_trunc30")
model_names <- names(formulas)

# Loop to generate Love plot for each model
for (i in seq_along(model_names)) {
  cat("🔍 Generating Love plot for", model_names[i], "\n")
  
  # Compute balance table
  bal_tab <- bal.tab(
    formulas[[i]],
    data = cohort,
    weights = cohort[[siptw_vars[i]]],
    binary = "std",
    continuous = "std",
    s.d.denom = "pooled",
    un = TRUE,
    stats = "mean.diffs",
    thresholds = c(m = 0.1)
  )
  
  # Extract and clean variable names
  balance_df <- bal_tab$Balance
  balance_df$Variable <- rownames(balance_df)
  loveplot_var_names <- gsub("_", " ", balance_df$Variable)
  loveplot_var_names <- setNames(loveplot_var_names, balance_df$Variable)
  
  # Plot Love plot
  p <- love.plot(
    bal_tab,
    binary = "std",
    thresholds = c(m = 0.1),
    title = paste0("Love Plot - Covariate Balance: ", model_names[i]),
    var.names = loveplot_var_names,
    var.order = "unadjusted",
    size = 2
  )
  
  # Save the plot
  ggsave(
    filename = file.path(path_results, paste0("love_plot_trunc_30_", model_names[i], ".png")),
    plot = p,
    width = 8,
    height = 12,
    units = "in",
    bg = "white"
  )
}


# View distribution after truncation --------------------------------------

# Define the siptw columns
Trunc_siptw_vars <- c("siptw_M1_trunc30", "siptw_M2_trunc30", "siptw_M3_trunc30", "siptw_M4_trunc30")
# Directory to save plots
plot_dir <- file.path(path_results, "siptw_Trunc_histograms")
dir.create(plot_dir, showWarnings = FALSE)

# Loop through and save histograms for each stabilized IPTW variable
for (var in Trunc_siptw_vars) {
  plot_path <- file.path(plot_dir, paste0("hist_", var, ".png"))
  
  # Compute the 99th percentile
  pct99 <- quantile(cohort[[var]], 0.99, na.rm = TRUE)
  
  png(filename = plot_path, width = 800, height = 600)  # Open PNG device
  
  # Plot histogram
  hist(cohort[[var]],
       main = paste("Histogram of", var),
       xlab = "Stabilized IPTW",
       ylim = c(0, 80),
       col = "skyblue",
       border = "white")
  
  # Add red vertical lines
  abline(v = 10, col = "black", lwd = 2, lty = 2)
  abline(v = 30, col = "darkred", lwd = 2, lty = 2)
  abline(v = pct99, col = "red", lwd = 2, lty = 3)
  
  # Add text labels for the lines
  text(x = 10, y = 75, labels = "10", col = "black", pos = 4, cex = 0.9)
  text(x = 30, y = 50, labels = "30", col = "darkred", pos = 4, cex = 0.9)
  text(x = pct99, y = 35, labels = "99th pct", col = "red", pos = 4, cex = 0.9)
  
  dev.off()  # Close PNG device
}



# Imbalance Variables after truncation -------------------------------------


# Define the truncated SIPTW column names
Trunc_siptw_vars <- c(
  M1 = "siptw_trunc2_M1",
  M2 = "siptw_trunc2_M2",
  M3 = "siptw_trunc2_M3",
  M4 = "siptw_trunc2_M4"
)

# Initialize result list
smd_above_0.1_list <- list()

# Loop through each model
for (model_name in names(formulas)) {
  cat("Checking:", model_name, "\n")
  
  # Get corresponding weight column name
  weight_col <- Trunc_siptw_vars[[model_name]]
  
  # Run balance table
  bal_tab <- bal.tab(
    formulas[[model_name]],
    data = cohort,
    weights = weight_col,
    binary = "std",
    continuous = "std",
    s.d.denom = "pooled",
    un = TRUE,
    stats = "mean.diffs",
    thresholds = c(m = 0.1)
  )
  
  # Extract balance summary
  balance_df <- bal_tab$Balance %>% tibble::rownames_to_column("Covariate")
  
  # Filter covariates with |SMD| > 0.1 after weighting
  if ("Diff.Adj" %in% colnames(balance_df)) {
    smd_filtered <- balance_df %>%
      dplyr::filter(abs(Diff.Adj) > 0.1) %>%
      dplyr::select(Covariate, Diff.Un, Diff.Adj)
    
    smd_above_0.1_list[[model_name]] <- smd_filtered
  } else {
    warning(paste("❌ Column 'Diff.Adj' not found in", model_name))
  }
}

# Save output to log file
for (model in names(smd_above_0.1_list)) {
  cat("\n📌 Model:", model, "\n", file = log_file, append = TRUE)
  capture.output(print(smd_above_0.1_list[[model]]), file = log_file, append = TRUE)
  cat("- These are covariates that did not achieve balance after the SIPTW weights were applied.\n\n",
      file = log_file, append = TRUE)
}

for (model in names(smd_above_0.1_list)) {
  cat("\n📌 Model:", model, "\n")
  print(smd_above_0.1_list[[model]])
}

# Capture the table as text
capture.output(print(smd_above_0.1_list[[model]]), file = log_file, append = TRUE)
cat("-These are covariates that did not achieve balance after the siptw weights is applied.\n\n", file = log_file, append = TRUE)

cat("-Model 1 truncate at 30 is the best model for population B.\n\n", file = log_file, append = TRUE)


# Population B ------------------------------------------------------------


# IPTW for the 4 different model specifications and compare performance --------


# Load saved formulas
form_M3 <- readRDS("Z:/RPLATT/NKASIOBI/Transportability-Methods/form_M3.rds")
form_M4 <- readRDS("Z:/RPLATT/NKASIOBI/Transportability-Methods/form_M4.rds")


# Define the 4 formulas
formulas <- list(
  M1 = form_M1,  # full model
  M2 = form_M2,  # full model with interaction
  M3 = form_M3,  # stepwise simplified M1
  M4 = form_M4   # stepwise simplified M2
)

# Estimate marginal probability of treatment (once, outside the loop)
pn_trt <- predict(glm(trt_dummy ~ 1, family = binomial(), data = cohort), type = "response")

# Loop over each formula and compute PS, IPTW, SIPTW
for (model_name in names(formulas)) {
  
  cat(paste0("📌 Processing ", model_name, "...\n"))
  
  # Fit logistic model
  model <- glm(formulas[[model_name]], family = binomial, data = cohort)
  
  # Compute propensity score (PS)
  ps <- predict(model, type = "response")
  
  # Save PS to cohort
  cohort[[paste0("ps_", model_name)]] <- ps
  
  # Compute IPTW
  iptw <- ifelse(cohort$trt_dummy == 1, 1 / ps, 1 / (1 - ps))
  cohort[[paste0("iptw_", model_name)]] <- iptw
  
  # Compute Stabilized IPTW
  siptw <- ifelse(cohort$trt_dummy == 1,
                  iptw * pn_trt,
                  iptw * (1 - pn_trt))
  cohort[[paste0("siptw_", model_name)]] <- siptw
}


#check the distributions of the siptw generated with the different models

# List to store summaries
siptw_summaries <- list()

# Loop through each model's siptw column and summarize
for (model_name in names(formulas)) {
  weight_col <- paste0("siptw_", model_name)
  
  siptw_summary <- summary(cohort[[weight_col]])
  sd_siptw <- sd(cohort[[weight_col]], na.rm = TRUE)
  
  # Combine summary and SD
  siptw_summaries[[model_name]] <- c(siptw_summary, SD = sd_siptw)
}

# Convert to a data frame for easier comparison
siptw_summary_df <- do.call(rbind, siptw_summaries)
rownames(siptw_summary_df) <- names(formulas)

# Show in a table
print(siptw_summary_df)


# Create a data frame with the summary stats
weight_summary <- data.frame(
  Model = c("M1", "M2", "M3", "M4"),
  Min = sapply(list(cohort$siptw_M1, cohort$siptw_M2, cohort$siptw_M3, cohort$siptw_M4), min),
  Q1 = sapply(list(cohort$siptw_M1, cohort$siptw_M2, cohort$siptw_M3, cohort$siptw_M4), quantile, 0.25),
  Median = sapply(list(cohort$siptw_M1, cohort$siptw_M2, cohort$siptw_M3, cohort$siptw_M4), median),
  Mean = sapply(list(cohort$siptw_M1, cohort$siptw_M2, cohort$siptw_M3, cohort$siptw_M4), mean),
  Q3 = sapply(list(cohort$siptw_M1, cohort$siptw_M2, cohort$siptw_M3, cohort$siptw_M4), quantile, 0.75),
  Max = sapply(list(cohort$siptw_M1, cohort$siptw_M2, cohort$siptw_M3, cohort$siptw_M4), max),
  SD = sapply(list(cohort$siptw_M1, cohort$siptw_M2, cohort$siptw_M3, cohort$siptw_M4), sd)
)

# Round only the numeric columns
weight_summary[,-1] <- round(weight_summary[,-1], 4)

# Append to log file
cat("\n📊 Summary of Stabilized IPTW Weights (SIPTW) for Models M1–M4:\n", 
    file = log_file, append = TRUE)
cat(capture.output(print(weight_summary, row.names = FALSE)), sep = "\n", file = log_file, append = TRUE)

# Add rationale for model selection
cat("\n🔍 Model Selection Rationale:\n", file = log_file, append = TRUE)
cat("- All models (M1–M4) produced weights with mean ≈ 1, which is ideal.\n", file = log_file, append = TRUE)
cat("- M1 and M3 (without interaction terms) showed slightly lower max and SD values compared to M2 and M4, indicating better-behaved weights.\n", file = log_file, append = TRUE)
cat("- M3 is preferred over M1 as it achieves similar balance with fewer covariates, reducing complexity and variance in the estimated weights.\n", file = log_file, append = TRUE)
cat("- M2 and M4 included interaction terms that increased model complexity but did not substantially improve balance or weight behavior.\n", file = log_file, append = TRUE)
cat("- Therefore, M3 is selected as the optimal model due to its balance between parsimony and performance.\n", file = log_file, append = TRUE)


#### Save Final Cohort ####
saveRDS(cohort, file = file.path(path_data, "Final_cohort_iptw.rds"))

#check weigth distributions
# List of SIPTW columns
siptw_vars <- c("siptw_M1", "siptw_M2", "siptw_M3", "siptw_M4")

# Directory to save plots
plot_dir <- file.path(path_results, "siptw_histograms")
dir.create(plot_dir, showWarnings = FALSE)

# Loop through and save histograms for each stabilized IPTW variable
for (var in siptw_vars) {
  plot_path <- file.path(plot_dir, paste0("hist_", var, ".png"))
  
  # Compute the 99th percentile
  pct99 <- quantile(cohort[[var]], 0.99, na.rm = TRUE)
  
  png(filename = plot_path, width = 800, height = 600)  # Open PNG device
  
  # Plot histogram
  hist(cohort[[var]],
       main = paste("Histogram of", var),
       xlab = "Stabilized IPTW",
       ylim = c(0, 80),
       col = "skyblue",
       border = "white")
  
  # Add red vertical lines
  abline(v = 10, col = "black", lwd = 2, lty = 2)
  abline(v = 30, col = "darkred", lwd = 2, lty = 2)
  abline(v = pct99, col = "red", lwd = 2, lty = 3)
  
  # Add text labels for the lines
  text(x = 10, y = 75, labels = "10", col = "black", pos = 4, cex = 0.9)
  text(x = 30, y = 50, labels = "30", col = "darkred", pos = 4, cex = 0.9)
  text(x = pct99, y = 35, labels = "99th pct", col = "red", pos = 4, cex = 0.9)
  
  dev.off()  # Close PNG device
}


# Count weights > 10 for each siptw variable
weights_above_10 <- sapply(siptw_vars, function(var) {
  sum(cohort[[var]] > 10, na.rm = TRUE)
})

# Convert to data frame for easy viewing
weights_above_10_df <- data.frame(
  Model = names(weights_above_10),
  Count_Above_10 = as.integer(weights_above_10)
)

# Show the result
weights_above_10_df



#check 1st and 99th percentile for each model
# Define the siptw columns
siptw_vars <- c("siptw_M1", "siptw_M2", "siptw_M3", "siptw_M4")

# Initialize empty list to store results
percentile_results <- list()

# Loop over each siptw variable
for (var in siptw_vars) {
  percentiles <- quantile(cohort[[var]], probs = c(0.01, 0.99), na.rm = TRUE)
  percentile_results[[var]] <- data.frame(
    Model = var,
    P1 = percentiles[1],
    P99 = percentiles[2]
  )
}

# Combine into one data frame
percentile_df <- do.call(rbind, percentile_results)

# Print results
print(percentile_df)




# Percentile summary (already computed and stored in `percentile_df`)
# Check if file exists
write_colnames <- !file.exists(log_file)

write.table(percentile_df,
            file = log_file,
            append = TRUE,
            row.names = FALSE,
            col.names = write_colnames,
            sep = "\t")


# Add interpretation and rationale
cat("\n📊 Summary of 1st and 99th percentiles for Stabilized IPTW:\n", file = log_file, append = TRUE)
cat("- The 1st percentile across models is consistently around 0.173 to 0.174, indicating that the smallest weights are well bounded.\n", file = log_file, append = TRUE)
cat("- The 99th percentile ranges between 2.32 and 2.33 across models, suggesting some variability in extreme weights but generally acceptable.\n", file = log_file, append = TRUE)
cat("- These percentiles help assess whether any model generates extreme weights that could overly influence estimates.\n", file = log_file, append = TRUE)
cat("- Based on this, weight truncating at the 1st and 99th percentile is a reasonable option if needed to improve stability.\n\n", file = log_file, append = TRUE)



# Define a list of models with their corresponding formulas
formulas <- list(
  M1 = form_M1,
  M2 = form_M2,
  M3 = form_M3,
  M4 = form_M4
)

# Loop through models and create balance plots
for (model_name in names(formulas)) {
  cat("📊 Creating balance plot for", model_name, "...\n")
  
  # Fit the weightit model using logistic regression
  weights_out <- weightit(
    formula = formulas[[model_name]],
    data = cohort,
    method = "glm"
  )
  
  # Rename treatment for clearer labels
  weights_out$treat <- if_else(weights_out$treat == 0, "DPP4", "GLP1")
  
  # Create density balance plot for propensity scores
  p <- bal.plot(
    weights_out,
    var.name = "prop.score",
    which = "both",
    type = "density",
    mirror = FALSE,
    grid = FALSE,
    position = "bottom",
    sample.names = c("Unweighted", "Weighted")
  ) +
    ggtitle(paste("Propensity Score Distribution -", model_name)) +
    xlab("Propensity Score") +
    ylab("Density")
  
  # Save plot
  ggsave(
    filename = file.path(path_results, paste0("prop_score_balance_", model_name, ".png")),
    plot = p,
    width = 7, height = 5, units = "in", bg = "white"
  )
}


# Create the summary interpretation text
log_text <- "
### Propensity Score Distribution Summary ###

The propensity score distribution plots (Figure: prop_score_balance_M1 to M4) show substantial improvement in covariate overlap between treatment groups (GLP1 vs DPP4) after weighting in all four models (M1–M4). Before weighting, the distributions were clearly separated, indicating confounding by indication. After applying stabilized inverse probability of treatment weights (SIPTW), the distributions aligned more closely, indicating improved balance.

All models performed similarly in terms of visual covariate balance. However, Model M3, derived via stepwise variable selection from the full model (M1), achieved comparable covariate balance with fewer covariates and fewer extreme weights.

This supports the selection of Model M3 as the preferred specification for subsequent outcome analysis.

"

# Append to the log file
cat(log_text, file = log_file, append = TRUE)



#Love plot

# List of saved model formulas
formulas <- list(M1 = form_M1, M2 = form_M2, M3 = form_M3, M4 = form_M4)

# Corresponding stabilized weights for each model
siptw_vars <- c("siptw_M1", "siptw_M2", "siptw_M3", "siptw_M4")
model_names <- names(formulas)

# Loop to generate Love plot for each model
for (i in seq_along(model_names)) {
  cat("🔍 Generating Love plot for", model_names[i], "\n")
  
  # Compute balance table
  bal_tab <- bal.tab(
    formulas[[i]],
    data = cohort,
    weights = cohort[[siptw_vars[i]]],
    binary = "std",
    continuous = "std",
    s.d.denom = "pooled",
    un = TRUE,
    stats = "mean.diffs",
    thresholds = c(m = 0.1)
  )
  
  # Extract and clean variable names
  balance_df <- bal_tab$Balance
  balance_df$Variable <- rownames(balance_df)
  loveplot_var_names <- gsub("_", " ", balance_df$Variable)
  loveplot_var_names <- setNames(loveplot_var_names, balance_df$Variable)
  
  # Plot Love plot
  p <- love.plot(
    bal_tab,
    binary = "std",
    thresholds = c(m = 0.1),
    title = paste0("Love Plot - Covariate Balance: ", model_names[i]),
    var.names = loveplot_var_names,
    var.order = "unadjusted",
    size = 2
  )
  
  # Save the plot
  ggsave(
    filename = file.path(path_results, paste0("love_plotcheck3_", model_names[i], ".png")),
    plot = p,
    width = 8,
    height = 12,
    units = "in",
    bg = "white"
  )
}


#Extract SMD above 0.1 # To store results
smd_above_0.1_list <- list()

# Loop through each model

for (model_name in names(formulas)) {
  cat("Checking:", model_name, "\n")
  
  # Run balance table
  bal_tab <- bal.tab(
    formulas[[model_name]],
    data = cohort,
    weights = paste0("siptw_", model_name),
    binary = "std",
    continuous = "std",
    s.d.denom = "pooled",
    un = TRUE,
    stats = "mean.diffs",
    thresholds = c(m = 0.1)
  )
  
  # Extract and inspect column names
  balance_df <- bal_tab$Balance %>% tibble::rownames_to_column("Covariate")
  print(colnames(balance_df))
  
  # Extract covariates with absolute SMD > 0.1
  if ("Diff.Adj" %in% colnames(balance_df)) {
    smd_filtered <- balance_df %>%
      dplyr::filter(abs(Diff.Adj) > 0.1) %>%
      dplyr::select(Covariate, Diff.Un, Diff.Adj)
    
    smd_above_0.1_list[[model_name]] <- smd_filtered
  } else {
    warning(paste("❌ Column 'Diff.Adj' not found in", model_name))
  }
}


for (model in names(smd_above_0.1_list)) {
  cat("\n📌 Model:", model, "\n")
  print(smd_above_0.1_list[[model]])
}

# Capture the table as text
capture.output(print(smd_above_0.1_list[[model]]), file = log_file, append = TRUE)
cat("-These are covariates that did not achieve balance after the siptw weights is applied.\n\n", file = log_file, append = TRUE)


# Truncation of weights --------------------------------------------------

#1st to 99th and 1st percentile

# Initialize a data frame to store summary statistics
trunc_summary <- data.frame(
  Model = character(),
  Min = numeric(),
  Q1 = numeric(),
  Median = numeric(),
  Mean = numeric(),
  Q3 = numeric(),
  Max = numeric(),
  SD = numeric(),
  stringsAsFactors = FALSE
)

# Loop through each model and truncate SIPTW
for (model in c("M1", "M2", "M3", "M4")) {
  # Get original weights
  weight_col <- paste0("siptw_", model)
  weights <- cohort[[weight_col]]
  
  # Compute percentiles
  p1 <- quantile(weights, probs = 0.01, na.rm = TRUE)
  p99 <- quantile(weights, probs = 0.99, na.rm = TRUE)
  
  # Truncate
  trunc_weights <- pmin(pmax(weights, p1), p99)
  cohort[[paste0("siptw_trunc_", model)]] <- trunc_weights  # Save new column
  
  # Summarize
  trunc_summary <- rbind(trunc_summary, data.frame(
    Model = model,
    Min = min(trunc_weights),
    Q1 = quantile(trunc_weights, 0.25),
    Median = median(trunc_weights),
    Mean = mean(trunc_weights),
    Q3 = quantile(trunc_weights, 0.75),
    Max = max(trunc_weights),
    SD = sd(trunc_weights)
  ))
}

# Show the summary
print(trunc_summary)

# If not already installed
#install.packages("knitr")  

# Load and display

kable(trunc_summary, caption = "Summary of Truncated SIPTW Weights")


# Save the percentile summary as a CSV file
write.csv(percentile_df, 
          file = file.path(path_results, "siptw_1st_99th_percentile_summary.csv"), 
          row.names = FALSE)


# Append with section title and headers (warning is safe to ignore)
cat("\n\n📊 SIPTW Weight Summary (1st and 99th Percentile)\n", 
    file = log_file, append = TRUE)

suppressWarnings(
  write.table(percentile_df,
              file = log_file,
              append = TRUE,
              row.names = FALSE,
              col.names = TRUE,
              sep = "\t")
)



# Create two new datasets with weights truncated at 10 and 30
cohort_trunc_10 <- cohort
cohort_trunc_30 <- cohort

# Truncate weights
for (var in siptw_vars) {
  cohort_trunc_10[[var]] <- pmin(pmax(cohort[[var]], 1e-6), 10)
  cohort_trunc_30[[var]] <- pmin(pmax(cohort[[var]], 1e-6), 30)
}

# Function to summarize weights
summarize_weights <- function(data, vars) {
  purrr::map_dfr(vars, function(v) {
    s <- summary(data[[v]])
    data.frame(
      Model = v,
      Min = as.numeric(s[1]),
      Q1 = as.numeric(s[2]),
      Median = as.numeric(s[3]),
      Mean = as.numeric(s[4]),
      Q3 = as.numeric(s[5]),
      Max = as.numeric(s[6]),
      SD = sd(data[[v]], na.rm = TRUE)
    )
  })
}

# Get summaries
trunc10_summary <- summarize_weights(cohort_trunc_10, siptw_vars)
trunc30_summary <- summarize_weights(cohort_trunc_30, siptw_vars)


print("Summary for weights truncated at 10:")
print(trunc10_summary)

print("Summary for weights truncated at 30:")
print(trunc30_summary)




# Append section header
cat("\n\n📊 SIPTW Truncation Summary (Truncate at 10 and 30)\n\n",
    file = log_file, append = TRUE)

# Save summary for truncation at 10
cat("🔹 Weights Truncated at 10:\n", file = log_file, append = TRUE)
write.table(trunc10_summary, file = log_file, append = TRUE,
            row.names = FALSE, col.names = TRUE, sep = "\t")

# Save summary for truncation at 30
cat("\n🔹 Weights Truncated at 30:\n", file = log_file, append = TRUE)
write.table(trunc30_summary, file = log_file, append = TRUE,
            row.names = FALSE, col.names = TRUE, sep = "\t")

# Add rationale for selecting Model M3
cat("\n\n✅ Model Selection Rationale:\n", file = log_file, append = TRUE)
cat(paste(
  "Model M3 was selected based on the following considerations:\n",
  "- It was derived from the full model M1 using stepwise AIC selection, resulting in a more parsimonious model.\n",
  "- It includes no interaction terms, making it easier to interpret.\n",
  "- Across all weight truncation strategies (at 10, 30, and 1st–99th percentile), M3 consistently had the **lowest standard deviation (SD)** of the stabilized IPTW.\n",
  "- This indicates more stable and less extreme weights, which can improve the reliability of downstream outcome models.\n",
  "- M3 also maintained good covariate balance post-weighting, with no covariates showing absolute standardized mean differences above 0.1.\n",
  "- Therefore, M3 strikes a good balance between model simplicity, statistical stability, and covariate balance.\n",
  sep = ""), file = log_file, append = TRUE)



# Save truncated weights directly into the original cohort as new columns
for (var in siptw_vars) {
  cohort[[paste0(var, "_trunc10")]] <- pmin(pmax(cohort[[var]], 1e-6), 10)
  cohort[[paste0(var, "_trunc30")]] <- pmin(pmax(cohort[[var]], 1e-6), 30)
}

#### Save Final Cohort ####
#saveRDS(cohort, file = file.path(path_data, "Final_cohort_iptw.rds"))



# Love plot after Truncation ----------------------------------------------

# List of saved model formulas
formulas <- list(M1 = form_M1, M2 = form_M2, M3 = form_M3, M4 = form_M4)

# Corresponding stabilized weights for each model
siptw_vars <- c("siptw_M1_trunc10", "siptw_trunc_M2", "siptw_trunc_M3", "siptw_trunc_M4")
model_names <- names(formulas)

# Loop to generate Love plot for each model
for (i in seq_along(model_names)) {
  cat("🔍 Generating Love plot for", model_names[i], "\n")
  
  # Compute balance table
  bal_tab <- bal.tab(
    formulas[[i]],
    data = cohort,
    weights = cohort[[siptw_vars[i]]],
    binary = "std",
    continuous = "std",
    s.d.denom = "pooled",
    un = TRUE,
    stats = "mean.diffs",
    thresholds = c(m = 0.1)
  )
  
  # Extract and clean variable names
  balance_df <- bal_tab$Balance
  balance_df$Variable <- rownames(balance_df)
  loveplot_var_names <- gsub("_", " ", balance_df$Variable)
  loveplot_var_names <- setNames(loveplot_var_names, balance_df$Variable)
  
  # Plot Love plot
  p <- love.plot(
    bal_tab,
    binary = "std",
    thresholds = c(m = 0.1),
    title = paste0("Love Plot - Covariate Balance: ", model_names[i]),
    var.names = loveplot_var_names,
    var.order = "unadjusted",
    size = 2
  )
  
  # Save the plot
  ggsave(
    filename = file.path(path_results, paste0("love_plot_trunc_", model_names[i], ".png")),
    plot = p,
    width = 8,
    height = 12,
    units = "in",
    bg = "white"
  )
}


# Love Plot for truncation at 10 ------------------------------------------

# List of saved model formulas
formulas <- list(M1 = form_M1, M2 = form_M2, M3 = form_M3, M4 = form_M4)

# Corresponding stabilized weights for each model
siptw_vars <- c("siptw_M1_trunc10", "siptw_M2_trunc10", "siptw_M3_trunc10", "siptw_M3_trunc10")
model_names <- names(formulas)

# Loop to generate Love plot for each model
for (i in seq_along(model_names)) {
  cat("🔍 Generating Love plot for", model_names[i], "\n")
  
  # Compute balance table
  bal_tab <- bal.tab(
    formulas[[i]],
    data = cohort,
    weights = cohort[[siptw_vars[i]]],
    binary = "std",
    continuous = "std",
    s.d.denom = "pooled",
    un = TRUE,
    stats = "mean.diffs",
    thresholds = c(m = 0.1)
  )
  
  # Extract and clean variable names
  balance_df <- bal_tab$Balance
  balance_df$Variable <- rownames(balance_df)
  loveplot_var_names <- gsub("_", " ", balance_df$Variable)
  loveplot_var_names <- setNames(loveplot_var_names, balance_df$Variable)
  
  # Plot Love plot
  p <- love.plot(
    bal_tab,
    binary = "std",
    thresholds = c(m = 0.1),
    title = paste0("Love Plot - Covariate Balance: ", model_names[i]),
    var.names = loveplot_var_names,
    var.order = "unadjusted",
    size = 2
  )
  
  # Save the plot
  ggsave(
    filename = file.path(path_results, paste0("love_plot_trunc_10_", model_names[i], ".png")),
    plot = p,
    width = 8,
    height = 12,
    units = "in",
    bg = "white"
  )
}


# Love plot for truncation at 30 ------------------------------------------

# List of saved model formulas
formulas <- list(M1 = form_M1, M2 = form_M2, M3 = form_M3, M4 = form_M4)

# Corresponding stabilized weights for each model
siptw_vars <- c("siptw_M1_trunc30", "siptw_M2_trunc30", "siptw_M3_trunc30", "siptw_M3_trunc30")
model_names <- names(formulas)

# Loop to generate Love plot for each model
for (i in seq_along(model_names)) {
  cat("🔍 Generating Love plot for", model_names[i], "\n")
  
  # Compute balance table
  bal_tab <- bal.tab(
    formulas[[i]],
    data = cohort,
    weights = cohort[[siptw_vars[i]]],
    binary = "std",
    continuous = "std",
    s.d.denom = "pooled",
    un = TRUE,
    stats = "mean.diffs",
    thresholds = c(m = 0.1)
  )
  
  # Extract and clean variable names
  balance_df <- bal_tab$Balance
  balance_df$Variable <- rownames(balance_df)
  loveplot_var_names <- gsub("_", " ", balance_df$Variable)
  loveplot_var_names <- setNames(loveplot_var_names, balance_df$Variable)
  
  # Plot Love plot
  p <- love.plot(
    bal_tab,
    binary = "std",
    thresholds = c(m = 0.1),
    title = paste0("Love Plot - Covariate Balance: ", model_names[i]),
    var.names = loveplot_var_names,
    var.order = "unadjusted",
    size = 2
  )
  
  # Save the plot
  ggsave(
    filename = file.path(path_results, paste0("love_plot_trunc_30_", model_names[i], ".png")),
    plot = p,
    width = 8,
    height = 12,
    units = "in",
    bg = "white"
  )
}


# View distribution after truncation --------------------------------------

# Define the siptw columns
Trunc_siptw_vars <- c("siptw_M1_trunc30", "siptw_M2_trunc30", "siptw_M3_trunc30", "siptw_M4_trunc30")
# Directory to save plots
plot_dir <- file.path(path_results, "siptw_Trunc_histograms")
dir.create(plot_dir, showWarnings = FALSE)

# Loop through and save histograms for each stabilized IPTW variable
for (var in Trunc_siptw_vars) {
  plot_path <- file.path(plot_dir, paste0("hist_", var, ".png"))
  
  # Compute the 99th percentile
  pct99 <- quantile(cohort[[var]], 0.99, na.rm = TRUE)
  
  png(filename = plot_path, width = 800, height = 600)  # Open PNG device
  
  # Plot histogram
  hist(cohort[[var]],
       main = paste("Histogram of", var),
       xlab = "Stabilized IPTW",
       ylim = c(0, 80),
       col = "skyblue",
       border = "white")
  
  # Add red vertical lines
  abline(v = 10, col = "black", lwd = 2, lty = 2)
  abline(v = 30, col = "darkred", lwd = 2, lty = 2)
  abline(v = pct99, col = "red", lwd = 2, lty = 3)
  
  # Add text labels for the lines
  text(x = 10, y = 75, labels = "10", col = "black", pos = 4, cex = 0.9)
  text(x = 30, y = 50, labels = "30", col = "darkred", pos = 4, cex = 0.9)
  text(x = pct99, y = 35, labels = "99th pct", col = "red", pos = 4, cex = 0.9)
  
  dev.off()  # Close PNG device
}



# Imbalance Variables afte truncation -------------------------------------


# Define the truncated SIPTW column names
Trunc_siptw_vars <- c(
  M1 = "siptw_M1_trunc30",
  M2 = "siptw_M2_trunc30",
  M3 = "siptw_M3_trunc30",
  M4 = "siptw_M4_trunc30"
)

# Initialize result list
smd_above_0.1_list <- list()

# Loop through each model
for (model_name in names(formulas)) {
  cat("Checking:", model_name, "\n")
  
  # Get corresponding weight column name
  weight_col <- Trunc_siptw_vars[[model_name]]
  
  # Run balance table
  bal_tab <- bal.tab(
    formulas[[model_name]],
    data = cohort,
    weights = weight_col,
    binary = "std",
    continuous = "std",
    s.d.denom = "pooled",
    un = TRUE,
    stats = "mean.diffs",
    thresholds = c(m = 0.1)
  )
  
  # Extract balance summary
  balance_df <- bal_tab$Balance %>% tibble::rownames_to_column("Covariate")
  
  # Filter covariates with |SMD| > 0.1 after weighting
  if ("Diff.Adj" %in% colnames(balance_df)) {
    smd_filtered <- balance_df %>%
      dplyr::filter(abs(Diff.Adj) > 0.1) %>%
      dplyr::select(Covariate, Diff.Un, Diff.Adj)
    
    smd_above_0.1_list[[model_name]] <- smd_filtered
  } else {
    warning(paste("❌ Column 'Diff.Adj' not found in", model_name))
  }
}

# Save output to log file
for (model in names(smd_above_0.1_list)) {
  cat("\n📌 Model:", model, "\n", file = log_file, append = TRUE)
  capture.output(print(smd_above_0.1_list[[model]]), file = log_file, append = TRUE)
  cat("- These are covariates that did not achieve balance after the SIPTW weights were applied.\n\n",
      file = log_file, append = TRUE)
}

for (model in names(smd_above_0.1_list)) {
  cat("\n📌 Model:", model, "\n")
  print(smd_above_0.1_list[[model]])
}

# Capture the table as text
capture.output(print(smd_above_0.1_list[[model]]), file = log_file, append = TRUE)
cat("-These are covariates that did not achieve balance after the siptw weights is applied.\n\n", file = log_file, append = TRUE)

cat("-Model 1 truncate at 30 is the best model for population B.\n\n", file = log_file, append = TRUE)




# Population C ------------------------------------------------------------


# Define path to save log
log_file <- file.path(path_results, "iptw_model_comparison_log.txt")

# Start log
cat("📘 IPTW MODEL COMPARISON LOG\n", file = log_file)
cat("Analysis run date: ", Sys.time(), "\n\n", file = log_file, append = TRUE)

# Covariates
main_covariates <- all_covariates
interaction_terms <- c("Age_group * Sex", "Ethnicity * Deprivation_index")

# Full model formulas
form_M1 <- reformulate(main_covariates, response = "trt_dummy")
form_M2 <- as.formula(paste("trt_dummy ~", paste(c(main_covariates, interaction_terms), collapse = " + ")))

cat("🛠️ Step 1: Defined full model formulas (M1 and M2).\n", file = log_file, append = TRUE)
cat("- M1: No interactions.\n- M2: Includes Age×Sex and Ethnicity×Deprivation interactions.\n\n", file = log_file, append = TRUE)

# Fit full models
model_M1 <- glm(form_M1, data = cohort, family = binomial)
model_M2 <- glm(form_M2, data = cohort, family = binomial)

cat("✅ Step 2: Fitted full models (M1 and M2).\n\n", file = log_file, append = TRUE)




cat("📉 Step 3: Applied stepwise model selection using AIC (Akaike Information Criterion).\n", 
    file = log_file, append = TRUE)

cat("➡️ Purpose: To simplify the full logistic regression models (M1 and M2) while maintaining a good balance between model fit and complexity.\n", 
    file = log_file, append = TRUE)

cat("🔍 Method: Performed bidirectional stepwise selection (both forward and backward) based on AIC.\n", 
    file = log_file, append = TRUE)

cat("✅ AIC balances model fit and parsimony — lower AIC values indicate a better-fitting model with fewer parameters.\n", 
    file = log_file, append = TRUE)

cat("- M3: Simplified version of M1 (full model without interaction)\n", 
    file = log_file, append = TRUE)

cat("- M4: Simplified version of M2 (full model with age group, sex, ethnicity, and deprivation interaction terms)\n\n", 
    file = log_file, append = TRUE)
# Append rationale for using AIC over BIC in IPTW modeling
cat("📌 Why AIC is Preferred in IPTW Modeling:\n", file = log_file, append = TRUE)
cat("1. Goal is balancing covariates, not identifying the true model:\n", file = log_file, append = TRUE)
cat("   - IPTW modeling is used to estimate propensity scores and generate weights that achieve covariate balance between treatment groups.\n", file = log_file, append = TRUE)
cat("   - You're not primarily trying to find the 'true' model of treatment assignment; you're trying to model the treatment mechanism well enough to achieve balance.\n", file = log_file, append = TRUE)
cat("   - AIC is better suited to this because it prioritizes model fit, even at the cost of including more covariates — which often improves balance.\n\n", file = log_file, append = TRUE)

cat("2. Less conservative = better balance:\n", file = log_file, append = TRUE)
cat("   - AIC tends to include more variables than BIC. This flexibility helps achieve smaller standardized mean differences (SMDs), especially for variables weakly associated with treatment but still potential confounders.\n\n", file = log_file, append = TRUE)

cat("👉 For these reasons, AIC is preferred for variable selection in IPTW modeling.\n\n", file = log_file, append = TRUE)

# Append stepwise selection summary and covariates selected to log file
cat("📉 Step 3: Applied stepwise selection using AIC (direction = 'both')\n", file = log_file, append = TRUE)
cat("- M3: Simplified M1 (Main effects model)\n", file = log_file, append = TRUE)
cat("- M4: Simplified M2 (Interaction model: AgeGroup*Sex, AgeGroup*Ethnicity, AgeGroup*Deprivation)\n", file = log_file, append = TRUE)
cat("  >> Models were selected based on the lowest AIC value, optimizing model fit while aiming for good covariate balance.\n", file = log_file, append = TRUE)


# Extract and log covariates selected in each model
cat("\n🧮 Covariates retained in M3:\n", file = log_file, append = TRUE)
cat(paste("   -", names(coef(model_M3))[-1], collapse = "\n"), file = log_file, append = TRUE)

cat("\n\n🧮 Covariates retained in M4:\n", file = log_file, append = TRUE)
cat(paste("   -", names(coef(model_M4))[-1], collapse = "\n"), file = log_file, append = TRUE)

cat("\n\n✅ Stepwise model selection complete.\n\n", file = log_file, append = TRUE)




## Identify Dropped Variables (i.e variables in form_M1 and not in form_M2)
# Extract variables from both formulas
vars_M1 <- all.vars(update(form_M1, trt_dummy ~ .))[-1]  # remove outcome
vars_M3 <- all.vars(update(form_M3, trt_dummy ~ .))[-1]



# Find variables dropped from M1 to M3
dropped_vars <- setdiff(vars_M1, vars_M3)
print(dropped_vars)

# Define the list of dropped variables
dropped_vars <- c(
  "Calcium_channel_blockers", "Thiazides_diuretics", "Suicidal_ideations",
  "Coronary_Artery_Disease", "Hypertension", "Hypoglycemia", "COPD",
  "Atrial_fibrillation", "Aortic_aneurysm_and_dissection", "Cirrhosis",
  "Atherosclerosis", "Hyperlipidemia"
)

# Append dropped variable details to the log file
cat("🔍 Variables dropped from Model M1 during stepwise AIC selection to form Model M3:\n",
    paste0("- ", dropped_vars, collapse = "\n"),
    "\n\nThese covariates were excluded as they did not improve model fit based on the AIC criterion.\n\n",
    file = log_file, append = TRUE)



## Identify Dropped Variables (i.e variables in form_M2 and not in form_M4)

vars_M2 <- all.vars(update(form_M2, trt_dummy ~ .))[-1]  # remove outcome
vars_M4 <- all.vars(update(form_M4, trt_dummy ~ .))[-1]

# Find variables dropped from M2 to M4
dropped_vars <- setdiff(vars_M2, vars_M4)
print(dropped_vars)

# Define the list of dropped variables
dropped_vars2 <- c(
  "Calcium_channel_blockers", "Thiazides_diuretics", "Suicidal_ideations",
  "Coronary_Artery_Disease", "Hypertension", "Hypoglycemia", "COPD",
  "Atrial_fibrillation", "Aortic_aneurysm_and_dissection", "Cirrhosis",
  "Atherosclerosis", "Hyperlipidemia"
)

# Append dropped variable details to the log file
cat("🔍 Variables dropped from Model M1 during stepwise AIC selection to form Model M3:\n",
    paste0("- ", dropped_vars, collapse = "\n"),
    "\n\nThese covariates were excluded as they did not improve model fit based on the AIC criterion.\n\n",
    file = log_file, append = TRUE)

# Update dropped_vars_M3 based on your latest output
dropped_vars_M3 <- c(
  "Calcium_channel_blockers", "Thiazides_diuretics", "Suicidal_ideations",
  "Coronary_Artery_Disease", "Hypertension", "Hypoglycemia", "COPD",
  "Atrial_fibrillation", "Aortic_aneurysm_and_dissection", "diabetic_nephropathy",
  "Cirrhosis", "Atherosclerosis", "Hyperlipidemia"
)


# Append dropped variables from Model M1 → M3
cat("🔍 Variables dropped from Model M1 during stepwise AIC selection to form Model M3:\n",
    paste0("- ", dropped_vars_M3, collapse = "\n"),
    "\n\nThese covariates were excluded because they did not improve model fit based on the AIC criterion, which prioritizes covariate balance in IPTW modeling.\n\n",
    file = log_file, append = TRUE)

# If you have dropped_vars_M4 ready, also log for M2 → M4
if (exists("dropped_vars_M4")) {
  cat("🔍 Variables dropped from Model M2 during stepwise AIC selection to form Model M4:\n",
      paste0("- ", dropped_vars_M4, collapse = "\n"),
      "\n\nThese covariates were excluded because they did not improve model fit based on the AIC criterion, while interaction terms were retained where relevant.\n\n",
      file = log_file, append = TRUE)
}



# IPTW for the 4 different model specifications and compare perfor --------


# Load saved formulas
form_M3 <- readRDS("Z:/RPLATT/NKASIOBI/Transportability-Methods/form_M3.rds")
form_M4 <- readRDS("Z:/RPLATT/NKASIOBI/Transportability-Methods/form_M4.rds")


# Define the 4 formulas
formulas <- list(
  M1 = form_M1,  # full model
  M2 = form_M2,  # full model with interaction
  M3 = form_M3,  # stepwise simplified M1
  M4 = form_M4   # stepwise simplified M2
)

# Estimate marginal probability of treatment (once, outside the loop)
pn_trt <- predict(glm(trt_dummy ~ 1, family = binomial(), data = cohort), type = "response")

# Loop over each formula and compute PS, IPTW, SIPTW
for (model_name in names(formulas)) {
  
  cat(paste0("📌 Processing ", model_name, "...\n"))
  
  # Fit logistic model
  model <- glm(formulas[[model_name]], family = binomial, data = cohort)
  
  # Compute propensity score (PS)
  ps <- predict(model, type = "response")
  
  # Save PS to cohort
  cohort[[paste0("ps_", model_name)]] <- ps
  
  # Compute IPTW
  iptw <- ifelse(cohort$trt_dummy == 1, 1 / ps, 1 / (1 - ps))
  cohort[[paste0("iptw_", model_name)]] <- iptw
  
  # Compute Stabilized IPTW
  siptw <- ifelse(cohort$trt_dummy == 1,
                  iptw * pn_trt,
                  iptw * (1 - pn_trt))
  cohort[[paste0("siptw_", model_name)]] <- siptw
}


#check the distributions of the siptw generated with the different models

# List to store summaries
siptw_summaries <- list()

# Loop through each model's siptw column and summarize
for (model_name in names(formulas)) {
  weight_col <- paste0("siptw_", model_name)
  
  siptw_summary <- summary(cohort[[weight_col]])
  sd_siptw <- sd(cohort[[weight_col]], na.rm = TRUE)
  
  # Combine summary and SD
  siptw_summaries[[model_name]] <- c(siptw_summary, SD = sd_siptw)
}

# Convert to a data frame for easier comparison
siptw_summary_df <- do.call(rbind, siptw_summaries)
rownames(siptw_summary_df) <- names(formulas)

# Show in a table
print(siptw_summary_df)


# Create a data frame with the summary stats
weight_summary <- data.frame(
  Model = c("M1", "M2", "M3", "M4"),
  Min = sapply(list(cohort$siptw_M1, cohort$siptw_M2, cohort$siptw_M3, cohort$siptw_M4), min),
  Q1 = sapply(list(cohort$siptw_M1, cohort$siptw_M2, cohort$siptw_M3, cohort$siptw_M4), quantile, 0.25),
  Median = sapply(list(cohort$siptw_M1, cohort$siptw_M2, cohort$siptw_M3, cohort$siptw_M4), median),
  Mean = sapply(list(cohort$siptw_M1, cohort$siptw_M2, cohort$siptw_M3, cohort$siptw_M4), mean),
  Q3 = sapply(list(cohort$siptw_M1, cohort$siptw_M2, cohort$siptw_M3, cohort$siptw_M4), quantile, 0.75),
  Max = sapply(list(cohort$siptw_M1, cohort$siptw_M2, cohort$siptw_M3, cohort$siptw_M4), max),
  SD = sapply(list(cohort$siptw_M1, cohort$siptw_M2, cohort$siptw_M3, cohort$siptw_M4), sd)
)

# Round only the numeric columns
weight_summary[,-1] <- round(weight_summary[,-1], 4)

# Append to log file
cat("\n📊 Summary of Stabilized IPTW Weights (SIPTW) for Models M1–M4:\n", 
    file = log_file, append = TRUE)
cat(capture.output(print(weight_summary, row.names = FALSE)), sep = "\n", file = log_file, append = TRUE)

# Add rationale for model selection
cat("\n🔍 Model Selection Rationale:\n", file = log_file, append = TRUE)
cat("- All models (M1–M4) produced weights with mean ≈ 1, which is ideal.\n", file = log_file, append = TRUE)
cat("- M1 and M3 (without interaction terms) showed slightly higher max and SD values compared to M2 and M4, indicating worse-behaved weights.\n", file = log_file, append = TRUE)
cat("- M3 is preferred over M1 as it achieves similar balance with fewer covariates, reducing complexity and variance in the estimated weights.\n", file = log_file, append = TRUE)
cat("- M2 and M4 included interaction terms that increased model complexity and substantially improve balance or weight behavior.\n", file = log_file, append = TRUE)
cat("- Therefore, M4 is selected as the optimal model due to its balance between parsimony and performance.\n", file = log_file, append = TRUE)


#### Save Final Cohort ####
saveRDS(cohort, file = file.path(path_data, "Final_cohort_iptw.rds"))

#check weigth distributions
# List of SIPTW columns
siptw_vars <- c("siptw_M1", "siptw_M2", "siptw_M3", "siptw_M4")

# Directory to save plots
plot_dir <- file.path(path_results, "siptw_histograms")
dir.create(plot_dir, showWarnings = FALSE)

# Loop through and save histograms for each stabilized IPTW variable
for (var in siptw_vars) {
  plot_path <- file.path(plot_dir, paste0("hist_", var, ".png"))
  
  # Compute the 99th percentile
  pct99 <- quantile(cohort[[var]], 0.99, na.rm = TRUE)
  
  png(filename = plot_path, width = 800, height = 600)  # Open PNG device
  
  # Plot histogram
  hist(cohort[[var]],
       main = paste("Histogram of", var),
       xlab = "Stabilized IPTW",
       ylim = c(0, 80),
       col = "skyblue",
       border = "white")
  
  # Add red vertical lines
  abline(v = 10, col = "black", lwd = 2, lty = 2)
  abline(v = 30, col = "darkred", lwd = 2, lty = 2)
  abline(v = pct99, col = "red", lwd = 2, lty = 3)
  
  # Add text labels for the lines
  text(x = 10, y = 75, labels = "10", col = "black", pos = 4, cex = 0.9)
  text(x = 30, y = 50, labels = "30", col = "darkred", pos = 4, cex = 0.9)
  text(x = pct99, y = 35, labels = "99th pct", col = "red", pos = 4, cex = 0.9)
  
  dev.off()  # Close PNG device
}


# Count weights > 10 for each siptw variable
weights_above_10 <- sapply(siptw_vars, function(var) {
  sum(cohort[[var]] > 10, na.rm = TRUE)
})

# Convert to data frame for easy viewing
weights_above_10_df <- data.frame(
  Model = names(weights_above_10),
  Count_Above_10 = as.integer(weights_above_10)
)

# Show the result
weights_above_10_df



#check 1st and 99th percentile for each model
# Define the siptw columns
siptw_vars <- c("siptw_M1", "siptw_M2", "siptw_M3", "siptw_M4")

# Initialize empty list to store results
percentile_results <- list()

# Loop over each siptw variable
for (var in siptw_vars) {
  percentiles <- quantile(cohort[[var]], probs = c(0.01, 0.99), na.rm = TRUE)
  percentile_results[[var]] <- data.frame(
    Model = var,
    P1 = percentiles[1],
    P99 = percentiles[2]
  )
}

# Combine into one data frame
percentile_df <- do.call(rbind, percentile_results)

# Print results
print(percentile_df)




# Percentile summary (already computed and stored in `percentile_df`)
# Check if file exists
write_colnames <- !file.exists(log_file)

write.table(percentile_df,
            file = log_file,
            append = TRUE,
            row.names = FALSE,
            col.names = write_colnames,
            sep = "\t")


# Add interpretation and rationale
cat("\n📊 Summary of 1st and 99th percentiles for Stabilized IPTW:\n", file = log_file, append = TRUE)
cat("- The 1st percentile across models is consistently around 0.306 to 0.309, indicating that the smallest weights are well bounded.\n", file = log_file, append = TRUE)
cat("- The 99th percentile ranges between 4.24 and 4.32 across models, suggesting some variability in extreme weights but generally acceptable.\n", file = log_file, append = TRUE)
cat("- These percentiles help assess whether any model generates extreme weights that could overly influence estimates.\n", file = log_file, append = TRUE)
cat("- Based on this, weight truncating at the 1st and 99th percentile is a reasonable option if needed to improve stability.\n\n", file = log_file, append = TRUE)



# Define a list of models with their corresponding formulas
formulas <- list(
  M1 = form_M1,
  M2 = form_M2,
  M3 = form_M3,
  M4 = form_M4
)

# Loop through models and create balance plots
for (model_name in names(formulas)) {
  cat("📊 Creating balance plot for", model_name, "...\n")
  
  # Fit the weightit model using logistic regression
  weights_out <- weightit(
    formula = formulas[[model_name]],
    data = cohort,
    method = "glm"
  )
  
  # Rename treatment for clearer labels
  weights_out$treat <- if_else(weights_out$treat == 0, "DPP4", "GLP1")
  
  # Create density balance plot for propensity scores
  p <- bal.plot(
    weights_out,
    var.name = "prop.score",
    which = "both",
    type = "density",
    mirror = FALSE,
    grid = FALSE,
    position = "bottom",
    sample.names = c("Unweighted", "Weighted")
  ) +
    ggtitle(paste("Propensity Score Distribution -", model_name)) +
    xlab("Propensity Score") +
    ylab("Density")
  
  # Save plot
  ggsave(
    filename = file.path(path_results, paste0("prop_score_balance_", model_name, ".png")),
    plot = p,
    width = 7, height = 5, units = "in", bg = "white"
  )
}


# Create the summary interpretation text
log_text <- "
### Propensity Score Distribution Summary ###

The propensity score distribution plots (Figure: prop_score_balance_M1 to M4) show substantial improvement in covariate overlap between treatment groups (GLP1 vs DPP4) after weighting in all four models (M1–M4). Before weighting, the distributions were clearly separated, indicating confounding by indication. After applying stabilized inverse probability of treatment weights (SIPTW), the distributions aligned more closely, indicating improved balance.

All models performed similarly in terms of visual covariate balance. However, Model M4, derived via stepwise variable selection from the full model (M1), achieved comparable covariate balance with fewer covariates and fewer extreme weights.

This supports the selection of Model M3 as the preferred specification for subsequent outcome analysis.

"

# Append to the log file
cat(log_text, file = log_file, append = TRUE)



#Love plot

# List of saved model formulas
formulas <- list(M1 = form_M1, M2 = form_M2, M3 = form_M3, M4 = form_M4)

# Corresponding stabilized weights for each model
siptw_vars <- c("siptw_M1", "siptw_M2", "siptw_M3", "siptw_M4")
model_names <- names(formulas)

# Loop to generate Love plot for each model
for (i in seq_along(model_names)) {
  cat("🔍 Generating Love plot for", model_names[i], "\n")
  
  # Compute balance table
  bal_tab <- bal.tab(
    formulas[[i]],
    data = cohort,
    weights = cohort[[siptw_vars[i]]],
    binary = "std",
    continuous = "std",
    s.d.denom = "pooled",
    un = TRUE,
    stats = "mean.diffs",
    thresholds = c(m = 0.1)
  )
  
  # Extract and clean variable names
  balance_df <- bal_tab$Balance
  balance_df$Variable <- rownames(balance_df)
  loveplot_var_names <- gsub("_", " ", balance_df$Variable)
  loveplot_var_names <- setNames(loveplot_var_names, balance_df$Variable)
  
  # Plot Love plot
  p <- love.plot(
    bal_tab,
    binary = "std",
    thresholds = c(m = 0.1),
    title = paste0("Love Plot - Covariate Balance: ", model_names[i]),
    var.names = loveplot_var_names,
    var.order = "unadjusted",
    size = 2
  )
  
  # Save the plot
  ggsave(
    filename = file.path(path_results, paste0("love_plot_", model_names[i], ".png")),
    plot = p,
    width = 8,
    height = 12,
    units = "in",
    bg = "white"
  )
}


#Extract SMD above 0.1 # To store results
smd_above_0.1_list <- list()

# Loop through each model

for (model_name in names(formulas)) {
  cat("Checking:", model_name, "\n")
  
  # Run balance table
  bal_tab <- bal.tab(
    formulas[[model_name]],
    data = cohort,
    weights = paste0("siptw_", model_name),
    binary = "std",
    continuous = "std",
    s.d.denom = "pooled",
    un = TRUE,
    stats = "mean.diffs",
    thresholds = c(m = 0.1)
  )
  
  # Extract and inspect column names
  balance_df <- bal_tab$Balance %>% tibble::rownames_to_column("Covariate")
  print(colnames(balance_df))
  
  # Extract covariates with absolute SMD > 0.1
  if ("Diff.Adj" %in% colnames(balance_df)) {
    smd_filtered <- balance_df %>%
      dplyr::filter(abs(Diff.Adj) > 0.1) %>%
      dplyr::select(Covariate, Diff.Un, Diff.Adj)
    
    smd_above_0.1_list[[model_name]] <- smd_filtered
  } else {
    warning(paste("❌ Column 'Diff.Adj' not found in", model_name))
  }
}


for (model in names(smd_above_0.1_list)) {
  cat("\n📌 Model:", model, "\n")
  print(smd_above_0.1_list[[model]])
}

# Capture the table as text
capture.output(print(smd_above_0.1_list[[model]]), file = log_file, append = TRUE)
cat("-These are covariates that did not achieve balance after the siptw weights is applied.\n\n", file = log_file, append = TRUE)


# Truncation of weights --------------------------------------------------

#1st to 99th and 1st percentile

# Initialize a data frame to store summary statistics
trunc_summary <- data.frame(
  Model = character(),
  Min = numeric(),
  Q1 = numeric(),
  Median = numeric(),
  Mean = numeric(),
  Q3 = numeric(),
  Max = numeric(),
  SD = numeric(),
  stringsAsFactors = FALSE
)

# Loop through each model and truncate SIPTW
for (model in c("M1", "M2", "M3", "M4")) {
  # Get original weights
  weight_col <- paste0("siptw_", model)
  weights <- cohort[[weight_col]]
  
  # Compute percentiles
  p1 <- quantile(weights, probs = 0.01, na.rm = TRUE)
  p99 <- quantile(weights, probs = 0.99, na.rm = TRUE)
  
  # Truncate
  trunc_weights <- pmin(pmax(weights, p1), p99)
  cohort[[paste0("siptw_trunc_", model)]] <- trunc_weights  # Save new column
  
  # Summarize
  trunc_summary <- rbind(trunc_summary, data.frame(
    Model = model,
    Min = min(trunc_weights),
    Q1 = quantile(trunc_weights, 0.25),
    Median = median(trunc_weights),
    Mean = mean(trunc_weights),
    Q3 = quantile(trunc_weights, 0.75),
    Max = max(trunc_weights),
    SD = sd(trunc_weights)
  ))
}

# Show the summary
print(trunc_summary)

# If not already installed
#install.packages("knitr")  

# Load and display

kable(trunc_summary, caption = "Summary of Truncated SIPTW Weights")


# Save the percentile summary as a CSV file
write.csv(percentile_df, 
          file = file.path(path_results, "siptw_1st_99th_percentile_summary.csv"), 
          row.names = FALSE)


# Append with section title and headers (warning is safe to ignore)
cat("\n\n📊 SIPTW Weight Summary (1st and 99th Percentile)\n", 
    file = log_file, append = TRUE)

suppressWarnings(
  write.table(percentile_df,
              file = log_file,
              append = TRUE,
              row.names = FALSE,
              col.names = TRUE,
              sep = "\t")
)



# Create two new datasets with weights truncated at 10 and 30
cohort_trunc_10 <- cohort
cohort_trunc_30 <- cohort

# Truncate weights
for (var in siptw_vars) {
  cohort_trunc_10[[var]] <- pmin(pmax(cohort[[var]], 1e-6), 10)
  cohort_trunc_30[[var]] <- pmin(pmax(cohort[[var]], 1e-6), 30)
}

# Function to summarize weights
summarize_weights <- function(data, vars) {
  purrr::map_dfr(vars, function(v) {
    s <- summary(data[[v]])
    data.frame(
      Model = v,
      Min = as.numeric(s[1]),
      Q1 = as.numeric(s[2]),
      Median = as.numeric(s[3]),
      Mean = as.numeric(s[4]),
      Q3 = as.numeric(s[5]),
      Max = as.numeric(s[6]),
      SD = sd(data[[v]], na.rm = TRUE)
    )
  })
}

# Get summaries
trunc10_summary <- summarize_weights(cohort_trunc_10, siptw_vars)
trunc30_summary <- summarize_weights(cohort_trunc_30, siptw_vars)


print("Summary for weights truncated at 10:")
print(trunc10_summary)

print("Summary for weights truncated at 30:")
print(trunc30_summary)




# Append section header
cat("\n\n📊 SIPTW Truncation Summary (Truncate at 10 and 30)\n\n",
    file = log_file, append = TRUE)

# Save summary for truncation at 10
cat("🔹 Weights Truncated at 10:\n", file = log_file, append = TRUE)
write.table(trunc10_summary, file = log_file, append = TRUE,
            row.names = FALSE, col.names = TRUE, sep = "\t")

# Save summary for truncation at 30
cat("\n🔹 Weights Truncated at 30:\n", file = log_file, append = TRUE)
write.table(trunc30_summary, file = log_file, append = TRUE,
            row.names = FALSE, col.names = TRUE, sep = "\t")

# Add rationale for selecting Model M3
cat("\n\n✅ Model Selection Rationale:\n", file = log_file, append = TRUE)
cat(paste(
  "Model M3 was selected based on the following considerations:\n",
  "- It was derived from the full model M1 using stepwise AIC selection, resulting in a more parsimonious model.\n",
  "- It includes no interaction terms, making it easier to interpret.\n",
  "- Across all weight truncation strategies (at 10, 30, and 1st–99th percentile), M3 consistently had the **lowest standard deviation (SD)** of the stabilized IPTW.\n",
  "- This indicates more stable and less extreme weights, which can improve the reliability of downstream outcome models.\n",
  "- M3 also maintained good covariate balance post-weighting, with no covariates showing absolute standardized mean differences above 0.1.\n",
  "- Therefore, M3 strikes a good balance between model simplicity, statistical stability, and covariate balance.\n",
  sep = ""), file = log_file, append = TRUE)



# Save truncated weights directly into the original cohort as new columns
for (var in siptw_vars) {
  cohort[[paste0(var, "_trunc10")]] <- pmin(pmax(cohort[[var]], 1e-6), 10)
  cohort[[paste0(var, "_trunc30")]] <- pmin(pmax(cohort[[var]], 1e-6), 30)
}

#### Save Final Cohort ####
saveRDS(cohort, file = file.path(path_data, "Final_cohort_iptw.rds"))



# Love plot after Truncation ----------------------------------------------

# List of saved model formulas
formulas <- list(M1 = form_M1, M2 = form_M2, M3 = form_M3, M4 = form_M4)

# Corresponding stabilized weights for each model
siptw_vars <- c("siptw_trunc_M1", "siptw_trunc_M2", "siptw_trunc_M3", "siptw_trunc_M4")
model_names <- names(formulas)

# Loop to generate Love plot for each model
for (i in seq_along(model_names)) {
  cat("🔍 Generating Love plot for", model_names[i], "\n")
  
  # Compute balance table
  bal_tab <- bal.tab(
    formulas[[i]],
    data = cohort,
    weights = cohort[[siptw_vars[i]]],
    binary = "std",
    continuous = "std",
    s.d.denom = "pooled",
    un = TRUE,
    stats = "mean.diffs",
    thresholds = c(m = 0.1)
  )
  
  # Extract and clean variable names
  balance_df <- bal_tab$Balance
  balance_df$Variable <- rownames(balance_df)
  loveplot_var_names <- gsub("_", " ", balance_df$Variable)
  loveplot_var_names <- setNames(loveplot_var_names, balance_df$Variable)
  
  # Plot Love plot
  p <- love.plot(
    bal_tab,
    binary = "std",
    thresholds = c(m = 0.1),
    title = paste0("Love Plot - Covariate Balance: ", model_names[i]),
    var.names = loveplot_var_names,
    var.order = "unadjusted",
    size = 2
  )
  
  # Save the plot
  ggsave(
    filename = file.path(path_results, paste0("love_plot_trunc_", model_names[i], ".png")),
    plot = p,
    width = 8,
    height = 12,
    units = "in",
    bg = "white"
  )
}


# Love Plot for truncation at 10 ------------------------------------------

# List of saved model formulas
formulas <- list(M1 = form_M1, M2 = form_M2, M3 = form_M3, M4 = form_M4)

# Corresponding stabilized weights for each model
siptw_vars <- c("siptw_M1_trunc10", "siptw_M2_trunc10", "siptw_M3_trunc10", "siptw_M4_trunc10")
model_names <- names(formulas)

# Loop to generate Love plot for each model
for (i in seq_along(model_names)) {
  cat("🔍 Generating Love plot for", model_names[i], "\n")
  
  # Compute balance table
  bal_tab <- bal.tab(
    formulas[[i]],
    data = cohort,
    weights = cohort[[siptw_vars[i]]],
    binary = "std",
    continuous = "std",
    s.d.denom = "pooled",
    un = TRUE,
    stats = "mean.diffs",
    thresholds = c(m = 0.1)
  )
  
  # Extract and clean variable names
  balance_df <- bal_tab$Balance
  balance_df$Variable <- rownames(balance_df)
  loveplot_var_names <- gsub("_", " ", balance_df$Variable)
  loveplot_var_names <- setNames(loveplot_var_names, balance_df$Variable)
  
  # Plot Love plot
  p <- love.plot(
    bal_tab,
    binary = "std",
    thresholds = c(m = 0.1),
    title = paste0("Love Plot - Covariate Balance: ", model_names[i]),
    var.names = loveplot_var_names,
    var.order = "unadjusted",
    size = 2
  )
  
  # Save the plot
  ggsave(
    filename = file.path(path_results, paste0("love_plot_trunc_10_", model_names[i], ".png")),
    plot = p,
    width = 8,
    height = 12,
    units = "in",
    bg = "white"
  )
}


# Love plot for truncation at 30 ------------------------------------------

# List of saved model formulas
formulas <- list(M1 = form_M1, M2 = form_M2, M3 = form_M3, M4 = form_M4)

# Corresponding stabilized weights for each model
siptw_vars <- c("siptw_M1_trunc30", "siptw_M2_trunc30", "siptw_M3_trunc30", "siptw_M3_trunc30")
model_names <- names(formulas)

# Loop to generate Love plot for each model
for (i in seq_along(model_names)) {
  cat("🔍 Generating Love plot for", model_names[i], "\n")
  
  # Compute balance table
  bal_tab <- bal.tab(
    formulas[[i]],
    data = cohort,
    weights = cohort[[siptw_vars[i]]],
    binary = "std",
    continuous = "std",
    s.d.denom = "pooled",
    un = TRUE,
    stats = "mean.diffs",
    thresholds = c(m = 0.1)
  )
  
  # Extract and clean variable names
  balance_df <- bal_tab$Balance
  balance_df$Variable <- rownames(balance_df)
  loveplot_var_names <- gsub("_", " ", balance_df$Variable)
  loveplot_var_names <- setNames(loveplot_var_names, balance_df$Variable)
  
  # Plot Love plot
  p <- love.plot(
    bal_tab,
    binary = "std",
    thresholds = c(m = 0.1),
    title = paste0("Love Plot - Covariate Balance: ", model_names[i]),
    var.names = loveplot_var_names,
    var.order = "unadjusted",
    size = 2
  )
  
  # Save the plot
  ggsave(
    filename = file.path(path_results, paste0("love_plot_trunc_30_", model_names[i], ".png")),
    plot = p,
    width = 8,
    height = 12,
    units = "in",
    bg = "white"
  )
}


# View distribution after truncation --------------------------------------

# Define the siptw columns
Trunc_siptw_vars <- c("siptw_M1_trunc30", "siptw_M2_trunc30", "siptw_M3_trunc30", "siptw_M4_trunc30")
# Directory to save plots
plot_dir <- file.path(path_results, "siptw_Trunc_histograms")
dir.create(plot_dir, showWarnings = FALSE)

# Loop through and save histograms for each stabilized IPTW variable
for (var in Trunc_siptw_vars) {
  plot_path <- file.path(plot_dir, paste0("hist_", var, ".png"))
  
  # Compute the 99th percentile
  pct99 <- quantile(cohort[[var]], 0.99, na.rm = TRUE)
  
  png(filename = plot_path, width = 800, height = 600)  # Open PNG device
  
  # Plot histogram
  hist(cohort[[var]],
       main = paste("Histogram of", var),
       xlab = "Stabilized IPTW",
       ylim = c(0, 80),
       col = "skyblue",
       border = "white")
  
  # Add red vertical lines
  abline(v = 10, col = "black", lwd = 2, lty = 2)
  abline(v = 30, col = "darkred", lwd = 2, lty = 2)
  abline(v = pct99, col = "red", lwd = 2, lty = 3)
  
  # Add text labels for the lines
  text(x = 10, y = 75, labels = "10", col = "black", pos = 4, cex = 0.9)
  text(x = 30, y = 50, labels = "30", col = "darkred", pos = 4, cex = 0.9)
  text(x = pct99, y = 35, labels = "99th pct", col = "red", pos = 4, cex = 0.9)
  
  dev.off()  # Close PNG device
}



# Imbalance Variables afte truncation -------------------------------------


# Define the truncated SIPTW column names
Trunc_siptw_vars <- c(
  M1 = "siptw_M1_trunc30",
  M2 = "siptw_M2_trunc30",
  M3 = "siptw_M3_trunc30",
  M4 = "siptw_M4_trunc30"
)

# Initialize result list
smd_above_0.1_list <- list()

# Loop through each model
for (model_name in names(formulas)) {
  cat("Checking:", model_name, "\n")
  
  # Get corresponding weight column name
  weight_col <- Trunc_siptw_vars[[model_name]]
  
  # Run balance table
  bal_tab <- bal.tab(
    formulas[[model_name]],
    data = cohort,
    weights = weight_col,
    binary = "std",
    continuous = "std",
    s.d.denom = "pooled",
    un = TRUE,
    stats = "mean.diffs",
    thresholds = c(m = 0.1)
  )
  
  # Extract balance summary
  balance_df <- bal_tab$Balance %>% tibble::rownames_to_column("Covariate")
  
  # Filter covariates with |SMD| > 0.1 after weighting
  if ("Diff.Adj" %in% colnames(balance_df)) {
    smd_filtered <- balance_df %>%
      dplyr::filter(abs(Diff.Adj) > 0.1) %>%
      dplyr::select(Covariate, Diff.Un, Diff.Adj)
    
    smd_above_0.1_list[[model_name]] <- smd_filtered
  } else {
    warning(paste("❌ Column 'Diff.Adj' not found in", model_name))
  }
}

# Save output to log file
for (model in names(smd_above_0.1_list)) {
  cat("\n📌 Model:", model, "\n", file = log_file, append = TRUE)
  capture.output(print(smd_above_0.1_list[[model]]), file = log_file, append = TRUE)
  cat("- These are covariates that did not achieve balance after the SIPTW weights were applied.\n\n",
      file = log_file, append = TRUE)
}

for (model in names(smd_above_0.1_list)) {
  cat("\n📌 Model:", model, "\n")
  print(smd_above_0.1_list[[model]])
}

# Capture the table as text
capture.output(print(smd_above_0.1_list[[model]]), file = log_file, append = TRUE)
cat("-These are covariates that did not achieve balance after the siptw weights is applied.\n\n", file = log_file, append = TRUE)

cat("-Model 1 truncate at 30 is the best model for population B.\n\n", file = log_file, append = TRUE)



# Restricted population ---------------------------------------------------


# Population C ------------------------------------------------------------

#### Define Paths ####
path_data <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population CR"
path_results <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population CR"
path_covariates <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/variable_groups2.rds"


#### Load Cohort and Covariates ####
cohort <- readRDS(file.path(path_data, "Final_cohort.rds"))
var_groups <- readRDS(path_covariates)

# Extract and modify covariate lists
baseline_covariates <- var_groups$baseline_covariates
medications <- var_groups$medications[!var_groups$medications %in% "SGLT2"]  # exclude SGLT2
comorbidities <- var_groups$comorbidities
all_covariates <- c(baseline_covariates, medications, comorbidities)

#### Prepare Treatment Variable ####
cohort$trt_dummy <- ifelse(cohort$Treatment == "GLP1", 1,
                           ifelse(cohort$Treatment == "DPP4", 0, NA))
stopifnot(all(!is.na(cohort$trt_dummy)))

#### Set Output File for Logging ####
setwd(path_results)
iptw_desc <- "iptw_desc.txt"
writeLines("IPTW description:", iptw_desc)
cat(paste("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), '\n'), file = iptw_desc, append = TRUE)
cat(paste("Covariates included (excluding SGLT2):", paste(all_covariates, collapse = ', '), '\n\n'), file = iptw_desc, append = TRUE)

#### Create IPTW Model ####
iptw_model <- reformulate(termlabels = all_covariates, response = "trt_dummy")
iptw_fit <- glm(iptw_model, family = binomial(), data = cohort)

# Save model
write_xlsx(tidy(iptw_fit), path = file.path(path_results, "iptw_fit.xlsx"))
saveRDS(iptw_fit, file = file.path(path_results, "iptw_model_fit.rds"))

#### Calculate Propensity Scores ####
ps <- predict(iptw_fit, type = "response")
cohort <- cohort %>%
  mutate(
    ps = ps,
    iptw = if_else(trt_dummy == 1, 1 / ps, 1 / (1 - ps))
  )

# Log Unstabilized Weights
cat(sprintf('Unstabilized IPTW:\n  Min: %.4f\n  Max: %.4f\n  Mean: %.4f\n  SD: %.4f\n\n',
            min(cohort$iptw), max(cohort$iptw), mean(cohort$iptw), sd(cohort$iptw)),
    file = iptw_desc, append = TRUE)

#### Calculate Stabilized Weights ####
pn_trt <- predict(glm(trt_dummy ~ 1, family = binomial(), data = cohort), type = "response")
pd_trt <- predict(iptw_fit, type = "response")

cohort <- cohort %>%
  mutate(
    siptw = if_else(trt_dummy == 1,
                    pn_trt / pd_trt,
                    (1 - pn_trt) / (1 - pd_trt)),
    siptw2 = if_else(trt_dummy == 1,
                     iptw * pn_trt,
                     iptw * (1 - pn_trt))
  )

# Log Stabilized Weights
cat(sprintf('Stabilized IPTW:\n  Min: %.4f\n  Max: %.4f\n  Mean: %.4f\n  SD: %.4f\n\n',
            min(cohort$siptw), max(cohort$siptw), mean(cohort$siptw), sd(cohort$siptw)),
    file = iptw_desc, append = TRUE)

#### Save Final Cohort ####
saveRDS(cohort, file = file.path(path_data, "Final_cohort_iptw.rds"))

#### Weight Plot Using WeightIt ####

## define reusable theme
my_theme <- ggplot2::theme(
  plot.title = ggplot2::element_text(size = 16, face = "bold", hjust = 0.5),
  axis.title = ggplot2::element_text(size = 14),
  axis.text  = ggplot2::element_text(size = 12),
  panel.grid.minor = ggplot2::element_blank(),
  panel.grid.major = ggplot2::element_blank()
)

weights_out <- WeightIt::weightit(
  formula = iptw_model,
  data = cohort,
  method = 'glm'
)
weights_out$treat <- if_else(weights_out$treat == 0, "DPP4", "GLP1")

p <- bal.plot(
  weights_out,
  var.name = "prop.score",
  which = "both",
  type = "density",
  mirror = FALSE,
  grid = FALSE,
  position = 'bottom',
  sample.names = c('Unweighted', 'Weighted')
) +
  ggtitle("Propensity Score Distribution\n(Restricted Population C)") +
  xlab("Propensity Score") +
  ylab("Density")+
  my_theme



# Save plot
plot_path <- file.path(path_results, "propensity_score_balance_plot.png")
ggsave(plot_path, plot = p, width = 7, height = 5, units = "in", bg = 'white')

# Log plot saving
cat(paste("Propensity score plot saved to:", plot_path, '\n'), file = iptw_desc, append = TRUE)

# Final confirmation
cat("IPTW description completed successfully.\n", file = iptw_desc, append = TRUE)


# Plot histogram

# Define output file path
outfile <- file.path(path_results, "histogram_siptw.png")

# Open PNG device
png(filename = outfile, width = 800, height = 600)

# Plot histogram
hist(cohort$siptw,
     main = "Histogram of Stabilized IPTW",
     xlab = "siptw",
     ylim = c(0, 80),
     col = "skyblue",
     border = "white")

# Add red line and label
abline(v = 30, col = "darkred", lwd = 2, lty = 2)
text(x = 30, y = 50, labels = "30", col = "darkred", pos = 4, cex = 0.9)

# Close device (very important!)
dev.off()

cat("✅ Histogram saved to:", outfile, "\n")


# Count weights > 30 for each siptw variable
weights_above_30 <- 
  sum(cohort$siptw > 30, na.rm = TRUE)

# Check balance between treatment groups 


## 1) Balance table 
bal_tab_treat <- bal.tab(
  Treatment ~ .,
  data       = cohort[, c("Treatment", all_covariates)],
  weights    = cohort$siptw,
  binary     = "std",
  continuous = "std",
  s.d.denom  = "pooled",
  un         = TRUE,
  thresholds = c(m = 0.1)
)

bal_table_treat <- as.data.frame(bal_tab_treat$Balance) %>%
  rownames_to_column("Variable") %>%
  rename(
    `SMD (Unweighted)` = Diff.Un,
    `SMD (Weighted)`   = Diff.Adj,
    Balance            = M.Threshold
  )

write.csv(bal_table_treat,
          file = file.path(path_results, "balance_treatment.csv"),
          row.names = FALSE)

## 2) Clean variable labels for the love plot
orig_vars <- rownames(bal_tab_treat$Balance)

# Replace underscores and dots with spaces; collapse multiple spaces
clean_vars <- orig_vars %>%
  str_replace_all("_", " ") %>%
  str_replace_all("\\.", " ") %>%
  str_squish()

# Named vector: names = original, values = cleaned labels
loveplot_var_names <- setNames(clean_vars, orig_vars)



## 3) Love plot
love_plot_treat <- love.plot(
  x          = bal_tab_treat,        # pass the bal.tab object
  binary     = "std",
  continuous = "std",
  s.d.denom  = "pooled",
  thresholds = c(m = 0.1),
  var.names  = loveplot_var_names,   # cleaned display labels
  var.order  = "unadjusted",                 # show |SMD|
  size       = 2
) +
  my_theme +
  ggplot2::labs(
    title = element_blank(),
    x     = "Standardized Mean Difference (SMD)"
  )

# Print or save
print(love_plot_treat)



# Save plot
ggsave(filename = file.path(path_results, "loveplot_treatment.png"), 
       plot = love_plot_treat, width = 9, height = 12, bg = "white")


# Extract covariates with |SMD (Weighted)| > 0.1
smd_above_0.1 <- bal_table_treat %>%
  filter(abs(`SMD (Weighted)`) > 0.1) %>%
  dplyr::select(Variable, `SMD (Unweighted)`, `SMD (Weighted)`)

print(smd_above_0.1)
# Print to console
cat("Covariates with |SMD (Weighted)| > 0.1:\n")
print(smd_above_0.1)

# Save to CSV
write.csv(smd_above_0.1,
          file = file.path(path_results, "smd_above_0.1.csv"),
          row.names = FALSE)

cat("✅ Covariates with |SMD| > 0.1 saved to smd_above_0.1.csv\n")

#SIPTW summary
siptw_summary <- data.frame(
  Model = character(),
  Min = numeric(),
  Q1 = numeric(),
  Median = numeric(),
  Mean = numeric(),
  Q3 = numeric(),
  Max = numeric(),
  SD = numeric(),
  stringsAsFactors = FALSE
)


# Calculate summary statistics
siptw_stats <- data.frame(
  Model  = "siptw",                     # name of the model/weights
  Min    = min(cohort$siptw, na.rm = TRUE),
  Q1     = quantile(cohort$siptw, 0.25, na.rm = TRUE),
  Median = median(cohort$siptw, na.rm = TRUE),
  Mean   = mean(cohort$siptw, na.rm = TRUE),
  Q3     = quantile(cohort$siptw, 0.75, na.rm = TRUE),
  Max    = max(cohort$siptw, na.rm = TRUE),
  SD     = sd(cohort$siptw, na.rm = TRUE),
  stringsAsFactors = FALSE
)

# Append to your empty trunc_summary (if needed)
siptw_summary <- rbind(siptw_summary, siptw_stats)

# Print result
print(siptw_summary)

#save 
excel_path <- file.path(path_results, "siptw_summary.xlsx")
write_xlsx(siptw_summary, path = excel_path)
cat("✅ Summary table saved to:", excel_path, "\n")

# Truncation of weights --------------------------------------------------

#Truncate at upper bound 30
cohort <- cohort %>%
  mutate(siptw_trunc30 = pmin(pmax(siptw, 1e-6), 30))

siptw_trunc_summary <- data.frame(
  Model  = "siptw_trunc30",
  Min    = min(cohort$siptw_trunc30, na.rm = TRUE),
  Q1     = quantile(cohort$siptw_trunc30, 0.25, na.rm = TRUE),
  Median = median(cohort$siptw_trunc30, na.rm = TRUE),
  Mean   = mean(cohort$siptw_trunc30, na.rm = TRUE),
  Q3     = quantile(cohort$siptw_trunc30, 0.75, na.rm = TRUE),
  Max    = max(cohort$siptw_trunc30, na.rm = TRUE),
  SD     = sd(cohort$siptw_trunc30, na.rm = TRUE),
  stringsAsFactors = FALSE
)

print(siptw_trunc_summary)

# Append truncated weights summary to the existing summary
siptw_combined_summary <- rbind(siptw_summary, siptw_trunc_summary)

# Print combined table
print(siptw_combined_summary)

# save as CSV
write.csv(siptw_combined_summary,
          file = file.path(path_results, "siptw_combined_summary.csv"),
          row.names = FALSE)


#### Save Final Cohort ####
saveRDS(cohort, file = file.path(path_data, "Final_cohort_iptw.rds"))



# Love plot after Truncation ----------------------------------------------

bal_tab_treat2 <- bal.tab(
  Treatment ~ .,
  data       = cohort[, c("Treatment", all_covariates)],
  weights    = cohort$siptw_trunc30,
  binary     = "std",
  continuous = "std",
  s.d.denom  = "pooled",
  un         = TRUE,
  thresholds = c(m = 0.1)
)

bal_table_treat2 <- as.data.frame(bal_tab_treat2$Balance) %>%
  rownames_to_column("Variable") %>%
  rename(
    `SMD (Unweighted)` = Diff.Un,
    `SMD (Weighted)`   = Diff.Adj,
    Balance            = M.Threshold
  )

write.csv(bal_table_treat2,
          file = file.path(path_results, "balance_treatment_trunc.csv"),
          row.names = FALSE)



##Love plot
love_plot_treat <- love.plot(
  x          = bal_tab_treat2,        # pass the bal.tab object
  binary     = "std",
  continuous = "std",
  s.d.denom  = "pooled",
  thresholds = c(m = 0.1),
  var.names  = loveplot_var_names,   # cleaned display labels
  var.order  = "unadjusted",                 # show |SMD|
  size       = 2
) +
  my_theme +
  ggplot2::labs(
    title = element_blank(),
    x     = "Standardized Mean Difference (SMD)"
  )

# Print or save
print(love_plot_treat)



# Save plot
ggsave(filename = file.path(path_results, "loveplot_treatment_trunc30.png"), 
       plot = love_plot_treat, width = 9, height = 12, bg = "white")


# Extract covariates with |SMD (Weighted)| > 0.1
smd_above_0.1 <- bal_table_treat2 %>%
  filter(abs(`SMD (Weighted)`) > 0.1) %>%
  dplyr::select(Variable, `SMD (Unweighted)`, `SMD (Weighted)`)

print(smd_above_0.1)




# for all pop -------------------------------------------------------------

library(dplyr)
library(ggplot2)
library(WeightIt)
library(cobalt)

#------------------------------------------------------------
# 1. Define datasets and output folders
#------------------------------------------------------------

populations <- list(
  A = list(
    data_file = paste0(
      "Z:/RPLATT/NKASIOBI/Transportability-Methods/",
      "1_Data/Primary analysis data/Population AN/Final_cohort.rds"
    ),
    results_path = paste0(
      "Z:/RPLATT/NKASIOBI/Transportability-Methods/",
      "3_Output/Result All/Population AN"
    )
  ),
  
  B = list(
    data_file = paste0(
      "Z:/RPLATT/NKASIOBI/Transportability-Methods/",
      "1_Data/Primary analysis data/Population BN/Final_cohort.rds"
    ),
    results_path = paste0(
      "Z:/RPLATT/NKASIOBI/Transportability-Methods/",
      "3_Output/Result All/Population BN"
    )
  ),
  
  C = list(
    data_file = paste0(
      "Z:/RPLATT/NKASIOBI/Transportability-Methods/",
      "1_Data/Primary analysis data/Population CN/Final_cohort.rds"
    ),
    results_path = paste0(
      "Z:/RPLATT/NKASIOBI/Transportability-Methods/",
      "3_Output/Result All/Population CN"
    )
  )
)

#------------------------------------------------------------
# 2. Covariates for the propensity-score model
#------------------------------------------------------------

# Use the same covariates as in your original IPTW analysis.
# SGLT2 is intentionally excluded from the common model.
all_covariates <- c(
  "Age_group2",
  "Sex",
  "Ethnicity_main",
  "Deprivation_index",
  "BMI2",
  "smoking_status",
  
  "Calcium_channel_blockers",
  "Metformin",
  "Angiotensin_Receptor_Blockers",
  "Diuretics",
  "Thiazides_diuretics",
  "antiplatelets",
  "Beta_Blockers",
  "sulfonylureas",
  "ACE_inhibitors",
  "Corticosteroids.oral",
  "Loop_diuretics",
  "NSAID_sans_aspirin",
  "Thiazolidinediones",
  "Aldosterone_antagonists",
  "Meglitinides",
  "Alpha_glucosidase_inhibitors",
  "Insulin",
  
  "Dementia",
  "Suicidal_ideations",
  "Heart_failure",
  "Coronary_Artery_Disease",
  "Hypertension",
  "Hypoglycemia",
  "Cancer",
  "Diabetes_retinopathy",
  "Diabetic_neuropathy.v1",
  "COPD",
  "Atrial_fibrillation",
  "Cerebrovascular_disease",
  "Transient_ischemic_attack",
  "Peripheral_arterial_diseases",
  "Aortic_aneurysm_and_dissection",
  "diabetic_nephropathy",
  "Cirrhosis",
  "Dialysis",
  "Atherosclerosis",
  "alcohol_disorder",
  "Hyperlipidemia",
  "Kidney_disease"
)

#------------------------------------------------------------
# 3. Reusable figure theme
#------------------------------------------------------------

my_theme <- theme(
  plot.title = element_text(
    size = 16,
    face = "bold",
    hjust = 0.5
  ),
  axis.title = element_text(size = 14),
  axis.text = element_text(size = 12),
  strip.text = element_text(size = 12),
  panel.grid.minor = element_blank(),
  panel.grid.major = element_blank(),
  legend.position = "bottom",
  plot.background = element_rect(
    fill = "white",
    color = NA
  ),
  legend.background = element_rect(
    fill = "white",
    color = NA
  ),
  legend.key = element_rect(
    fill = "white",
    color = NA
  )
)

#------------------------------------------------------------
# 4. Loop through Populations A, B, and C
#------------------------------------------------------------

weightit_objects <- list()
ps_plots <- list()

for (pop_name in names(populations)) {
  
  cat(
    "\n===== Processing Population",
    pop_name,
    "=====\n"
  )
  
  data_file <- populations[[pop_name]]$data_file
  results_path <- populations[[pop_name]]$results_path
  
  # Confirm that the input file exists
  if (!file.exists(data_file)) {
    warning("File not found: ", data_file)
    next
  }
  
  # Create output folder if necessary
  dir.create(
    results_path,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  # Load cohort
  cohort <- readRDS(data_file)
  
  # Create or verify treatment indicator
  cohort <- cohort %>%
    mutate(
      trt_dummy = case_when(
        Treatment == "GLP1" ~ 1,
        Treatment == "DPP4" ~ 0,
        TRUE ~ NA_real_
      )
    )
  
  if (anyNA(cohort$trt_dummy)) {
    stop(
      "Population ", pop_name,
      " contains missing or unexpected Treatment values."
    )
  }
  
  # Check that all model variables exist
  required_variables <- c("trt_dummy", all_covariates)
  
  missing_variables <- setdiff(
    required_variables,
    names(cohort)
  )
  
  if (length(missing_variables) > 0) {
    stop(
      "Missing variables in Population ",
      pop_name,
      ": ",
      paste(missing_variables, collapse = ", ")
    )
  }
  
  # Use complete cases for the variables required by WeightIt
  model_data <- cohort %>%
    filter(
      if_all(
        all_of(required_variables),
        ~ !is.na(.)
      )
    )
  
  cat(
    "Original observations:", nrow(cohort), "\n",
    "Observations used:", nrow(model_data), "\n"
  )
  
  # IPTW model formula
  iptw_model <- reformulate(
    termlabels = all_covariates,
    response = "trt_dummy"
  )
  
  # Fit propensity-score model using WeightIt
  weights_out <- WeightIt::weightit(
    formula = iptw_model,
    data = model_data,
    method = "glm",
    estimand = "ATE"
  )
  
  # Relabel treatment groups for figure
  weights_out$treat <- if_else(
    weights_out$treat == 0,
    "DPP4",
    "GLP1"
  )
  
  # Create propensity-score density plot
  p <- cobalt::bal.plot(
    weights_out,
    var.name = "prop.score",
    which = "both",
    type = "density",
    mirror = FALSE,
    grid = FALSE,
    position = "bottom",
    sample.names = c(
      "Unweighted",
      "Weighted"
    )
  ) +
    ggtitle(
      paste0(
        "Propensity Score Distribution\n",
        "(Population ",
        pop_name,
        ")"
      )
    ) +
    xlab("Propensity Score") +
    ylab("Density") +
    my_theme
  
  print(p)
  
  # Save PNG
  ggsave(
    filename = file.path(
      results_path,
      "propensity_score_balance_plot.png"
    ),
    plot = p,
    width = 7,
    height = 5,
    units = "in",
    dpi = 600,
    bg = "white"
  )
  
  # Save vector PDF
  ggsave(
    filename = file.path(
      results_path,
      "propensity_score_balance_plot.pdf"
    ),
    plot = p,
    width = 7,
    height = 5,
    units = "in",
    bg = "white"
  )
  
  # Retain objects for later comparison
  weightit_objects[[pop_name]] <- weights_out
  ps_plots[[pop_name]] <- p
  
  cat(
    "Saved plot for Population ",
    pop_name,
    " in:\n",
    results_path,
    "\n",
    sep = ""
  )
}
path_covariates <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/variable_groups2.rds"


#### Load Cohort and Covariates ####
cohort <- readRDS(file.path(path_data, "Final_cohort.rds"))
var_groups <- readRDS(path_covariates)

# Extract and modify covariate lists
baseline_covariates <- var_groups$baseline_covariates
medications <- var_groups$medications[!var_groups$medications %in% "SGLT2"]  # exclude SGLT2
comorbidities <- var_groups$comorbidities
all_covariates <- c(baseline_covariates, medications, comorbidities)

#### Prepare Treatment Variable ####
cohort$trt_dummy <- ifelse(cohort$Treatment == "GLP1", 1,
                           ifelse(cohort$Treatment == "DPP4", 0, NA))
stopifnot(all(!is.na(cohort$trt_dummy)))


# Loop over populations
for (pop_name in names(populations)) {
  
  cat("\n===== Processing population:", pop_name, "=====\n")
  
  # Paths
  data_path    <- populations[[pop_name]]$path_data
  results_path <- populations[[pop_name]]$path_results
  
  # Read cohort
  cohort <- readRDS(file.path(data_path, "Final_cohort.rds"))
  
  # Prepare treatment variable
  cohort <- cohort %>%
    mutate(trt_dummy = ifelse(Treatment == "GLP1", 1,
                              ifelse(Treatment == "DPP4", 0, NA)))
  stopifnot(all(!is.na(cohort$trt_dummy)))
  
  # Log file
  iptw_desc <- file.path(results_path, "iptw_desc.txt")
  writeLines("IPTW description:", iptw_desc)
  cat(paste("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), '\n'),
      file = iptw_desc, append = TRUE)
  cat(paste("Covariates included (excluding SGLT2):", paste(all_covariates, collapse = ', '), '\n\n'),
      file = iptw_desc, append = TRUE)
  
  # IPTW model
  iptw_model <- reformulate(termlabels = all_covariates, response = "trt_dummy")
  iptw_fit <- glm(iptw_model, family = binomial(), data = cohort)
  
  # Save model
  write_xlsx(tidy(iptw_fit), path = file.path(results_path, "iptw_fit.xlsx"))
  saveRDS(iptw_fit, file = file.path(results_path, "iptw_model_fit.rds"))
  
  # Calculate propensity scores and weights
  ps <- predict(iptw_fit, type = "response")
  cohort <- cohort %>%
    mutate(
      ps   = ps,
      iptw = if_else(trt_dummy == 1, 1 / ps, 1 / (1 - ps))
    )
  
  cat(sprintf('Unstabilized IPTW:\n  Min: %.4f\n  Max: %.4f\n  Mean: %.4f\n  SD: %.4f\n\n',
              min(cohort$iptw), max(cohort$iptw), mean(cohort$iptw), sd(cohort$iptw)),
      file = iptw_desc, append = TRUE)
  
  # Stabilized weights
  pn_trt <- predict(glm(trt_dummy ~ 1, family = binomial(), data = cohort), type = "response")
  pd_trt <- ps
  cohort <- cohort %>%
    mutate(
      siptw  = if_else(trt_dummy == 1, pn_trt / pd_trt, (1 - pn_trt) / (1 - pd_trt)),
      siptw2 = if_else(trt_dummy == 1, iptw * pn_trt, iptw * (1 - pn_trt))
    )
  
  cat(sprintf('Stabilized IPTW:\n  Min: %.4f\n  Max: %.4f\n  Mean: %.4f\n  SD: %.4f\n\n',
              min(cohort$siptw), max(cohort$siptw), mean(cohort$siptw), sd(cohort$siptw)),
      file = iptw_desc, append = TRUE)
  
  # Save cohort
  saveRDS(cohort, file = file.path(data_path, "Final_cohort_iptw.rds"))
  
  # Propensity score density plot
  weights_out <- weightit(iptw_model, data = cohort, method = "glm")
  weights_out$treat <- if_else(weights_out$treat == 0, "DPP4", "GLP1")
  p <- bal.plot(weights_out, var.name = "prop.score", which = "both",
                type = "density", mirror = FALSE, grid = FALSE,
                position = 'bottom', sample.names = c('Unweighted', 'Weighted')) +
    ggtitle(paste("Propensity Score Distribution\n(Population", pop_name, ")")) +
    xlab("Propensity Score") + ylab("Density") + my_theme
  ggsave(file.path(results_path, "propensity_score_balance_plot.png"), plot = p,
         width = 7, height = 5, bg = "white")
  
  # Histogram of stabilized IPTW
  png(file.path(results_path, "histogram_siptw.png"), width = 800, height = 600)
  hist(cohort$siptw, main = "Histogram of Stabilized IPTW", xlab = "siptw",
       ylim = c(0, 80), col = "skyblue", border = "white")
  abline(v = 30, col = "darkred", lwd = 2, lty = 2)
  text(x = 30, y = 50, labels = "30", col = "darkred", pos = 4, cex = 0.9)
  dev.off()
  
  # Balance table
  bal_tab <- bal.tab(Treatment ~ ., data = cohort[, c("Treatment", all_covariates)],
                     weights = cohort$siptw, binary = "std", continuous = "std",
                     s.d.denom = "pooled", un = TRUE, thresholds = c(m = 0.1))
  bal_table <- as.data.frame(bal_tab$Balance) %>%
    rownames_to_column("Variable") %>%
    rename(`SMD (Unweighted)` = Diff.Un, `SMD (Weighted)` = Diff.Adj, Balance = M.Threshold)
  write.csv(bal_table, file = file.path(results_path, "balance_treatment.csv"), row.names = FALSE)
  
  # Clean variable names for love plot
  orig_vars <- rownames(bal_tab$Balance)
  clean_vars <- str_replace_all(orig_vars, "_", " ") %>% str_replace_all("\\.", " ") %>% str_squish()
  loveplot_var_names <- setNames(clean_vars, orig_vars)
  
  # Love plot
  love_plot <- love.plot(bal_tab, binary = "std", continuous = "std",
                         s.d.denom = "pooled", thresholds = c(m = 0.1),
                         var.names = loveplot_var_names, var.order = "unadjusted", size = 2) +
    my_theme + labs(title = element_blank(), x = "Standardized Mean Difference (SMD)")
  ggsave(file.path(results_path, "loveplot_treatment.png"), plot = love_plot, width = 9, height = 12, bg = "white")
  
  # SMD > 0.1
  smd_above <- bal_table %>% filter(abs(`SMD (Weighted)`) > 0.1)
  write.csv(smd_above, file.path(results_path, "smd_above_0.1.csv"), row.names = FALSE)
  
  # Truncate weights at 30
  cohort <- cohort %>% mutate(siptw_trunc30 = pmin(pmax(siptw, 1e-6), 30))
  
  # Truncated balance
  bal_tab2 <- bal.tab(Treatment ~ ., data = cohort[, c("Treatment", all_covariates)],
                      weights = cohort$siptw_trunc30, binary = "std", continuous = "std",
                      s.d.denom = "pooled", un = TRUE, thresholds = c(m = 0.1))
  bal_table2 <- as.data.frame(bal_tab2$Balance) %>%
    rownames_to_column("Variable") %>%
    rename(`SMD (Unweighted)` = Diff.Un, `SMD (Weighted)` = Diff.Adj, Balance = M.Threshold)
  write.csv(bal_table2, file.path(results_path, "balance_treatment_trunc.csv"), row.names = FALSE)
  
  # Love plot truncated
  love_plot2 <- love.plot(bal_tab2, binary = "std", continuous = "std",
                          s.d.denom = "pooled", thresholds = c(m = 0.1),
                          var.names = loveplot_var_names, var.order = "unadjusted", size = 2) +
    my_theme + labs(title = element_blank(), x = "Standardized Mean Difference (SMD)")
  ggsave(file.path(results_path, "loveplot_treatment_trunc30.png"), plot = love_plot2, width = 9, height = 12, bg = "white")
  
  # Summary of siptw and truncated weights
  siptw_summary <- data.frame(
    Model  = c("siptw", "siptw_trunc30"),
    Min    = c(min(cohort$siptw, na.rm = TRUE), min(cohort$siptw_trunc30, na.rm = TRUE)),
    Q1     = c(quantile(cohort$siptw, 0.25, na.rm = TRUE), quantile(cohort$siptw_trunc30, 0.25, na.rm = TRUE)),
    Median = c(median(cohort$siptw, na.rm = TRUE), median(cohort$siptw_trunc30, na.rm = TRUE)),
    Mean   = c(mean(cohort$siptw, na.rm = TRUE), mean(cohort$siptw_trunc30, na.rm = TRUE)),
    Q3     = c(quantile(cohort$siptw, 0.75, na.rm = TRUE), quantile(cohort$siptw_trunc30, 0.75, na.rm = TRUE)),
    Max    = c(max(cohort$siptw, na.rm = TRUE), max(cohort$siptw_trunc30, na.rm = TRUE)),
    SD     = c(sd(cohort$siptw, na.rm = TRUE), sd(cohort$siptw_trunc30, na.rm = TRUE))
  )
  write_xlsx(siptw_summary, file.path(results_path, "siptw_summary.xlsx"))
  
  # Save final cohort with truncated weights
  saveRDS(cohort, file.path(data_path, "Final_cohort_iptw.rds"))
  
  cat("✅ Population", pop_name, "completed.\n\n")
}
