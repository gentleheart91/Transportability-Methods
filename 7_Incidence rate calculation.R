#### Libraries ####
library(dplyr)
library(readr)

#### Define Paths ####
path_data <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population A"
path_results <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population A"

#### Load IPTW-Weighted Cohort ####
cohort <- readRDS(file.path(path_data, "Final_cohort_iptw.rds"))

#### Required Variable Names ####
outcome_var <- "MACE_Death"       # outcome variable
followup_var <- "follow_up_time"  # follow-up time (in years)
weight_var <- "siptw"             # stabilized IPTW weight

#### Logging ####
setwd(path_results)
incidence_desc <- "incidence_rate_description.txt"
writeLines("Incidence Rate Calculation (overall, by treatment group, and comparisons):", incidence_desc)
cat(paste("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), '\n', "Variables:",
          "\n  Outcome:", outcome_var,
          "\n  Follow-up time:", followup_var,
          "\n  Weight used:", weight_var, '\n\n'),
    file = incidence_desc, append = TRUE)

#### 1. Overall Incidence (Cohort Combined) ####
overall_incidence <- cohort %>%
  summarise(
    cohort = "Overall",
    events_unweighted = sum(.data[[outcome_var]] == 1, na.rm = TRUE),
    py_unweighted = sum(.data[[followup_var]], na.rm = TRUE),
    events_weighted = sum(.data[[outcome_var]] * .data[[weight_var]], na.rm = TRUE),
    py_weighted = sum(.data[[followup_var]] * .data[[weight_var]], na.rm = TRUE)
  ) %>%
  mutate(
    IR_unweighted = events_unweighted / py_unweighted,
    IR_weighted = events_weighted / py_weighted,
    IR_unweighted_1000PY = IR_unweighted * 1000,
    IR_weighted_1000PY = IR_weighted * 1000
  )

cat(sprintf(
  "\n--- OVERALL COHORT ---\nEvents (unweighted): %d\nPerson-years (unweighted): %.1f\nEvents (weighted): %.1f\nPerson-years (weighted): %.1f\nIR (unweighted): %.4f per 1000 PY\nIR (weighted): %.4f per 1000 PY\n\n",
  overall_incidence$events_unweighted, overall_incidence$py_unweighted,
  overall_incidence$events_weighted, overall_incidence$py_weighted,
  overall_incidence$IR_unweighted_1000PY, overall_incidence$IR_weighted_1000PY
), file = incidence_desc, append = TRUE)

#### 2. By Treatment Group ####
by_trt_incidence <- cohort %>%
  group_by(Treatment) %>%
  summarise(
    events_unweighted = sum(.data[[outcome_var]] == 1, na.rm = TRUE),
    py_unweighted = sum(.data[[followup_var]], na.rm = TRUE),
    events_weighted = sum(.data[[outcome_var]] * .data[[weight_var]], na.rm = TRUE),
    py_weighted = sum(.data[[followup_var]] * .data[[weight_var]], na.rm = TRUE)
  ) %>%
  mutate(
    IR_unweighted = events_unweighted / py_unweighted,
    IR_weighted = events_weighted / py_weighted,
    IR_unweighted_1000PY = IR_unweighted * 1000,
    IR_weighted_1000PY = IR_weighted * 1000
  )

cat("--- BY TREATMENT GROUP ---\n", file = incidence_desc, append = TRUE)
write.table(by_trt_incidence, file = incidence_desc, append = TRUE, sep = "\t", row.names = FALSE, col.names = TRUE)

#### 3. Calculate Incidence Rate Difference and Ratio ####
# Ensure you have exactly two treatment groups: GLP1 and DPP4
if(nrow(by_trt_incidence) != 2){
  warning("Incidence rate difference and ratio calculation assumes exactly two treatment groups")
} else {
  # Create a named vector of weighted IR per 1000 PY for each treatment
  ir_rates <- by_trt_incidence$IR_weighted_1000PY
  names(ir_rates) <- by_trt_incidence$Treatment
  
  # Define reference and comparison groups - here: DPP4 as reference, GLP1 as comparison
  ref_group <- "DPP4"
  comp_group <- "GLP1"
  
  if(!(ref_group %in% names(ir_rates) & comp_group %in% names(ir_rates))){
    warning("Treatment groups do not match expected names 'DPP4' and 'GLP1'. Please adjust the code accordingly.")
  } else {
    IRD <- ir_rates[comp_group] - ir_rates[ref_group]
    IRR <- ir_rates[comp_group] / ir_rates[ref_group]
    
    cat("\n--- INCIDENCE RATE COMPARISONS ---\n", file = incidence_desc, append = TRUE)
    cat(sprintf("Incidence Rate Difference (IRD) per 1000 PY ( %s - %s ): %.4f\n", 
                comp_group, ref_group, IRD), file = incidence_desc, append = TRUE)
    cat(sprintf("Incidence Rate Ratio (IRR) ( %s / %s ): %.4f\n\n", 
                comp_group, ref_group, IRR), file = incidence_desc, append = TRUE)
  }
}

#### 4. Save Results ####
overall_fname <- "incidence_summary_overall.csv"
trt_fname     <- "incidence_by_treatment_group.csv"

write.csv(overall_incidence, file = file.path(path_results, overall_fname), row.names = FALSE)
write.csv(by_trt_incidence, file = file.path(path_results, trt_fname), row.names = FALSE)

cat("\nIncidence rates and comparisons written to:\n  -", overall_fname, "\n  -", trt_fname, "\n", file = incidence_desc, append = TRUE)
cat("Analysis completed successfully.\n", file = incidence_desc, append = TRUE)


#Population B

#### Libraries ####
library(dplyr)
library(readr)

#### Define Paths ####
path_data <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population B"
path_results <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population B"

#### Load IPTW-Weighted Cohort ####
cohort <- readRDS(file.path(path_data, "Final_cohort_iptw.rds"))

#### Required Variable Names ####
outcome_var <- "MACE_Death"       # outcome variable
followup_var <- "follow_up_time"  # follow-up time (in years)
weight_var <- "siptw"             # stabilized IPTW weight

#### Logging ####
setwd(path_results)
incidence_desc <- "incidence_rate_description.txt"
writeLines("Incidence Rate Calculation (overall, by treatment group, and comparisons):", incidence_desc)
cat(paste("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), '\n', "Variables:",
          "\n  Outcome:", outcome_var,
          "\n  Follow-up time:", followup_var,
          "\n  Weight used:", weight_var, '\n\n'),
    file = incidence_desc, append = TRUE)

#### 1. Overall Incidence (Cohort Combined) ####
overall_incidence <- cohort %>%
  summarise(
    cohort = "Overall",
    events_unweighted = sum(.data[[outcome_var]] == 1, na.rm = TRUE),
    py_unweighted = sum(.data[[followup_var]], na.rm = TRUE),
    events_weighted = sum(.data[[outcome_var]] * .data[[weight_var]], na.rm = TRUE),
    py_weighted = sum(.data[[followup_var]] * .data[[weight_var]], na.rm = TRUE)
  ) %>%
  mutate(
    IR_unweighted = events_unweighted / py_unweighted,
    IR_weighted = events_weighted / py_weighted,
    IR_unweighted_1000PY = IR_unweighted * 1000,
    IR_weighted_1000PY = IR_weighted * 1000
  )

cat(sprintf(
  "\n--- OVERALL COHORT ---\nEvents (unweighted): %d\nPerson-years (unweighted): %.1f\nEvents (weighted): %.1f\nPerson-years (weighted): %.1f\nIR (unweighted): %.4f per 1000 PY\nIR (weighted): %.4f per 1000 PY\n\n",
  overall_incidence$events_unweighted, overall_incidence$py_unweighted,
  overall_incidence$events_weighted, overall_incidence$py_weighted,
  overall_incidence$IR_unweighted_1000PY, overall_incidence$IR_weighted_1000PY
), file = incidence_desc, append = TRUE)

#### 2. By Treatment Group ####
by_trt_incidence <- cohort %>%
  group_by(Treatment) %>%
  summarise(
    events_unweighted = sum(.data[[outcome_var]] == 1, na.rm = TRUE),
    py_unweighted = sum(.data[[followup_var]], na.rm = TRUE),
    events_weighted = sum(.data[[outcome_var]] * .data[[weight_var]], na.rm = TRUE),
    py_weighted = sum(.data[[followup_var]] * .data[[weight_var]], na.rm = TRUE)
  ) %>%
  mutate(
    IR_unweighted = events_unweighted / py_unweighted,
    IR_weighted = events_weighted / py_weighted,
    IR_unweighted_1000PY = IR_unweighted * 1000,
    IR_weighted_1000PY = IR_weighted * 1000
  )

cat("--- BY TREATMENT GROUP ---\n", file = incidence_desc, append = TRUE)
write.table(by_trt_incidence, file = incidence_desc, append = TRUE, sep = "\t", row.names = FALSE, col.names = TRUE)

#### 3. Calculate Incidence Rate Difference and Ratio ####
# Ensure you have exactly two treatment groups: GLP1 and DPP4
if(nrow(by_trt_incidence) != 2){
  warning("Incidence rate difference and ratio calculation assumes exactly two treatment groups")
} else {
  # Create a named vector of weighted IR per 1000 PY for each treatment
  ir_rates <- by_trt_incidence$IR_weighted_1000PY
  names(ir_rates) <- by_trt_incidence$Treatment
  
  # Define reference and comparison groups - here: DPP4 as reference, GLP1 as comparison
  ref_group <- "DPP4"
  comp_group <- "GLP1"
  
  if(!(ref_group %in% names(ir_rates) & comp_group %in% names(ir_rates))){
    warning("Treatment groups do not match expected names 'DPP4' and 'GLP1'. Please adjust the code accordingly.")
  } else {
    IRD <- ir_rates[comp_group] - ir_rates[ref_group]
    IRR <- ir_rates[comp_group] / ir_rates[ref_group]
    
    cat("\n--- INCIDENCE RATE COMPARISONS ---\n", file = incidence_desc, append = TRUE)
    cat(sprintf("Incidence Rate Difference (IRD) per 1000 PY ( %s - %s ): %.4f\n", 
                comp_group, ref_group, IRD), file = incidence_desc, append = TRUE)
    cat(sprintf("Incidence Rate Ratio (IRR) ( %s / %s ): %.4f\n\n", 
                comp_group, ref_group, IRR), file = incidence_desc, append = TRUE)
  }
}

#### 4. Save Results ####
overall_fname <- "incidence_summary_overall.csv"
trt_fname     <- "incidence_by_treatment_group.csv"

write.csv(overall_incidence, file = file.path(path_results, overall_fname), row.names = FALSE)
write.csv(by_trt_incidence, file = file.path(path_results, trt_fname), row.names = FALSE)

cat("\nIncidence rates and comparisons written to:\n  -", overall_fname, "\n  -", trt_fname, "\n", file = incidence_desc, append = TRUE)
cat("Analysis completed successfully.\n", file = incidence_desc, append = TRUE)



# Population C ------------------------------------------------------------

#### Define Paths ####
path_data <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population C"
path_results <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population C"

#### Load IPTW-Weighted Cohort ####
cohort <- readRDS(file.path(path_data, "Final_cohort_iptw.rds"))

#### Required Variable Names ####
outcome_var <- "MACE_Death"       # outcome variable
followup_var <- "follow_up_time"  # follow-up time (in years)
weight_var <- "siptw"             # stabilized IPTW weight

#### Logging ####
setwd(path_results)
incidence_desc <- "incidence_rate_description.txt"
writeLines("Incidence Rate Calculation (overall, by treatment group, and comparisons):", incidence_desc)
cat(paste("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), '\n', "Variables:",
          "\n  Outcome:", outcome_var,
          "\n  Follow-up time:", followup_var,
          "\n  Weight used:", weight_var, '\n\n'),
    file = incidence_desc, append = TRUE)

#### 1. Overall Incidence (Cohort Combined) ####
overall_incidence <- cohort %>%
  summarise(
    cohort = "Overall",
    events_unweighted = sum(.data[[outcome_var]] == 1, na.rm = TRUE),
    py_unweighted = sum(.data[[followup_var]], na.rm = TRUE),
    events_weighted = sum(.data[[outcome_var]] * .data[[weight_var]], na.rm = TRUE),
    py_weighted = sum(.data[[followup_var]] * .data[[weight_var]], na.rm = TRUE)
  ) %>%
  mutate(
    IR_unweighted = events_unweighted / py_unweighted,
    IR_weighted = events_weighted / py_weighted,
    IR_unweighted_1000PY = IR_unweighted * 1000,
    IR_weighted_1000PY = IR_weighted * 1000
  )

cat(sprintf(
  "\n--- OVERALL COHORT ---\nEvents (unweighted): %d\nPerson-years (unweighted): %.1f\nEvents (weighted): %.1f\nPerson-years (weighted): %.1f\nIR (unweighted): %.4f per 1000 PY\nIR (weighted): %.4f per 1000 PY\n\n",
  overall_incidence$events_unweighted, overall_incidence$py_unweighted,
  overall_incidence$events_weighted, overall_incidence$py_weighted,
  overall_incidence$IR_unweighted_1000PY, overall_incidence$IR_weighted_1000PY
), file = incidence_desc, append = TRUE)

#### 2. By Treatment Group ####
by_trt_incidence <- cohort %>%
  group_by(Treatment) %>%
  summarise(
    events_unweighted = sum(.data[[outcome_var]] == 1, na.rm = TRUE),
    py_unweighted = sum(.data[[followup_var]], na.rm = TRUE),
    events_weighted = sum(.data[[outcome_var]] * .data[[weight_var]], na.rm = TRUE),
    py_weighted = sum(.data[[followup_var]] * .data[[weight_var]], na.rm = TRUE)
  ) %>%
  mutate(
    IR_unweighted = events_unweighted / py_unweighted,
    IR_weighted = events_weighted / py_weighted,
    IR_unweighted_1000PY = IR_unweighted * 1000,
    IR_weighted_1000PY = IR_weighted * 1000
  )

cat("--- BY TREATMENT GROUP ---\n", file = incidence_desc, append = TRUE)
write.table(by_trt_incidence, file = incidence_desc, append = TRUE, sep = "\t", row.names = FALSE, col.names = TRUE)

#### 3. Calculate Incidence Rate Difference and Ratio ####
# Ensure you have exactly two treatment groups: GLP1 and DPP4
if(nrow(by_trt_incidence) != 2){
  warning("Incidence rate difference and ratio calculation assumes exactly two treatment groups")
} else {
  # Create a named vector of weighted IR per 1000 PY for each treatment
  ir_rates <- by_trt_incidence$IR_weighted_1000PY
  names(ir_rates) <- by_trt_incidence$Treatment
  
  # Define reference and comparison groups - here: DPP4 as reference, GLP1 as comparison
  ref_group <- "DPP4"
  comp_group <- "GLP1"
  
  if(!(ref_group %in% names(ir_rates) & comp_group %in% names(ir_rates))){
    warning("Treatment groups do not match expected names 'DPP4' and 'GLP1'. Please adjust the code accordingly.")
  } else {
    IRD <- ir_rates[comp_group] - ir_rates[ref_group]
    IRR <- ir_rates[comp_group] / ir_rates[ref_group]
    
    cat("\n--- INCIDENCE RATE COMPARISONS ---\n", file = incidence_desc, append = TRUE)
    cat(sprintf("Incidence Rate Difference (IRD) per 1000 PY ( %s - %s ): %.4f\n", 
                comp_group, ref_group, IRD), file = incidence_desc, append = TRUE)
    cat(sprintf("Incidence Rate Ratio (IRR) ( %s / %s ): %.4f\n\n", 
                comp_group, ref_group, IRR), file = incidence_desc, append = TRUE)
  }
}

#### 4. Save Results ####
overall_fname <- "incidence_summary_overall.csv"
trt_fname     <- "incidence_by_treatment_group.csv"

write.csv(overall_incidence, file = file.path(path_results, overall_fname), row.names = FALSE)
write.csv(by_trt_incidence, file = file.path(path_results, trt_fname), row.names = FALSE)

cat("\nIncidence rates and comparisons written to:\n  -", overall_fname, "\n  -", trt_fname, "\n", file = incidence_desc, append = TRUE)
cat("Analysis completed successfully.\n", file = incidence_desc, append = TRUE)




# Overall population ------------------------------------------------------

#### Define Paths ####
path_data <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population"
path_results <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population"

#### Load IPTW-Weighted Cohort ####
cohort <- readRDS(file.path(path_data, "Final_cohort_iptw.rds"))

#### Required Variable Names ####
outcome_var <- "MACE_Death"       # outcome variable
followup_var <- "follow_up_time"  # follow-up time (in years)
weight_var <- "siptw"             # stabilized IPTW weight

#### Logging ####
setwd(path_results)
incidence_desc <- "incidence_rate_description.txt"
writeLines("Incidence Rate Calculation (overall, by treatment group, and comparisons):", incidence_desc)
cat(paste("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), '\n', "Variables:",
          "\n  Outcome:", outcome_var,
          "\n  Follow-up time:", followup_var,
          "\n  Weight used:", weight_var, '\n\n'),
    file = incidence_desc, append = TRUE)

#### 1. Overall Incidence (Cohort Combined) ####
overall_incidence <- cohort %>%
  summarise(
    cohort = "Overall",
    events_unweighted = sum(.data[[outcome_var]] == 1, na.rm = TRUE),
    py_unweighted = sum(.data[[followup_var]], na.rm = TRUE),
    events_weighted = sum(.data[[outcome_var]] * .data[[weight_var]], na.rm = TRUE),
    py_weighted = sum(.data[[followup_var]] * .data[[weight_var]], na.rm = TRUE)
  ) %>%
  mutate(
    IR_unweighted = events_unweighted / py_unweighted,
    IR_weighted = events_weighted / py_weighted,
    IR_unweighted_1000PY = IR_unweighted * 1000,
    IR_weighted_1000PY = IR_weighted * 1000
  )

cat(sprintf(
  "\n--- OVERALL COHORT ---\nEvents (unweighted): %d\nPerson-years (unweighted): %.1f\nEvents (weighted): %.1f\nPerson-years (weighted): %.1f\nIR (unweighted): %.4f per 1000 PY\nIR (weighted): %.4f per 1000 PY\n\n",
  overall_incidence$events_unweighted, overall_incidence$py_unweighted,
  overall_incidence$events_weighted, overall_incidence$py_weighted,
  overall_incidence$IR_unweighted_1000PY, overall_incidence$IR_weighted_1000PY
), file = incidence_desc, append = TRUE)

#### 2. By Treatment Group ####
by_trt_incidence <- cohort %>%
  group_by(Treatment) %>%
  summarise(
    events_unweighted = sum(.data[[outcome_var]] == 1, na.rm = TRUE),
    py_unweighted = sum(.data[[followup_var]], na.rm = TRUE),
    events_weighted = sum(.data[[outcome_var]] * .data[[weight_var]], na.rm = TRUE),
    py_weighted = sum(.data[[followup_var]] * .data[[weight_var]], na.rm = TRUE)
  ) %>%
  mutate(
    IR_unweighted = events_unweighted / py_unweighted,
    IR_weighted = events_weighted / py_weighted,
    IR_unweighted_1000PY = IR_unweighted * 1000,
    IR_weighted_1000PY = IR_weighted * 1000
  )

cat("--- BY TREATMENT GROUP ---\n", file = incidence_desc, append = TRUE)
write.table(by_trt_incidence, file = incidence_desc, append = TRUE, sep = "\t", row.names = FALSE, col.names = TRUE)

#### 3. Calculate Incidence Rate Difference and Ratio ####
# Ensure you have exactly two treatment groups: GLP1 and DPP4
if(nrow(by_trt_incidence) != 2){
  warning("Incidence rate difference and ratio calculation assumes exactly two treatment groups")
} else {
  # Create a named vector of weighted IR per 1000 PY for each treatment
  ir_rates <- by_trt_incidence$IR_weighted_1000PY
  names(ir_rates) <- by_trt_incidence$Treatment
  
  # Define reference and comparison groups - here: DPP4 as reference, GLP1 as comparison
  ref_group <- "DPP4"
  comp_group <- "GLP1"
  
  if(!(ref_group %in% names(ir_rates) & comp_group %in% names(ir_rates))){
    warning("Treatment groups do not match expected names 'DPP4' and 'GLP1'. Please adjust the code accordingly.")
  } else {
    IRD <- ir_rates[comp_group] - ir_rates[ref_group]
    IRR <- ir_rates[comp_group] / ir_rates[ref_group]
    
    cat("\n--- INCIDENCE RATE COMPARISONS ---\n", file = incidence_desc, append = TRUE)
    cat(sprintf("Incidence Rate Difference (IRD) per 1000 PY ( %s - %s ): %.4f\n", 
                comp_group, ref_group, IRD), file = incidence_desc, append = TRUE)
    cat(sprintf("Incidence Rate Ratio (IRR) ( %s / %s ): %.4f\n\n", 
                comp_group, ref_group, IRR), file = incidence_desc, append = TRUE)
  }
}

#### 4. Save Results ####
overall_fname <- "incidence_summary_overall.csv"
trt_fname     <- "incidence_by_treatment_group.csv"

write.csv(overall_incidence, file = file.path(path_results, overall_fname), row.names = FALSE)
write.csv(by_trt_incidence, file = file.path(path_results, trt_fname), row.names = FALSE)

cat("\nIncidence rates and comparisons written to:\n  -", overall_fname, "\n  -", trt_fname, "\n", file = incidence_desc, append = TRUE)
cat("Analysis completed successfully.\n", file = incidence_desc, append = TRUE)




# Incidence rate calculation using the different weight -------------------

# Define paths

inc_output_dir <- file.path(path_results, "incidence_rate_results")
dir.create(inc_output_dir, showWarnings = FALSE)

# Log file path
incidence_desc <- file.path(inc_output_dir, "incidence_rates_log.txt")

# Define key variables
outcome_var <- "MACE_Death"
followup_var <- "follow_up_time"
treatment_var <- "Treatment"  # Should be either "GLP1" or "DPP4"

# List of weight variables
siptw_all <- c("siptw_M1", "siptw_M2", "siptw_M3", "siptw_M4",
               "siptw_trunc_M1", "siptw_trunc_M2", "siptw_trunc_M3", "siptw_trunc_M4",
               "siptw_M1_trunc10", "siptw_M1_trunc30",
               "siptw_M2_trunc10", "siptw_M2_trunc30",
               "siptw_M3_trunc10", "siptw_M3_trunc30",
               "siptw_M4_trunc10", "siptw_M4_trunc30")

# Loop through weights
for (weight_var in siptw_all) {
  message("Calculating for weight: ", weight_var)
  
  ## ---- By Treatment Group ----
  by_trt_incidence <- cohort %>%
    mutate(weight = .data[[weight_var]]) %>%
    group_by(.data[[treatment_var]]) %>%
    summarise(
      events_unweighted = sum(.data[[outcome_var]] == 1, na.rm = TRUE),
      py_unweighted = sum(.data[[followup_var]], na.rm = TRUE),
      events_weighted = sum(.data[[outcome_var]] * weight, na.rm = TRUE),
      py_weighted = sum(.data[[followup_var]] * weight, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      IR_unweighted = events_unweighted / py_unweighted,
      IR_weighted = events_weighted / py_weighted,
      IR_unweighted_1000PY = IR_unweighted * 1000,
      IR_weighted_1000PY = IR_weighted * 1000
    )
  
  ## ---- IRD and IRR Calculation ----
  IR_diff <- IR_ratio <- NA  # default
  if (nrow(by_trt_incidence) == 2) {
    ir_vec <- by_trt_incidence$IR_weighted_1000PY
    names(ir_vec) <- by_trt_incidence[[treatment_var]]
    
    if (all(c("GLP1", "DPP4") %in% names(ir_vec))) {
      IR_diff <- ir_vec["GLP1"] - ir_vec["DPP4"]
      IR_ratio <- ir_vec["GLP1"] / ir_vec["DPP4"]
    }
  }
  
  ## ---- Write to Log File ----
  cat(sprintf("\n========== Weight: %s ==========\n", weight_var), file = incidence_desc, append = TRUE)
  cat("--- BY TREATMENT GROUP ---\n", file = incidence_desc, append = TRUE)
  write.table(by_trt_incidence, file = incidence_desc, append = TRUE, sep = "\t", row.names = FALSE, col.names = TRUE)
  cat(sprintf("→ Rate Difference (GLP1 - DPP4): %.4f per 1000 PY\n", IR_diff), file = incidence_desc, append = TRUE)
  cat(sprintf("→ Rate Ratio (GLP1 / DPP4): %.4f\n", IR_ratio), file = incidence_desc, append = TRUE)
  
  ## ---- Save Excel for this weight ----
  export_df <- by_trt_incidence %>%
    mutate(Weight = weight_var,
           IR_diff = IR_diff,
           IR_ratio = IR_ratio)
  
  write_xlsx(export_df, file.path(inc_output_dir, paste0("incidence_by_trt_", weight_var, ".xlsx")))
}
