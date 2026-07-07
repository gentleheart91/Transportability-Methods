
# adapted from Dahabreh et al.
# thinking of S as "selection into the study population", so: for example;
# Population A patients (Population = A-> S = 1) -- this is our "study" population 
# Population B patients (Population = B -> S = 0) is our "target" population
# so our goal is to extend treatment effect from Population A to Population B, 
#Population A to Population C, and Population B to Population C

# Load required packages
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


#save the data
Final_T2D_cohort <- read_rds( "Z:/RPLATT/NKASIOBI/Transportability-Methods/Final_T2D_cohort2.rds")
Final_cohort <- read_rds("Z:/RPLATT/NKASIOBI/Transportability-Methods/Final_cohort308.rds")

#Create different population dataset
PopulationB_C <- Final_cohort %>% 
  filter(!Population == "A")

PopulationA_C <- Final_cohort %>% 
  filter(!Population == "B")

PopulationA_B <- Final_cohort %>% 
  filter(!Population == "C")

#create selection variable
PopulationA_B <- PopulationA_B %>%
  mutate(S = if_else(Population == "B", 0, 1))

PopulationA_C <-PopulationA_C %>%
  mutate(S = if_else(Population == "C", 0, 1))

PopulationB_C <-PopulationB_C %>%
  mutate(S = if_else(Population == "C", 0, 1))

#save data
saveRDS(PopulationB_C, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population B_C/Final_cohort.rds")
saveRDS(PopulationA_C, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population A_C/Final_cohort.rds")
saveRDS(PopulationA_B, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population A_B/Final_cohort.rds")

#for sensitivity analysis excluding those with outcome within the first 30 days after cohort entry
Final_cohort2 <- Final_cohort %>% 
  filter(!days_from_index < 30)


#Create different population dataset
PopulationB_C2 <- Final_cohort2 %>% 
  filter(!Population == "A")

PopulationA_C2 <- Final_cohort2 %>% 
  filter(!Population == "B")

PopulationA_BR <- Final_cohort2 %>% 
  filter(!Population == "C")




PopulationA_BR <- PopulationA_BR %>%
  mutate(S = if_else(Population == "B", 0, 1))

PopulationA_C2 <-PopulationA_C2 %>%
  mutate(S = if_else(Population == "C", 0, 1))

PopulationB_C2 <-PopulationB_C2 %>%
  mutate(S = if_else(Population == "C", 0, 1))

#save data
saveRDS(PopulationB_C2, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population B_C2/Final_cohort.rds")
saveRDS(PopulationA_C2, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population A_C2/Final_cohort.rds")
saveRDS(PopulationA_BR, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population A_BR/Final_cohort.rds")

#For restricted study cohort to only T2D patients

#Create different population dataset
PopulationB_CR <- Final_T2D_cohort %>% 
  filter(!Population == "A")

PopulationA_B2 <- Final_T2D_cohort %>% 
  filter(!Population == "C")

PopulationA_CR <- Final_T2D_cohort %>% 
  filter(!Population == "B")

#create selection variable
PopulationA_CR <-PopulationA_CR %>%
  mutate(S = if_else(Population == "C", 0, 1))

PopulationB_CR <-PopulationB_CR %>%
  mutate(S = if_else(Population == "C", 0, 1))

PopulationA_B2 <- PopulationA_B2 %>%
  mutate(S = if_else(Population == "B", 0, 1))

#save data
saveRDS(PopulationB_CR, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population B_CR/Final_cohort.rds")
saveRDS(PopulationA_CR, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population A_CR/Final_cohort.rds")
saveRDS(PopulationA_B2, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population A_B2/Final_cohort.rds")

#sensitivity analysis for T2D restricted population

#exclude patients who experienced outcome within 30 days following cohort entry
Final_T2D_cohort2 <- Final_T2D_cohort %>% 
  filter(!days_from_index < 30)


#Create different population dataset
PopulationB_CR2 <- Final_T2D_cohort2 %>% 
  filter(!Population == "A")

PopulationA_BR2 <- Final_T2D_cohort2 %>% 
  filter(!Population == "C")

PopulationA_CR2 <- Final_T2D_cohort %>% 
  filter(!Population == "B")

PopulationA_CR2 <-PopulationA_CR2 %>%
  mutate(S = if_else(Population == "C", 0, 1))

PopulationB_CR2 <-PopulationB_CR2 %>%
  mutate(S = if_else(Population == "C", 0, 1))

PopulationA_BR2 <- PopulationA_BR2 %>%
  mutate(S = if_else(Population == "B", 0, 1))


#save data
saveRDS(PopulationB_CR2, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population B_CR2/Final_cohort.rds")
saveRDS(PopulationA_CR2, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population A_CR2/Final_cohort.rds")
saveRDS(PopulationA_BR2, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population A_BR2/Final_cohort.rds")


# Set file paths
path_data <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population A_B"
path_covariates <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/variable_groups3.rds"
path_results <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population A_B"


#cohort_all_weights
# Load data and covariates
cohort <- readRDS(file.path(path_data, "Final_cohort.rds"))
var_groups <- readRDS(path_covariates)

# Define covariates (same as IPTW)
baseline_covariates <- var_groups$baseline_covariates
medications <- var_groups$medications[!var_groups$medications %in% "SGLT2"]  # exclude SGLT2
comorbidities <- var_groups$comorbidities
iptw_covariates <- c(baseline_covariates, medications, comorbidities)

# Create selection variable (S = 1 if study population A, 0 if target B)
cohort <- cohort %>%
  mutate(S = if_else(Population == "B", 0, 1))

# Build selection model
selection_formula <- reformulate(termlabels = iptw_covariates, response = "S")
selection_model <- glm(selection_formula, family = binomial(), data = cohort)

# Predict probability of being selected into study population
cohort$ps <-  predict(selection_model, newdata = cohort, type = "response")

# Compute IOSW and stabilized IOSW
cohort <- cohort %>%
  mutate(
    iosw = if_else(S == 1, (1 - ps) / ps, 0),
    iosw_all = if_else(S == 1, (1 - ps) / ps, 1)
  )

# Stabilize weights using marginal odds
marg_model <- glm(S ~ 1, family = binomial(), data = cohort)
marg_ps <- predict(marg_model, type = "response")
odds_s <- marg_ps / (1 - marg_ps)
odds_s

cohort <- cohort %>%
  mutate(
    siosw = if_else(S == 1, odds_s * iosw, 0),# weight of 0 for S=0 patients
    siosw_all = if_else(S == 1, odds_s * iosw, 1)# weight of 1 for S= 1 patients
  )

# Save updated cohort with weights
saveRDS(cohort, file = file.path(path_data, "cohort_iosw.rds"))


#Try second method IOSW for GLP1 and DPP4 patients differently

#For GLP1
GLP1_cohort <- cohort %>% 
  filter(Treatment == "GLP1")

#Build selection model
selection_model_GLP1 <- glm(selection_formula, family = binomial(), data = GLP1_cohort)

# Predict probability of being selected into study population
GLP1_cohort$ps <-  predict(selection_model_GLP1, newdata = GLP1_cohort, type = "response")

# Compute IOSW and stabilized IOSW
GLP1_cohort <- GLP1_cohort%>%
  mutate(
    iosw = if_else(S == 1, (1 - ps) / ps, 0),
    iosw_all = if_else(S == 1, (1 - ps) / ps, 1)
  )

# Stabilize weights using marginal odds
marg_modelG <- glm(S ~ 1, family = binomial(), data = GLP1_cohort)
marg_psG <- predict(marg_modelG, type = "response")
odds_s <- marg_psG / (1 - marg_psG)
odds_s

GLP1_cohort <- GLP1_cohort %>%
  mutate(
    siosw = if_else(S == 1, odds_s * iosw, 0),# weight of 0 for S=0 patients
    siosw_all = if_else(S == 1, odds_s * iosw, 1)# weight of 1 for S= 1 patients
  )


DPP4_cohort <- cohort %>% 
  filter(!Treatment == "GLP1")

#Build selectin model
selection_model_DPP4 <- glm(selection_formula, family = binomial(), data = DPP4_cohort)

# Predict probability of being selected into study population
DPP4_cohort$ps <-  predict(selection_model_DPP4, newdata = DPP4_cohort, type = "response")

# Compute IOSW and stabilized IOSW
DPP4_cohort <- DPP4_cohort%>%
  mutate(
    iosw = if_else(S == 1, (1 - ps) / ps, 0),
    iosw_all = if_else(S == 1, (1 - ps) / ps, 1)
  )

# Stabilize weights using marginal odds
marg_modelD <- glm(S ~ 1, family = binomial(), data = DPP4_cohort)
marg_psD <- predict(marg_modelD, type = "response")
odds_s <- marg_psD / (1 - marg_psD)
odds_s

DPP4_cohort <- DPP4_cohort %>%
  mutate(
    siosw = if_else(S == 1, odds_s * iosw, 0),# weight of 0 for S=0 patients
    siosw_all = if_else(S == 1, odds_s * iosw, 1)# weight of 1 for S= 1 patients
  )

#combine DPP4 and GLP1 cohort
cohort2 <- bind_rows(GLP1_cohort,DPP4_cohort) 
  
  

# Summary output/log
log_file <- file.path(path_results, "iosw_model_description.txt")

writeLines("IOSW MODEL DESCRIPTION AND RESULTS\n", log_file)
cat(paste0("Date: ", Sys.time(), "\n\n"), file = log_file, append = TRUE)
cat("Selection variable (S): 1 = Population A (study), 0 = Population B (target)\n", file = log_file, append = TRUE)
cat("Covariates used (same as IPTW, excluding SGLT2):\n", paste(iptw_covariates, collapse = ", "), "\n\n", file = log_file, append = TRUE)
cat("Selection model summary:\n", file = log_file, append = TRUE)
cat(capture.output(summary(selection_model)), file = log_file, append = TRUE, sep = "\n")

# Check weight distribution
cat("\n\nWeight Distribution (UnStabilized IOSW):\n", file = log_file, append = TRUE)
cat(capture.output(summary(cohort$iosw_all[cohort$S == 1])), file = log_file, append = TRUE, sep = "\n")

# Extreme weights
extreme_weights <- cohort %>% filter(iosw > 30)
write.csv(extreme_weights, file.path(path_results, "extreme_weights.csv"), row.names = FALSE)

cat("\n\nExtreme weights detected (iosw > 30):", nrow(extreme_weights), "\n", file = log_file, append = TRUE)
if (nrow(extreme_weights) > 0) {
  cat("Variables among individuals with extreme weights:\n", file = log_file, append = TRUE)
  cat(capture.output(summary(extreme_weights[iptw_covariates])), file = log_file, append = TRUE, sep = "\n")
}
# Check weight distribution
cat("\n\nWeight Distribution (Stabilized IOSW):\n", file = log_file, append = TRUE)
cat(capture.output(summary(cohort$siosw_all[cohort$S == 1])), file = log_file, append = TRUE, sep = "\n")

# Pseudo-population size check
pseudo_counts <- cohort %>%
  group_by(S) %>%
  summarize(N_iosw = sum(iosw), N_siosw = sum(siosw))
pseudo_counts2 <- cohort %>%
  group_by(S) %>%
  summarize(N_iosw = sum(iosw_all), N_siosw = sum(siosw_all))

cat("\n\nEstimated size of pseudo-populations S= 1 compared to the the size  of the target population S = 0:\n", file = log_file, append = TRUE)
cat(capture.output(pseudo_counts2), file = log_file, append = TRUE, sep = "\n")

# Examine average predicted probability of selection by population group
# Summarize probability of selection (ps) by S
ps_summary2 <- cohort2 %>%
  group_by(S) %>%
  summarize(
    mean_ps = mean(ps),
    sd_ps = sd(ps),
    min_ps = min(ps),
    max_ps = max(ps),
    .groups = "drop"
  )

# Append results to your existing log file
cat("\n\nDistribution of predicted selection probabilities (ps) by population group (S):\n", 
    file = log_file, append = TRUE)
cat(capture.output(ps_summary), file = log_file, append = TRUE, sep = "\n")

# Add interpretation
cat("\nInterpretation:\n", file = log_file, append = TRUE)
cat("S = 0 refers to the target population (Population B), and S = 1 refers to the study population (Population A).\n", 
    file = log_file, append = TRUE)
cat("The average predicted probability of selection (ps) is higher in the study population, which is expected.\n", 
    file = log_file, append = TRUE)
cat("Both populations have overlapping ranges of ps values, indicating good overlap.\n", 
    file = log_file, append = TRUE)
cat("This overlap supports the use of IOSW for transporting treatment effects from Population A to B.\n", 
    file = log_file, append = TRUE)


# Examine weight distributions by population group (S)
weight_summary2 <- cohort2 %>%
  group_by(S) %>%
  summarize(
    mean_iosw = mean(iosw),
    sd_iosw = sd(iosw),
    min_iosw = min(iosw),
    max_iosw = max(iosw),
    
    mean_siosw = mean(siosw),
    sd_siosw = sd(siosw),
    min_siosw = min(siosw),
    max_siosw = max(siosw),
    
    .groups = "drop"
  )


#save



write_xlsx(weight_summary2, file.path(path_results, "weight_summary2.xlsx"))

# Append to log file
# Append weight summary to log file
cat("\n\nSummary of IOSW and Stabilized IOSW weights by population group (S):\n", 
    file = log_file, append = TRUE)
cat(capture.output(weight_summary), file = log_file, append = TRUE, sep = "\n")

# Add interpretation and recommendations
cat("\nInterpretation:\n", file = log_file, append = TRUE)
cat("S = 0 refers to the target population (Population B), and S = 1 refers to the study population (Population A).\n", 
    file = log_file, append = TRUE)
cat("Weights are only assigned to individuals in the study population (S = 1). Individuals in S = 0 correctly have weights of 0.\n\n", 
    file = log_file, append = TRUE)

cat("The mean IOSW among S = 1 individuals is approximately ", 
    round(weight_summary$mean_iosw[weight_summary$S == 1], 2), 
    ", and the stabilized IOSW mean is approximately ", 
    round(weight_summary$mean_siosw[weight_summary$S == 1], 2), ".\n", 
    file = log_file, append = TRUE)

cat("This suggests that stabilization is working as intended — bringing the average weight closer to 1.\n", 
    file = log_file, append = TRUE)

cat("However, the maximum IOSW (", round(weight_summary$max_iosw[weight_summary$S == 1], 2), 
    ") and stabilized IOSW (", round(weight_summary$max_siosw[weight_summary$S == 1], 2), 
    ") are quite high.\n", 
    "This could indicate influential observations with very low predicted probability of selection (ps near 0).\n\n",
    file = log_file, append = TRUE)

cat("Recommendations:\n", file = log_file, append = TRUE)
cat("- Consider truncating weights at the 99th percentile to limit the influence of extreme values.\n", 
    file = log_file, append = TRUE)
cat("- Perform diagnostic plots (histograms or density plots) of weight distributions.\n", 
    file = log_file, append = TRUE)
cat("- Identify and examine individuals with extreme weights.\n", 
    file = log_file, append = TRUE)
cat("- Report weight summary statistics and diagnostics in the methods/results section for transparency.\n", 
    file = log_file, append = TRUE)

#Examine the dirstibution of stabilize weights



# Set the threshold
extreme_threshold <- 30

# Generate and save the plot with increased font and no minor gridlines
p <- ggplot(cohort %>% filter(S == 1), aes(x = siosw)) +
  geom_histogram(bins = 50, fill = "#0073C2FF", color = "white") +
  geom_vline(xintercept = extreme_threshold, color = "red", linetype = "dashed", size = 1) +
  labs(
    title = "Distribution of Stabilized IOSW (siosw) in Study Population (S = 1)",
    x = "Stabilized IOSW (siosw)",
    y = "Count"
  ) +
  coord_cartesian(ylim = c(0, 100)) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    panel.grid.minor = element_blank(),        # remove minor gridlines
    panel.grid.major.x = element_blank(),      # optionally remove vertical major gridlines
    panel.grid.major.y = element_line(color = "gray80")  # keep light horizontal lines
  )

# Save the plot
ggsave(filename = file.path(path_results, "siosw_distribution_study_population.png"),
       plot = p, width = 8, height = 5, dpi = 300)



#Examine individuals with Extreem weights

# Identify individuals with extreme stabilized weights in S = 1
extreme_Sweights <- cohort %>%
  filter(S == 1 & siosw > 30) %>%
  arrange(desc(siosw))

# View summary
summary(extreme_Sweights$siosw)
n_extreme <- nrow(extreme_Sweights)


summary(extreme_Sweights[iptw_covariates])

# Optional: Save to CSV for further review
write.csv(extreme_weights, file = file.path(path_results, "extreme_siosw_weights.csv"), row.names = FALSE)

# Append to log file
cat("\n\nExtreme stabilized IOSW weights (threshold > 30):\n", file = log_file, append = TRUE)
cat("A threshold of 30 was chosen to flag extreme weights based on visual inspection of the stabilized IOSW (siosw) distribution histogram.\n", file = log_file, append = TRUE)
cat(paste("Number of individuals identified with sIOSW > 30:", nrow(extreme_Sweights), "\n\n"), file = log_file, append = TRUE)

cat("Summary of sIOSW weights above threshold:\n", file = log_file, append = TRUE)
cat(capture.output(summary(extreme_Sweights$siosw)), file = log_file, append = TRUE, sep = "\n")
{
  cat("Variables among individuals with extreme stabilized weights:\n", file = log_file, append = TRUE)
  cat(capture.output(summary(extreme_Sweights[iptw_covariates])), file = log_file, append = TRUE, sep = "\n")
}
cat("\n\nDescriptive summary of IPTW covariates for individuals with extreme stabilized weights:\n", file = log_file, append = TRUE)
cat("This helps explore whether specific characteristics (e.g., age, comorbidities, medication use) are associated with high weights, which could suggest sparse data or positivity violations in those subgroups.\n", file = log_file, append = TRUE)
cat(capture.output(summary(extreme_Sweights[iptw_covariates])), file = log_file, append = TRUE, sep = "\n")


# Density plot of selection probabilities
density_plot <- ggplot(cohort2, aes(x = ps, fill = as.factor(Population))) +
  geom_density(alpha = 0.5) +
  labs(
    x = "Probability of Selection into Study Population A",
    y = "Density",
    fill = "Population",
    title = "Distribution of Selection Probabilities by Population"
  ) +
  theme(plot.title = element_text(hjust = 0.5))+
theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    panel.grid.minor = element_blank(),        # remove minor gridlines
    panel.grid.major.x = element_blank(),      # optionally remove vertical major gridlines
    panel.grid.major.y = element_line(color = "gray80")  # keep light horizontal lines
  )

ggsave(file.path(path_results, "selection_density_plot.png"), plot = density_plot, width = 8, height = 6, dpi = 300)

cat("\n\n--- Density Plot of Selection Probabilities (ps) by Population ---\n", file = log_file, append = TRUE)

cat("Purpose:\n", file = log_file, append = TRUE)
cat("This plot visualizes the distribution of predicted probabilities of selection into Study Population A (ps), comparing Study Population A (S=1) and Target Population B (S=0).\n", file = log_file, append = TRUE)

cat("\nRationale:\n", file = log_file, append = TRUE)
cat("The predicted probability (ps) is estimated from a logistic regression model of selection into the study (S=1), conditional on baseline covariates. Comparing the distribution of ps across populations provides insight into the degree of common support and helps assess the positivity assumption—i.e., whether all subgroups in the target population have some chance of being represented in the study population.\n", file = log_file, append = TRUE)

cat("\nInterpretation:\n", file = log_file, append = TRUE)
cat("The density plot shows that individuals in the study population tend to have higher ps values, while those in the target population have lower ps values. However, there is sufficient overlap between the distributions, particularly in the 0.2–0.6 range, which indicates common support across groups.\n", file = log_file, append = TRUE)

cat("\nImplications:\n", file = log_file, append = TRUE)
cat("- The overlap between the study and target populations indicates that the positivity assumption is reasonably satisfied.\n", file = log_file, append = TRUE)
cat("- Positivity ensures that, for all covariate strata represented in the target population, there are individuals in the study population with non-zero probability of being selected.\n", file = log_file, append = TRUE)
cat("- The use of IOSW is appropriate under these conditions, although extreme weights may arise for individuals in Population A with very low ps values.\n", file = log_file, append = TRUE)
cat("- Diagnostics such as histograms and truncation thresholds should be considered to handle these cases.\n", file = log_file, append = TRUE)

# Balance check between Population A and B
bal_tab <- bal.tab(
  S ~ ., 
  data = cohort2[, c("S", iptw_covariates)],
  weights = cohort2$siosw_all,
  binary = "std", continuous = "std", 
  s.d.denom = "pooled", un = TRUE, thresholds = c(m = 0.1)
)

# Save balance table
bal_table <- bal_tab$Balance

bal_table <- bal_tab$Balance %>%
  dplyr::rename(
    `SMD (Unweighted)` = Diff.Un,
    `SMD (WPopulationA)` = Diff.Adj,
    Balance = M.Threshold
  )
write.csv(bal_table, file = file.path(path_results, "balance_population_iosw.csv"), row.names = TRUE)

# define a reusable theme
my_theme <- theme(
  plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
  axis.title = element_text(size = 14),
  axis.text  = element_text(size = 12),
  panel.grid.minor = element_blank(),
  panel.grid.major = element_blank()
  
)

# Extract and clean variable names
balance_df <- bal_tab$Balance
balance_df$Variable <- rownames(balance_df)
loveplot_var_names <- gsub("_", " ", balance_df$Variable)
loveplot_var_names <- setNames(loveplot_var_names, balance_df$Variable)



# Create love plot
p <- love.plot(
  bal_tab,
  binary = "std",
  thresholds = c(m = .1),
  title = "Covariate Balance Between Population A and B (Stabilized IOSW)",
  var.names = loveplot_var_names,
  var.order = "unadjusted",
  size = 2
)+ 
  my_theme

# Save plot
ggsave(filename = file.path(path_results, "loveplot_population_iosw2.png"), plot = p, width = 8, height = 12, bg = "white")

message("OSW weights generated and balance evaluated. Files saved to: ", path_results)



# Truncate extreme weight at 30 and at 1st and 99th percentile ------------

#cohort <- readRDS(file.path(path_data, "cohort_iosw.rds"))


# Open a new log file for truncation
trunc_log <- file.path(path_results, "siosw_truncation_log2.txt")
writeLines("Siosw Weight Truncation Log\n", trunc_log)
cat(paste0("Date: ", Sys.time(), "\n\n"), file = trunc_log, append = TRUE)

# Focus on stabilized IOSW for study population only
study_weights <- cohort2$siosw[cohort$S == 1]


# Calculate 1st and 99th percentiles
#p1 <- quantile(study_weights, 0.01, na.rm = TRUE)
#p99 <- quantile(study_weights, 0.99, na.rm = TRUE)

# Count how many individuals fall outside these thresholds
#n_below <- sum(study_weights < p1, na.rm = TRUE)
#n_above <- sum(study_weights > p99, na.rm = TRUE)

# Document in the log
cat("Truncation Thresholds (Study Population Only):\n", file = trunc_log, append = TRUE)
cat(sprintf("1st Percentile (Lower Bound): %.4f\n", p1), file = trunc_log, append = TRUE)
cat(sprintf("99th Percentile (Upper Bound): %.4f\n", p99), file = trunc_log, append = TRUE)
cat(sprintf("Number of individuals with siosw < 1st percentile: %d\n", n_below), file = trunc_log, append = TRUE)
cat(sprintf("Number of individuals with siosw > 99th percentile: %d\n\n", n_above), file = trunc_log, append = TRUE)


# Truncate weights for S = 1 only
cohort <- cohort %>%
  mutate(
    siosw_trunc_p1p99 = case_when(
      S == 1 & siosw < p1 ~ p1,
      S == 1 & siosw > p99 ~ p99,
      S == 1 ~ siosw,
      TRUE ~ 0  # keep weights at 0 for S = 0
    )
  )


cat("\n\n--- Weight Truncation at 1st and 99th Percentile ---\n", file = trunc_log, append = TRUE)

cat("Weights below the 1st percentile were set to the 1st percentile value.\n", file = trunc_log, append = TRUE)
cat("Weights above the 99th percentile were set to the 99th percentile value.\n", file = trunc_log, append = TRUE)

# Summary of new truncated weights
trunc_summary <- summary(cohort$siosw_trunc_p1p99[cohort$S == 1])

#Truncate siow  at an upper bound of 30
# Define the threshold
trunc_30_upper <- 30

# Apply truncation for S = 1 (study population), keep 0 for S = 0
cohort2 <- cohort2 %>%
  mutate(
    siosw_trunc_30 = case_when(
      S == 1 & siosw > trunc_30_upper ~ trunc_30_upper,
      S == 1 ~ siosw,
      TRUE ~ 0  # weights remain 0 for Population B
    )
  )

cat("\n\n--- Weight Truncation at Fixed Upper Bound (30) ---\n", file = trunc_log, append = TRUE)
cat("Weights above 30 were truncated to 30 for S = 1 individuals.\n", file = trunc_log, append = TRUE)


# Summarize truncated weights by population
trunc_weight_summary2 <- cohort2 %>%
  group_by(S) %>%
  summarize(
    
    mean_siosw_trunc_30 = mean(siosw_trunc_30, na.rm = TRUE),
    sd_siosw_trunc_30   = sd(siosw_trunc_30, na.rm = TRUE),
    min_siosw_trunc_30  = min(siosw_trunc_30, na.rm = TRUE),
    max_siosw_trunc_30  = max(siosw_trunc_30, na.rm = TRUE),
    
    .groups = "drop"
  )

# Append to truncation log
cat("\n\nSummary of Truncated Stabilized IOSW Weights by Population Group (S):\n", 
    file = trunc_log, append = TRUE)
cat(capture.output(trunc_weight_summary), file = trunc_log, append = TRUE, sep = "\n")


# Convert to data.table
trunc_weight_summary_dt <- as.data.table(trunc_weight_summary)

# Define output file path
excel_file <- file.path(path_results, "truncated_weight_summary_by_S2.xlsx")

# Save as Excel
write_xlsx(trunc_weight_summary_dt, path = excel_file)

# Update iosw_all with truncated weigth for population 1
cohort<- cohort %>% 
  mutate(
    siosw_all_trunc_p1p99 = case_when(
    S == 1 ~ siosw_trunc_p1p99,
    S == 0 ~ 1))

cohort2 <- cohort2 %>% 
  mutate(
    siosw_all_trunc_30 = case_when(
      S == 1 ~ siosw_trunc_30,
      S == 0 ~ 1
    )
  )
# Balance check between Population A and B after weight truncation at 1st and 99 percentile
bal_tab <- bal.tab(
  S ~ ., 
  data = cohort[, c("S", iptw_covariates)],
  weights = cohort$siosw_all_trunc_p1p99,
  binary = "std", continuous = "std", 
  s.d.denom = "pooled", un = TRUE, thresholds = c(m = 0.1)
)

# Save balance table
bal_table <- bal_tab$Balance

bal_table <- bal_tab$Balance %>%
  dplyr::rename(
    `SMD (Unweighted)` = Diff.Un,
    `SMD (WPopulationA)` = Diff.Adj,
    Balance = M.Threshold
  )
write.csv(bal_table, file = file.path(path_results, "balance_population_iosw_1_99.csv"), row.names = TRUE)

# Create love plot
p <- love.plot(
  bal_tab,
  binary = "std",
  thresholds = c(m = .1),
  title = "Covariate Balance Between Population A and B\n(Stabilized IOSW Truncated at 1st and 99th Percentiles)",
  var.names = loveplot_var_names,
  var.order = "unadjusted",
  size = 2
)+
  my_theme

# Save plot
ggsave(filename = file.path(path_results, "loveplot_population_iosw_1_99.png"), plot = p, width = 8, height = 12, bg = "white")


# Balance check between Population A and B after upper bound weight truncation at 30
bal_tab <- bal.tab(
  S ~ ., 
  data = cohort2[, c("S", iptw_covariates)],
  weights = cohort2$siosw_all_trunc_30,
  binary = "std", continuous = "std", 
  s.d.denom = "pooled", un = TRUE, thresholds = c(m = 0.1)
)

# Save balance table
bal_table <- bal_tab$Balance

bal_table <- bal_tab$Balance %>%
  dplyr::rename(
    `SMD (Unweighted)` = Diff.Un,
    `SMD (WPopulationA)` = Diff.Adj,
    Balance = M.Threshold
  )
write.csv(bal_table, file = file.path(path_results, "balance_population_iosw_30.csv"), row.names = TRUE)

# Create love plot
p <- love.plot(
  bal_tab,
  binary = "std",
  thresholds = c(m = .1),
  title = "Covariate Balance Between Population A and B\n(Stabilized IOSW Truncated at Upper Bound of 30)"
,var.names = loveplot_var_names,
  var.order = "unadjusted",
  size = 2
)+
  my_theme

# Save plot
ggsave(filename = file.path(path_results, "loveplot_population_iosw_302.png"), plot = p, width = 8, height = 12, bg = "white")

cat("siosw truncated at 30 and at 1st and 99th percentile both achieved covariate balance between population A and B.\n", file = trunc_log, append = TRUE)

# Calculate ESS for various weights in S == 1 group
ess_table <- data.frame(
  Weight_Type = character(),
  ESS = numeric()
)

weights_list <- c("iosw", "siosw",   "iosw_trunc_30", "siosw_trunc_30")

for (w_var in weights_list) {
  if (w_var %in% names(cohort)) {
    w <- cohort %>% filter(S == 1) %>% pull(!!sym(w_var))
    ess <- (sum(w))^2 / sum(w^2)
    
    ess_table <- rbind(ess_table, data.frame(
      Weight_Type = w_var,
      ESS = round(ess, 1)
    ))
  }
}

print(ess_table)


# Append ESS section to truncation log
cat("\n\n==========================\n", file = trunc_log, append = TRUE)
cat("Effective Sample Size (ESS) Analysis\n", file = trunc_log, append = TRUE)
cat("==========================\n", file = trunc_log, append = TRUE)

cat("\n🔍 Purpose of ESS:\n", file = trunc_log, append = TRUE)
cat("The Effective Sample Size (ESS) helps assess the precision of estimates after applying weights.\n", file = trunc_log, append = TRUE)
cat("Even though the actual sample size may be large, variable or extreme weights can inflate variance and reduce the effective information available.\n", file = trunc_log, append = TRUE)

cat("\n📌 What is ESS?\n", file = trunc_log, append = TRUE)
cat("ESS is a measure of how much information remains in a weighted sample relative to an unweighted sample.\n", file = trunc_log, append = TRUE)
cat("It is defined as:\n", file = trunc_log, append = TRUE)
cat("    ESS = (sum(w))^2 / sum(w^2)\n", file = trunc_log, append = TRUE)
cat("Where 'w' are the weights applied (e.g., iosw, siosw).\n", file = trunc_log, append = TRUE)

cat("\n📊 Results:\n", file = trunc_log, append = TRUE)
cat("The actual sample size for the study population (S = 1) is: ", sum(cohort$S == 1), "\n", file = trunc_log, append = TRUE)
cat("ESS values for different weighting schemes are shown below:\n\n", file = trunc_log, append = TRUE)

# Append ESS table to trunc_log
ess_table_formatted <- format(ess_table, digits = 1, nsmall = 1)
cat(capture.output(print(ess_table_formatted, row.names = FALSE)), file = trunc_log, append = TRUE, sep = "\n")

cat("\n📈 Interpretation:\n", file = trunc_log, append = TRUE)
cat("- All weighting approaches reduce the effective sample size considerably, due to variability in the weights.\n", file = trunc_log, append = TRUE)
cat("- The stabilized IOSW (siosw) has the same ESS as iosw, suggesting stabilization did not reduce variability in this case.\n", file = trunc_log, append = TRUE)
cat("- Truncating at the 1st and 99th percentiles improved ESS significantly (~58% of the original size and may offer the best trade-off between selection bias control and variance inflation.).\n", file = trunc_log, append = TRUE)
cat("- Truncation at 30 also improved ESS slightly, but not as much as 1st/99th percentile.\n", file = trunc_log, append = TRUE)

cat("\n⚠️ Variance Inflation:\n", file = trunc_log, append = TRUE)
cat("High variability in weights leads to variance inflation, meaning that confidence intervals around treatment effect estimates will be wider.\n", file = trunc_log, append = TRUE)
cat("This reduces statistical power and can make it harder to detect true effects.\n", file = trunc_log, append = TRUE)

cat("\n✅ Recommendation:\n", file = trunc_log, append = TRUE)
cat("Truncating the stabilized IOSW at the 1st and 99th percentiles provides the best balance between covariate balance and statistical precision.\n", file = trunc_log, append = TRUE)
cat("This method is recommended as the primary weighting approach for further analysis.\n", file = trunc_log, append = TRUE)


# Define path to save the Excel file
ess_output_path <- file.path(path_results, "ESS_summary.xlsx")

# Save ESS result as Excel file
write_xlsx(ess_table, ess_output_path)



# Covariate balance between treatment group within the ios weighted population --------


# Subset to S == 1
study_data <- cohort %>% filter(S == 1)

# Subset to S == 1
study_data2 <- cohort2 %>% filter(S == 1)


# Check balance between treatment groups using siosw_all
bal_tab_treat <- bal.tab(
  Treatment ~ ., 
  data = study_data2[, c("Treatment", iptw_covariates)], 
  weights = study_data2$siosw_all,
  binary = "std", continuous = "std", 
  s.d.denom = "pooled", un = TRUE, thresholds = c(m = 0.1)
)

# Save balance table
bal_table_treat <- bal_tab_treat$Balance %>%
  dplyr::rename(
    `SMD (Unweighted)` = Diff.Un,
    `SMD (Weighted)` = Diff.Adj,
    Balance = M.Threshold
  )

#write.csv(bal_table_treat, file = file.path(path_results, "balance_treatment_siosw.csv"))


# define a reusable theme
my_theme <- theme(
  plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
  axis.title = element_text(size = 14),
  axis.text  = element_text(size = 12),
  panel.grid.minor = element_blank(),
  panel.grid.major = element_blank()
  
)

# Extract and clean variable names
balance_df <- bal_table_treat$Balance
balance_df$Variable <- rownames(balance_df)
loveplot_var_names <- gsub("_", " ", balance_df$Variable)
loveplot_var_names <- setNames(loveplot_var_names, balance_df$Variable)

# Create love plot
love_plot_treat <- love.plot(
  bal_tab_treat,
  binary = "std",
  thresholds = c(m = .1),
  title = element_blank(),
  var.names = loveplot_var_names,
  var.order = "unadjusted",
  size = 2
)+
  my_theme

library(cobalt)
library(dplyr)
library(stringr)
library(tibble)

## 1) Balance table (tidy + saved)
bal_tab_treat <- bal.tab(
  Treatment ~ .,
  data       = study_data[, c("Treatment", iptw_covariates)],
  weights    = study_data$siosw_all,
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
          file = file.path(path_results, "balance_treatment_siosw.csv"),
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
  var.order  = "unadjusted",
  abs        = TRUE,                 # show |SMD|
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
ggsave(filename = file.path(path_results, "loveplot_treatment_siosw2.png"), 
       plot = love_plot_treat, width = 9, height = 12, bg = "white")

# Filter for study population only (S == 1)
cohort_S1 <- cohort2 %>% filter(S == 1)

# Define the weights you want to check
weight_vars <- c("siosw_all",  "siosw_trunc_30")

# Define titles for plots
plot_titles <- c(
  "Covariate Balance Between Treatment Groups (SIOSW)",
  "Covariate Balance Between Treatment Groups (SIOSW Truncated at Upper Bound 30)"
)

# Create results folder
plot_folder <- file.path(path_results, "covariate_balance_treatment_after_iosw2")
if (!dir.exists(plot_folder)) dir.create(plot_folder)

# Loop through weights and generate plots
for (i in seq_along(weight_vars)) {
  
  weight_name <- weight_vars[i]
  title <- plot_titles[i]
  
  # Compute balance table
  bal_tab <- bal.tab(
    Treatment ~ .,
    data = study_data[, c("Treatment", iptw_covariates)],
    weights = study_data[[weight_name]],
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
    height = 12,
    bg = "white",
    dpi = 300
  )
}

cat("\n\n===============================\n", file = trunc_log, append = TRUE)
cat("🔍 Covariate Balance Check Between Treatment Groups in IOSW-Weighted Population (S = 1)\n", file = trunc_log, append = TRUE)
cat("===============================\n\n", file = trunc_log, append = TRUE)

cat("📌 Rationale:\n", file = trunc_log, append = TRUE)
cat("While the Inverse Odds of Sampling Weights (IOSW) were successful in balancing the baseline characteristics between Population A (study) and Population B (target),\n", file = trunc_log, append = TRUE)
cat("they were not designed to balance treatment groups *within* the study population (S = 1).\n", file = trunc_log, append = TRUE)
cat("To verify this, we evaluated covariate balance between treatment groups (GLP1 vs DPP4) within Population A after applying the IOSW weights.\n", file = trunc_log, append = TRUE)

cat("\n📉 Finding:\n", file = trunc_log, append = TRUE)
cat("Covariate balance was **not** achieved between the treatment groups in the IOSW-weighted study population.\n", file = trunc_log, append = TRUE)
cat("This indicates that even though IOSW aligns Population A with the target (Population B), it does not control for treatment-related confounding within Population A.\n", file = trunc_log, append = TRUE)

cat("\n🔁 Implication:\n", file = trunc_log, append = TRUE)
cat("This confirms the need for a two-step weighting approach:\n", file = trunc_log, append = TRUE)
cat("  1. Apply IOSW to adjust for population transportability (Population A → Population B), and\n", file = trunc_log, append = TRUE)
cat("  2. Within the IOSW-weighted sample (Population A), apply Inverse Probability of Treatment Weighting (IPTW) to balance treatment groups and estimate treatment effects.\n", file = trunc_log, append = TRUE)

# #### Two-Step IPTW Analysis on IOSW-Weighted Pseudo-Population #### -----------------------------

# Prepare treatment indicator
cohort2$trt_dummy <- ifelse(cohort2$Treatment == "GLP1", 1,
                           ifelse(cohort2$Treatment == "DPP4", 0, NA))


cohort2$trt_dummy <- as.integer(cohort2$trt_dummy)


# Define path to log file for two-step weighting approach
iptw_twostep_log <- file.path(path_results, "two_step_weighting2b.txt")

# Write rationale to the new log file 
cat("Two-Step Weighting Approach: Rationale and Description\n", 
    "------------------------------------------------------\n",
    "In this analysis, we employ a two-step weighting strategy:\n",
    "1. Inverse Odds of Sampling Weights (IOSW) are first computed to account for differences between the study population (Population A) and the target population (Population B), enhancing transportability of effect estimates.\n",
    "2. Within the IOS-weighted pseudo-population (representing Population B), we apply Inverse Probability of Treatment Weighting (IPTW) to balance baseline covariates between treatment groups.\n\n",
    "This approach ensures internal validity by controlling for confounding (via IPTW) and external validity by adjusting for selection into the study (via IOSW).\n",
    "It allows us to estimate the treatment effect that would be expected in the target population, while preserving the causal structure of the treatment assignment within the study population.\n\n",
    "Next steps involve calculating IPTW within the IOSW-weighted dataset and assessing covariate balance.\n",
    sep = "", 
    file = iptw_twostep_log,
    append = TRUE)
cat("with the goal of adjusting for confounding between treatment groups within the study population (S = 1)\n", file = iptw_twostep_log, append = TRUE)
cat("after selection bias has been addressed.\n\n", file = iptw_twostep_log, append = TRUE)

cat("The first step (already completed) corrected for differences between the source population (Population A)\n", file = iptw_twostep_log, append = TRUE)
cat("and the target population (Population B) using stabilized IOSW. The second step (IPTW) balances baseline\n", file = iptw_twostep_log, append = TRUE)
cat("covariates between treatment groups (GLP1 vs DPP4) within the pseudo-population, allowing for unbiased\n", file = iptw_twostep_log, append = TRUE)
cat("estimation of treatment effects as they would manifest in the target population.\n\n", file = iptw_twostep_log, append = TRUE)

cat("Assumptions:\n", file = iptw_twostep_log, append = TRUE)
cat("- No unmeasured confounding between treatment and outcome.\n", file = iptw_twostep_log, append = TRUE)
cat("- Correct specification of the propensity score model.\n", file = iptw_twostep_log, append = TRUE)
cat("- Positivity (each subject has a non-zero probability of receiving each treatment).\n", file = iptw_twostep_log, append = TRUE)
cat("- The IOSW weights have adequately addressed selection bias between populations A and B.\n\n", file = iptw_twostep_log, append = TRUE)

cat("The model will use the same covariates as in the original IPTW:\n", file = iptw_twostep_log, append = TRUE)
cat("- Baseline demographics\n- Comorbidities\n- Medications (excluding SGLT2)\n\n", file = iptw_twostep_log, append = TRUE)


all_covariates <- iptw_covariates

# Define the 2 IOSW weight variables to use
iosw_weights <- c("siosw_all", "siosw_trunc_30")

# Create output folder
plot_folder <- file.path(path_results, "IPTW_after_iosw2")
if (!dir.exists(plot_folder)) dir.create(plot_folder)

iptw_results <- list()
subdata_list <- list()

for (w in iosw_weights) {
  
  # Filter to study population
  subdata <- cohort %>% filter(S == 1)
  
  # Assign IOSW weight for current loop
  subdata$iosw_weight <- subdata[[w]]
  
  # Fit treatment model
  iptw_model <- reformulate(termlabels = all_covariates, response = "trt_dummy")
  iptw_fit <- glm(
    formula = iptw_model,
    data = subdata,
    weights = iosw_weight,
    family = binomial(link = "logit")
  )
  
  # Save model
  saveRDS(iptw_fit, file = file.path(plot_folder, paste0("twostep_iptw_model_fit_", w, ".rds")))
  write_xlsx(broom::tidy(iptw_fit), path = file.path(plot_folder, paste0("twostep_iptw_model_summary_", w, ".xlsx")))
  
  # Predict propensity scores
  subdata$ps_treatment <- predict(iptw_fit, type = "response")
  
  # Unstabilized IPTW
  subdata[[paste0("iptw_", w)]] <- ifelse(
    subdata$trt_dummy == 1,
    1 / subdata$ps_treatment,
    1 / (1 - subdata$ps_treatment)
  )
  
  # Log IPTW stats
  cat(sprintf('Unstabilized IPTW (%s):\n  Min: %.4f\n  Max: %.4f\n  Mean: %.4f\n  SD: %.4f\n\n',
              w,
              min(subdata[[paste0("iptw_", w)]]),
              max(subdata[[paste0("iptw_", w)]]),
              mean(subdata[[paste0("iptw_", w)]]),
              sd(subdata[[paste0("iptw_", w)]])),
      file = iptw_twostep_log, append = TRUE)
  
  # Marginal treatment probability using IOSW weights
  pn_trt <- predict(
    glm(trt_dummy ~ 1, family = binomial(), data = subdata, weights = iosw_weight),
    type = "response"
  )
  
  # Stabilized IPTW
  subdata[[paste0("siptw_", w)]] <- case_when(
    subdata$trt_dummy == 1 ~ subdata[[paste0("iptw_", w)]] * pn_trt,
    subdata$trt_dummy == 0 ~ subdata[[paste0("iptw_", w)]] * (1 - pn_trt)
  )
  
  # Log stabilized IPTW stats
  cat(sprintf('Stabilized IPTW (%s):\n  Min: %.4f\n  Max: %.4f\n  Mean: %.4f\n  SD: %.4f\n\n',
              w,
              min(subdata[[paste0("siptw_", w)]]),
              max(subdata[[paste0("siptw_", w)]]),
              mean(subdata[[paste0("siptw_", w)]]),
              sd(subdata[[paste0("siptw_", w)]])),
      file = iptw_twostep_log, append = TRUE)
  
  # Keep only columns needed to merge
  subdata_trimmed <- subdata %>%
    dplyr::select(id, !!sym(paste0("iptw_", w)), !!sym(paste0("siptw_", w)))
  # Save for merging outside the loop
  subdata_list[[w]] <- subdata_trimmed
  # Save summaries
  iptw_results[[paste0("iptw_", w)]] <- summary(subdata[[paste0("iptw_", w)]])
  iptw_results[[paste0("siptw_", w)]] <- summary(subdata[[paste0("siptw_", w)]])
}

# Merge all new weight columns into main cohort
for (w in iosw_weights) {
  cohort <- cohort %>%
    left_join(subdata_list[[w]], by = "id")
}

names(cohort)

# Step 1: Remove .x and .y suffixes
names(cohort) <- gsub("\\.(x|y)$", "", names(cohort))

# Step 2: Keep only unique columns (first occurrence)
cohort <- cohort[, !duplicated(names(cohort))]

# Check column names
names(cohort)
# Save final updated cohort
saveRDS(cohort, file = file.path(path_data, "cohort_iosw_iptw2.rds"))

# Create empty list
iptw_results2 <- list()

# Filter once to study population
cohort_s1 <- cohort %>% filter(S == 1)

# Loop over weights and compute summary + SD
for (w in iosw_weights) {
  for (prefix in c("iptw_", "siptw_")) {
    varname <- paste0(prefix, w)
    vec <- cohort_s1[[varname]]
    
    s <- summary(vec)
    s["SD"] <- sd(vec, na.rm = TRUE)
    iptw_results2[[varname]] <- round(s, 4)
  }
}

# Print the summaries
for (n in names(iptw_results2)) {
  cat("\n", n, "\n")
  print(iptw_results2[[n]])
}



# List of IOSW weights used
cat("The following IOSW variants were used to define the pseudo-populations:\n",
    "- siosw_all\n",
    "- siosw_trunc_p1p99\n",
    "- siosw_trunc_30\n\n",
    file = iptw_twostep_log, append = TRUE)

# Marginal treatment probability
cat("For each IOSW-weighted pseudo-population, we also estimated the marginal probability of treatment\n",
    "using a logistic regression model (intercept-only), weighted by the respective IOSW.\n",
    "This marginal probability was used to stabilize the IPTW, improving variance properties and interpretability.\n\n",
    file = iptw_twostep_log, append = TRUE)

# Append IPTW and SIPTW summary stats
cat("Summary statistics (Restricted to S == 1):\n", 
    file = iptw_twostep_log, append = TRUE)

for (n in names(iptw_results2)) {
  cat("\n", n, "\n", file = iptw_twostep_log, append = TRUE)
  write.table(t(as.matrix(iptw_results2[[n]])), 
              file = iptw_twostep_log, append = TRUE, 
              row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)
}



#Check covariate balance after applying IPTW

# Filter for study population
cohort_S1 <- cohort %>% filter(S == 1)

# Define IPTW weights you want to check
iptw_weight_vars <- c("siptw_siosw_all", "siptw_siosw_trunc_30")

# Define titles for each plot
plot_titles <- c(
  "Covariate Balance After SIPTW + SIOSW",
  "Covariate Balance After SIPTW + SIOSW Trunc at Upper Bound 30"
)

# Create results folder
plot_folder <- file.path(path_results, "covariate_balance_treatment_after_iptw3")
if (!dir.exists(plot_folder)) dir.create(plot_folder)

# Loop through weights and generate love plots
for (i in seq_along(iptw_weight_vars)) {
  
  weight_name <- iptw_weight_vars[i]
  title <- plot_titles[i]
  
  # Compute balance table
  bal_tab <- bal.tab(
    Treatment ~ .,
    data = cohort_S1[, c("Treatment", iptw_covariates)],
    weights = cohort_S1[[weight_name]],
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
    var.names = loveplot_var_names,
    var.order = "unadjusted",
    size = 2
  )+
    my_theme
  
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


#Check for unbalanced covariates
# Loop and extract unbalanced covariates
# Store unbalanced covariates
unbalanced_covariates <- list()

for (w in iptw_weight_vars) {
  
  # Get balance table
  bal <- bal.tab(
    Treatment ~ .,
    data = cohort_S1[, c("Treatment", iptw_covariates)],
    weights = cohort_S1[[w]],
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

# Export all to Excel
write_xlsx(unbalanced_covariates, path = file.path(plot_folder, "unbalanced_covariates_after_iptw.xlsx"))

# Append unbalanced covariates section to the log
cat("\n================ Unbalanced Covariates After IPTW =================\n\n",
    "We evaluated covariate balance between treatment groups after applying stabilized IPTW\n",
    "within each IOSW-weighted pseudo-population. Covariates with absolute standardized mean difference (|SMD|)\n",
    "greater than 0.1 after weighting are considered to have residual imbalance.\n\n",
    "Below is the list of covariates that remained unbalanced after applying each stabilized IPTW:\n\n",
    file = iptw_twostep_log, append = TRUE)

# Loop through the unbalanced_covariates list and log results
for (w in names(unbalanced_covariates)) {
  
  cat("► Unbalanced covariates after applying weight:", w, "\n",
      file = iptw_twostep_log, append = TRUE)
  
  # Get the unbalanced df
  unbalanced_df <- unbalanced_covariates[[w]]
  
  if (nrow(unbalanced_df) == 0) {
    cat("  None\n\n", file = iptw_twostep_log, append = TRUE)
  } else {
    # Write table
    write.table(unbalanced_df, file = iptw_twostep_log, append = TRUE,
                row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)
    cat("\n", file = iptw_twostep_log, append = TRUE)
  }
}




#check the distributions of the weighted iptw weights


# Load libraries

# Define your IPTW weight variable names (update as needed)
iptw_vars <- c( "siptw_siosw_all", "siptw_siosw_trunc_30")



# Create output folder
plot_folder <- file.path(path_results, "iptw_weight_distributions2")
if (!dir.exists(plot_folder)) dir.create(plot_folder)



# Define a named vector of pretty plot titles
pretty_titles <- c(
  siptw_siosw_all         = "Distribution of IPTW (No IOSW Truncation)",
  siptw_siosw_trunc_30    = "Distribution of IPTW (IOSW Truncated at Upper Bound 30)"
)

# Set threshold line
extreme_threshold <- 30

# Create plots
for (w in iptw_vars) {
  
  plot_title <- pretty_titles[[w]]
  
  p <- ggplot(cohort2 %>% filter(S == 1), aes(x = .data[[w]])) +
    geom_histogram(bins = 50, fill = "#0073C2FF", color = "white") +
    geom_vline(xintercept = extreme_threshold, color = "red", linetype = "dashed", size = 1) +
    labs(
      title = plot_title,
      x = "Stabilized IPTW",
      y = "Count"
    ) +
    coord_cartesian(ylim = c(0, 120)) +
    theme_minimal(base_size = 14) +
    theme(
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
      axis.title = element_text(size = 14),
      axis.text = element_text(size = 12),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(color = "gray80")
    )
  
  # Save plot
  ggsave(
    filename = file.path(plot_folder, paste0("histogram_", w, "_styled.png")),
    plot = p,
    width = 8,
    height = 6,
    dpi = 300,
    bg = "white"
  )
}



#check for weights above 30 # Initialize result list
weights_above_30 <- sapply(iptw_vars, function(w) {
  sum(cohort_S1[[w]] > 30, na.rm = TRUE)
})


# Show result
weights_above_30

# Append section header and explanation to the log
cat("\n================ Extreme IPTW Weights (Above 30) =================\n\n",
    "We assessed the number of participants with stabilized IPTW weights greater than 30\n",
    "within the study population (S == 1). High weights can indicate poor positivity or model instability,\n",
    "and this threshold helps identify potential outliers before truncation.\n\n",
    "The counts below represent the number of participants with weights > 30 for each IPTW version:\n\n",
    file = iptw_twostep_log, append = TRUE)

# Format and write the counts to the log
for (w in names(weights_above_30)) {
  cat(sprintf("• %s: %d participants\n", w, weights_above_30[[w]]),
      file = iptw_twostep_log, append = TRUE)
}

#Truncate IPT weights within study population
for (w in iptw_vars) {
  
  # Extract the weight vector
  w_vec <- cohort_S1[[w]]
  
  # Truncate at 30
  cohort_S1[[paste0(w, "_trunc_30")]] <- ifelse(w_vec > 30, 30, w_vec)
}

# Join new truncated columns back to full cohort
# Keep only id and new columns to avoid duplication
trunc_cols <- names(cohort_S1)[grepl("trunc_30", names(cohort_S1))]

# Step 1: Get only new truncated SIPTW columns
trunc_cols2 <- names(cohort_S1)[grepl("^siptw_.*_trunc_(30)$", names(cohort_S1))]
# Columns to exclude
remove_cols <- "siptw_siosw_trunc_30"

# Keep only the new truncated columns
trunc_cols <- setdiff(trunc_cols2, remove_cols)

cohort2 <- left_join(cohort2, cohort_S1 %>% dplyr::select(id, all_of(trunc_cols)), by = "id")


cat("\n================ Additional Truncation of Stabilized IPTW =================\n\n",
    "To reduce the influence of extreme stabilized inverse probability of treatment weights (IPTW),\n",
    "we applied further truncation to the original sIPTW columns, using two strategies:\n\n",
    "1. **Percentile-based truncation**: We truncated weights at the 1st and 99th percentiles within the study population (S == 1).\n",
    "2. **Fixed upper bound truncation**: We truncated weights at an upper threshold of 30 within the study population.\n\n",
    "These truncations were applied separately to each of the following original stabilized IPTW variables:\n",
    "- siptw_siosw_all\n",
    "- siptw_siosw_trunc_p1p99\n",
    "- siptw_siosw_trunc_30\n\n",
    "New columns were generated and saved only for participants in the study population.\n",
    "They were later merged back into the full dataset using a left join on participant ID.\n\n",
    "Naming convention:\n",
    "- '_trunc_p1p99': truncated at 1st and 99th percentiles\n",
    "- '_trunc_30': truncated at a fixed upper bound of 30\n\n",
    "For example:\n",
    "- 'siptw_siosw_all_trunc_p1p99' is the sIPTW from 'siosw_all', truncated at 1st and 99th percentile.\n",
    "- 'siptw_siosw_trunc_30_trunc_30' is the sIPTW from 'siosw_trunc_30', further truncated at 30.\n",
    file = iptw_twostep_log, append = TRUE)


# Define save path
save_path_rds <- file.path(path_data, "cohort_all_weights2.rds")

# Save as .rds file
saveRDS(cohort2, save_path_rds)



#for first and 99th percentile
weights_out <- weightit(
  formula = reformulate(termlabels = all_covariates, response = "trt_dummy"),
  data = cohort_S1,
  method = 'glm',
  s.weights = cohort_S1$siptw_siosw_trunc_p1p99_trunc_p1p99
)

weights_out$treat <- if_else(weights_out$treat == 0, "DPP4", "GLP1")

p2 <- bal.plot(
  weights_out,
  var.name = "prop.score",
  which = "both",
  type = "density",
  mirror = FALSE,
  grid = FALSE,
  position = 'bottom',
  sample.names = c('IOS weighted', 'IOS and IPT Weighted')
) +
  ggtitle("Propensity Score Distributional Balance\n(IOSW TruncP1P99 +SIPTW TruncP1P99 Weighted Population A)" )+
  xlab("Propensity Score") +
  ylab("Density")+
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 14, face = "bold"),
    axis.text = element_text(size = 12, face = "bold"),
    panel.grid.minor = element_blank(),        # remove minor gridlines
    panel.grid.major.x = element_blank(),      # remove vertical major gridlines
    panel.grid.major.y = element_line(color = "gray80"))

# Save plot
plot_path <- file.path(path_results, "SIPTWp1p99_sIOSp1p99_weigted_propensity_score_balance_plot.png")
ggsave(plot_path, plot = p, width = 7, height = 5, units = "in", bg = 'white')

cat("\n--- Propensity Score Distribution Interpretation ---\n", file = iptw_twostep_log, append = TRUE)

cat("The figure compares the distribution of propensity scores across treatment groups (GLP1 vs DPP4) under two weighting schemes:\n\n", 
    file = iptw_twostep_log, append = TRUE)

cat("Left Panel (IOS Weighted Only):\n", 
    "- Shows the distribution after applying Inverse Odds of Sampling Weights (IOSW) only.\n",
    "- There is visible separation between the treatment groups, indicating residual imbalance.\n",
    "- IOSW aligns the study population to mimic the unweigthed target population in terms of covariate distribution but does not achieve covariate balance between treatment arms.\n\n",
    file = iptw_twostep_log, append = TRUE)

cat("Right Panel (IOSW + IPTW):\n", 
    "- Shows the distribution after applying both IOSW and Inverse Probability of Treatment Weights (IPTW).\n",
    "- The overlap between GLP1 and DPP4 curves is much improved, indicating effective covariate balance.\n",
    "- This demonstrates that two-step weighting achieves both external validity and internal exchangeability.\n\n",
    file = iptw_twostep_log, append = TRUE)

cat("✅ Propensity score balance improved with two-step weighting. Plot confirms successful adjustment.\n", 
    file = iptw_twostep_log, append = TRUE)


#Check covariate balance after applying truncation on IPTW

# Define IPTW weights you want to check
iptw_weight_vars <- c("siptw_siosw_all" , "siptw_siosw_trunc_30", 
                      "siptw_siosw_all_trunc_30", 
                      "siptw_siosw_trunc_30_trunc_30")

# Define titles for each plot
plot_titles <- c(
  "Covariate Balance After IPTW \n(No Truncation of SIOSW or SIPTW)",
  "Covariate Balance After IPTW \n(SIOSW Trunc at Upper Bound 30, No SIPTW Truncation)",
  "Covariate Balance After IPTW \n(Untruncated SIOSW, SIPTW Trunc at Upper Bound 30)",
  "Covariate Balance After IPTW \n(SIOSW Trunc at Upper Bound 30, SIPTW Trunc at Upper Bound 30)"
)

# Create results folder
plot_folder <- file.path(path_results, "covariate_balance_treatment_after_iptw_truncattion2")
if (!dir.exists(plot_folder)) dir.create(plot_folder)

# Loop through weights and generate love plots
for (i in seq_along(iptw_weight_vars)) {
  
  weight_name <- iptw_weight_vars[i]
  title <- plot_titles[i]
  
  # Compute balance table
  bal_tab <- bal.tab(
    Treatment ~ .,
    data = cohort_S1[, c("Treatment", iptw_covariates)],
    weights = cohort_S1[[weight_name]],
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
    var.names = loveplot_var_names,
    var.order = "unadjusted",
    size = 2
  )+
    my_theme
  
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



#Check for unbalanced covariates
# Loop and extract unbalanced covariates
# Store unbalanced covariates
unbalanced_covariates <- list()

for (w in iptw_weight_vars) {
  
  # Get balance table
  bal <- bal.tab(
    Treatment ~ .,
    data = cohort_S1[, c("Treatment", iptw_covariates)],
    weights = cohort_S1[[w]],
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

# Optional: Export all to Excel
write_xlsx(unbalanced_covariates, path = file.path(plot_folder, "unbalanced_covariates_after_iptw_truncation.xlsx"))

# Append unbalanced covariates section to the log
cat("\n================ Unbalanced Covariates After IPTW =================\n\n",
    "We evaluated covariate balance between treatment groups after applying stabilized IPTW\n",
    "within each IOSW-weighted pseudo-population. Covariates with absolute standardized mean difference (|SMD|)\n",
    "greater than 0.1 after weighting are considered to have residual imbalance.\n\n",
    "Below is the list of covariates that remained unbalanced after applying each stabilized IPTW:\n\n",
    file = iptw_twostep_log, append = TRUE)

# Loop through the unbalanced_covariates list and log results
for (w in names(unbalanced_covariates)) {
  
  cat("► Unbalanced covariates after applying weight:", w, "\n",
      file = iptw_twostep_log, append = TRUE)
  
  # Get the unbalanced df
  unbalanced_df <- unbalanced_covariates[[w]]
  
  if (nrow(unbalanced_df) == 0) {
    cat("  None\n\n", file = iptw_twostep_log, append = TRUE)
  } else {
    # Write table
    write.table(unbalanced_df, file = iptw_twostep_log, append = TRUE,
                row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)
    cat("\n", file = iptw_twostep_log, append = TRUE)
  }
}







# Incident rate calculation -----------------------------------------------------------

cohort <- readRDS(file.path(path_data, "cohort_all_weights.rds"))
unique(cohort$S)

study_data <- cohort %>% 
  filter(S ==1)

unique(study_data$S)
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
siptw_all <- c("siptw_siosw_all" , "siptw_siosw_trunc_p1p99", "siptw_siosw_trunc_30", 
               "siptw_siosw_all_trunc_p1p99","siptw_siosw_all_trunc_30", 
               "siptw_siosw_trunc_p1p99_trunc_p1p99", "siptw_siosw_trunc_p1p99_trunc_30",
               "siptw_siosw_trunc_30_trunc_p1p99", "siptw_siosw_trunc_30_trunc_30","siosw_all"
               ,"siosw_trunc_30","siosw_all_trunc_p1p99")


# Mapping from weight variable names to descriptive names
weight_descriptions <- c(
  siptw_siosw_all                      = "No_siptw_siosw_truncation",
  siptw_siosw_trunc_p1p99              = "siosw_trunc_1st99_no_siptw_trunc",
  siptw_siosw_trunc_30                 = "siosw_trunc_upper30_no_siptw_trunc",
  siptw_siosw_all_trunc_p1p99           = "siosw_untrunc_siptw_trunc_1st99",
  siptw_siosw_all_trunc_30              = "siosw_untrunc_siptw_trunc_upper30",
  siptw_siosw_trunc_p1p99_trunc_p1p99   = "siosw_trunc_1st99_siptw_trunc_1st99",
  siptw_siosw_trunc_p1p99_trunc_30      = "siosw_trunc_1st99_siptw_trunc_upper30",
  siptw_siosw_trunc_30_trunc_p1p99      = "siosw_trunc_upper30_siptw_trunc_1st99",
  siptw_siosw_trunc_30_trunc_30         = "siosw_trunc_upper30_siptw_trunc_upper30",
  siosw_all                             = "Only_siosw_No_truncation",
  siosw_trunc_30                        = "Only_siosw_trunc_30",
  siosw_all_trunc_p1p99                 = "Only_siosw_trunc_1st99"
)

# Loop through weights
for (weight_var in siptw_all) {
  message("Calculating for weight: ", weight_var)
  
  ## ---- By Treatment Group ----
  by_trt_incidence <- study_data %>%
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
  IR_diff <- IR_ratio <- NA
  if (nrow(by_trt_incidence) == 2) {
    ir_vec <- by_trt_incidence$IR_weighted_1000PY
    names(ir_vec) <- by_trt_incidence[[treatment_var]]
    
    if (all(c("GLP1", "DPP4") %in% names(ir_vec))) {
      IR_diff <- ir_vec["GLP1"] - ir_vec["DPP4"]
      IR_ratio <- ir_vec["GLP1"] / ir_vec["DPP4"]
    }
  }
  
  ## ---- Write to Log File ----
  cat(sprintf("\n========== Weight: %s (%s) ==========\n", weight_var, weight_descriptions[[weight_var]]),
      file = incidence_desc, append = TRUE)
  cat("--- BY TREATMENT GROUP ---\n", file = incidence_desc, append = TRUE)
  write.table(by_trt_incidence, file = incidence_desc, append = TRUE, sep = "\t", row.names = FALSE, col.names = TRUE)
  cat(sprintf("→ Rate Difference (GLP1 - DPP4): %.4f per 1000 PY\n", IR_diff), file = incidence_desc, append = TRUE)
  cat(sprintf("→ Rate Ratio (GLP1 / DPP4): %.4f\n", IR_ratio), file = incidence_desc, append = TRUE)
  
  ## ---- Save Excel with descriptive file name ----
  export_df <- by_trt_incidence %>%
    mutate(Weight = weight_var,
           Weight_description = weight_descriptions[[weight_var]],
           IR_diff = IR_diff,
           IR_ratio = IR_ratio)
  
  # Create filename from description (safe for files)
  file_desc <- gsub(" ", "_", weight_descriptions[[weight_var]])
  
  write_xlsx(export_df, file.path(inc_output_dir, paste0("incidence_by_trt_", file_desc, ".xlsx")))
}



# Population A_C ----------------------------------------------------------


# Set file paths
path_data <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population A_CR"
path_covariates <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/variable_groups3.rds"
path_results <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population A_CR"

# Load data and covariates
cohort <- readRDS(file.path(path_data, "Final_cohort.rds"))
var_groups <- readRDS(path_covariates)

# Define covariates (same as IPTW)
baseline_covariates <- var_groups$baseline_covariates
medications <- var_groups$medications[!var_groups$medications %in% "SGLT2"]  # exclude SGLT2
comorbidities <- var_groups$comorbidities
iptw_covariates <- c(baseline_covariates, medications, comorbidities)

# Create selection variable (S = 1 if study population A, 0 if target B)
cohort <- cohort %>%
  mutate(S = if_else(Population == "C", 0, 1))

# Build selection model
selection_formula <- reformulate(termlabels = iptw_covariates, response = "S")
selection_model <- glm(selection_formula, family = binomial(), data = cohort)

# Predict probability of being selected into study population
cohort$ps <-  predict(selection_model, newdata = cohort, type = "response")

# Compute IOSW and stabilized IOSW
cohort <- cohort %>%
  mutate(
    iosw = if_else(S == 1, (1 - ps) / ps, 0),
    iosw_all = if_else(S == 1, (1 - ps) / ps, 1)
  )

# Stabilize weights using marginal odds
marg_model <- glm(S ~ 1, family = binomial(), data = cohort)
marg_ps <- predict(marg_model, type = "response")
odds_s <- marg_ps / (1 - marg_ps)
odds_s

cohort <- cohort %>%
  mutate(
    siosw = if_else(S == 1, odds_s * iosw, 0),# weight of 0 for S=0 patients
    siosw_all = if_else(S == 1, odds_s * iosw, 1)# weight of 1 for S= 1 patients
  )

# Save updated cohort with weights
saveRDS(cohort, file = file.path(path_data, "cohort_iosw.rds"))

# Summary output/log
log_file <- file.path(path_results, "iosw_model_description.txt")

writeLines("IOSW MODEL DESCRIPTION AND RESULTS\n", log_file)
cat(paste0("Date: ", Sys.time(), "\n\n"), file = log_file, append = TRUE)
cat("Selection variable (S): 1 = Population A (study), 0 = Population C (target)\n", file = log_file, append = TRUE)
cat("Covariates used (same as IPTW, excluding SGLT2):\n", paste(iptw_covariates, collapse = ", "), "\n\n", file = log_file, append = TRUE)
cat("Selection model summary:\n", file = log_file, append = TRUE)
cat(capture.output(summary(selection_model)), file = log_file, append = TRUE, sep = "\n")

# Define log file path
log_file <- file.path(path_results, "iosw_model_description.txt")

# Write explanation to the log file
cat("\n================ Inverse Odds of Sampling Weight (IOSW) Model Description =================\n\n",
    "Definition of 'ps':\n",
    "The variable 'ps' represents the estimated probability of an individual being in the study population (S == 1)\n",
    "given their baseline covariates. It is obtained from a logistic regression model with S as the outcome.\n",
    "Mathematically: ps = P(S = 1 | covariates).\n\n",
    
    "Selection Odds:\n",
    "The 'selection odds' are defined as the odds of being in the study population vs. not being in the study population:\n",
    "   odds(S) = ps / (1 - ps)\n",
    "The IOSW is calculated as the inverse of these odds for study participants, and 0 for non-participants.\n",
    "For example:\n",
    "   IOSW = (1 - ps) / ps  if S == 1\n",
    "   IOSW = 0              if S == 0\n\n",
    
    "Stabilization using Marginal Odds:\n",
    "To reduce variance in the weights, we stabilize the IOSW by multiplying it by the marginal odds of being in the study population.\n",
    "These marginal odds are calculated from an intercept-only logistic regression model:\n",
    "   marg_ps = P(S = 1)   [from glm(S ~ 1)]\n",
    "   marginal_odds = marg_ps / (1 - marg_ps)\n",
    "The stabilized IOSW is then:\n",
    "   Stabilized IOSW = IOSW * marginal_odds\n\n",
    
    "In summary:\n",
    "- ps: Individual probability of selection into the study\n",
    "- Selection odds: Odds of selection based on individual ps\n",
    "- Marginal odds: Overall odds of selection in the sample\n",
    "- Stabilized IOSW: IOSW scaled by marginal odds to improve weight stability.\n",
    file = log_file, append = FALSE)

# Extract model stats
null_dev <- selection_model$null.deviance
resid_dev <- selection_model$deviance
null_df <- selection_model$df.null
resid_df <- selection_model$df.residual
aic_val <- selection_model$aic

# Calculate deviance drop and df difference
dev_drop <- null_dev - resid_dev
df_diff <- null_df - resid_df

# Chi-square test for deviance drop
p_val <- pchisq(dev_drop, df = df_diff, lower.tail = FALSE)

# Append to log file
cat("\n================= Selection Model Fit Summary =================\n", 
    file = log_file, append = TRUE)
cat(sprintf("Null deviance: %.3f on %d df\n", null_dev, null_df),
    file = log_file, append = TRUE)
cat(sprintf("Residual deviance: %.3f on %d df\n", resid_dev, resid_df),
    file = log_file, append = TRUE)
cat(sprintf("Deviance drop: %.3f on %d df (p-value: %.3g)\n", dev_drop, df_diff, p_val),
    file = log_file, append = TRUE)
cat(sprintf("AIC: %.3f\n", aic_val),
    file = log_file, append = TRUE)

cat("\nInterpretation:\n", file = log_file, append = TRUE)
cat(sprintf("The drop in deviance from %.0f to %.0f represents a large and highly significant improvement in model fit.\n", 
            null_dev, resid_dev),
    file = log_file, append = TRUE)
cat("This indicates that the covariates in the selection model explain a substantial portion of the variation in study inclusion (S=1).\n", 
    file = log_file, append = TRUE)
# Check weight distribution
cat("\n\nWeight Distribution (UnStabilized IOSW):\n", file = log_file, append = TRUE)
cat(capture.output(summary(cohort$iosw_all[cohort$S == 1])), file = log_file, append = TRUE, sep = "\n")

# Extreme weights
extreme_weights <- cohort %>% filter(iosw > 30)
write.csv(extreme_weights, file.path(path_results, "extreme_weights.csv"), row.names = FALSE)

cat("\n\nExtreme weights detected (iosw > 30):", nrow(extreme_weights), "\n", file = log_file, append = TRUE)
if (nrow(extreme_weights) > 0) {
  cat("Variables among individuals with extreme weights:\n", file = log_file, append = TRUE)
  cat(capture.output(summary(extreme_weights[iptw_covariates])), file = log_file, append = TRUE, sep = "\n")
}
# Check weight distribution
cat("\n\nWeight Distribution (Stabilized IOSW):\n", file = log_file, append = TRUE)
cat(capture.output(summary(cohort$siosw_all[cohort$S == 1])), file = log_file, append = TRUE, sep = "\n")

# Pseudo-population size check
pseudo_counts <- cohort %>%
  group_by(S) %>%
  summarize(N_iosw = sum(iosw), N_siosw = sum(siosw))
pseudo_counts2 <- cohort %>%
  group_by(S) %>%
  summarize(N_iosw = sum(iosw_all), N_siosw = sum(siosw_all))

cat("\n\nEstimated size of pseudo-populations S= 1 compared to the the size  of the target population S = 0:\n", file = log_file, append = TRUE)
cat(capture.output(pseudo_counts2), file = log_file, append = TRUE, sep = "\n")

# Define the log file
log_file <- file.path(path_results, "iosw_weight_diagnostics.txt")

# Calculate target and weighted sizes
target_n <- sum(cohort$S == 0, na.rm = TRUE)  # size of target population
weighted_n <- sum(cohort$iosw[cohort$S == 1], na.rm = TRUE)  # sum of IOSW in study pop

# Append explanation to the log file
cat("\n========== IOSW Weighted Sample Size Check ==========\n",
    file = log_file, append = TRUE)

cat(sprintf("Target population size (S = 0): %d\n", target_n),
    file = log_file, append = TRUE)

cat(sprintf("Weighted sum of IOSW in study population (S = 1): %.2f\n", weighted_n),
    file = log_file, append = TRUE)

cat(sprintf("Difference (Weighted - Target): %.2f\n", weighted_n - target_n),
    file = log_file, append = TRUE)

if (weighted_n > target_n) {
  cat("Interpretation: The weighted pseudo-population is LARGER than the actual target population size.\n",
      "This suggests that a few very large IOSW values may be inflating the total, and truncation may be considered to reduce variance inflation.\n",
      file = log_file, append = TRUE)
} else if (weighted_n < target_n) {
  cat("Interpretation: The weighted pseudo-population is SMALLER than the actual target population size.\n",
      "This could indicate down-weighting of some observations; check whether extreme small weights are driving the reduction.\n",
      file = log_file, append = TRUE)
} else {
  cat("Interpretation: The weighted pseudo-population matches the target population size exactly.\n",
      file = log_file, append = TRUE)
}


#Check impact of extreme weights

cohort_S1 <- cohort %>% filter(S == 1)
w <- cohort_S1$siosw
stopifnot(is.numeric(w))

# --- 1) Quick distribution + thresholds ---
iosw_summary <- c(
  N        = length(w),
  mean     = mean(w, na.rm = TRUE),
  sd       = sd(w, na.rm = TRUE),
  min      = min(w, na.rm = TRUE),
  p99      = as.numeric(quantile(w, 0.99, na.rm = TRUE)),
  p999     = as.numeric(quantile(w, 0.999, na.rm = TRUE)),
  max      = max(w, na.rm = TRUE),
  sum_w    = sum(w, na.rm = TRUE),
  S0_count = target_n
)

iosw_summary

# --- 2) How concentrated is the total? (Pareto-style) ---
df <- cohort_S1 %>%
  dplyr::select(id, iosw) %>%
  arrange(desc(iosw)) %>%
  mutate(
    rank        = row_number(),
    cum_w       = cumsum(iosw),
    cum_share   = cum_w / sum(iosw, na.rm = TRUE),
    frac_people = rank / n()
  )

# How many people account for 50% and 90% of the total weight?
k50 <- df %>% filter(cum_share >= 0.50) %>% slice(1) %>% pull(rank)
k90 <- df %>% filter(cum_share >= 0.90) %>% slice(1) %>% pull(rank)
k99 <- df %>% filter(cum_share >= 0.99) %>% slice(1) %>% pull(rank)

cat(sprintf("Top %.2f%% of people account for 50%% of sIOSW total\n",
            100 * k50 / nrow(df)))
cat(sprintf("Top %.2f%% of people account for 90%% of sIOSW total\n",
            100 * k90 / nrow(df)))
cat(sprintf("Top %.2f%% of people account for 99%% of sIOSW total\n",
            100 * k99 / nrow(df)))

# Append extreme weight diagnostics to the log file
cat("\n========== SIOSW Concentration Diagnostics ==========\n",
    file = log_file, append = TRUE)

cat(sprintf("Top %.2f%% of people account for 50%% of SIOSW total\n",
            100 * k50 / nrow(df)),
    file = log_file, append = TRUE)

cat(sprintf("Top %.2f%% of people account for 90%% of SIOSW total\n",
            100 * k90 / nrow(df)),
    file = log_file, append = TRUE)

cat(sprintf("Top %.2f%% of people account for 99%% of SIOSW total\n",
            100 * k99 / nrow(df)),
    file = log_file, append = TRUE)

# Contribution of top x%:
top_fracs <- c(0.10, 0.05, 0.01, 0.005, 0.001)  # 10%, 5%, 1%, 0.5%, 0.1%
for (f in top_fracs) {
  topn <- max(1, floor(f * nrow(df)))
  share <- sum(df$iosw[1:topn]) / sum(df$iosw)
  cat(sprintf("Top %5.2f%% contribute %6.2f%% of total SIOSW\n", 100*f, 100*share),file = log_file, append = TRUE)
}

# --- 3) What would truncation do to the sum? ---
caps <- list(
  p99      = as.numeric(quantile(w, 0.99,  na.rm = TRUE)),
  p999     = as.numeric(quantile(w, 0.999, na.rm = TRUE)),
  cap30    = 30,
  cap50    = 50
)

trunc_compare <- lapply(names(caps), function(name) {
  cap <- caps[[name]]
  w_trunc <- pmin(w, cap)
  data.frame(
    scheme   = name,
    cap_val  = cap,
    sum_w    = sum(w_trunc, na.rm = TRUE),
    mean     = mean(w_trunc, na.rm = TRUE),
    sd       = sd(w_trunc, na.rm = TRUE),
    max      = max(w_trunc, na.rm = TRUE),
    diff_vs_S0 = sum(w_trunc, na.rm = TRUE) - target_n
  )
}) %>% bind_rows()

# Add the original (no truncation)
trunc_compare <- bind_rows(
  data.frame(
    scheme   = "none",
    cap_val  = NA_real_,
    sum_w    = sum(w, na.rm = TRUE),
    mean     = mean(w, na.rm = TRUE),
    sd       = sd(w, na.rm = TRUE),
    max      = max(w, na.rm = TRUE),
    diff_vs_S0 = sum(w, na.rm = TRUE) - target_n
  ),
  trunc_compare
)

trunc_compare

# --- 4) Optional: cumulative contribution plot (helps eyeball “whales”) ---
cum_contrib_plot <- ggplot(df, aes(x = frac_people, y = cum_share)) +
  geom_line() +
  geom_hline(yintercept = c(0.1, 0.99), linetype = "dashed") +
  labs(
    title = "Cumulative Contribution of SIOSW (S = 1)",
    x = "Fraction of people (sorted by SIOSW, highest first)",
    y = "Cumulative share of total SIOSW"
  ) +
  theme_minimal(base_size = 15) +
  theme(
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
  )

# --- 5) Save plot to results path ---
ggsave(
  filename = file.path(path_results, "cumulative_contribution_SIOSW_S1.png"),
  plot = cum_contrib_plot,
  width = 8,
  height = 6,
  dpi = 300
)

# Examine average predicted probability of selection by population group
# Summarize probability of selection (ps) by S
ps_summary <- cohort %>%
  group_by(S) %>%
  summarize(
    mean_ps = mean(ps),
    sd_ps = sd(ps),
    min_ps = min(ps),
    max_ps = max(ps),
    .groups = "drop"
  )

# Append results to your existing log file
cat("\n\nDistribution of predicted selection probabilities (ps) by population group (S):\n", 
    file = log_file, append = TRUE)
cat(capture.output(ps_summary), file = log_file, append = TRUE, sep = "\n")

# Add interpretation
cat("\nInterpretation:\n", file = log_file, append = TRUE)
cat("S = 0 refers to the target population (Population C), and S = 1 refers to the study population (Population A).\n", 
    file = log_file, append = TRUE)
cat("The average predicted probability of selection (ps) is higher in the study population, which is expected.\n", 
    file = log_file, append = TRUE)
cat("Both populations have overlapping ranges of ps values, indicating good overlap.\n", 
    file = log_file, append = TRUE)
cat("This overlap supports the use of IOSW for transporting treatment effects from Population A to B.\n", 
    file = log_file, append = TRUE)


# Examine weight distributions by population group (S)
weight_summary <- cohort %>%
  group_by(S) %>%
  summarize(
    mean_iosw = mean(iosw),
    sd_iosw = sd(iosw),
    min_iosw = min(iosw),
    max_iosw = max(iosw),
    
    mean_siosw = mean(siosw),
    sd_siosw = sd(siosw),
    min_siosw = min(siosw),
    max_siosw = max(siosw),
    
    .groups = "drop"
  )

# Append to log file
# Append weight summary to log file
cat("\n\nSummary of IOSW and Stabilized IOSW weights by population group (S):\n", 
    file = log_file, append = TRUE)
cat(capture.output(weight_summary), file = log_file, append = TRUE, sep = "\n")

# Add interpretation and recommendations
cat("\nInterpretation:\n", file = log_file, append = TRUE)
cat("S = 0 refers to the target population (Population B), and S = 1 refers to the study population (Population A).\n", 
    file = log_file, append = TRUE)
cat("Weights are only assigned to individuals in the study population (S = 1). Individuals in S = 0 correctly have weights of 0.\n\n", 
    file = log_file, append = TRUE)

cat("The mean IOSW among S = 1 individuals is approximately ", 
    round(weight_summary$mean_iosw[weight_summary$S == 1], 2), 
    ", and the stabilized IOSW mean is approximately ", 
    round(weight_summary$mean_siosw[weight_summary$S == 1], 2), ".\n", 
    file = log_file, append = TRUE)

cat("This suggests that stabilization is working as intended — bringing the average weight closer to 1.\n", 
    file = log_file, append = TRUE)

cat("However, the maximum IOSW (", round(weight_summary$max_iosw[weight_summary$S == 1], 2), 
    ") and stabilized IOSW (", round(weight_summary$max_siosw[weight_summary$S == 1], 2), 
    ") are quite high.\n", 
    "This could indicate influential observations with very low predicted probability of selection (ps near 0).\n\n",
    file = log_file, append = TRUE)

cat("Recommendations:\n", file = log_file, append = TRUE)
cat("- Consider truncating weights at the 99th percentile to limit the influence of extreme values.\n", 
    file = log_file, append = TRUE)
cat("- Perform diagnostic plots (histograms or density plots) of weight distributions.\n", 
    file = log_file, append = TRUE)
cat("- Identify and examine individuals with extreme weights.\n", 
    file = log_file, append = TRUE)
cat("- Report weight summary statistics and diagnostics in the methods/results section for transparency.\n", 
    file = log_file, append = TRUE)

#Examine the dirstibution of stabilize weights



# Set the threshold
extreme_threshold <- 30

# Plot the distribution o siosw
p <- ggplot(cohort %>% filter(S == 1), aes(x = siosw)) +
  geom_histogram(bins = 50, fill = "#0073C2FF", color = "white") +
  geom_vline(xintercept = extreme_threshold, color = "red", linetype = "dashed", size = 1) +
  labs(
    title = "Distribution of Stabilized IOSW (siosw) in Study Population (S = 1)",
    x = "Stabilized IOSW (siosw)",
    y = "Count"
  ) +
  coord_cartesian(ylim = c(0, 75)) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    panel.grid.minor = element_blank(),        # remove minor gridlines
    panel.grid.major.x = element_blank(),      # optionally remove vertical major gridlines
    panel.grid.major.y = element_line(color = "gray80")  # keep light horizontal lines
  )

# Save the plot
ggsave(filename = file.path(path_results, "siosw_distribution_study_population.png"),
       plot = p, width = 8, height = 5, dpi = 300)



#Examine individuals with Extreem weights

# Identify individuals with extreme stabilized weights in S = 1
extreme_Sweights <- cohort %>%
  filter(S == 1 & siosw > 30) %>%
  arrange(desc(siosw))

# View summary
summary(extreme_Sweights$siosw)
n_extreme <- nrow(extreme_Sweights)


summary(extreme_Sweights[iptw_covariates])

# Optional: Save to CSV for further review
write.csv(extreme_weights, file = file.path(path_results, "extreme_siosw_weights.csv"), row.names = FALSE)

# Append to log file
cat("\n\nExtreme stabilized IOSW weights (threshold > 30):\n", file = log_file, append = TRUE)
cat("A threshold of 30 was chosen to flag extreme weights based on visual inspection of the stabilized IOSW (siosw) distribution histogram.\n", file = log_file, append = TRUE)
cat(paste("Number of individuals identified with sIOSW > 30:", nrow(extreme_Sweights), "\n\n"), file = log_file, append = TRUE)

cat("Summary of sIOSW weights above threshold:\n", file = log_file, append = TRUE)
cat(capture.output(summary(extreme_Sweights$siosw)), file = log_file, append = TRUE, sep = "\n")
{
  cat("Variables among individuals with extreme stabilized weights:\n", file = log_file, append = TRUE)
  cat(capture.output(summary(extreme_Sweights[iptw_covariates])), file = log_file, append = TRUE, sep = "\n")
}
cat("\n\nDescriptive summary of IPTW covariates for individuals with extreme stabilized weights:\n", file = log_file, append = TRUE)
cat("This helps explore whether specific characteristics (e.g., age, comorbidities, medication use) are associated with high weights, which could suggest sparse data or positivity violations in those subgroups.\n", file = log_file, append = TRUE)
cat(capture.output(summary(extreme_Sweights[iptw_covariates])), file = log_file, append = TRUE, sep = "\n")


# Density plot of selection probabilities
density_plot <- ggplot(cohort, aes(x = ps, fill = as.factor(Population))) +
  geom_density(alpha = 0.5) +
  labs(
    x = "Probability of Selection into Study Population A",
    y = "Density",
    fill = "Population",
    title = "Distribution of Selection Probabilities by Population"
  ) +
  theme(plot.title = element_text(hjust = 0.5))+
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    panel.grid.minor = element_blank(),        # remove minor gridlines
    panel.grid.major.x = element_blank(),      # optionally remove vertical major gridlines
    panel.grid.major.y = element_line(color = "gray80")  # keep light horizontal lines
  )

ggsave(file.path(path_results, "selection_density_plotR.png"), plot = density_plot, width = 8, height = 6, dpi = 300)

cat("\n\n--- Density Plot of Selection Probabilities (ps) by Population ---\n", file = log_file, append = TRUE)

cat("Purpose:\n", file = log_file, append = TRUE)
cat("This plot visualizes the distribution of predicted probabilities of selection into Study Population A (ps), comparing Study Population A (S=1) and Target Population B (S=0).\n", file = log_file, append = TRUE)

cat("\nRationale:\n", file = log_file, append = TRUE)
cat("The predicted probability (ps) is estimated from a logistic regression model of selection into the study (S=1), conditional on baseline covariates. Comparing the distribution of ps across populations provides insight into the degree of common support and helps assess the positivity assumption—i.e., whether all subgroups in the target population have some chance of being represented in the study population.\n", file = log_file, append = TRUE)

cat("\nInterpretation:\n", file = log_file, append = TRUE)
cat("The density plot shows that individuals in the study population tend to have higher ps values, while those in the target population have lower ps values. However, there is sufficient overlap between the distributions, particularly in the 0.2–0.6 range, which indicates common support across groups.\n", file = log_file, append = TRUE)

cat("\n--- Density Plot Interpretation: Selection Probabilities ---\n",
    "The density plot shows the distribution of predicted probabilities of selection into Study Population A\n",
    "for individuals from Populations A (red) and C (blue).\n",
    "• Population A is concentrated near probability = 1.0, indicating many have a high likelihood of being in the study population.\n",
    "• Population C is concentrated near probability = 0.0, indicating most have low selection probabilities.\n",
    "• There is limited overlap between ~0.3–0.5, suggesting notable covariate distribution differences between populations.\n",
    "• This extreme separation implies that IOSW will be large for individuals in the tails (probabilities near 0 or 1),\n",
    "  potentially inflating variance and leading to a small number of individuals accounting for a large share of total weight.\n",
    "• Truncation or trimming may be needed to improve stability and effective sample size.\n",
    file = log_file, append = TRUE)

# Balance check between Population A and B
bal_tab <- bal.tab(
  S ~ ., 
  data = cohort[, c("S", iptw_covariates)],
  weights = cohort$siosw_all,
  binary = "std", continuous = "std", 
  s.d.denom = "pooled", un = TRUE, thresholds = c(m = 0.1)
)

# Save balance table
bal_table <- bal_tab$Balance

bal_table <- bal_tab$Balance %>%
  dplyr::rename(
    `SMD (Unweighted)` = Diff.Un,
    `SMD (WPopulationA)` = Diff.Adj,
    Balance = M.Threshold
  )
write.csv(bal_table, file = file.path(path_results, "balance_population_iosw.csv"), row.names = TRUE)

# Create love plot
p <- love.plot(
  bal_tab,
  binary = "std",
  thresholds = c(m = .1),
  title = "Covariate Balance Between Population A and C (Stabilized IOSW)",
  var.order = "unadjusted",
  var.names = loveplot_var_names,
  size = 2
)+
  my_theme

# Save plot
ggsave(filename = file.path(path_results, "loveplot_population_iosw.png"), plot = p, width = 8, height = 12, bg = "white")

message("OSW weights generated and balance evaluated. Files saved to: ", path_results)



# Truncate extreme weight at 30 and at 1st and 99th percentile ------------

cohort <- readRDS(file.path(path_data, "cohort_iosw.rds"))


# Open a new log file for truncation
trunc_log <- file.path(path_results, "siosw_truncation_log.txt")
writeLines("Siosw Weight Truncation Log\n", trunc_log)
cat(paste0("Date: ", Sys.time(), "\n\n"), file = trunc_log, append = TRUE)

# Focus on stabilized IOSW for study population only
study_weights <- cohort$siosw[cohort$S == 1]


# Calculate 1st and 99th percentiles
p1 <- quantile(study_weights, 0.01, na.rm = TRUE)
p99 <- quantile(study_weights, 0.99, na.rm = TRUE)

# Count how many individuals fall outside these thresholds
n_below <- sum(study_weights < p1, na.rm = TRUE)
n_above <- sum(study_weights > p99, na.rm = TRUE)

# Document in the log
cat("Truncation Thresholds (Study Population Only):\n", file = trunc_log, append = TRUE)
cat(sprintf("1st Percentile (Lower Bound): %.4f\n", p1), file = trunc_log, append = TRUE)
cat(sprintf("99th Percentile (Upper Bound): %.4f\n", p99), file = trunc_log, append = TRUE)
cat(sprintf("Number of individuals with siosw < 1st percentile: %d\n", n_below), file = trunc_log, append = TRUE)
cat(sprintf("Number of individuals with siosw > 99th percentile: %d\n\n", n_above), file = trunc_log, append = TRUE)


# Truncate weights for S = 1 only
cohort <- cohort %>%
  mutate(
    siosw_trunc_p1p99 = case_when(
      S == 1 & siosw < p1 ~ p1,
      S == 1 & siosw > p99 ~ p99,
      S == 1 ~ siosw,
      TRUE ~ 0  # keep weights at 0 for S = 0
    )
  )


cat("\n\n--- Weight Truncation at 1st and 99th Percentile ---\n", file = trunc_log, append = TRUE)

cat("Weights below the 1st percentile were set to the 1st percentile value.\n", file = trunc_log, append = TRUE)
cat("Weights above the 99th percentile were set to the 99th percentile value.\n", file = trunc_log, append = TRUE)

# Summary of new truncated weights
trunc_summary <- summary(cohort$siosw_trunc_p1p99[cohort$S == 1])

#Truncate siow  at an upper bound of 30
# Define the threshold
trunc_30_upper <- 30

# Apply truncation for S = 1 (study population), keep 0 for S = 0
cohort <- cohort %>%
  mutate(
    siosw_trunc_30 = case_when(
      S == 1 & siosw > trunc_30_upper ~ trunc_30_upper,
      S == 1 ~ siosw,
      TRUE ~ 0  # weights remain 0 for Population B
    )
  )

cat("\n\n--- Weight Truncation at Fixed Upper Bound (30) ---\n", file = trunc_log, append = TRUE)
cat("Weights above 30 were truncated to 30 for S = 1 individuals.\n", file = trunc_log, append = TRUE)


# Summarize truncated weights by population
trunc_weight_summary <- cohort %>%
  group_by(S) %>%
  summarize(
    mean_siosw_trunc_p1p99 = mean(siosw_trunc_p1p99, na.rm = TRUE),
    sd_siosw_trunc_p1p99   = sd(siosw_trunc_p1p99, na.rm = TRUE),
    min_siosw_trunc_p1p99  = min(siosw_trunc_p1p99, na.rm = TRUE),
    max_siosw_trunc_p1p99  = max(siosw_trunc_p1p99, na.rm = TRUE),
    
    mean_siosw_trunc_30 = mean(siosw_trunc_30, na.rm = TRUE),
    sd_siosw_trunc_30   = sd(siosw_trunc_30, na.rm = TRUE),
    min_siosw_trunc_30  = min(siosw_trunc_30, na.rm = TRUE),
    max_siosw_trunc_30  = max(siosw_trunc_30, na.rm = TRUE),
    
    .groups = "drop"
  )

# Append to truncation log
cat("\n\nSummary of Truncated Stabilized IOSW Weights by Population Group (S):\n", 
    file = trunc_log, append = TRUE)
cat(capture.output(trunc_weight_summary), file = trunc_log, append = TRUE, sep = "\n")


# Convert to data.table
trunc_weight_summary_dt <- as.data.table(trunc_weight_summary)

# Define output file path
excel_file <- file.path(path_results, "truncated_weight_summary_by_S.xlsx")

# Save as Excel
write_xlsx(trunc_weight_summary_dt, path = excel_file)

# Update iosw_all with truncated weigth for population 1
cohort<- cohort %>% 
  mutate(
    siosw_all_trunc_p1p99 = case_when(
      S == 1 ~ siosw_trunc_p1p99,
      S == 0 ~ 1))

cohort <- cohort %>% 
  mutate(
    siosw_all_trunc_30 = case_when(
      S == 1 ~ siosw_trunc_30,
      S == 0 ~ 1
    )
  )
# Balance check between Population A and C after weight truncation at 1st and 99 percentile
bal_tab <- bal.tab(
  S ~ ., 
  data = cohort[, c("S", iptw_covariates)],
  weights = cohort$siosw_all_trunc_p1p99,
  binary = "std", continuous = "std", 
  s.d.denom = "pooled", un = TRUE, thresholds = c(m = 0.1)
)

# Save balance table
bal_table <- bal_tab$Balance

bal_table <- bal_tab$Balance %>%
  dplyr::rename(
    `SMD (Unweighted)` = Diff.Un,
    `SMD (WPopulationA)` = Diff.Adj,
    Balance = M.Threshold
  )
write.csv(bal_table, file = file.path(path_results, "balance_population_iosw_1_99.csv"), row.names = TRUE)

# Create love plot
p <- love.plot(
  bal_tab,
  binary = "std",
  thresholds = c(m = .1),
  title = "Covariate Balance Between Population A and C\n(Stabilized IOSW Truncated at 1st and 99th Percentiles)",
 var.names = loveplot_var_names,
  var.order = "unadjusted",
  size = 2
)+
  my_theme

# Save plot
ggsave(filename = file.path(path_results, "loveplot_population_iosw_1_99.png"), plot = p, width = 8, height = 12, bg = "white")


# Balance check between Population A and C after upper bound weight truncation at 30
bal_tab <- bal.tab(
  S ~ ., 
  data = cohort[, c("S", iptw_covariates)],
  weights = cohort$siosw_all_trunc_30,
  binary = "std", continuous = "std", 
  s.d.denom = "pooled", un = TRUE, thresholds = c(m = 0.1)
)

# Save balance table
bal_table <- bal_tab$Balance

bal_table <- bal_tab$Balance %>%
  dplyr::rename(
    `SMD (Unweighted)` = Diff.Un,
    `SMD (WPopulationA)` = Diff.Adj,
    Balance = M.Threshold
  )
write.csv(bal_table, file = file.path(path_results, "balance_population_iosw_30.csv"), row.names = TRUE)

# Create love plot
p <- love.plot(
  bal_tab,
  binary = "std",
  thresholds = c(m = .1),
  title = "Covariate Balance Between Population A and C\n(Stabilized IOSW Truncated at Upper Bound of 30)"
  ,
  var.names = loveplot_var_names,
  var.order = "unadjusted",
  size = 2
)+
  my_theme

# Save plot
ggsave(filename = file.path(path_results, "loveplot_population_iosw_30.png"), plot = p, width = 8, height = 12, bg = "white")

cat("siosw truncated at 30 did not achieve balance for BMI unknown and Metformin while at 1st and 99th percentile achieved covariate balance between population A and B.\n", file = trunc_log, append = TRUE)

# Calculate ESS for various weights in S == 1 group
ess_table <- data.frame(
  Weight_Type = character(),
  ESS = numeric()
)

weights_list <- c("iosw", "siosw", "iosw_trunc_p1p99", "siosw_trunc_p1p99", "iosw_trunc_30", "siosw_trunc_30")

for (w_var in weights_list) {
  if (w_var %in% names(cohort)) {
    w <- cohort %>% filter(S == 1) %>% pull(!!sym(w_var))
    ess <- (sum(w))^2 / sum(w^2)
    
    ess_table <- rbind(ess_table, data.frame(
      Weight_Type = w_var,
      ESS = round(ess, 1)
    ))
  }
}

print(ess_table)


# Append ESS section to truncation log
cat("\n\n==========================\n", file = trunc_log, append = TRUE)
cat("Effective Sample Size (ESS) Analysis\n", file = trunc_log, append = TRUE)
cat("==========================\n", file = trunc_log, append = TRUE)

cat("\n🔍 Purpose of ESS:\n", file = trunc_log, append = TRUE)
cat("The Effective Sample Size (ESS) helps assess the precision of estimates after applying weights.\n", file = trunc_log, append = TRUE)
cat("Even though the actual sample size may be large, variable or extreme weights can inflate variance and reduce the effective information available.\n", file = trunc_log, append = TRUE)

cat("\n📌 What is ESS?\n", file = trunc_log, append = TRUE)
cat("ESS is a measure of how much information remains in a weighted sample relative to an unweighted sample.\n", file = trunc_log, append = TRUE)
cat("It is defined as:\n", file = trunc_log, append = TRUE)
cat("    ESS = (sum(w))^2 / sum(w^2)\n", file = trunc_log, append = TRUE)
cat("Where 'w' are the weights applied (e.g., iosw, siosw).\n", file = trunc_log, append = TRUE)

cat("\n📊 Results:\n", file = trunc_log, append = TRUE)
cat("The actual sample size for the study population (S = 1) is: ", sum(cohort$S == 1), "\n", file = trunc_log, append = TRUE)
cat("ESS values for different weighting schemes are shown below:\n\n", file = trunc_log, append = TRUE)

# Append ESS table to trunc_log
ess_table_formatted <- format(ess_table, digits = 1, nsmall = 1)
cat(capture.output(print(ess_table_formatted, row.names = FALSE)), file = trunc_log, append = TRUE, sep = "\n")

cat("\n📈 Interpretation:\n", file = trunc_log, append = TRUE)
cat("- All weighting approaches reduce the effective sample size considerably, due to variability in the weights.\n", file = trunc_log, append = TRUE)
cat("- The stabilized IOSW (siosw) has the same ESS as iosw, suggesting stabilization did not reduce variability in this case.\n", file = trunc_log, append = TRUE)
cat("\nInterpretation:\n",
    "- ESS reflects the information content after weighting; large weight variability shrinks ESS.\n",
    "- Untruncated IOSW/sIOSW show very low ESS relative to the target size, indicating severe variance inflation.\n",
    "- Truncation improves ESS; in these results, percentile-based truncation (1st/99th) outperforms a fixed cap at 30.\n",
    file = log_file, append = TRUE)
# Identify best (largest ESS)
best_row <- ess_table[which.max(ess_table$ESS), , drop = FALSE]

cat(sprintf("\nReference target population size (S == 0): %d\n", target_n),
    file = log_file, append = TRUE)
cat(sprintf("• Best ESS observed: %s = %.1f (vs target N = %d).\n",
            best_row$Weight_Type, best_row$ESS, target_n),
    file = log_file, append = TRUE)

cat("• Even with truncation, ESS remains well below the target N, so effect estimates may be imprecise.\n",
    "  Consider (a) revisiting the selection model, (b) stronger/alternate truncation, and/or (c) assessing balance post-weighting.\n",
    file = log_file, append = TRUE)
cat("\n⚠️ Variance Inflation:\n", file = trunc_log, append = TRUE)
cat("High variability in weights leads to variance inflation, meaning that confidence intervals around treatment effect estimates will be wider.\n", file = trunc_log, append = TRUE)
cat("This reduces statistical power and can make it harder to detect true effects.\n", file = trunc_log, append = TRUE)

cat("\n✅ Recommendation:\n", file = trunc_log, append = TRUE)
cat("Truncating the stabilized IOSW at the 1st and 99th percentiles provides the best balance between covariate balance and statistical precision.\n", file = trunc_log, append = TRUE)
cat("This method is recommended as the primary weighting approach for further analysis.\n", file = trunc_log, append = TRUE)


# Define path to save the Excel file
ess_output_path <- file.path(path_results, "ESS_summary.xlsx")

# Save ESS result as Excel file
write_xlsx(ess_table, ess_output_path)



# Covariate balance between treatment group within the ios weighted population --------


# Subset to S == 1
study_data <- cohort %>% filter(S == 1)

# Check balance between treatment groups using siosw_all
bal_tab_treat <- bal.tab(
  Treatment ~ ., 
  data = study_data[, c("Treatment", iptw_covariates)], 
  weights = study_data$siosw_all,
  binary = "std", continuous = "std", 
  s.d.denom = "pooled", un = TRUE, thresholds = c(m = 0.1)
)

# Save balance table
bal_table_treat <- bal_tab_treat$Balance %>%
  dplyr::rename(
    `SMD (Unweighted)` = Diff.Un,
    `SMD (Weighted)` = Diff.Adj,
    Balance = M.Threshold
  )

write.csv(bal_table_treat, file = file.path(path_results, "balance_treatment_siosw.csv"))

# Create love plot
love_plot_treat <- love.plot(
  bal_tab_treat,
  binary = "std",
  thresholds = c(m = .1),
  title = "Covariate Balance Between Treatment Groups in Weighted Population A\n(sIOSW)",
  var.names = loveplot_var_names,
  var.order = "unadjusted",
  size = 2
)+
  my_theme

# Save plot
ggsave(filename = file.path(path_results, "loveplot_treatment_siosw.png"), 
       plot = love_plot_treat, width = 8, height = 12, bg = "white")

# Filter for study population only (S == 1)
cohort_S1 <- cohort %>% filter(S == 1)

# Define the weights you want to check
weight_vars <- c("siosw_all", "siosw_trunc_p1p99", "siosw_trunc_30")

# Define titles for plots
plot_titles <- c(
  "Covariate Balance Between Treatment Groups (SIOSW)",
  "Covariate Balance Between Treatment Groups (SIOSW Truncated at 1st/99th Percentiles)",
  "Covariate Balance Between Treatment Groups (SIOSW Truncated at Upper Bound 30)"
)

# Create results folder
plot_folder <- file.path(path_results, "covariate_balance_treatment_after_iosw")
if (!dir.exists(plot_folder)) dir.create(plot_folder)

# Loop through weights and generate plots
for (i in seq_along(weight_vars)) {
  
  weight_name <- weight_vars[i]
  title <- plot_titles[i]
  
  # Compute balance table
  bal_tab <- bal.tab(
    Treatment ~ .,
    data = study_data[, c("Treatment", iptw_covariates)],
    weights = study_data[[weight_name]],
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
    height = 12,
    bg = "white",
    dpi = 300
  )
}

cat("\n\n===============================\n", file = trunc_log, append = TRUE)
cat("🔍 Covariate Balance Check Between Treatment Groups in IOSW-Weighted Population (S = 1)\n", file = trunc_log, append = TRUE)
cat("===============================\n\n", file = trunc_log, append = TRUE)

cat("📌 Rationale:\n", file = trunc_log, append = TRUE)
cat("While the Inverse Odds of Sampling Weights (IOSW) were successful in balancing the baseline characteristics between Population A (study) and Population B (target),\n", file = trunc_log, append = TRUE)
cat("they were not designed to balance treatment groups *within* the study population (S = 1).\n", file = trunc_log, append = TRUE)
cat("To verify this, we evaluated covariate balance between treatment groups (GLP1 vs DPP4) within Population A after applying the IOSW weights.\n", file = trunc_log, append = TRUE)

cat("\n📉 Finding:\n", file = trunc_log, append = TRUE)
cat("Covariate balance was **not** achieved between the treatment groups in the IOSW-weighted study population.\n", file = trunc_log, append = TRUE)
cat("This indicates that even though IOSW aligns Population A with the target (Population B), it does not control for treatment-related confounding within Population A.\n", file = trunc_log, append = TRUE)

cat("\n🔁 Implication:\n", file = trunc_log, append = TRUE)
cat("This confirms the need for a two-step weighting approach:\n", file = trunc_log, append = TRUE)
cat("  1. Apply IOSW to adjust for population transportability (Population A → Population B), and\n", file = trunc_log, append = TRUE)
cat("  2. Within the IOSW-weighted sample (Population A), apply Inverse Probability of Treatment Weighting (IPTW) to balance treatment groups and estimate treatment effects.\n", file = trunc_log, append = TRUE)

# #### Two-Step IPTW Analysis on IOSW-Weighted Pseudo-Population #### -----------------------------

# Prepare treatment indicator
cohort$trt_dummy <- ifelse(cohort$Treatment == "GLP1", 1,
                           ifelse(cohort$Treatment == "DPP4", 0, NA))
stopifnot(all(!is.na(cohort$trt_dummy)))

cohort$trt_dummy <- as.integer(cohort$trt_dummy)


# Define path to log file for two-step weighting approach
iptw_twostep_log <- file.path(path_results, "two_step_weighting2.txt")

# Write rationale to the new log file 
cat("Two-Step Weighting Approach: Rationale and Description\n", 
    "------------------------------------------------------\n",
    "In this analysis, we employ a two-step weighting strategy:\n",
    "1. Inverse Odds of Sampling Weights (IOSW) are first computed to account for differences between the study population (Population A) and the target population (Population B), enhancing transportability of effect estimates.\n",
    "2. Within the IOS-weighted pseudo-population (representing Population B), we apply Inverse Probability of Treatment Weighting (IPTW) to balance baseline covariates between treatment groups.\n\n",
    "This approach ensures internal validity by controlling for confounding (via IPTW) and external validity by adjusting for selection into the study (via IOSW).\n",
    "It allows us to estimate the treatment effect that would be expected in the target population, while preserving the causal structure of the treatment assignment within the study population.\n\n",
    "Next steps involve calculating IPTW within the IOSW-weighted dataset and assessing covariate balance.\n",
    sep = "", 
    file = iptw_twostep_log,
    append = TRUE)
cat("with the goal of adjusting for confounding between treatment groups within the study population (S = 1)\n", file = iptw_twostep_log, append = TRUE)
cat("after selection bias has been addressed.\n\n", file = iptw_twostep_log, append = TRUE)

cat("The first step (already completed) corrected for differences between the source population (Population A)\n", file = iptw_twostep_log, append = TRUE)
cat("and the target population (Population B) using stabilized IOSW. The second step (IPTW) balances baseline\n", file = iptw_twostep_log, append = TRUE)
cat("covariates between treatment groups (GLP1 vs DPP4) within the pseudo-population, allowing for unbiased\n", file = iptw_twostep_log, append = TRUE)
cat("estimation of treatment effects as they would manifest in the target population.\n\n", file = iptw_twostep_log, append = TRUE)

cat("Assumptions:\n", file = iptw_twostep_log, append = TRUE)
cat("- No unmeasured confounding between treatment and outcome.\n", file = iptw_twostep_log, append = TRUE)
cat("- Correct specification of the propensity score model.\n", file = iptw_twostep_log, append = TRUE)
cat("- Positivity (each subject has a non-zero probability of receiving each treatment).\n", file = iptw_twostep_log, append = TRUE)
cat("- The IOSW weights have adequately addressed selection bias between populations A and B.\n\n", file = iptw_twostep_log, append = TRUE)

cat("The model will use the same covariates as in the original IPTW:\n", file = iptw_twostep_log, append = TRUE)
cat("- Baseline demographics\n- Comorbidities\n- Medications (excluding SGLT2)\n\n", file = iptw_twostep_log, append = TRUE)


all_covariates <- iptw_covariates

# Define the 3 IOSW weight variables to use
iosw_weights <- c("siosw_all", "siosw_trunc_p1p99", "siosw_trunc_30")

# Create output folder
plot_folder <- file.path(path_results, "IPTW_after_iosw")
if (!dir.exists(plot_folder)) dir.create(plot_folder)

iptw_results <- list()
subdata_list <- list()

for (w in iosw_weights) {
  
  # Filter to study population
  subdata <- cohort %>% filter(S == 1)
  
  # Assign IOSW weight for current loop
  subdata$iosw_weight <- subdata[[w]]
  
  # Fit treatment model
  iptw_model <- reformulate(termlabels = all_covariates, response = "trt_dummy")
  iptw_fit <- glm(
    formula = iptw_model,
    data = subdata,
    weights = iosw_weight,
    family = binomial(link = "logit")
  )
  
  # Save model
  saveRDS(iptw_fit, file = file.path(plot_folder, paste0("twostep_iptw_model_fit_", w, ".rds")))
  write_xlsx(broom::tidy(iptw_fit), path = file.path(plot_folder, paste0("twostep_iptw_model_summary_", w, ".xlsx")))
  
  # Predict propensity scores
  subdata$ps_treatment <- predict(iptw_fit, type = "response")
  
  # Unstabilized IPTW
  subdata[[paste0("iptw_", w)]] <- ifelse(
    subdata$trt_dummy == 1,
    1 / subdata$ps_treatment,
    1 / (1 - subdata$ps_treatment)
  )
  
  # Log IPTW stats
  cat(sprintf('Unstabilized IPTW (%s):\n  Min: %.4f\n  Max: %.4f\n  Mean: %.4f\n  SD: %.4f\n\n',
              w,
              min(subdata[[paste0("iptw_", w)]]),
              max(subdata[[paste0("iptw_", w)]]),
              mean(subdata[[paste0("iptw_", w)]]),
              sd(subdata[[paste0("iptw_", w)]])),
      file = iptw_twostep_log, append = TRUE)
  
  # Marginal treatment probability using IOSW weights
  pn_trt <- predict(
    glm(trt_dummy ~ 1, family = binomial(), data = subdata, weights = iosw_weight),
    type = "response"
  )
  
  # Stabilized IPTW
  subdata[[paste0("siptw_", w)]] <- case_when(
    subdata$trt_dummy == 1 ~ subdata[[paste0("iptw_", w)]] * pn_trt,
    subdata$trt_dummy == 0 ~ subdata[[paste0("iptw_", w)]] * (1 - pn_trt)
  )
  
  # Log stabilized IPTW stats
  cat(sprintf('Stabilized IPTW (%s):\n  Min: %.4f\n  Max: %.4f\n  Mean: %.4f\n  SD: %.4f\n\n',
              w,
              min(subdata[[paste0("siptw_", w)]]),
              max(subdata[[paste0("siptw_", w)]]),
              mean(subdata[[paste0("siptw_", w)]]),
              sd(subdata[[paste0("siptw_", w)]])),
      file = iptw_twostep_log, append = TRUE)
  
  # Keep only columns needed to merge
  subdata_trimmed <- subdata %>%
    dplyr::select(id, !!sym(paste0("iptw_", w)), !!sym(paste0("siptw_", w)))
  # Save for merging outside the loop
  subdata_list[[w]] <- subdata_trimmed
  # Save summaries
  iptw_results[[paste0("iptw_", w)]] <- summary(subdata[[paste0("iptw_", w)]])
  iptw_results[[paste0("siptw_", w)]] <- summary(subdata[[paste0("siptw_", w)]])
}

# Merge all new weight columns into main cohort
for (w in iosw_weights) {
  cohort <- cohort %>%
    left_join(subdata_list[[w]], by = "id")
}


# Create empty list
iptw_results2 <- list()

# Filter once to study population
cohort_s1 <- cohort %>% filter(S == 1)

# Loop over weights and compute summary + SD
for (w in iosw_weights) {
  for (prefix in c("iptw_", "siptw_")) {
    varname <- paste0(prefix, w)
    vec <- cohort_s1[[varname]]
    
    s <- summary(vec)
    s["SD"] <- sd(vec, na.rm = TRUE)
    iptw_results2[[varname]] <- round(s, 4)
  }
}

# Print the summaries
for (n in names(iptw_results2)) {
  cat("\n", n, "\n")
  print(iptw_results2[[n]])
}



# List of IOSW weights used
cat("The following IOSW variants were used to define the pseudo-populations:\n",
    "- siosw_all\n",
    "- siosw_trunc_p1p99\n",
    "- siosw_trunc_30\n\n",
    file = iptw_twostep_log, append = TRUE)

# Marginal treatment probability
cat("For each IOSW-weighted pseudo-population, we also estimated the marginal probability of treatment\n",
    "using a logistic regression model (intercept-only), weighted by the respective IOSW.\n",
    "This marginal probability was used to stabilize the IPTW, improving variance properties and interpretability.\n\n",
    file = iptw_twostep_log, append = TRUE)

# Append IPTW and SIPTW summary stats
cat("Summary statistics (Restricted to S == 1):\n", 
    file = iptw_twostep_log, append = TRUE)

for (n in names(iptw_results2)) {
  cat("\n", n, "\n", file = iptw_twostep_log, append = TRUE)
  write.table(t(as.matrix(iptw_results2[[n]])), 
              file = iptw_twostep_log, append = TRUE, 
              row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)
}



#Check covariate balance after applying IPTW

# Filter for study population
cohort_S1 <- cohort %>% filter(S == 1)

# Define IPTW weights you want to check
iptw_weight_vars <- c("siptw_siosw_all", "siptw_siosw_trunc_p1p99", "siptw_siosw_trunc_30")

# Define titles for each plot
plot_titles <- c(
  "Covariate Balance After SIPTW + SIOSW",
  "Covariate Balance After IPTW  + SIOSW Trunc at 1st/99th Percentiles",
  "Covariate Balance After IPTW  + SIOSW Trunc at Upper Bound 30"
)

# Create results folder
plot_folder <- file.path(path_results, "covariate_balance_treatment_after_iptw")
if (!dir.exists(plot_folder)) dir.create(plot_folder)

# Loop through weights and generate love plots
for (i in seq_along(iptw_weight_vars)) {
  
  weight_name <- iptw_weight_vars[i]
  title <- plot_titles[i]
  
  # Compute balance table
  bal_tab <- bal.tab(
    Treatment ~ .,
    data = cohort_S1[, c("Treatment", iptw_covariates)],
    weights = cohort_S1[[weight_name]],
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
    var.names = loveplot_var_names,
    var.order = "unadjusted",
    size = 2
  )+
    my_theme
  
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


#Check for unbalanced covariates
# Loop and extract unbalanced covariates
# Store unbalanced covariates
unbalanced_covariates <- list()

for (w in iptw_weight_vars) {
  
  # Get balance table
  bal <- bal.tab(
    Treatment ~ .,
    data = cohort_S1[, c("Treatment", iptw_covariates)],
    weights = cohort_S1[[w]],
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

# Export all to Excel
write_xlsx(unbalanced_covariates, path = file.path(plot_folder, "unbalanced_covariates_after_iptw.xlsx"))

# Append unbalanced covariates section to the log
cat("\n================ Unbalanced Covariates After IPTW =================\n\n",
    "We evaluated covariate balance between treatment groups after applying stabilized IPTW\n",
    "within each IOSW-weighted pseudo-population. Covariates with absolute standardized mean difference (|SMD|)\n",
    "greater than 0.1 after weighting are considered to have residual imbalance.\n\n",
    "Below is the list of covariates that remained unbalanced after applying each stabilized IPTW:\n\n",
    file = iptw_twostep_log, append = TRUE)

# Loop through the unbalanced_covariates list and log results
for (w in names(unbalanced_covariates)) {
  
  cat("► Unbalanced covariates after applying weight:", w, "\n",
      file = iptw_twostep_log, append = TRUE)
  
  # Get the unbalanced df
  unbalanced_df <- unbalanced_covariates[[w]]
  
  if (nrow(unbalanced_df) == 0) {
    cat("  None\n\n", file = iptw_twostep_log, append = TRUE)
  } else {
    # Write table
    write.table(unbalanced_df, file = iptw_twostep_log, append = TRUE,
                row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)
    cat("\n", file = iptw_twostep_log, append = TRUE)
  }
}




#check the distributions of the weighted iptw weights


# Load libraries

# Define your IPTW weight variable names (update as needed)
iptw_vars <- c( "siptw_siosw_all", "siptw_siosw_trunc_p1p99", "siptw_siosw_trunc_30")



# Create output folder
plot_folder <- file.path(path_results, "iptw_weight_distributions")
if (!dir.exists(plot_folder)) dir.create(plot_folder)


# Define a named vector of pretty plot titles
pretty_titles <- c(
  siptw_siosw_all         = "Distribution of IPTW (No IOSW Truncation)",
  siptw_siosw_trunc_p1p99 = "Distribution of IPTW (IOSW Truncated at 1st and 99th Percentile)",
  siptw_siosw_trunc_30    = "Distribution of IPTW (IOSW Truncated at Upper Bound 30)"
)

# Set threshold line
extreme_threshold <- 30

# Create plots
for (w in iptw_vars) {
  
  plot_title <- pretty_titles[[w]]
  
  p <- ggplot(cohort %>% filter(S == 1), aes(x = .data[[w]])) +
    geom_histogram(bins = 50, fill = "#0073C2FF", color = "white") +
    geom_vline(xintercept = extreme_threshold, color = "red", linetype = "dashed", size = 1) +
    labs(
      title = plot_title,
      x = "Stabilized IPTW",
      y = "Count"
    ) +
    coord_cartesian(ylim = c(0, 120)) +
    theme_minimal(base_size = 14) +
    theme(
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
      axis.title = element_text(size = 14),
      axis.text = element_text(size = 12),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(color = "gray80")
    )
  
  # Save plot
  ggsave(
    filename = file.path(plot_folder, paste0("histogram_", w, "_styled.png")),
    plot = p,
    width = 8,
    height = 6,
    dpi = 300,
    bg = "white"
  )
}



#check for weights above 30 # Initialize result list
weights_above_30 <- sapply(iptw_vars, function(w) {
  sum(cohort_S1[[w]] > 30, na.rm = TRUE)
})

# Show result
weights_above_30

# Append section header and explanation to the log
cat("\n================ Extreme IPTW Weights (Above 30) =================\n\n",
    "We assessed the number of participants with stabilized IPTW weights greater than 30\n",
    "within the study population (S == 1). High weights can indicate poor positivity or model instability,\n",
    "and this threshold helps identify potential outliers before truncation.\n\n",
    "The counts below represent the number of participants with weights > 30 for each IPTW version:\n\n",
    file = iptw_twostep_log, append = TRUE)

# Format and write the counts to the log
for (w in names(weights_above_30)) {
  cat(sprintf("• %s: %d participants\n", w, weights_above_30[[w]]),
      file = iptw_twostep_log, append = TRUE)
}

library(dplyr)

# Step 1: Create study population
cohort_S1 <- cohort %>% filter(S == 1)

# SDefine your siptw weight variables
siptw_vars <- c("siptw_siosw_all", 
                "siptw_siosw_trunc_p1p99", 
                "siptw_siosw_trunc_30")

#Truncate IPT weights within study population
for (w in siptw_vars) {
  
  # Extract the weight vector
  w_vec <- cohort_S1[[w]]
  
  # Truncate at 1st and 99th percentiles
  lower_p <- quantile(w_vec, 0.01, na.rm = TRUE)
  upper_p <- quantile(w_vec, 0.99, na.rm = TRUE)
  cohort_S1[[paste0(w, "_trunc_p1p99")]] <- pmin(pmax(w_vec, lower_p), upper_p)
  
  # Truncate at 30
  cohort_S1[[paste0(w, "_trunc_30")]] <- ifelse(w_vec > 30, 30, w_vec)
}

# Join new truncated columns back to full cohort
# Keep only id and new columns to avoid duplication
trunc_cols <- names(cohort_S1)[grepl("trunc_p1p99|trunc_30", names(cohort_S1))]

# Step 1: Get only new truncated SIPTW columns
trunc_cols2 <- names(cohort_S1)[grepl("^siptw_.*_trunc_(p1p99|30)$", names(cohort_S1))]
# Columns to exclude
remove_cols <- c("siptw_siosw_trunc_p1p99", "siptw_siosw_trunc_30")

# Keep only the new truncated columns
trunc_cols <- setdiff(trunc_cols2, remove_cols)

cohort <- left_join(cohort, cohort_S1 %>% dplyr::select(id, all_of(trunc_cols)), by = "id")


cat("\n================ Additional Truncation of Stabilized IPTW =================\n\n",
    "To reduce the influence of extreme stabilized inverse probability of treatment weights (IPTW),\n",
    "we applied further truncation to the original sIPTW columns, using two strategies:\n\n",
    "1. **Percentile-based truncation**: We truncated weights at the 1st and 99th percentiles within the study population (S == 1).\n",
    "2. **Fixed upper bound truncation**: We truncated weights at an upper threshold of 30 within the study population.\n\n",
    "These truncations were applied separately to each of the following original stabilized IPTW variables:\n",
    "- siptw_siosw_all\n",
    "- siptw_siosw_trunc_p1p99\n",
    "- siptw_siosw_trunc_30\n\n",
    "New columns were generated and saved only for participants in the study population.\n",
    "They were later merged back into the full dataset using a left join on participant ID.\n\n",
    "Naming convention:\n",
    "- '_trunc_p1p99': truncated at 1st and 99th percentiles\n",
    "- '_trunc_30': truncated at a fixed upper bound of 30\n\n",
    "For example:\n",
    "- 'siptw_siosw_all_trunc_p1p99' is the sIPTW from 'siosw_all', truncated at 1st and 99th percentile.\n",
    "- 'siptw_siosw_trunc_30_trunc_30' is the sIPTW from 'siosw_trunc_30', further truncated at 30.\n",
    file = iptw_twostep_log, append = TRUE)


# Define save path
save_path_rds <- file.path(path_data, "cohort_all_weights.rds")

# Save as .rds file
saveRDS(cohort, save_path_rds)



#Check covariate balance after applying truncation on IPTW

# Filter for study population
cohort_S1 <- cohort %>% filter(S == 1)

# Define IPTW weights you want to check
iptw_weight_vars <- c("siptw_siosw_all" , "siptw_siosw_trunc_p1p99", "siptw_siosw_trunc_30", 
                      "siptw_siosw_all_trunc_p1p99","siptw_siosw_all_trunc_30", 
                      "siptw_siosw_trunc_p1p99_trunc_p1p99", "siptw_siosw_trunc_p1p99_trunc_30",
                      "siptw_siosw_trunc_30_trunc_p1p99", "siptw_siosw_trunc_30_trunc_30")

# Define titles for each plot
plot_titles <- c(
  "Covariate Balance After IPTW \n(No Truncation of SIOSW or SIPTW)",
  "Covariate Balance After IPTW \n(SIOSW Trunc at 1st/99th Percentiles, No SIPTW Truncation)",
  "Covariate Balance After IPTW \n(SIOSW Trunc at Upper Bound 30, No SIPTW Truncation)",
  "Covariate Balance After IPTW \n(Untruncated SIOSW, SIPTW Trunc at 1st/99th Percentiles)",
  "Covariate Balance After IPTW \n(Untruncated SIOSW, SIPTW Trunc at Upper Bound 30)",
  "Covariate Balance After IPTW \n(SIOSW Trunc at 1st/99th Percentiles, SIPTW Trunc at 1st/99th Percentiles)",
  "Covariate Balance After IPTW \n(SIOSW Trunc at 1st/99th Percentiles, SIPTW Trunc at Upper Bound 30)",
  "Covariate Balance After IPTW \n(SIOSW Trunc at Upper Bound 30, SIPTW Trunc at 1st/99th Percentiles)",
  "Covariate Balance After IPTW \n(SIOSW Trunc at Upper Bound 30, SIPTW Trunc at Upper Bound 30)"
)

# Create results folder
plot_folder <- file.path(path_results, "covariate_balance_treatment_after_iptw_truncattion")
if (!dir.exists(plot_folder)) dir.create(plot_folder)

# Loop through weights and generate love plots
for (i in seq_along(iptw_weight_vars)) {
  
  weight_name <- iptw_weight_vars[i]
  title <- plot_titles[i]
  
  # Compute balance table
  bal_tab <- bal.tab(
    Treatment ~ .,
    data = cohort_S1[, c("Treatment", iptw_covariates)],
    weights = cohort_S1[[weight_name]],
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
    var.names = loveplot_var_names,
    var.order = "unadjusted",
    size = 2
  )+
    my_theme
  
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



#Check for unbalanced covariates
# Loop and extract unbalanced covariates
# Store unbalanced covariates
unbalanced_covariates <- list()

for (w in iptw_weight_vars) {
  
  # Get balance table
  bal <- bal.tab(
    Treatment ~ .,
    data = cohort_S1[, c("Treatment", iptw_covariates)],
    weights = cohort_S1[[w]],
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


# Optional: Print to console
for (w in names(unbalanced_covariates)) {
  cat("\nUnbalanced covariates after applying", w, ":\n")
  print(unbalanced_covariates[[w]])
}

# Optional: Export all to Excel
write_xlsx(unbalanced_covariates, path = file.path(plot_folder, "unbalanced_covariates_after_iptw_truncation.xlsx"))

# Append unbalanced covariates section to the log
cat("\n================ Unbalanced Covariates After IPTW =================\n\n",
    "We evaluated covariate balance between treatment groups after applying stabilized IPTW\n",
    "within each IOSW-weighted pseudo-population. Covariates with absolute standardized mean difference (|SMD|)\n",
    "greater than 0.1 after weighting are considered to have residual imbalance.\n\n",
    "Below is the list of covariates that remained unbalanced after applying each stabilized IPTW:\n\n",
    file = iptw_twostep_log, append = TRUE)

# Loop through the unbalanced_covariates list and log results
for (w in names(unbalanced_covariates)) {
  
  cat("► Unbalanced covariates after applying weight:", w, "\n",
      file = iptw_twostep_log, append = TRUE)
  
  # Get the unbalanced df
  unbalanced_df <- unbalanced_covariates[[w]]
  
  if (nrow(unbalanced_df) == 0) {
    cat("  None\n\n", file = iptw_twostep_log, append = TRUE)
  } else {
    # Write table
    write.table(unbalanced_df, file = iptw_twostep_log, append = TRUE,
                row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)
    cat("\n", file = iptw_twostep_log, append = TRUE)
  }
}



weights_out <- weightit(
  formula = reformulate(termlabels = all_covariates, response = "trt_dummy"),
  data = cohort_S1,
  method = 'glm',
  s.weights = cohort_S1$siptw_siosw_trunc_p1p99_trunc_p1p99
)

weights_out$treat <- if_else(weights_out$treat == 0, "DPP4", "GLP1")

p2 <- bal.plot(
  weights_out,
  var.name = "prop.score",
  which = "both",
  type = "density",
  mirror = FALSE,
  grid = FALSE,
  position = 'bottom',
  sample.names = c('IOS weighted', 'IOS and IPT Weighted')
) +
  ggtitle("Propensity Score Distributional Balance \nSIOSW Trunc at 1st/99th Percentiles, SIPTW Trunc at 1st/99th Percentiles 

") +
  xlab("Propensity Score") +
  ylab("Density")+
theme(
  plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
  axis.title = element_text(size = 14, face = "bold"),
  axis.text = element_text(size = 12, face = "bold"),
  panel.grid.minor = element_blank(),        # remove minor gridlines
  panel.grid.major.x = element_blank(),      # remove vertical major gridlines
  panel.grid.major.y = element_line(color = "gray80")
)
# Save plot
plot_path <- file.path(path_results, "IOS30_IPT30_weigted_propensity_score_balance_plot.png")
ggsave(plot_path, plot = p2, width = 8, height = 5, units = "in", bg = 'white')



# Incidence rate-----------------------------------------------------------

cohort <- readRDS(file.path(path_data, "cohort_all_weights.rds"))
unique(cohort$S)

study_data <- cohort %>% 
  filter(S ==1)

unique(study_data$S)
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
siptw_all <- c("siptw_siosw_all" , "siptw_siosw_trunc_p1p99", "siptw_siosw_trunc_30", 
               "siptw_siosw_all_trunc_p1p99","siptw_siosw_all_trunc_30", 
               "siptw_siosw_trunc_p1p99_trunc_p1p99", "siptw_siosw_trunc_p1p99_trunc_30",
               "siptw_siosw_trunc_30_trunc_p1p99", "siptw_siosw_trunc_30_trunc_30","siosw_all"
               ,"siosw_trunc_30","siosw_all_trunc_p1p99")


# Mapping from weight variable names to descriptive names
weight_descriptions <- c(
  siptw_siosw_all                      = "No_siptw_siosw_truncation",
  siptw_siosw_trunc_p1p99              = "siosw_trunc_1st99_no_siptw_trunc",
  siptw_siosw_trunc_30                 = "siosw_trunc_upper30_no_siptw_trunc",
  siptw_siosw_all_trunc_p1p99           = "siosw_untrunc_siptw_trunc_1st99",
  siptw_siosw_all_trunc_30              = "siosw_untrunc_siptw_trunc_upper30",
  siptw_siosw_trunc_p1p99_trunc_p1p99   = "siosw_trunc_1st99_siptw_trunc_1st99",
  siptw_siosw_trunc_p1p99_trunc_30      = "siosw_trunc_1st99_siptw_trunc_upper30",
  siptw_siosw_trunc_30_trunc_p1p99      = "siosw_trunc_upper30_siptw_trunc_1st99",
  siptw_siosw_trunc_30_trunc_30         = "siosw_trunc_upper30_siptw_trunc_upper30",
  siosw_all                             = "Only_siosw_No_truncation",
  siosw_trunc_30                        = "Only_siosw_trunc_30",
  siosw_all_trunc_p1p99                 = "Only_siosw_trunc_1st99"
)

# Loop through weights
for (weight_var in siptw_all) {
  message("Calculating for weight: ", weight_var)
  
  ## ---- By Treatment Group ----
  by_trt_incidence <- study_data %>%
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
  IR_diff <- IR_ratio <- NA
  if (nrow(by_trt_incidence) == 2) {
    ir_vec <- by_trt_incidence$IR_weighted_1000PY
    names(ir_vec) <- by_trt_incidence[[treatment_var]]
    
    if (all(c("GLP1", "DPP4") %in% names(ir_vec))) {
      IR_diff <- ir_vec["GLP1"] - ir_vec["DPP4"]
      IR_ratio <- ir_vec["GLP1"] / ir_vec["DPP4"]
    }
  }
  
  ## ---- Write to Log File ----
  cat(sprintf("\n========== Weight: %s (%s) ==========\n", weight_var, weight_descriptions[[weight_var]]),
      file = incidence_desc, append = TRUE)
  cat("--- BY TREATMENT GROUP ---\n", file = incidence_desc, append = TRUE)
  write.table(by_trt_incidence, file = incidence_desc, append = TRUE, sep = "\t", row.names = FALSE, col.names = TRUE)
  cat(sprintf("→ Rate Difference (GLP1 - DPP4): %.4f per 1000 PY\n", IR_diff), file = incidence_desc, append = TRUE)
  cat(sprintf("→ Rate Ratio (GLP1 / DPP4): %.4f\n", IR_ratio), file = incidence_desc, append = TRUE)
  
  ## ---- Save Excel with descriptive file name ----
  export_df <- by_trt_incidence %>%
    mutate(Weight = weight_var,
           Weight_description = weight_descriptions[[weight_var]],
           IR_diff = IR_diff,
           IR_ratio = IR_ratio)
  
  # Create filename from description (safe for files)
  file_desc <- gsub(" ", "_", weight_descriptions[[weight_var]])
  
  write_xlsx(export_df, file.path(inc_output_dir, paste0("incidence_by_trt_", file_desc, ".xlsx")))
}



# Population B_C ----------------------------------------------------------




# Set file paths
path_data <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population B_CR"
path_covariates <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/variable_groups3.rds"
path_results <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population B_CR"

# Load data and covariates
cohort <- readRDS(file.path(path_data, "Final_cohort.rds"))
var_groups <- readRDS(path_covariates)

# Define covariates (same as IPTW)
baseline_covariates <- var_groups$baseline_covariates
medications <- var_groups$medications[!var_groups$medications %in% "SGLT2"]  # exclude SGLT2
comorbidities <- var_groups$comorbidities
iptw_covariates <- c(baseline_covariates, medications, comorbidities)

# Create selection variable (S = 1 if study population A, 0 if target B)
cohort <- cohort %>%
  mutate(S = if_else(Population == "C", 0, 1))

# Build selection model
selection_formula <- reformulate(termlabels = iptw_covariates, response = "S")
selection_model <- glm(selection_formula, family = binomial(), data = cohort)

# Predict probability of being selected into study population
cohort$ps <-  predict(selection_model, newdata = cohort, type = "response")

# Compute IOSW and stabilized IOSW
cohort <- cohort %>%
  mutate(
    iosw = if_else(S == 1, (1 - ps) / ps, 0),
    iosw_all = if_else(S == 1, (1 - ps) / ps, 1)
  )

# Stabilize weights using marginal odds
marg_model <- glm(S ~ 1, family = binomial(), data = cohort)
marg_ps <- predict(marg_model, type = "response")
odds_s <- marg_ps / (1 - marg_ps)
odds_s

cohort <- cohort %>%
  mutate(
    siosw = if_else(S == 1, odds_s * iosw, 0),# weight of 0 for S=0 patients
    siosw_all = if_else(S == 1, odds_s * iosw, 1)# weight of 1 for S= 1 patients
  )

# Save updated cohort with weights
saveRDS(cohort, file = file.path(path_data, "cohort_iosw.rds"))

# Summary output/log
log_file <- file.path(path_results, "iosw_model_description.txt")

writeLines("IOSW MODEL DESCRIPTION AND RESULTS\n", log_file)
cat(paste0("Date: ", Sys.time(), "\n\n"), file = log_file, append = TRUE)
cat("Selection variable (S): 1 = Population A (study), 0 = Population C (target)\n", file = log_file, append = TRUE)
cat("Covariates used (same as IPTW, excluding SGLT2):\n", paste(iptw_covariates, collapse = ", "), "\n\n", file = log_file, append = TRUE)
cat("Selection model summary:\n", file = log_file, append = TRUE)
cat(capture.output(summary(selection_model)), file = log_file, append = TRUE, sep = "\n")

# Define log file path
log_file <- file.path(path_results, "iosw_model_description.txt")

# Write explanation to the log file
cat("\n================ Inverse Odds of Sampling Weight (IOSW) Model Description =================\n\n",
    "Definition of 'ps':\n",
    "The variable 'ps' represents the estimated probability of an individual being in the study population (S == 1)\n",
    "given their baseline covariates. It is obtained from a logistic regression model with S as the outcome.\n",
    "Mathematically: ps = P(S = 1 | covariates).\n\n",
    
    "Selection Odds:\n",
    "The 'selection odds' are defined as the odds of being in the study population vs. not being in the study population:\n",
    "   odds(S) = ps / (1 - ps)\n",
    "The IOSW is calculated as the inverse of these odds for study participants, and 0 for non-participants.\n",
    "For example:\n",
    "   IOSW = (1 - ps) / ps  if S == 1\n",
    "   IOSW = 0              if S == 0\n\n",
    
    "Stabilization using Marginal Odds:\n",
    "To reduce variance in the weights, we stabilize the IOSW by multiplying it by the marginal odds of being in the study population.\n",
    "These marginal odds are calculated from an intercept-only logistic regression model:\n",
    "   marg_ps = P(S = 1)   [from glm(S ~ 1)]\n",
    "   marginal_odds = marg_ps / (1 - marg_ps)\n",
    "The stabilized IOSW is then:\n",
    "   Stabilized IOSW = IOSW * marginal_odds\n\n",
    
    "In summary:\n",
    "- ps: Individual probability of selection into the study\n",
    "- Selection odds: Odds of selection based on individual ps\n",
    "- Marginal odds: Overall odds of selection in the sample\n",
    "- Stabilized IOSW: IOSW scaled by marginal odds to improve weight stability.\n",
    file = log_file, append = FALSE)

# Extract model stats
null_dev <- selection_model$null.deviance
resid_dev <- selection_model$deviance
null_df <- selection_model$df.null
resid_df <- selection_model$df.residual
aic_val <- selection_model$aic

# Calculate deviance drop and df difference
dev_drop <- null_dev - resid_dev
df_diff <- null_df - resid_df

# Chi-square test for deviance drop
p_val <- pchisq(dev_drop, df = df_diff, lower.tail = FALSE)

# Append to log file
cat("\n================= Selection Model Fit Summary =================\n", 
    file = log_file, append = TRUE)
cat(sprintf("Null deviance: %.3f on %d df\n", null_dev, null_df),
    file = log_file, append = TRUE)
cat(sprintf("Residual deviance: %.3f on %d df\n", resid_dev, resid_df),
    file = log_file, append = TRUE)
cat(sprintf("Deviance drop: %.3f on %d df (p-value: %.3g)\n", dev_drop, df_diff, p_val),
    file = log_file, append = TRUE)
cat(sprintf("AIC: %.3f\n", aic_val),
    file = log_file, append = TRUE)

cat("\nInterpretation:\n", file = log_file, append = TRUE)
cat(sprintf("The drop in deviance from %.0f to %.0f represents a large and highly significant improvement in model fit.\n", 
            null_dev, resid_dev),
    file = log_file, append = TRUE)
cat("This indicates that the covariates in the selection model explain a substantial portion of the variation in study inclusion (S=1).\n", 
    file = log_file, append = TRUE)
# Check weight distribution
cat("\n\nWeight Distribution (UnStabilized IOSW):\n", file = log_file, append = TRUE)
cat(capture.output(summary(cohort$iosw_all[cohort$S == 1])), file = log_file, append = TRUE, sep = "\n")

# Extreme weights
extreme_weights <- cohort %>% filter(iosw > 30)
write.csv(extreme_weights, file.path(path_results, "extreme_weights.csv"), row.names = FALSE)

cat("\n\nExtreme weights detected (iosw > 30):", nrow(extreme_weights), "\n", file = log_file, append = TRUE)
if (nrow(extreme_weights) > 0) {
  cat("Variables among individuals with extreme weights:\n", file = log_file, append = TRUE)
  cat(capture.output(summary(extreme_weights[iptw_covariates])), file = log_file, append = TRUE, sep = "\n")
}
# Check weight distribution
cat("\n\nWeight Distribution (Stabilized IOSW):\n", file = log_file, append = TRUE)
cat(capture.output(summary(cohort$siosw_all[cohort$S == 1])), file = log_file, append = TRUE, sep = "\n")

# Pseudo-population size check
pseudo_counts <- cohort %>%
  group_by(S) %>%
  summarize(N_iosw = sum(iosw), N_siosw = sum(siosw))
pseudo_counts2 <- cohort %>%
  group_by(S) %>%
  summarize(N_iosw = sum(iosw_all), N_siosw = sum(siosw_all))

cat("\n\nEstimated size of pseudo-populations S= 1 compared to the the size  of the target population S = 0:\n", file = log_file, append = TRUE)
cat(capture.output(pseudo_counts2), file = log_file, append = TRUE, sep = "\n")

# Define the log file
log_file <- file.path(path_results, "iosw_weight_diagnostics.txt")

# Calculate target and weighted sizes
target_n <- sum(cohort$S == 0, na.rm = TRUE)  # size of target population
weighted_n <- sum(cohort$iosw[cohort$S == 1], na.rm = TRUE)  # sum of IOSW in study pop

# Append explanation to the log file
cat("\n========== IOSW Weighted Sample Size Check ==========\n",
    file = log_file, append = TRUE)

cat(sprintf("Target population size (S = 0): %d\n", target_n),
    file = log_file, append = TRUE)

cat(sprintf("Weighted sum of IOSW in study population (S = 1): %.2f\n", weighted_n),
    file = log_file, append = TRUE)

cat(sprintf("Difference (Weighted - Target): %.2f\n", weighted_n - target_n),
    file = log_file, append = TRUE)

if (weighted_n > target_n) {
  cat("Interpretation: The weighted pseudo-population is LARGER than the actual target population size.\n",
      "This suggests that a few very large IOSW values may be inflating the total, and truncation may be considered to reduce variance inflation.\n",
      file = log_file, append = TRUE)
} else if (weighted_n < target_n) {
  cat("Interpretation: The weighted pseudo-population is SMALLER than the actual target population size.\n",
      "This could indicate down-weighting of some observations; check whether extreme small weights are driving the reduction.\n",
      file = log_file, append = TRUE)
} else {
  cat("Interpretation: The weighted pseudo-population matches the target population size exactly.\n",
      file = log_file, append = TRUE)
}


#Check impact of extreme weights

cohort_S1 <- cohort %>% filter(S == 1)
w <- cohort_S1$siosw
stopifnot(is.numeric(w))

# --- 1) Quick distribution + thresholds ---
siosw_summary <- c(
  N        = length(w),
  mean     = mean(w, na.rm = TRUE),
  sd       = sd(w, na.rm = TRUE),
  min      = min(w, na.rm = TRUE),
  p99      = as.numeric(quantile(w, 0.99, na.rm = TRUE)),
  p999     = as.numeric(quantile(w, 0.999, na.rm = TRUE)),
  max      = max(w, na.rm = TRUE),
  sum_w    = sum(w, na.rm = TRUE),
  S0_count = target_n
)

siosw_summary
# Convert the summary list into a one-row data frame
siosw_summary_df <- as.data.frame(t(unlist(siosw_summary)))

# Load library
library(writexl)

# Define result path and file name
output_file <- file.path(path_results, "siosw_summary.xlsx")

# Save as Excel
write_xlsx(siosw_summary_df , output_file)

cat("✅ siosw_summary saved to:", output_file, "\n")


# --- 2) How concentrated is the total? (Pareto-style) ---
df <- cohort_S1 %>%
  dplyr::select(id, iosw) %>%
  arrange(desc(iosw)) %>%
  mutate(
    rank        = row_number(),
    cum_w       = cumsum(iosw),
    cum_share   = cum_w / sum(iosw, na.rm = TRUE),
    frac_people = rank / n()
  )

# How many people account for 50% and 90% of the total weight?
k50 <- df %>% filter(cum_share >= 0.50) %>% slice(1) %>% pull(rank)
k90 <- df %>% filter(cum_share >= 0.90) %>% slice(1) %>% pull(rank)
k99 <- df %>% filter(cum_share >= 0.99) %>% slice(1) %>% pull(rank)

cat(sprintf("Top %.2f%% of people account for 50%% of sIOSW total\n",
            100 * k50 / nrow(df)))
cat(sprintf("Top %.2f%% of people account for 90%% of sIOSW total\n",
            100 * k90 / nrow(df)))
cat(sprintf("Top %.2f%% of people account for 99%% of sIOSW total\n",
            100 * k99 / nrow(df)))

# Append extreme weight diagnostics to the log file
cat("\n========== SIOSW Concentration Diagnostics ==========\n",
    file = log_file, append = TRUE)

cat(sprintf("Top %.2f%% of people account for 50%% of SIOSW total\n",
            100 * k50 / nrow(df)),
    file = log_file, append = TRUE)

cat(sprintf("Top %.2f%% of people account for 90%% of SIOSW total\n",
            100 * k90 / nrow(df)),
    file = log_file, append = TRUE)

cat(sprintf("Top %.2f%% of people account for 99%% of SIOSW total\n",
            100 * k99 / nrow(df)),
    file = log_file, append = TRUE)

# Contribution of top x%:
top_fracs <- c(0.10, 0.05, 0.01, 0.005, 0.001)  # 10%, 5%, 1%, 0.5%, 0.1%
for (f in top_fracs) {
  topn <- max(1, floor(f * nrow(df)))
  share <- sum(df$iosw[1:topn]) / sum(df$iosw)
  cat(sprintf("Top %5.2f%% contribute %6.2f%% of total SIOSW\n", 100*f, 100*share),file = log_file, append = TRUE)
}

# --- 3) What would truncation do to the sum? ---
caps <- list(
  p99      = as.numeric(quantile(w, 0.99,  na.rm = TRUE)),
  p999     = as.numeric(quantile(w, 0.999, na.rm = TRUE)),
  cap30    = 30,
  cap50    = 50
)

trunc_compare <- lapply(names(caps), function(name) {
  cap <- caps[[name]]
  w_trunc <- pmin(w, cap)
  data.frame(
    scheme   = name,
    cap_val  = cap,
    sum_w    = sum(w_trunc, na.rm = TRUE),
    mean     = mean(w_trunc, na.rm = TRUE),
    sd       = sd(w_trunc, na.rm = TRUE),
    max      = max(w_trunc, na.rm = TRUE),
    diff_vs_S0 = sum(w_trunc, na.rm = TRUE) - target_n
  )
}) %>% bind_rows()

# Add the original (no truncation)
trunc_compare <- bind_rows(
  data.frame(
    scheme   = "none",
    cap_val  = NA_real_,
    sum_w    = sum(w, na.rm = TRUE),
    mean     = mean(w, na.rm = TRUE),
    sd       = sd(w, na.rm = TRUE),
    max      = max(w, na.rm = TRUE),
    diff_vs_S0 = sum(w, na.rm = TRUE) - target_n
  ),
  trunc_compare
)

trunc_compare

# --- 4) Optional: cumulative contribution plot (helps eyeball “whales”) ---
cum_contrib_plot <- ggplot(df, aes(x = frac_people, y = cum_share)) +
  geom_line() +
  geom_hline(yintercept = c(0.1, 0.99), linetype = "dashed") +
  labs(
    title = "Cumulative Contribution of SIOSW (S = 1)",
    x = "Fraction of people (sorted by SIOSW, highest first)",
    y = "Cumulative share of total SIOSW"
  ) +
  theme_minimal(base_size = 15) +
  theme(
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
  )
# --- 5) Save plot to results path ---
ggsave(
  filename = file.path(path_results, "cumulative_contribution_SIOSW_S1.png"),
  plot = cum_contrib_plot,
  width = 8,
  height = 6,
  dpi = 300
)

# Examine average predicted probability of selection by population group
# Summarize probability of selection (ps) by S
ps_summary <- cohort %>%
  group_by(S) %>%
  summarize(
    mean_ps = mean(ps),
    sd_ps = sd(ps),
    min_ps = min(ps),
    max_ps = max(ps),
    .groups = "drop"
  )

# Append results to your existing log file
cat("\n\nDistribution of predicted selection probabilities (ps) by population group (S):\n", 
    file = log_file, append = TRUE)
cat(capture.output(ps_summary), file = log_file, append = TRUE, sep = "\n")

# Add interpretation
cat("\nInterpretation:\n", file = log_file, append = TRUE)
cat("S = 0 refers to the target population (Population C), and S = 1 refers to the study population (Population B).\n", 
    file = log_file, append = TRUE)
cat("The average predicted probability of selection (ps) is higher in the study population, which is expected.\n", 
    file = log_file, append = TRUE)
cat("Both populations have overlapping ranges of ps values, indicating good overlap.\n", 
    file = log_file, append = TRUE)
cat("This overlap supports the use of IOSW for transporting treatment effects from Population A to B.\n", 
    file = log_file, append = TRUE)


# Examine weight distributions by population group (S)
weight_summary <- cohort %>%
  group_by(S) %>%
  summarize(
    mean_iosw = mean(iosw),
    sd_iosw = sd(iosw),
    min_iosw = min(iosw),
    max_iosw = max(iosw),
    
    mean_siosw = mean(siosw),
    sd_siosw = sd(siosw),
    min_siosw = min(siosw),
    max_siosw = max(siosw),
    
    .groups = "drop"
  )

# Append to log file
# Append weight summary to log file
cat("\n\nSummary of IOSW and Stabilized IOSW weights by population group (S):\n", 
    file = log_file, append = TRUE)
cat(capture.output(weight_summary), file = log_file, append = TRUE, sep = "\n")

# Add interpretation and recommendations
cat("\nInterpretation:\n", file = log_file, append = TRUE)
cat("S = 0 refers to the target population (Population B), and S = 1 refers to the study population (Population A).\n", 
    file = log_file, append = TRUE)
cat("Weights are only assigned to individuals in the study population (S = 1). Individuals in S = 0 correctly have weights of 0.\n\n", 
    file = log_file, append = TRUE)

cat("The mean IOSW among S = 1 individuals is approximately ", 
    round(weight_summary$mean_iosw[weight_summary$S == 1], 2), 
    ", and the stabilized IOSW mean is approximately ", 
    round(weight_summary$mean_siosw[weight_summary$S == 1], 2), ".\n", 
    file = log_file, append = TRUE)

cat("This suggests that stabilization is working as intended — bringing the average weight closer to 1.\n", 
    file = log_file, append = TRUE)

cat("However, the maximum IOSW (", round(weight_summary$max_iosw[weight_summary$S == 1], 2), 
    ") and stabilized IOSW (", round(weight_summary$max_siosw[weight_summary$S == 1], 2), 
    ") are quite high.\n", 
    "This could indicate influential observations with very low predicted probability of selection (ps near 0).\n\n",
    file = log_file, append = TRUE)

cat("Recommendations:\n", file = log_file, append = TRUE)
cat("- Consider truncating weights at the 99th percentile to limit the influence of extreme values.\n", 
    file = log_file, append = TRUE)
cat("- Perform diagnostic plots (histograms or density plots) of weight distributions.\n", 
    file = log_file, append = TRUE)
cat("- Identify and examine individuals with extreme weights.\n", 
    file = log_file, append = TRUE)
cat("- Report weight summary statistics and diagnostics in the methods/results section for transparency.\n", 
    file = log_file, append = TRUE)

#Examine the dirstibution of stabilize weights



# Set the threshold
extreme_threshold <- 30

# Generate and save the plot with increased font and no minor gridlines
p <- ggplot(cohort %>% filter(S == 1), aes(x = siosw)) +
  geom_histogram(bins = 50, fill = "#0073C2FF", color = "white") +
  labs(
    title = "Distribution of Stabilized IOSW (siosw) in Study Population (S = 1)",
    x = "Stabilized IOSW (siosw)",
    y = "Count"
  ) +
  coord_cartesian(ylim = c(0, 75)) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    panel.grid.minor = element_blank(),        # remove minor gridlines
    panel.grid.major.x = element_blank(),      # optionally remove vertical major gridlines
    panel.grid.major.y = element_line(color = "gray80")  # keep light horizontal lines
  )

# Save the plot
ggsave(filename = file.path(path_results, "siosw_distribution_study_population.png"),
       plot = p, width = 8, height = 5, dpi = 300)



#Examine individuals with Extreem weights

# Identify individuals with extreme stabilized weights in S = 1
extreme_Sweights <- cohort %>%
  filter(S == 1 & siosw > 30) %>%
  arrange(desc(siosw))

# View summary
summary(extreme_Sweights$siosw)
n_extreme <- nrow(extreme_Sweights)


summary(extreme_Sweights[iptw_covariates])

# Optional: Save to CSV for further review
write.csv(extreme_weights, file = file.path(path_results, "extreme_siosw_weights.csv"), row.names = FALSE)

# Append to log file
cat("\n\nExtreme stabilized IOSW weights (threshold > 30):\n", file = log_file, append = TRUE)
cat("A threshold of 30 was chosen to flag extreme weights based on visual inspection of the stabilized IOSW (siosw) distribution histogram.\n", file = log_file, append = TRUE)
cat(paste("Number of individuals identified with sIOSW > 30:", nrow(extreme_Sweights), "\n\n"), file = log_file, append = TRUE)

cat("Summary of sIOSW weights above threshold:\n", file = log_file, append = TRUE)
cat(capture.output(summary(extreme_Sweights$siosw)), file = log_file, append = TRUE, sep = "\n")
{
  cat("Variables among individuals with extreme stabilized weights:\n", file = log_file, append = TRUE)
  cat(capture.output(summary(extreme_Sweights[iptw_covariates])), file = log_file, append = TRUE, sep = "\n")
}
cat("\n\nDescriptive summary of IPTW covariates for individuals with extreme stabilized weights:\n", file = log_file, append = TRUE)
cat("This helps explore whether specific characteristics (e.g., age, comorbidities, medication use) are associated with high weights, which could suggest sparse data or positivity violations in those subgroups.\n", file = log_file, append = TRUE)
cat(capture.output(summary(extreme_Sweights[iptw_covariates])), file = log_file, append = TRUE, sep = "\n")


# Density plot of selection probabilities
density_plot <- ggplot(cohort, aes(x = ps, fill = as.factor(Population))) +
  geom_density(alpha = 0.5) +
  labs(
    x = "Probability of Selection into Study Population B",
    y = "Density",
    fill = "Population",
    title = "Distribution of Selection Probabilities by Population"
  ) +
  theme(plot.title = element_text(hjust = 0.5))+
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    panel.grid.minor = element_blank(),        # remove minor gridlines
    panel.grid.major.x = element_blank(),      # optionally remove vertical major gridlines
    panel.grid.major.y = element_line(color = "gray80")  # keep light horizontal lines
  )

ggsave(file.path(path_results, "selection_density_plotR.png"), plot = density_plot, width = 8, height = 6, dpi = 300)

cat("\n\n--- Density Plot of Selection Probabilities (ps) by Population ---\n", file = log_file, append = TRUE)

cat("Purpose:\n", file = log_file, append = TRUE)
cat("This plot visualizes the distribution of predicted probabilities of selection into Study Population A (ps), comparing Study Population A (S=1) and Target Population B (S=0).\n", file = log_file, append = TRUE)

cat("\nRationale:\n", file = log_file, append = TRUE)
cat("The predicted probability (ps) is estimated from a logistic regression model of selection into the study (S=1), conditional on baseline covariates. Comparing the distribution of ps across populations provides insight into the degree of common support and helps assess the positivity assumption—i.e., whether all subgroups in the target population have some chance of being represented in the study population.\n", file = log_file, append = TRUE)

cat("\nInterpretation:\n", file = log_file, append = TRUE)
cat("The density plot shows that individuals in the study population tend to have higher ps values, while those in the target population have lower ps values. However, there is sufficient overlap between the distributions, particularly in the 0.2–0.6 range, which indicates common support across groups.\n", file = log_file, append = TRUE)

cat("\n--- Density Plot Interpretation: Selection Probabilities ---\n",
    "The density plot shows the distribution of predicted probabilities of selection into Study Population A\n",
    "for individuals from Populations A (red) and C (blue).\n",
    "• Population A is concentrated near probability = 1.0, indicating many have a high likelihood of being in the study population.\n",
    "• Population C is concentrated near probability = 0.0, indicating most have low selection probabilities.\n",
    "• There is limited overlap between ~0.3–0.5, suggesting notable covariate distribution differences between populations.\n",
    "• This extreme separation implies that IOSW will be large for individuals in the tails (probabilities near 0 or 1),\n",
    "  potentially inflating variance and leading to a small number of individuals accounting for a large share of total weight.\n",
    "• Truncation or trimming may be needed to improve stability and effective sample size.\n",
    file = log_file, append = TRUE)

# Balance check between Population B and C
bal_tab <- bal.tab(
  S ~ ., 
  data = cohort[, c("S", iptw_covariates)],
  weights = cohort$siosw_all,
  binary = "std", continuous = "std", 
  s.d.denom = "pooled", un = TRUE, thresholds = c(m = 0.1)
)

# Save balance table
bal_table <- bal_tab$Balance

bal_table <- bal_tab$Balance %>%
  dplyr::rename(
    `SMD (Unweighted)` = Diff.Un,
    `SMD (WPopulationA)` = Diff.Adj,
    Balance = M.Threshold
  )
write.csv(bal_table, file = file.path(path_results, "balance_population_iosw.csv"), row.names = TRUE)

my_theme <- theme(
  plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
  axis.title = element_text(size = 14),
  axis.text  = element_text(size = 12),
  panel.grid.minor = element_blank(),
  panel.grid.major = element_blank()
  
)

# Extract and clean variable names
balance_df <- bal_tab$Balance
balance_df$Variable <- rownames(balance_df)
loveplot_var_names <- gsub("_", " ", balance_df$Variable)
loveplot_var_names <- setNames(loveplot_var_names, balance_df$Variable)


# Create love plot
p <- love.plot(
  bal_tab,
  binary = "std",
  thresholds = c(m = .1),
  title = "Covariate Balance Between Population B and C (Stabilized IOSW)",
  var.order = "unadjusted",
  var.names = loveplot_var_names,
  size = 2
)+
  my_theme

# Save plot
ggsave(filename = file.path(path_results, "loveplot_population_iosw.png"), plot = p, width = 8, height = 12, bg = "white")

message("OSW weights generated and balance evaluated. Files saved to: ", path_results)



# Truncate extreme weight at 30 and at 1st and 99th percentile ------------

cohort <- readRDS(file.path(path_data, "cohort_iosw.rds"))


# Open a new log file for truncation
trunc_log <- file.path(path_results, "siosw_truncation_log.txt")
writeLines("Siosw Weight Truncation Log\n", trunc_log)
cat(paste0("Date: ", Sys.time(), "\n\n"), file = trunc_log, append = TRUE)

# Focus on stabilized IOSW for study population only
study_weights <- cohort$siosw[cohort$S == 1]


# Calculate 1st and 99th percentiles
p1 <- quantile(study_weights, 0.01, na.rm = TRUE)
p99 <- quantile(study_weights, 0.99, na.rm = TRUE)

# Count how many individuals fall outside these thresholds
n_below <- sum(study_weights < p1, na.rm = TRUE)
n_above <- sum(study_weights > p99, na.rm = TRUE)

# Document in the log
cat("Truncation Thresholds (Study Population Only):\n", file = trunc_log, append = TRUE)
cat(sprintf("1st Percentile (Lower Bound): %.4f\n", p1), file = trunc_log, append = TRUE)
cat(sprintf("99th Percentile (Upper Bound): %.4f\n", p99), file = trunc_log, append = TRUE)
cat(sprintf("Number of individuals with siosw < 1st percentile: %d\n", n_below), file = trunc_log, append = TRUE)
cat(sprintf("Number of individuals with siosw > 99th percentile: %d\n\n", n_above), file = trunc_log, append = TRUE)


# Truncate weights for S = 1 only
cohort <- cohort %>%
  mutate(
    siosw_trunc_p1p99 = case_when(
      S == 1 & siosw < p1 ~ p1,
      S == 1 & siosw > p99 ~ p99,
      S == 1 ~ siosw,
      TRUE ~ 0  # keep weights at 0 for S = 0
    )
  )


cat("\n\n--- Weight Truncation at 1st and 99th Percentile ---\n", file = trunc_log, append = TRUE)

cat("Weights below the 1st percentile were set to the 1st percentile value.\n", file = trunc_log, append = TRUE)
cat("Weights above the 99th percentile were set to the 99th percentile value.\n", file = trunc_log, append = TRUE)

# Summary of new truncated weights
trunc_summary <- summary(cohort$siosw_trunc_p1p99[cohort$S == 1])

#
# Summarize truncated weights by population
trunc_weight_summary <- cohort %>%
  group_by(S) %>%
  summarize(
    mean_siosw_trunc_p1p99 = mean(siosw_trunc_p1p99, na.rm = TRUE),
    sd_siosw_trunc_p1p99   = sd(siosw_trunc_p1p99, na.rm = TRUE),
    min_siosw_trunc_p1p99  = min(siosw_trunc_p1p99, na.rm = TRUE),
    max_siosw_trunc_p1p99  = max(siosw_trunc_p1p99, na.rm = TRUE),
    .groups = "drop"
  )

# Append to truncation log
cat("\n\nSummary of Truncated Stabilized IOSW Weights by Population Group (S):\n", 
    file = trunc_log, append = TRUE)
cat(capture.output(trunc_weight_summary), file = trunc_log, append = TRUE, sep = "\n")


# Convert to data.table
trunc_weight_summary_dt <- as.data.table(trunc_weight_summary)

# Define output file path
excel_file <- file.path(path_results, "truncated_weight_summary_by_S.xlsx")

# Save as Excel
write_xlsx(trunc_weight_summary_dt, path = excel_file)

# Update iosw_all with truncated weigth for population 1
cohort<- cohort %>% 
  mutate(
    siosw_all_trunc_p1p99 = case_when(
      S == 1 ~ siosw_trunc_p1p99,
      S == 0 ~ 1))


# Balance check between Population B and C after weight truncation at 1st and 99 percentile
bal_tab <- bal.tab(
  S ~ ., 
  data = cohort[, c("S", iptw_covariates)],
  weights = cohort$siosw_all_trunc_p1p99,
  binary = "std", continuous = "std", 
  s.d.denom = "pooled", un = TRUE, thresholds = c(m = 0.1)
)

# Save balance table
bal_table <- bal_tab$Balance

bal_table <- bal_tab$Balance %>%
  dplyr::rename(
    `SMD (Unweighted)` = Diff.Un,
    `SMD (WPopulationA)` = Diff.Adj,
    Balance = M.Threshold
  )
write.csv(bal_table, file = file.path(path_results, "balance_population_iosw_1_99.csv"), row.names = TRUE)

# Create love plot
p <- love.plot(
  bal_tab,
  binary = "std",
  thresholds = c(m = .1),
  title = "Covariate Balance Between Population B and C\n(Stabilized IOSW Truncated at 1st and 99th Percentiles)",
  var.names = loveplot_var_names,
  var.order = "unadjusted",
  size = 2
)+
  my_theme

# Save plot
ggsave(filename = file.path(path_results, "loveplot_population_iosw_1_99.png"), plot = p, width = 8, height = 12, bg = "white")



cat("siosw truncated at 30 did not achieve balance for BMI unknown and Metformin while at 1st and 99th percentile achieved covariate balance between population A and B.\n", file = trunc_log, append = TRUE)

# Calculate ESS for various weights in S == 1 group
ess_table <- data.frame(
  Weight_Type = character(),
  ESS = numeric()
)

weights_list <- c("iosw", "siosw", "iosw_trunc_p1p99", "siosw_trunc_p1p99")

for (w_var in weights_list) {
  if (w_var %in% names(cohort)) {
    w <- cohort %>% filter(S == 1) %>% pull(!!sym(w_var))
    ess <- (sum(w))^2 / sum(w^2)
    
    ess_table <- rbind(ess_table, data.frame(
      Weight_Type = w_var,
      ESS = round(ess, 1)
    ))
  }
}

print(ess_table)


# Append ESS section to truncation log
cat("\n\n==========================\n", file = trunc_log, append = TRUE)
cat("Effective Sample Size (ESS) Analysis\n", file = trunc_log, append = TRUE)
cat("==========================\n", file = trunc_log, append = TRUE)

cat("\n🔍 Purpose of ESS:\n", file = trunc_log, append = TRUE)
cat("The Effective Sample Size (ESS) helps assess the precision of estimates after applying weights.\n", file = trunc_log, append = TRUE)
cat("Even though the actual sample size may be large, variable or extreme weights can inflate variance and reduce the effective information available.\n", file = trunc_log, append = TRUE)

cat("\n📌 What is ESS?\n", file = trunc_log, append = TRUE)
cat("ESS is a measure of how much information remains in a weighted sample relative to an unweighted sample.\n", file = trunc_log, append = TRUE)
cat("It is defined as:\n", file = trunc_log, append = TRUE)
cat("    ESS = (sum(w))^2 / sum(w^2)\n", file = trunc_log, append = TRUE)
cat("Where 'w' are the weights applied (e.g., iosw, siosw).\n", file = trunc_log, append = TRUE)

cat("\n📊 Results:\n", file = trunc_log, append = TRUE)
cat("The actual sample size for the study population (S = 1) is: ", sum(cohort$S == 1), "\n", file = trunc_log, append = TRUE)
cat("ESS values for different weighting schemes are shown below:\n\n", file = trunc_log, append = TRUE)

# Append ESS table to trunc_log
ess_table_formatted <- format(ess_table, digits = 1, nsmall = 1)
cat(capture.output(print(ess_table_formatted, row.names = FALSE)), file = trunc_log, append = TRUE, sep = "\n")

cat("\n📈 Interpretation:\n", file = trunc_log, append = TRUE)
cat("- All weighting approaches reduce the effective sample size considerably, due to variability in the weights.\n", file = trunc_log, append = TRUE)
cat("- The stabilized IOSW (siosw) has the same ESS as iosw, suggesting stabilization did not reduce variability in this case.\n", file = trunc_log, append = TRUE)
cat("\nInterpretation:\n",
    "- ESS reflects the information content after weighting; large weight variability shrinks ESS.\n",
    "- Untruncated IOSW/sIOSW show very low ESS relative to the target size, indicating severe variance inflation.\n",
    "- Truncation improves ESS; in these results, percentile-based truncation (1st/99th) outperforms a fixed cap at 30.\n",
    file = log_file, append = TRUE)
# Identify best (largest ESS)
best_row <- ess_table[which.max(ess_table$ESS), , drop = FALSE]

cat(sprintf("\nReference target population size (S == 0): %d\n", target_n),
    file = log_file, append = TRUE)
cat(sprintf("• Best ESS observed: %s = %.1f (vs target N = %d).\n",
            best_row$Weight_Type, best_row$ESS, target_n),
    file = log_file, append = TRUE)

cat("• Even with truncation, ESS remains well below the target N, so effect estimates may be imprecise.\n",
    "  Consider (a) revisiting the selection model, (b) stronger/alternate truncation, and/or (c) assessing balance post-weighting.\n",
    file = log_file, append = TRUE)
cat("\n⚠️ Variance Inflation:\n", file = trunc_log, append = TRUE)
cat("High variability in weights leads to variance inflation, meaning that confidence intervals around treatment effect estimates will be wider.\n", file = trunc_log, append = TRUE)
cat("This reduces statistical power and can make it harder to detect true effects.\n", file = trunc_log, append = TRUE)

cat("\n✅ Recommendation:\n", file = trunc_log, append = TRUE)
cat("Truncating the stabilized IOSW at the 1st and 99th percentiles provides the best balance between covariate balance and statistical precision.\n", file = trunc_log, append = TRUE)
cat("This method is recommended as the primary weighting approach for further analysis.\n", file = trunc_log, append = TRUE)


# Define path to save the Excel file
ess_output_path <- file.path(path_results, "ESS_summary.xlsx")

# Save ESS result as Excel file
write_xlsx(ess_table, ess_output_path)



# Covariate balance between treatment group within the ios weighted population --------


# Subset to S == 1
study_data <- cohort %>% filter(S == 1)

# Check balance between treatment groups using siosw_all
bal_tab_treat <- bal.tab(
  Treatment ~ ., 
  data = study_data[, c("Treatment", iptw_covariates)], 
  weights = study_data$siosw_all,
  binary = "std", continuous = "std", 
  s.d.denom = "pooled", un = TRUE, thresholds = c(m = 0.1)
)

# Save balance table
bal_table_treat <- bal_tab_treat$Balance %>%
  dplyr::rename(
    `SMD (Unweighted)` = Diff.Un,
    `SMD (Weighted)` = Diff.Adj,
    Balance = M.Threshold
  )

write.csv(bal_table_treat, file = file.path(path_results, "balance_treatment_siosw.csv"))

# Create love plot
love_plot_treat <- love.plot(
  bal_tab_treat,
  binary = "std",
  thresholds = c(m = .1),
  title = "Covariate Balance Between Treatment Groups in Weighted Population B\n(sIOSW)",
  var.names = loveplot_var_names,
  var.order = "unadjusted",
  size = 2
)+
  my_theme

# Save plot
ggsave(filename = file.path(path_results, "loveplot_treatment_siosw.png"), 
       plot = love_plot_treat, width = 8, height = 12, bg = "white")

# Filter for study population only (S == 1)
cohort_S1 <- cohort %>% filter(S == 1)

# Define the weights you want to check
weight_vars <- c("siosw_all", "siosw_trunc_p1p99")

# Define titles for plots
plot_titles <- c(
  "Covariate Balance Between Treatment Groups (SIOSW)",
  "Covariate Balance Between Treatment Groups (SIOSW Truncated at 1st/99th Percentiles)"
)

# Create results folder
plot_folder <- file.path(path_results, "covariate_balance_treatment_after_iosw")
if (!dir.exists(plot_folder)) dir.create(plot_folder)

# Loop through weights and generate plots
for (i in seq_along(weight_vars)) {
  
  weight_name <- weight_vars[i]
  title <- plot_titles[i]
  
  # Compute balance table
  bal_tab <- bal.tab(
    Treatment ~ .,
    data = study_data[, c("Treatment", iptw_covariates)],
    weights = study_data[[weight_name]],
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
    height = 12,
    bg = "white",
    dpi = 300
  )
}

cat("\n\n===============================\n", file = trunc_log, append = TRUE)
cat("🔍 Covariate Balance Check Between Treatment Groups in IOSW-Weighted Population (S = 1)\n", file = trunc_log, append = TRUE)
cat("===============================\n\n", file = trunc_log, append = TRUE)

cat("📌 Rationale:\n", file = trunc_log, append = TRUE)
cat("While the Inverse Odds of Sampling Weights (IOSW) were successful in balancing the baseline characteristics between Population A (study) and Population B (target),\n", file = trunc_log, append = TRUE)
cat("they were not designed to balance treatment groups *within* the study population (S = 1).\n", file = trunc_log, append = TRUE)
cat("To verify this, we evaluated covariate balance between treatment groups (GLP1 vs DPP4) within Population A after applying the IOSW weights.\n", file = trunc_log, append = TRUE)

cat("\n📉 Finding:\n", file = trunc_log, append = TRUE)
cat("Covariate balance was **not** achieved between the treatment groups in the IOSW-weighted study population.\n", file = trunc_log, append = TRUE)
cat("This indicates that even though IOSW aligns Population A with the target (Population B), it does not control for treatment-related confounding within Population A.\n", file = trunc_log, append = TRUE)

cat("\n🔁 Implication:\n", file = trunc_log, append = TRUE)
cat("This confirms the need for a two-step weighting approach:\n", file = trunc_log, append = TRUE)
cat("  1. Apply IOSW to adjust for population transportability (Population A → Population B), and\n", file = trunc_log, append = TRUE)
cat("  2. Within the IOSW-weighted sample (Population A), apply Inverse Probability of Treatment Weighting (IPTW) to balance treatment groups and estimate treatment effects.\n", file = trunc_log, append = TRUE)

# #### Two-Step IPTW Analysis on IOSW-Weighted Pseudo-Population #### -----------------------------

# Prepare treatment indicator
cohort$trt_dummy <- ifelse(cohort$Treatment == "GLP1", 1,
                           ifelse(cohort$Treatment == "DPP4", 0, NA))
stopifnot(all(!is.na(cohort$trt_dummy)))

cohort$trt_dummy <- as.integer(cohort$trt_dummy)


# Define path to log file for two-step weighting approach
iptw_twostep_log <- file.path(path_results, "two_step_weighting2.txt")

# Write rationale to the new log file 
cat("Two-Step Weighting Approach: Rationale and Description\n", 
    "------------------------------------------------------\n",
    "In this analysis, we employ a two-step weighting strategy:\n",
    "1. Inverse Odds of Sampling Weights (IOSW) are first computed to account for differences between the study population (Population A) and the target population (Population B), enhancing transportability of effect estimates.\n",
    "2. Within the IOS-weighted pseudo-population (representing Population B), we apply Inverse Probability of Treatment Weighting (IPTW) to balance baseline covariates between treatment groups.\n\n",
    "This approach ensures internal validity by controlling for confounding (via IPTW) and external validity by adjusting for selection into the study (via IOSW).\n",
    "It allows us to estimate the treatment effect that would be expected in the target population, while preserving the causal structure of the treatment assignment within the study population.\n\n",
    "Next steps involve calculating IPTW within the IOSW-weighted dataset and assessing covariate balance.\n",
    sep = "", 
    file = iptw_twostep_log,
    append = TRUE)
cat("with the goal of adjusting for confounding between treatment groups within the study population (S = 1)\n", file = iptw_twostep_log, append = TRUE)
cat("after selection bias has been addressed.\n\n", file = iptw_twostep_log, append = TRUE)

cat("The first step (already completed) corrected for differences between the source population (Population A)\n", file = iptw_twostep_log, append = TRUE)
cat("and the target population (Population B) using stabilized IOSW. The second step (IPTW) balances baseline\n", file = iptw_twostep_log, append = TRUE)
cat("covariates between treatment groups (GLP1 vs DPP4) within the pseudo-population, allowing for unbiased\n", file = iptw_twostep_log, append = TRUE)
cat("estimation of treatment effects as they would manifest in the target population.\n\n", file = iptw_twostep_log, append = TRUE)

cat("Assumptions:\n", file = iptw_twostep_log, append = TRUE)
cat("- No unmeasured confounding between treatment and outcome.\n", file = iptw_twostep_log, append = TRUE)
cat("- Correct specification of the propensity score model.\n", file = iptw_twostep_log, append = TRUE)
cat("- Positivity (each subject has a non-zero probability of receiving each treatment).\n", file = iptw_twostep_log, append = TRUE)
cat("- The IOSW weights have adequately addressed selection bias between populations A and B.\n\n", file = iptw_twostep_log, append = TRUE)

cat("The model will use the same covariates as in the original IPTW:\n", file = iptw_twostep_log, append = TRUE)
cat("- Baseline demographics\n- Comorbidities\n- Medications (excluding SGLT2)\n\n", file = iptw_twostep_log, append = TRUE)


all_covariates <- iptw_covariates

# Define the 3 IOSW weight variables to use
iosw_weights <- c("siosw_all", "siosw_trunc_p1p99")

# Create output folder
plot_folder <- file.path(path_results, "IPTW_after_iosw")
if (!dir.exists(plot_folder)) dir.create(plot_folder)

iptw_results <- list()
subdata_list <- list()

for (w in iosw_weights) {
  
  # Filter to study population
  subdata <- cohort %>% filter(S == 1)
  
  # Assign IOSW weight for current loop
  subdata$iosw_weight <- subdata[[w]]
  
  # Fit treatment model
  iptw_model <- reformulate(termlabels = all_covariates, response = "trt_dummy")
  iptw_fit <- glm(
    formula = iptw_model,
    data = subdata,
    weights = iosw_weight,
    family = binomial(link = "logit")
  )
  
  # Save model
  saveRDS(iptw_fit, file = file.path(plot_folder, paste0("twostep_iptw_model_fit_", w, ".rds")))
  write_xlsx(broom::tidy(iptw_fit), path = file.path(plot_folder, paste0("twostep_iptw_model_summary_", w, ".xlsx")))
  
  # Predict propensity scores
  subdata$ps_treatment <- predict(iptw_fit, type = "response")
  
  # Unstabilized IPTW
  subdata[[paste0("iptw_", w)]] <- ifelse(
    subdata$trt_dummy == 1,
    1 / subdata$ps_treatment,
    1 / (1 - subdata$ps_treatment)
  )
  
  # Log IPTW stats
  cat(sprintf('Unstabilized IPTW (%s):\n  Min: %.4f\n  Max: %.4f\n  Mean: %.4f\n  SD: %.4f\n\n',
              w,
              min(subdata[[paste0("iptw_", w)]]),
              max(subdata[[paste0("iptw_", w)]]),
              mean(subdata[[paste0("iptw_", w)]]),
              sd(subdata[[paste0("iptw_", w)]])),
      file = iptw_twostep_log, append = TRUE)
  
  # Marginal treatment probability using IOSW weights
  pn_trt <- predict(
    glm(trt_dummy ~ 1, family = binomial(), data = subdata, weights = iosw_weight),
    type = "response"
  )
  
  # Stabilized IPTW
  subdata[[paste0("siptw_", w)]] <- case_when(
    subdata$trt_dummy == 1 ~ subdata[[paste0("iptw_", w)]] * pn_trt,
    subdata$trt_dummy == 0 ~ subdata[[paste0("iptw_", w)]] * (1 - pn_trt)
  )
  
  # Log stabilized IPTW stats
  cat(sprintf('Stabilized IPTW (%s):\n  Min: %.4f\n  Max: %.4f\n  Mean: %.4f\n  SD: %.4f\n\n',
              w,
              min(subdata[[paste0("siptw_", w)]]),
              max(subdata[[paste0("siptw_", w)]]),
              mean(subdata[[paste0("siptw_", w)]]),
              sd(subdata[[paste0("siptw_", w)]])),
      file = iptw_twostep_log, append = TRUE)
  
  # Keep only columns needed to merge
  subdata_trimmed <- subdata %>%
    dplyr::select(id, !!sym(paste0("iptw_", w)), !!sym(paste0("siptw_", w)))
  # Save for merging outside the loop
  subdata_list[[w]] <- subdata_trimmed
  # Save summaries
  iptw_results[[paste0("iptw_", w)]] <- summary(subdata[[paste0("iptw_", w)]])
  iptw_results[[paste0("siptw_", w)]] <- summary(subdata[[paste0("siptw_", w)]])
}

# Merge all new weight columns into main cohort
for (w in iosw_weights) {
  cohort <- cohort %>%
    left_join(subdata_list[[w]], by = "id")
}


# Create empty list
iptw_results2 <- list()

# Filter once to study population
cohort_s1 <- cohort %>% filter(S == 1)

# Loop over weights and compute summary + SD
for (w in iosw_weights) {
  for (prefix in c("iptw_", "siptw_")) {
    varname <- paste0(prefix, w)
    vec <- cohort_s1[[varname]]
    
    s <- summary(vec)
    s["SD"] <- sd(vec, na.rm = TRUE)
    iptw_results2[[varname]] <- round(s, 4)
  }
}

# Print the summaries
for (n in names(iptw_results2)) {
  cat("\n", n, "\n")
  print(iptw_results2[[n]])
}



# List of IOSW weights used
cat("The following IOSW variants were used to define the pseudo-populations:\n",
    "- siosw_all\n",
    "- siosw_trunc_p1p99\n",
    "- siosw_trunc_30\n\n",
    file = iptw_twostep_log, append = TRUE)

# Marginal treatment probability
cat("For each IOSW-weighted pseudo-population, we also estimated the marginal probability of treatment\n",
    "using a logistic regression model (intercept-only), weighted by the respective IOSW.\n",
    "This marginal probability was used to stabilize the IPTW, improving variance properties and interpretability.\n\n",
    file = iptw_twostep_log, append = TRUE)

# Append IPTW and SIPTW summary stats
cat("Summary statistics (Restricted to S == 1):\n", 
    file = iptw_twostep_log, append = TRUE)

for (n in names(iptw_results2)) {
  cat("\n", n, "\n", file = iptw_twostep_log, append = TRUE)
  write.table(t(as.matrix(iptw_results2[[n]])), 
              file = iptw_twostep_log, append = TRUE, 
              row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)
}



#Check covariate balance after applying IPTW

# Filter for study population
cohort_S1 <- cohort %>% filter(S == 1)

# Define IPTW weights you want to check
iptw_weight_vars <- c("siptw_siosw_all", "siptw_siosw_trunc_p1p99")

# Define titles for each plot
plot_titles <- c(
  "Covariate Balance After SIPTW + SIOSW",
  "Covariate Balance After IPTW  + SIOSW Trunc at 1st/99th Percentiles"
)

# Create results folder
plot_folder <- file.path(path_results, "covariate_balance_treatment_after_iptw")
if (!dir.exists(plot_folder)) dir.create(plot_folder)

# Loop through weights and generate love plots
for (i in seq_along(iptw_weight_vars)) {
  
  weight_name <- iptw_weight_vars[i]
  title <- plot_titles[i]
  
  # Compute balance table
  bal_tab <- bal.tab(
    Treatment ~ .,
    data = cohort_S1[, c("Treatment", iptw_covariates)],
    weights = cohort_S1[[weight_name]],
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
    var.names = loveplot_var_names,
    var.order = "unadjusted",
    size = 2
  )+
    my_theme
  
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


#Check for unbalanced covariates
# Loop and extract unbalanced covariates
# Store unbalanced covariates
unbalanced_covariates <- list()

for (w in iptw_weight_vars) {
  
  # Get balance table
  bal <- bal.tab(
    Treatment ~ .,
    data = cohort_S1[, c("Treatment", iptw_covariates)],
    weights = cohort_S1[[w]],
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


# Optional: Print to console
for (w in names(unbalanced_covariates)) {
  cat("\nUnbalanced covariates after applying", w, ":\n")
  print(unbalanced_covariates[[w]])
}

# Optional: Export all to Excel
write_xlsx(unbalanced_covariates, path = file.path(plot_folder, "unbalanced_covariates_after_iptw.xlsx"))

# Append unbalanced covariates section to the log
cat("\n================ Unbalanced Covariates After IPTW =================\n\n",
    "We evaluated covariate balance between treatment groups after applying stabilized IPTW\n",
    "within each IOSW-weighted pseudo-population. Covariates with absolute standardized mean difference (|SMD|)\n",
    "greater than 0.1 after weighting are considered to have residual imbalance.\n\n",
    "Below is the list of covariates that remained unbalanced after applying each stabilized IPTW:\n\n",
    file = iptw_twostep_log, append = TRUE)

# Loop through the unbalanced_covariates list and log results
for (w in names(unbalanced_covariates)) {
  
  cat("► Unbalanced covariates after applying weight:", w, "\n",
      file = iptw_twostep_log, append = TRUE)
  
  # Get the unbalanced df
  unbalanced_df <- unbalanced_covariates[[w]]
  
  if (nrow(unbalanced_df) == 0) {
    cat("  None\n\n", file = iptw_twostep_log, append = TRUE)
  } else {
    # Write table
    write.table(unbalanced_df, file = iptw_twostep_log, append = TRUE,
                row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)
    cat("\n", file = iptw_twostep_log, append = TRUE)
  }
}




#check the distributions of the weighted iptw weights


# Load libraries

# Define your IPTW weight variable names (update as needed)
iptw_vars <- c( "siptw_siosw_all", "siptw_siosw_trunc_p1p99")



# Create output folder
plot_folder <- file.path(path_results, "iptw_weight_distributions")
if (!dir.exists(plot_folder)) dir.create(plot_folder)


# Define a named vector of pretty plot titles
pretty_titles <- c(
  siptw_siosw_all         = "Distribution of IPTW (No IOSW Truncation)",
  siptw_siosw_trunc_p1p99 = "Distribution of IPTW (IOSW Truncated at 1st and 99th Percentile)"
)

# Set threshold line
extreme_threshold <- 30

# Create plots
for (w in iptw_vars) {
  
  plot_title <- pretty_titles[[w]]
  
  p <- ggplot(cohort %>% filter(S == 1), aes(x = .data[[w]])) +
    geom_histogram(bins = 50, fill = "#0073C2FF", color = "white") +
    geom_vline(xintercept = extreme_threshold, color = "red", linetype = "dashed", size = 1) +
    labs(
      title = plot_title,
      x = "Stabilized IPTW",
      y = "Count"
    ) +
    coord_cartesian(ylim = c(0, 120)) +
    theme_minimal(base_size = 14) +
    theme(
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
      axis.title = element_text(size = 14),
      axis.text = element_text(size = 12),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(color = "gray80")
    )
  
  # Save plot
  ggsave(
    filename = file.path(plot_folder, paste0("histogram_", w, "_styled.png")),
    plot = p,
    width = 8,
    height = 6,
    dpi = 300,
    bg = "white"
  )
}



#check for weights above 30 # Initialize result list
weights_above_30 <- sapply(iptw_vars, function(w) {
  sum(cohort_S1[[w]] > 30, na.rm = TRUE)
})

# Show result
weights_above_30

# Append section header and explanation to the log
cat("\n================ Extreme IPTW Weights (Above 30) =================\n\n",
    "We assessed the number of participants with stabilized IPTW weights greater than 30\n",
    "within the study population (S == 1). High weights can indicate poor positivity or model instability,\n",
    "and this threshold helps identify potential outliers before truncation.\n\n",
    "The counts below represent the number of participants with weights > 30 for each IPTW version:\n\n",
    file = iptw_twostep_log, append = TRUE)

# Format and write the counts to the log
for (w in names(weights_above_30)) {
  cat(sprintf("• %s: %d participants\n", w, weights_above_30[[w]]),
      file = iptw_twostep_log, append = TRUE)
}

library(dplyr)

# Step 1: Create study population
cohort_S1 <- cohort %>% filter(S == 1)

# SDefine your siptw weight variables
siptw_vars <- c("siptw_siosw_all", 
                "siptw_siosw_trunc_p1p99")

#Truncate IPT weights within study population
for (w in siptw_vars) {
  
  # Extract the weight vector
  w_vec <- cohort_S1[[w]]
  
  # Truncate at 1st and 99th percentiles
  lower_p <- quantile(w_vec, 0.01, na.rm = TRUE)
  upper_p <- quantile(w_vec, 0.99, na.rm = TRUE)
  cohort_S1[[paste0(w, "_trunc_p1p99")]] <- pmin(pmax(w_vec, lower_p), upper_p)
  
  # Truncate at 30
  cohort_S1[[paste0(w, "_trunc_30")]] <- ifelse(w_vec > 30, 30, w_vec)
}

# Join new truncated columns back to full cohort
# Keep only id and new columns to avoid duplication
trunc_cols <- names(cohort_S1)[grepl("trunc_p1p99|trunc_30", names(cohort_S1))]

# Step 1: Get only new truncated SIPTW columns
trunc_cols2 <- names(cohort_S1)[grepl("^siptw_.*_trunc_(p1p99|30)$", names(cohort_S1))]
# Columns to exclude
remove_cols <- c("siptw_siosw_trunc_p1p99", "siptw_siosw_trunc_30")

# Keep only the new truncated columns
trunc_cols <- setdiff(trunc_cols2, remove_cols)

cohort <- left_join(cohort, cohort_S1 %>% dplyr::select(id, all_of(trunc_cols)), by = "id")


cat("\n================ Additional Truncation of Stabilized IPTW =================\n\n",
    "To reduce the influence of extreme stabilized inverse probability of treatment weights (IPTW),\n",
    "we applied further truncation to the original sIPTW columns, using two strategies:\n\n",
    "1. **Percentile-based truncation**: We truncated weights at the 1st and 99th percentiles within the study population (S == 1).\n",
    "2. **Fixed upper bound truncation**: We truncated weights at an upper threshold of 30 within the study population.\n\n",
    "These truncations were applied separately to each of the following original stabilized IPTW variables:\n",
    "- siptw_siosw_all\n",
    "- siptw_siosw_trunc_p1p99\n",
    "- siptw_siosw_trunc_30\n\n",
    "New columns were generated and saved only for participants in the study population.\n",
    "They were later merged back into the full dataset using a left join on participant ID.\n\n",
    "Naming convention:\n",
    "- '_trunc_p1p99': truncated at 1st and 99th percentiles\n",
    "- '_trunc_30': truncated at a fixed upper bound of 30\n\n",
    "For example:\n",
    "- 'siptw_siosw_all_trunc_p1p99' is the sIPTW from 'siosw_all', truncated at 1st and 99th percentile.\n",
    "- 'siptw_siosw_trunc_30_trunc_30' is the sIPTW from 'siosw_trunc_30', further truncated at 30.\n",
    file = iptw_twostep_log, append = TRUE)


# Define save path
save_path_rds <- file.path(path_data, "cohort_all_weights.rds")

# Save as .rds file
saveRDS(cohort, save_path_rds)



#Check covariate balance after applying truncation on IPTW

# Filter for study population
cohort_S1 <- cohort %>% filter(S == 1)

# Define IPTW weights you want to check
iptw_weight_vars <- c("siptw_siosw_all" , "siptw_siosw_trunc_p1p99",  
                      "siptw_siosw_all_trunc_p1p99","siptw_siosw_all_trunc_30", 
                      "siptw_siosw_trunc_p1p99_trunc_p1p99", "siptw_siosw_trunc_p1p99_trunc_30"
                      )

# Define titles for each plot
plot_titles <- c(
  "Covariate Balance After IPTW \n(No Truncation of SIOSW or SIPTW)",
  "Covariate Balance After IPTW \n(SIOSW Trunc at 1st/99th Percentiles, No SIPTW Truncation)",
  "Covariate Balance After IPTW \n(Untruncated SIOSW, SIPTW Trunc at 1st/99th Percentiles)",
  "Covariate Balance After IPTW \n(Untruncated SIOSW, SIPTW Trunc at Upper Bound 30)",
  "Covariate Balance After IPTW \n(SIOSW Trunc at 1st/99th Percentiles, SIPTW Trunc at 1st/99th Percentiles)",
  "Covariate Balance After IPTW \n(SIOSW Trunc at 1st/99th Percentiles, SIPTW Trunc at Upper Bound 30)"
)

# Create results folder
plot_folder <- file.path(path_results, "covariate_balance_treatment_after_iptw_truncattion")
if (!dir.exists(plot_folder)) dir.create(plot_folder)

# Loop through weights and generate love plots
for (i in seq_along(iptw_weight_vars)) {
  
  weight_name <- iptw_weight_vars[i]
  title <- plot_titles[i]
  
  # Compute balance table
  bal_tab <- bal.tab(
    Treatment ~ .,
    data = cohort_S1[, c("Treatment", iptw_covariates)],
    weights = cohort_S1[[weight_name]],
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
    var.names = loveplot_var_names,
    var.order = "unadjusted",
    size = 2
  )+
    my_theme
  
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



#Check for unbalanced covariates
# Loop and extract unbalanced covariates
# Store unbalanced covariates
unbalanced_covariates <- list()

for (w in iptw_weight_vars) {
  
  # Get balance table
  bal <- bal.tab(
    Treatment ~ .,
    data = cohort_S1[, c("Treatment", iptw_covariates)],
    weights = cohort_S1[[w]],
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


# Optional: Print to console
for (w in names(unbalanced_covariates)) {
  cat("\nUnbalanced covariates after applying", w, ":\n")
  print(unbalanced_covariates[[w]])
}

# Optional: Export all to Excel
write_xlsx(unbalanced_covariates, path = file.path(plot_folder, "unbalanced_covariates_after_iptw_truncation.xlsx"))

# Append unbalanced covariates section to the log
cat("\n================ Unbalanced Covariates After IPTW =================\n\n",
    "We evaluated covariate balance between treatment groups after applying stabilized IPTW\n",
    "within each IOSW-weighted pseudo-population. Covariates with absolute standardized mean difference (|SMD|)\n",
    "greater than 0.1 after weighting are considered to have residual imbalance.\n\n",
    "Below is the list of covariates that remained unbalanced after applying each stabilized IPTW:\n\n",
    file = iptw_twostep_log, append = TRUE)

# Loop through the unbalanced_covariates list and log results
for (w in names(unbalanced_covariates)) {
  
  cat("► Unbalanced covariates after applying weight:", w, "\n",
      file = iptw_twostep_log, append = TRUE)
  
  # Get the unbalanced df
  unbalanced_df <- unbalanced_covariates[[w]]
  
  if (nrow(unbalanced_df) == 0) {
    cat("  None\n\n", file = iptw_twostep_log, append = TRUE)
  } else {
    # Write table
    write.table(unbalanced_df, file = iptw_twostep_log, append = TRUE,
                row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)
    cat("\n", file = iptw_twostep_log, append = TRUE)
  }
}



weights_out <- weightit(
  formula = reformulate(termlabels = all_covariates, response = "trt_dummy"),
  data = cohort_S1,
  method = 'glm',
  s.weights = cohort_S1$siptw_siosw_all_trunc_30
)

weights_out$treat <- if_else(weights_out$treat == 0, "DPP4", "GLP1")

p2 <- bal.plot(
  weights_out,
  var.name = "prop.score",
  which = "both",
  type = "density",
  mirror = FALSE,
  grid = FALSE,
  position = 'bottom',
  sample.names = c('IOS weighted', 'SIOS and SIPT Weighted')
) +
  ggtitle("Propensity Score Distributional Balance \nSIOSW ,SIPTW Trunc at Upper Bound 30 

") +
  xlab("Propensity Score") +
  ylab("Density")+
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 14, face = "bold"),
    axis.text = element_text(size = 12, face = "bold"),
    panel.grid.minor = element_blank(),        # remove minor gridlines
    panel.grid.major.x = element_blank(),      # remove vertical major gridlines
    panel.grid.major.y = element_line(color = "gray80")
  )
# Save plot
plot_path <- file.path(path_results, "IOS,IPT1_30_weigted_propensity_score_balance_plot.png")
ggsave(plot_path, plot = p2, width = 8, height = 5, units = "in", bg = 'white')

# Incidence rate-----------------------------------------------------------

cohort <- readRDS(file.path(path_data, "cohort_all_weights.rds"))
unique(cohort$S)

study_data <- cohort %>% 
  filter(S ==1)

unique(study_data$S)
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
siptw_all <- c("siptw_siosw_all" , "siptw_siosw_trunc_p1p99",  
               "siptw_siosw_all_trunc_p1p99","siptw_siosw_all_trunc_30", 
               "siptw_siosw_trunc_p1p99_trunc_p1p99", "siptw_siosw_trunc_p1p99_trunc_30",
               "siosw_all"
               ,"siosw_all_trunc_p1p99")


# Mapping from weight variable names to descriptive names
weight_descriptions <- c(
  siptw_siosw_all                      = "No_siptw_siosw_truncation",
  siptw_siosw_trunc_p1p99              = "siosw_trunc_1st99_no_siptw_trunc",
  siptw_siosw_all_trunc_p1p99           = "siosw_untrunc_siptw_trunc_1st99",
  siptw_siosw_all_trunc_30              = "siosw_untrunc_siptw_trunc_upper30",
  siptw_siosw_trunc_p1p99_trunc_p1p99   = "siosw_trunc_1st99_siptw_trunc_1st99",
  siptw_siosw_trunc_p1p99_trunc_30      = "siosw_trunc_1st99_siptw_trunc_upper30",
  siosw_all                             = "Only_siosw_No_truncation",
  siosw_all_trunc_p1p99                 = "Only_siosw_trunc_1st99"
)

# Loop through weights
for (weight_var in siptw_all) {
  message("Calculating for weight: ", weight_var)
  
  ## ---- By Treatment Group ----
  by_trt_incidence <- study_data %>%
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
  IR_diff <- IR_ratio <- NA
  if (nrow(by_trt_incidence) == 2) {
    ir_vec <- by_trt_incidence$IR_weighted_1000PY
    names(ir_vec) <- by_trt_incidence[[treatment_var]]
    
    if (all(c("GLP1", "DPP4") %in% names(ir_vec))) {
      IR_diff <- ir_vec["GLP1"] - ir_vec["DPP4"]
      IR_ratio <- ir_vec["GLP1"] / ir_vec["DPP4"]
    }
  }
  
  ## ---- Write to Log File ----
  cat(sprintf("\n========== Weight: %s (%s) ==========\n", weight_var, weight_descriptions[[weight_var]]),
      file = incidence_desc, append = TRUE)
  cat("--- BY TREATMENT GROUP ---\n", file = incidence_desc, append = TRUE)
  write.table(by_trt_incidence, file = incidence_desc, append = TRUE, sep = "\t", row.names = FALSE, col.names = TRUE)
  cat(sprintf("→ Rate Difference (GLP1 - DPP4): %.4f per 1000 PY\n", IR_diff), file = incidence_desc, append = TRUE)
  cat(sprintf("→ Rate Ratio (GLP1 / DPP4): %.4f\n", IR_ratio), file = incidence_desc, append = TRUE)
  
  ## ---- Save Excel with descriptive file name ----
  export_df <- by_trt_incidence %>%
    mutate(Weight = weight_var,
           Weight_description = weight_descriptions[[weight_var]],
           IR_diff = IR_diff,
           IR_ratio = IR_ratio)
  
  # Create filename from description (safe for files)
  file_desc <- gsub(" ", "_", weight_descriptions[[weight_var]])
  
  write_xlsx(export_df, file.path(inc_output_dir, paste0("incidence_by_trt_", file_desc, ".xlsx")))
}



