# Load necessary library
library(cobalt)
library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(tidyverse)
library(grid)

# Define paths and population labels
paths <- list(
  "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population A",
  "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population B",
  "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population C",
  "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population" ,  
)






# Set path to Population B output folder
path_results <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Reverse_Analysis"


# Load the SMD summary Excel file from this folder
smd_summary_path <- file.path(path_results, "smd_summary_table.xlsx")
smd_wide <- readxl::read_excel(smd_summary_path)

# Prepare data for Love plot using just observed and siptw columns
smd_long <- smd_wide %>%
  select(variable, observed, siptw) %>%
  pivot_longer(cols = c(observed, siptw), names_to = "Sample", values_to = "SMD") %>%
  mutate(Sample = recode(Sample,
                         observed = "Unweighted",
                         siptw = "Weighted"))

# Order variables by observed SMD descending for better plot ordering
smd_long$variable <- factor(
  smd_long$variable,
  levels = smd_wide$variable[order(smd_wide$observed, decreasing = TRUE)]
)

# Get the min and max SMD values (rounded for better axis scaling)
smd_min <- floor(min(smd_long$SMD, na.rm = TRUE) / 0.3) * 0.3
smd_max <- ceiling(max(smd_long$SMD, na.rm = TRUE) / 0.3) * 0.3

# Create the Love plot with custom x-axis scale
p <- ggplot(smd_long, aes(x = SMD, y = variable, color = Sample, shape = Sample)) +
  geom_point(size = 3) +
  geom_vline(xintercept = 0.1, linetype = "dashed", color = "gray40") +
  labs(
    title = "Love Plot: Standardized Mean Differences Before and After Weighting",
    x = "Absolute Standardized Mean Difference (|SMD|)",
    y = "Covariates",
    color = "Sample",
    shape = "Sample"
  ) +
  theme_minimal() +
  theme(legend.position = "top", axis.text.y = element_text(size = 14)) +
  scale_color_manual(values = c("Unweighted" = "red", "Weighted" = "blue")) +
  scale_shape_manual(values = c("Unweighted" = 16, "Weighted" = 17)) +
  scale_x_continuous(breaks = seq(smd_min, smd_max, by = 0.3),
                     limits = c(smd_min, smd_max))

# Print the plot
p

# Save the plot to the same folder
plot_path <- file.path(path_results, "love_plot_population.png")
ggsave(plot_path, p, width = 10, height = 10, units = "in", bg = "white")
cat("Love plot saved to:", plot_path, "\n")




#population C

# Set path to Population B output folder
path_results <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population C"

# Load the SMD summary Excel file from this folder
smd_summary_path <- file.path(path_results, "smd_summary_table.xlsx")
smd_wide <- readxl::read_excel(smd_summary_path)

# Prepare data for Love plot using just observed and siptw columns
smd_long <- smd_wide %>%
  select(variable, observed, siptw) %>%
  pivot_longer(cols = c(observed, siptw), names_to = "Sample", values_to = "SMD") %>%
  mutate(Sample = recode(Sample,
                         observed = "Unweighted",
                         siptw = "Weighted"))

# Order variables by observed SMD descending for better plot ordering
smd_long$variable <- factor(
  smd_long$variable,
  levels = smd_wide$variable[order(smd_wide$observed, decreasing = TRUE)]
)

# Get the min and max SMD values (rounded for better axis scaling)
smd_min <- floor(min(smd_long$SMD, na.rm = TRUE) / 0.3) * 0.3
smd_max <- ceiling(max(smd_long$SMD, na.rm = TRUE) / 0.3) * 0.3

# Create the Love plot with custom x-axis scale
p <- ggplot(smd_long, aes(x = SMD, y = variable, color = Sample, shape = Sample)) +
  geom_point(size = 3) +
  geom_vline(xintercept = 0.1, linetype = "dashed", color = "gray40") +
  labs(
    title = "Love Plot: Standardized Mean Differences Before and After Weighting",
    x = "Absolute Standardized Mean Difference (|SMD|)",
    y = "Covariates",
    color = "Sample",
    shape = "Sample"
  ) +
  theme_minimal() +
  theme(legend.position = "top", axis.text.y = element_text(size = 14)) +
  scale_color_manual(values = c("Unweighted" = "red", "Weighted" = "blue")) +
  scale_shape_manual(values = c("Unweighted" = 16, "Weighted" = 17)) +
  scale_x_continuous(breaks = seq(smd_min, smd_max, by = 0.3),
                     limits = c(smd_min, smd_max))

# Print the plot
p

# Save the plot to the same folder
plot_path <- file.path(path_results, "love_plot_population.png")
ggsave(plot_path, p, width = 10, height = 10, units = "in", bg = "white")
cat("Love plot saved to:", plot_path, "\n")


#Population A

# Set path to Population B output folder
path_results <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population A"


# Load the SMD summary Excel file from this folder
smd_summary_path <- file.path(path_results, "smd_summary_table.xlsx")
smd_wide <- readxl::read_excel(smd_summary_path)

# Prepare data for Love plot using just observed and siptw columns
smd_long <- smd_wide %>%
  select(variable, observed, siptw) %>%
  pivot_longer(cols = c(observed, siptw), names_to = "Sample", values_to = "SMD") %>%
  mutate(Sample = recode(Sample,
                         observed = "Unweighted",
                         siptw = "Weighted"))

# Order variables by observed SMD descending for better plot ordering
smd_long$variable <- factor(
  smd_long$variable,
  levels = smd_wide$variable[order(smd_wide$observed, decreasing = TRUE)]
)

# Get the min and max SMD values (rounded for better axis scaling)
smd_min <- floor(min(smd_long$SMD, na.rm = TRUE) / 0.3) * 0.3
smd_max <- ceiling(max(smd_long$SMD, na.rm = TRUE) / 0.3) * 0.3

# Create the Love plot with custom x-axis scale
p <- ggplot(smd_long, aes(x = SMD, y = variable, color = Sample, shape = Sample)) +
  geom_point(size = 3) +
  geom_vline(xintercept = 0.1, linetype = "dashed", color = "gray40") +
  labs(
    title = "Love Plot: Standardized Mean Differences Before and After Weighting",
    x = "Absolute Standardized Mean Difference (|SMD|)",
    y = "Covariates",
    color = "Sample",
    shape = "Sample"
  ) +
  theme_minimal() +
  theme(legend.position = "top", axis.text.y = element_text(size = 14)) +
  scale_color_manual(values = c("Unweighted" = "red", "Weighted" = "blue")) +
  scale_shape_manual(values = c("Unweighted" = 16, "Weighted" = 17)) +
  scale_x_continuous(breaks = seq(smd_min, smd_max, by = 0.3),
                     limits = c(smd_min, smd_max))

# Print the plot
p

# Save the plot to the same folder
plot_path <- file.path(path_results, "love_plot_population.png")
ggsave(plot_path, p, width = 10, height = 10, units = "in", bg = "white")
cat("Love plot saved to:", plot_path, "\n")


# Overall population ------------------------------------------------------

# Set path to Population B output folder
path_results <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/4_Figures"

# Load the SMD summary Excel file from this folder
smd_summary_path <- file.path(path_results, "smd_summary_table.xlsx")
smd_wide <- readxl::read_excel(smd_summary_path)

# Prepare data for Love plot using just observed and siptw columns
smd_long <- smd_wide %>%
  select(variable, observed, siptw) %>%
  pivot_longer(cols = c(observed, siptw), names_to = "Sample", values_to = "SMD") %>%
  mutate(Sample = recode(Sample,
                         observed = "Unweighted",
                         siptw = "Weighted"))

# Order variables by observed SMD descending for better plot ordering
smd_long$variable <- factor(
  smd_long$variable,
  levels = smd_wide$variable[order(smd_wide$observed, decreasing = TRUE)]
)

# Get the min and max SMD values (rounded for better axis scaling)
smd_min <- floor(min(smd_long$SMD, na.rm = TRUE) / 0.3) * 0.3
smd_max <- ceiling(max(smd_long$SMD, na.rm = TRUE) / 0.3) * 0.3

# Create the Love plot with custom x-axis scale
p <- ggplot(smd_long, aes(x = SMD, y = variable, color = Sample, shape = Sample)) +
  geom_point(size = 3) +
  geom_vline(xintercept = 0.1, linetype = "dashed", color = "gray40") +
  labs(
    title = "Love Plot: Standardized Mean Differences Before and After Weighting",
    x = "Absolute Standardized Mean Difference (|SMD|)",
    y = "Covariates",
    color = "Sample",
    shape = "Sample"
  ) +
  theme_minimal() +
  theme(legend.position = "top", axis.text.y = element_text(size = 14)) +
  scale_color_manual(values = c("Unweighted" = "red", "Weighted" = "blue")) +
  scale_shape_manual(values = c("Unweighted" = 16, "Weighted" = 17)) +
  scale_x_continuous(breaks = seq(smd_min, smd_max, by = 0.3),
                     limits = c(smd_min, smd_max))

# Print the plot
p

# Save the plot to the same folder
plot_path <- file.path(path_results, "love_plot_population.png")
ggsave(plot_path, p, width = 10, height = 10, units = "in", bg = "white")
cat("Love plot saved to:", plot_path, "\n")



# Love plot ---------------------------------------------------------------




# Combine all covariates into a formula
covariate_formula <- reformulate(termlabels = all_covariates, response = "trt_dummy")

# Generate balance table using cobalt
bal_tab <- bal.tab(
  covariate_formula,  # ✅ Pass the formula as the first unnamed argument
  data = cohort,
  weights = "siptw",   # or "siptw"
  binary = "std",
  continuous = "std",
  s.d.denom = "pooled",
  un = TRUE,
  stats = "mean.diffs",
  thresholds = c(m = 0.1)
)


# Optional: Extract balance table and save
balance_df <- bal_tab$Balance
balance_df$Variable <- rownames(balance_df)
write.csv(balance_df, file = file.path(path_results, "smd_summary_cobalt.csv"), row.names = FALSE)

# Optional: Rename variables for prettier plot labels
loveplot_var_names <- gsub("_", " ", balance_df$Variable)
loveplot_var_names <- setNames(loveplot_var_names, balance_df$Variable)

# Create the Love plot
p <- love.plot(
  bal_tab,
  binary = "std",
  thresholds = c(m = .1),
  title = "Love Plot: Covariate Balance Before and After Weighting",
  var.names = loveplot_var_names,
  var.order = "unadjusted",
  size = 2
)

# Save plot
ggsave(filename = file.path(path_results, "love_plot_cobalt.png"),
       plot = p, width = 8, height = 12, units = "in", bg = "white")






# Forest lot --------------------------------------------------------------

library(dplyr)
library(ggplot2)

results <- tribble(
  ~Population, ~Model, ~IRR, ~IRR_LCL, ~IRR_UCL,
  "A", "SIPTW", 1.01, 0.98, 1.03,
  "B", "SIPTW", 1.06, 1.0002, 1.12,
  "A to B", "SIOSW + SIPTW", 1.03, 1.002, 1.07,
  "A to B", "Log-linear NB", 1.06, 1.05, 1.08,
  "A to B", "Super Learner", 1.06, 1.05, 1.07,
  "A to B", "BART", 1.04, 1.01, 1.06,
  "C", "SIPTW", 0.97, 0.92, 1.03,
  "A to C", "SIOSW + SIPTW", 1.07, 1.03, 1.12,
  "A to C", "Log-linear NB", 1.06, 1.05, 1.07,
  "A to C", "Super Learner", 1.06, 1.05, 1.07,
  "A to C", "BART", 1.04, 1.02, 1.05,
  "B to C", "SIOSW + SIPTW", 1.07, 1.01, 1.15,
  "B to C", "Log-linear NB", 1.07, 1.05, 1.09,
  "B to C", "Super Learner", 1.07, 1.04, 1.09,
  "B to C", "BART", 1.02, 0.98, 1.05
)

# keep your exact order
pop_levels   <- c("A", "B", "A to B", "C", "A to C", "B to C")
model_levels <- c("SIPTW", "SIOSW + SIPTW", "Log-linear NB", "Super Learner", "BART")

results <- results %>%
  mutate(
    Population = factor(Population, levels = pop_levels),
    Model      = factor(Model, levels = model_levels)
  )

results <- results %>%
  mutate(
    Population = factor(Population, levels = pop_levels),
    Model      = factor(Model, levels = model_levels)
  )

# ---- 2) Background shading rows (for A→B, A→C, B→C) -----------------------
# very light, color-blind-friendly tints
shade_cols <- c(
  "A to B" = "#EAF4D3",  # light tint of Okabe–Ito yellow/green
  "A to C" = "#E7F0FA",  # light tint of sky blue
  "B to C" = "#F6EAFE"   # light tint of red-purple
)

bg <- tibble(Scenario = c("A to B", "A to C", "B to C")) %>%
  mutate(
    y       = match(Scenario, pop_levels),
    ymin    = y - 0.5,
    ymax    = y + 0.5,
    fillcol = shade_cols[Scenario]
  )

# ---- 3) Okabe–Ito palette for models --------------------------------------
okabe_ito <- c(
  "SIPTW"           = "#0072B2", # blue
  "SIOSW + SIPTW"   = "#E69F00", # orange
  "Log-linear NB"   = "#009E73", # bluish green
  "Super Learner"   = "#56B4E9", # sky blue
  "BART"            = "#D55E00"  # vermillion
)

# ---- 4) Forest plot (IRR only) --------------------------------------------
library(dplyr)
library(ggplot2)

# same dodge you use for points/CI bars
pd <- position_dodge(width = 0.6)
offset_map <- c("SIPTW" = +0.28, "SIOSW + SIPTW" = +0.14, "Log-linear NB" = 0,
                "Super Learner" = -0.14, "BART" = -0.28)
# 1) Build the label text
lab_df <- results %>%
  mutate(
    label = sprintf("%.2f (%.2f, %.2f)", IRR, IRR_LCL, IRR_UCL)
  )


# 2) Pick a fixed x-position for the label column (a bit to the right of max UCL)
rng   <- range(c(results$IRR_LCL, results$IRR_UCL), na.rm = TRUE)
x_col <- max(results$IRR_UCL, na.rm = TRUE) + 0.06 * diff(rng)  # tweak 0.06 if you need more space

# 3) Plot
IRRs <- ggplot(results, aes(x = IRR, y = Population, color = Model)) +
  # background shading for transported rows
  geom_rect(data = bg,
            aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax),
            inherit.aes = FALSE, fill = bg$fillcol, color = NA) +
  # CI bars + points
  geom_errorbarh(aes(xmin = IRR_LCL, xmax = IRR_UCL),
                 position = pd, height = 0.22) +
  geom_point(position = pd, size = 3) +
  # vertical null line
  geom_vline(xintercept = 1, linetype = "dashed") +
  # 4) Label column (aligned in a straight vertical line)
  geom_text(data = lab_df,
            aes(x = x_col, y = Population, label = label, color = "black"),
            position = pd, hjust = 0, size = 3.6) +
  # make sure there’s room for the labels
  expand_limits(x = x_col) +
  coord_cartesian(clip = "off") +
  labs(
    title = "Incidence Rate Ratios (IRR) by Population and Model",
    x = "IRR (95% CI)", y = "Population", color = "Model"
  ) +
  scale_color_manual(values = okabe_ito) +
  scale_y_discrete(drop = FALSE, limits = pop_levels) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 14),
    axis.text  = element_text(size = 12),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(color = "gray80"),
    legend.position = "bottom",
    plot.margin = margin(10, 30, 10, 10)  # extra right margin so labels don't clip
  )








library(dplyr)
library(ggplot2)

# --- enforce orders ---
pop_levels   <- c("A", "B", "A to B", "C", "A to C", "B to C")
model_levels <- c("SIPTW", "SIOSW + SIPTW", "Log-linear NB", "Super Learner", "BART")

results <- results %>%
  mutate(
    Population = factor(Population, levels = pop_levels),
    Model      = factor(Model,      levels = model_levels)
  )

# --- shading for transported rows (unchanged) ---
shade_cols <- c("A to B"="#EAF4D3","A to C"="#E7F0FA","B to C"="#F6EAFE")
bg <- data.frame(Scenario = c("A to B","A to C","B to C")) %>%
  mutate(
    y    = as.numeric(factor(Scenario, levels = levels(results$Population))),
    ymin = y - 0.5, ymax = y + 0.5, fillcol = unname(shade_cols[Scenario])
  )

# --- colors for models (Okabe–Ito) ---
okabe_ito <- c(
  "SIPTW"="#0072B2","SIOSW + SIPTW"="#E69F00","Log-linear NB"="#009E73",
  "Super Learner"="#56B4E9","BART"="#D55E00"
)

# --- labels (black), and a fixed label column to the right ---
lab_df <- results %>% mutate(label = sprintf("%.2f (%.2f, %.2f)", IRR, IRR_LCL, IRR_UCL))
rng   <- range(c(results$IRR_LCL, results$IRR_UCL), na.rm = TRUE)
x_col <- max(results$IRR_UCL, na.rm = TRUE) + 0.06 * diff(rng)

# >>> KEY: use dodge2(reverse=TRUE) so first factor level (SIPTW) is TOP <<<
pd <- position_dodge2(width = 0.6, reverse = TRUE)

ggplot(results, aes(x = IRR, y = Population, color = Model)) +
  # background bands
  geom_rect(data = bg,
            aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax),
            inherit.aes = FALSE, fill = bg$fillcol, color = NA) +
  # CIs + points (respecting order)
  geom_errorbarh(aes(xmin = IRR_LCL, xmax = IRR_UCL), position = pd, height = 0.22) +
  geom_point(position = pd, size = 3) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  # aligned black labels; grouped and dodged by Model so they line up with bars
  geom_text(data = lab_df,
            aes(x = x_col, y = Population, label = label, group = Model),
            position = pd, hjust = 0, size = 3.6, color = "black") +
  expand_limits(x = x_col) +
  coord_cartesian(clip = "off") +
  labs(
    title = "Incidence Rate Ratios (IRR) by Population and Model",
    x = "IRR (95% CI)", y = "Population", color = "Model"
  ) +
  scale_color_manual(values = okabe_ito, limits = model_levels, drop = FALSE) +
  scale_y_discrete(drop = FALSE, limits = pop_levels) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 14),
    axis.text  = element_text(size = 12),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(color = "gray80"),
    legend.position = "bottom",
    legend.title = element_text(size = 12, face = "bold"),
    legend.text  = element_text(size = 12),
    plot.margin = margin(10, 50, 10, 10)
  )





# Sensitivity analysis ----------------------------------------------------

path_results <- "Z:/RPLATT/NKASIOBI/Transportability-Methods/4_Figures"
 
 results_sens <- tribble(
   ~Population, ~Model, ~IRR, ~IRR_LCL, ~IRR_UCL,
   "A", "SIPTW", 0.95, 0.89, 1.01,
   "B", "SIPTW", 1.05, 1.00, 1.11,
   "A to B", "SIOSW + SIPTW", 1.03, 1.00, 1.07,
   "A to B", "Log-linear NB", 1.06, 1.05, 1.08,
   "A to B", "Super Learner", 1.06, 1.05, 1.07,
   "A to B", "BART", 1.05, 1.01, 1.07,
   "C", "SIPTW", 0.96, 0.91, 1.02,
   "A to C", "SIOSW + SIPTW", 1.07, 1.03, 1.11,
   "A to C", "Log-linear NB", 1.06, 1.05, 1.08,
   "A to C", "Super Learner", 1.06, 1.05, 1.08,
   "A to C", "BART", 1.05, 1.01, 1.07,
   "B to C", "SIOSW + SIPTW", 1.07, 1.01, 1.13,
   "B to C", "Log-linear NB", 1.07, 1.04, 1.09,
   "B to C", "Super Learner", 1.07, 1.04, 1.09,
   "B to C", "BART", 1.02, 0.98, 1.06
 )
 # --- enforce orders ---
 pop_levels   <- c("B to C", "A to C", "C", "A to B", "B", "A")
 model_levels <- c("BART", "Super Learner",  "Log-linear NB", "SIOSW + SIPTW","SIPTW")
 results_sens <- results_sens %>%
   mutate(
     Population = factor(Population, levels = pop_levels),
     Model      = factor(Model,      levels = model_levels)
   )
 # --- shading for transported rows (unchanged) ---
 shade_cols <- c(
   "A to B" = "#EAF4D3",  # light tint of Okabe–Ito yellow/green
   "A to C" = "#E7F0FA",  # light tint of sky blue
   "B to C" = "#F6EAFE"   # light tint of red-purple
 )
 bg <- data.frame(Scenario = c("A to B","A to C","B to C")) %>%
   mutate(
     y    = as.numeric(factor(Scenario, levels = levels(results_sens$Population))),
     ymin = y - 0.5, ymax = y + 0.5, fillcol = unname(shade_cols[Scenario])
   )
 # --- colors for models (Okabe–Ito) ---
 okabe_ito <- c(
   "SIPTW"="#0072B2","SIOSW + SIPTW"="#E69F00","Log-linear NB"="#009E73",
   "Super Learner"="#56B4E9","BART"="#D55E00"  # vermillion
 )
 # same dodge you use for points/CI bars
 pd <- position_dodge(width = 0.6)
 offset_map <- c("SIPTW" = +0.28, "SIOSW + SIPTW" = +0.14, "Log-linear NB" = 0,
                 "Super Learner" = -0.14, "BART" = -0.28)
 
 # 1) Build the label text
 lab_df <- results %>%
   mutate(
     label = sprintf("%.2f (%.2f, %.2f)", IRR, IRR_LCL, IRR_UCL)
   )
 
 # --- labels (black), and a fixed label column to the right ---
 lab_df <- results_sens %>% mutate(label = sprintf("%.2f (%.2f, %.2f)", IRR, IRR_LCL, IRR_UCL))
 rng   <- range(c(results_sens$IRR_LCL, results_sens$IRR_UCL), na.rm = TRUE)
 x_col <- max(results_sens$IRR_UCL, na.rm = TRUE) + 0.06 * diff(rng)

 
  IRR_all <- ggplot(results_sens, aes(x = IRR, y = Population, color = Model)) +
   # background bands
   geom_rect(data = bg,
             aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax),
             inherit.aes = FALSE, fill = bg$fillcol, color = NA) +
   # CIs + points (respecting order)
   geom_errorbarh(aes(xmin = IRR_LCL, xmax = IRR_UCL, group = Model), position = pd, height = 0.22) +
   geom_point(aes(group = Model), position = pd, size = 3) +
   geom_vline(xintercept = 1, linetype = "dashed") +
   # aligned black labels; grouped and dodged by Model so they line up with bars
   geom_text(data = lab_df,
             aes(x = x_col, y = Population, label = label, group = Model),
             position = pd, hjust = 0, size = 3.6, color = "black") +
   expand_limits(x = x_col) +
   coord_cartesian(clip = "off") +
   labs(
     title = element_blank(),
     x = "IRR (95% CI)", y = "Population", color = "Model"
   ) +
   scale_color_manual(values = okabe_ito, limits = model_levels, drop = FALSE) +
   scale_y_discrete(drop = FALSE, limits = pop_levels) +
   theme_minimal(base_size = 14) +
   theme(
     plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
     axis.title = element_text(size = 14),
     axis.text  = element_text(size = 12),
     panel.grid.minor = element_blank(),
     panel.grid.major.x = element_blank(),
     panel.grid.major.y = element_line(color = "gray80"),
     legend.position = "bottom",
     legend.title = element_text(size = 12, face = "bold"),
     legend.text  = element_text(size = 12),
     plot.margin = margin(10, 50, 10, 10)
   )
 IRR_all
 
 
 # Save plot
 ggsave(filename = file.path(path_results, "Main_sensitivity.png"),
        plot = IRR_all, width = 10, height = 12, units = "in", bg = "white")
 

# Restricted population ---------------------------------------------------

#Main analysis 

 
 results_res <- tribble(
   ~Population, ~Model, ~IRR, ~IRR_LCL, ~IRR_UCL,
   "A", "SIPTW", 1.01, 0.98, 1.03,
   "B", "SIPTW", 1.06, 1.0002, 1.12,
   "A to B", "SIOSW + SIPTW", 1.03, 1.002, 1.07,
   "A to B", "Log-linear NB", 1.06, 1.05, 1.08,
   "A to B", "Super Learner", 1.06, 1.05, 1.07,
   "A to B", "BART", 1.04, 1.01, 1.06,
   "C", "SIPTW", 0.96, 0.90, 1.02,
   "A to C", "SIOSW + SIPTW", 1.07, 1.03, 1.11,
   "A to C", "Log-linear NB", 1.06, 1.05, 1.07,
   "A to C", "Super Learner", 1.06, 1.05, 1.07,
   "A to C", "BART", 1.04, 1.02, 1.06,
   "B to C", "SIOSW + SIPTW", 1.07, 1.01, 1.13,
   "B to C", "Log-linear NB", 1.07, 1.05, 1.09,
   "B to C", "Super Learner", 1.07, 1.04, 1.09,
   "B to C", "BART", 1.02, 0.98, 1.05
 )
 # --- enforce orders ---
 pop_levels   <- c("B to C", "A to C", "C", "A to B", "B", "A")
 model_levels <- c("BART", "Super Learner",  "Log-linear NB", "SIOSW + SIPTW","SIPTW")
 results_res <-  results_res %>%
   mutate(
     Population = factor(Population, levels = pop_levels),
     Model      = factor(Model,      levels = model_levels)
   )
 # --- shading for transported rows (unchanged) ---
 shade_cols <- c(
   "A to B" = "#EAF4D3",  # light tint of Okabe–Ito yellow/green
   "A to C" = "#E7F0FA",  # light tint of sky blue
   "B to C" = "#F6EAFE"   # light tint of red-purple
 )
 bg <- data.frame(Scenario = c("A to B","A to C","B to C")) %>%
   mutate(
     y    = as.numeric(factor(Scenario, levels = levels( results_res$Population))),
     ymin = y - 0.5, ymax = y + 0.5, fillcol = unname(shade_cols[Scenario])
   )
 # --- colors for models (Okabe–Ito) ---
 okabe_ito <- c(
   "SIPTW"="#0072B2","SIOSW + SIPTW"="#E69F00","Log-linear NB"="#009E73",
   "Super Learner"="#56B4E9","BART"="#D55E00"  # vermillion
 )
 # same dodge you use for points/CI bars
 pd <- position_dodge(width = 0.6)
 offset_map <- c("SIPTW" = +0.28, "SIOSW + SIPTW" = +0.14, "Log-linear NB" = 0,
                 "Super Learner" = -0.14, "BART" = -0.28)
 

 
 # --- labels (black), and a fixed label column to the right ---
 lab_df <-  results_res %>% mutate(label = sprintf("%.2f (%.2f, %.2f)", IRR, IRR_LCL, IRR_UCL))
 rng   <- range(c(results_sens$IRR_LCL, results_sens$IRR_UCL), na.rm = TRUE)
 x_col <- max(results_sens$IRR_UCL, na.rm = TRUE) + 0.06 * diff(rng)
 
 
 IRR_all <- ggplot( results_res, aes(x = IRR, y = Population, color = Model)) +
   # background bands
   geom_rect(data = bg,
             aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax),
             inherit.aes = FALSE, fill = bg$fillcol, color = NA) +
   # CIs + points (respecting order)
   geom_errorbarh(aes(xmin = IRR_LCL, xmax = IRR_UCL, group = Model), position = pd, height = 0.22) +
   geom_point(aes(group = Model), position = pd, size = 3) +
   geom_vline(xintercept = 1, linetype = "dashed") +
   # aligned black labels; grouped and dodged by Model so they line up with bars
   geom_text(data = lab_df,
             aes(x = x_col, y = Population, label = label, group = Model),
             position = pd, hjust = 0, size = 3.6, color = "black") +
   expand_limits(x = x_col) +
   coord_cartesian(clip = "off") +
   labs(
     title = element_blank(),
     x = "IRR (95% CI)", y = "Population", color = "Model"
   ) +
   scale_color_manual(values = okabe_ito, limits = model_levels, drop = FALSE) +
   scale_y_discrete(drop = FALSE, limits = pop_levels) +
   theme_minimal(base_size = 14) +
   theme(
     plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
     axis.title = element_text(size = 14),
     axis.text  = element_text(size = 12),
     panel.grid.minor = element_blank(),
     panel.grid.major.x = element_blank(),
     panel.grid.major.y = element_line(color = "gray80"),
     legend.position = "bottom",
     legend.title = element_text(size = 12, face = "bold"),
     legend.text  = element_text(size = 12),
     plot.margin = margin(10, 50, 10, 10)
   )
 IRR_all

 
 # Save plot
 ggsave(filename = file.path(path_results, "Main_restricted.png"),
        plot = IRR_all, width = 10, height = 12, units = "in", bg = "white")
 
 
 #Restricted population(sensitivity Analysis)
 
 results_sens <- tribble(
   ~Population, ~Model, ~IRR, ~IRR_LCL, ~IRR_UCL,
   "A", "SIPTW", 1.02, 1.00, 1.05,
   "B", "SIPTW", 1.02, 0.96, 1.08,
   "A to B", "SIOSW + SIPTW", 1.05, 1.02, 1.08,
   "A to B", "Log-linear NB", 1.06, 1.04, 1.07,
   "A to B", "Super Learner", 1.06, 1.04, 1.07,
   "A to B", "BART", 1.05, 1.01, 1.07,
   "C", "SIPTW", 0.95, 0.89, 1.01,
   "A to C", "SIOSW + SIPTW", 1.09, 1.05, 1.13,
   "A to C", "Log-linear NB", 1.06, 1.04, 1.07,
   "A to C", "Super Learner", 1.06, 1.05, 1.07,
   "A to C", "BART", 1.04, 1.01, 1.06,
   "B to C", "SIOSW + SIPTW", 1.04, 0.98, 1.10,
   "B to C", "Log-linear NB", 1.06, 1.04, 1.08,
   "B to C", "Super Learner", 1.06, 1.04, 1.09,
   "B to C", "BART", 1.00, 0.97, 1.03
 )
 # --- enforce orders ---
 pop_levels   <- c("B to C", "A to C", "C", "A to B", "B", "A")
 model_levels <- c("BART", "Super Learner",  "Log-linear NB", "SIOSW + SIPTW","SIPTW")
 results_sens <- results_sens %>%
   mutate(
     Population = factor(Population, levels = pop_levels),
     Model      = factor(Model,      levels = model_levels)
   )
 # --- shading for transported rows (unchanged) ---
 shade_cols <- c(
   "A to B" = "#EAF4D3",  # light tint of Okabe–Ito yellow/green
   "A to C" = "#E7F0FA",  # light tint of sky blue
   "B to C" = "#F6EAFE"   # light tint of red-purple
 )
 bg <- data.frame(Scenario = c("A to B","A to C","B to C")) %>%
   mutate(
     y    = as.numeric(factor(Scenario, levels = levels(results_sens$Population))),
     ymin = y - 0.5, ymax = y + 0.5, fillcol = unname(shade_cols[Scenario])
   )
 # --- colors for models (Okabe–Ito) ---
 okabe_ito <- c(
   "SIPTW"="#0072B2","SIOSW + SIPTW"="#E69F00","Log-linear NB"="#009E73",
   "Super Learner"="#56B4E9","BART"="#D55E00"  # vermillion
 )
 # same dodge you use for points/CI bars
 pd <- position_dodge(width = 0.6)
 offset_map <- c("SIPTW" = +0.28, "SIOSW + SIPTW" = +0.14, "Log-linear NB" = 0,
                 "Super Learner" = -0.14, "BART" = -0.28)
 
 # 1) Build the label text
 lab_df <-  results_sens %>%
   mutate(
     label = sprintf("%.2f (%.2f, %.2f)", IRR, IRR_LCL, IRR_UCL)
   )
 
 # --- labels (black), and a fixed label column to the right ---
 lab_df <- results_sens %>% mutate(label = sprintf("%.2f (%.2f, %.2f)", IRR, IRR_LCL, IRR_UCL))
 rng   <- range(c(results_sens$IRR_LCL, results_sens$IRR_UCL), na.rm = TRUE)
 x_col <- max(results_sens$IRR_UCL, na.rm = TRUE) + 0.06 * diff(rng)
 
 
 IRR_all <- ggplot(results_sens, aes(x = IRR, y = Population, color = Model)) +
   # background bands
   geom_rect(data = bg,
             aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax),
             inherit.aes = FALSE, fill = bg$fillcol, color = NA) +
   # CIs + points (respecting order)
   geom_errorbarh(aes(xmin = IRR_LCL, xmax = IRR_UCL, group = Model), position = pd, height = 0.22) +
   geom_point(aes(group = Model), position = pd, size = 3) +
   geom_vline(xintercept = 1, linetype = "dashed") +
   # aligned black labels; grouped and dodged by Model so they line up with bars
   geom_text(data = lab_df,
             aes(x = x_col, y = Population, label = label, group = Model),
             position = pd, hjust = 0, size = 3.6, color = "black") +
   expand_limits(x = x_col) +
   coord_cartesian(clip = "off") +
   labs(
     title = element_blank(),
     x = "IRR (95% CI)", y = "Population", color = "Model"
   ) +
   scale_color_manual(values = okabe_ito, limits = model_levels, drop = FALSE) +
   scale_y_discrete(drop = FALSE, limits = pop_levels) +
   theme_minimal(base_size = 14) +
   theme(
     plot.title = element_text(size = 24, face = "bold", hjust = 0.5),
     axis.title = element_text(size = 20),
     axis.text  = element_text(size = 18),
     panel.grid.minor = element_blank(),
     panel.grid.major.x = element_blank(),
     panel.grid.major.y = element_line(color = "gray80"),
     legend.position = "bottom",
     legend.title = element_text(size = 12, face = "bold"),
     legend.text  = element_text(size = 12),
     plot.margin = margin(10, 50, 10, 10)
   )
 IRR_all
 
 results_sens <- tribble(
   ~Population, ~Model, ~IRD, ~IRD_LCL, ~IRD_UCL,
   "A", "SIPTW", 1.12, -0.24, 2.49,
   "B", "SIPTW", 1.02, -2.24, 4.36,
   "A to B", "SIOSW + SIPTW", 2.53, 0.82, 3.97,
   "A to B", "Log-linear NB", 3.90, 2.89, 4.97,
   "A to B", "Super Learner", 3.33, 2.42, 4.31,
   "A to B", "BART", 3.55, 0.62, 5.09,
   "C", "SIPTW", -2.20, -5.13, 0.49,
   "A to C", "SIOSW + SIPTW", 4.44, 2.71, 6.90,
   "A to C", "Log-linear NB", 3.67, 2.77, 4.68,
   "A to C", "Super Learner", 3.40, 2.89, 4.10,
   "A to C", "BART", 3.29, 1.07, 4.44,
   "B to C", "SIOSW + SIPTW", 1.96, -1.12, 5.68,
   "B to C", "Log-linear NB", 3.73, 2.17, 5.33,
   "B to C", "Super Learner", 3.44, 2.11, 4.98,
   "B to C", "BART", 0.22, -1.76, 2.20
 )
 # --- enforce orders ---
 pop_levels   <- c("B to C", "A to C", "C", "A to B", "B", "A")
 model_levels <- c("BART", "Super Learner",  "Log-linear NB", "SIOSW + SIPTW","SIPTW")
 results_sens <- results_sens %>%
   mutate(
     Population = factor(Population, levels = pop_levels),
     Model      = factor(Model,      levels = model_levels)
   )
 # --- shading for transported rows (unchanged) ---
 shade_cols <- c(
   "A to B" = "#EAF4D3",  # light tint of Okabe–Ito yellow/green
   "A to C" = "#E7F0FA",  # light tint of sky blue
   "B to C" = "#F6EAFE"   # light tint of red-purple
 )
 bg <- data.frame(Scenario = c("A to B","A to C","B to C")) %>%
   mutate(
     y    = as.numeric(factor(Scenario, levels = levels(results_sens$Population))),
     ymin = y - 0.5, ymax = y + 0.5, fillcol = unname(shade_cols[Scenario])
   )
 # --- colors for models (Okabe–Ito) ---
 okabe_ito <- c(
   "SIPTW"="#0072B2","SIOSW + SIPTW"="#E69F00","Log-linear NB"="#009E73",
   "Super Learner"="#56B4E9","BART"="#D55E00"  # vermillion
 )
 # same dodge you use for points/CI bars
 pd <- position_dodge(width = 0.6)
 offset_map <- c("SIPTW" = +0.28, "SIOSW + SIPTW" = +0.14, "Log-linear NB" = 0,
                 "Super Learner" = -0.14, "BART" = -0.28)
 
 # 1) Build the label text
 lab_df <-  results_sens %>%
   mutate(
     label = sprintf("%.2f (%.2f, %.2f)", IRD, IRD_LCL, IRD_UCL)
   )
 
 # --- labels (black), and a fixed label column to the right ---
 lab_df <- results_sens %>% mutate(label = sprintf("%.2f (%.2f, %.2f)", IRD, IRD_LCL, IRD_UCL))
 rng   <- range(c(results_sens$IRD_LCL, results_sens$IRD_UCL), na.rm = TRUE)
 x_col <- max(results_sens$IRD_UCL, na.rm = TRUE) + 0.06 * diff(rng)
 
 
 IRD_all <- ggplot(results_sens, aes(x = IRD, y = Population, color = Model)) +
   # background bands
   geom_rect(data = bg,
             aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax),
             inherit.aes = FALSE, fill = bg$fillcol, color = NA) +
   # CIs + points (respecting order)
   geom_errorbarh(aes(xmin = IRD_LCL, xmax = IRD_UCL, group = Model), position = pd, height = 0.22) +
   geom_point(aes(group = Model), position = pd, size = 3) +
   geom_vline(xintercept = 0, linetype = "dashed") +
   # aligned black labels; grouped and dodged by Model so they line up with bars
   geom_text(data = lab_df,
             aes(x = x_col, y = Population, label = label, group = Model),
             position = pd, hjust = 0, size = 3.6, color = "black") +
   expand_limits(x = x_col) +
   coord_cartesian(clip = "off") +
   labs(
     title = element_blank(),
     x = "IRD (95% CI)", y = "Population", color = "Model"
   ) +
   scale_color_manual(values = okabe_ito, limits = model_levels, drop = FALSE) +
   scale_y_discrete(drop = FALSE, limits = pop_levels) +
   theme_minimal(base_size = 14) +
   theme(
     plot.title = element_text(size = 24, face = "bold", hjust = 0.5),
     axis.title = element_text(size = 20),
     axis.text  = element_text(size = 18),
     panel.grid.minor = element_blank(),
     panel.grid.major.x = element_blank(),
     panel.grid.major.y = element_line(color = "gray80"),
     legend.position = "bottom",
     legend.title = element_text(size = 12, face = "bold"),
     legend.text  = element_text(size = 12),
     plot.margin = margin(10, 50, 10, 10)
   )
 IRD_all
 
 class(IRR_all)
 class(IRD_all)
 
 
 
 
 
#IRR, IRD forest plot for main analysis
 
 # -------------------------
 # 1) Input tables
 # -------------------------
 results_irr <- tribble(
   ~Population, ~Model, ~IRR, ~IRR_LCL, ~IRR_UCL,
   "A", "SIPTW", 1.03, 1.00, 1.05,
   "B", "SIPTW", 1.02, 0.96, 1.08,
   "A to B", "SIOSW + SIPTW", 1.05, 1.02, 1.08,
   "A to B", "Log-linear NB", 1.06, 1.04, 1.07,
   "A to B", "Super Learner", 1.06, 1.04, 1.07,
   "A to B", "BART", 1.04, 1.01, 1.06,
   "C", "SIPTW", 0.96, 0.89, 1.02,
   "A to C", "SIOSW + SIPTW", 1.09, 1.05, 1.13,
   "A to C", "Log-linear NB", 1.06, 1.05, 1.07,
   "A to C", "Super Learner", 1.06, 1.05, 1.07,
   "A to C", "BART", 1.04, 1.01, 1.06,
   "B to C", "SIOSW + SIPTW", 1.04, 0.98, 1.10,
   "B to C", "Log-linear NB", 1.06, 1.04, 1.08,
   "B to C", "Super Learner", 1.06, 1.03, 1.09,
   "B to C", "BART", 1.02, 0.98, 1.05
 )
 
 results_ird <- tribble(
   ~Population, ~Model, ~IRD, ~IRD_LCL, ~IRD_UCL,
   "A", "SIPTW", 1.32, 0.07, 2.58,
   "B", "SIPTW", 1.13, -2.14, 4.52,
   "A to B", "SIOSW + SIPTW", 2.70, 1.12, 4.11,
   "A to B", "Log-linear NB", 3.84, 2.83, 4.92,
   "A to B", "Super Learner", 3.27, 2.53, 4.14,
   "A to B", "BART", 3.34, 1.08, 4.54,
   "C", "SIPTW", -2.13, -5.08, 1.03,
   "A to C", "SIOSW + SIPTW", 4.44, 2.71, 6.90,
   "A to C", "Log-linear NB", 3.67, 2.77, 4.68,
   "A to C", "Super Learner", 3.40, 2.89, 4.10,
   "A to C", "BART", 3.29, 1.07, 4.44,
   "B to C", "SIOSW + SIPTW", 1.98, -1.25, 5.56,
   "B to C", "Log-linear NB", 3.82, 2.20, 5.34,
   "B to C", "Super Learner", 3.51, 1.83, 5.05,
   "B to C", "BART", 1.15, -1.06, 3.17
 )
 
 # -------------------------
 # 2) Orders + colors
 # -------------------------
 pop_levels   <- c("B to C", "A to C", "C", "A to B", "B", "A")
 model_levels <- c("BART", "Super Learner", "Log-linear NB", "SIOSW + SIPTW", "SIPTW")
 
 okabe_ito <- c(
   "SIPTW"          = "#0072B2",
   "SIOSW + SIPTW"  = "#E69F00",
   "Log-linear NB"  = "#009E73",
   "Super Learner"  = "#56B4E9",
   "BART"           = "#D55E00"
 )
 
 # -------------------------
 # 3) Background shading (replicated for facets)
 # -------------------------
 shade_cols <- c(
   "A to B" = "#EAF4D3",
   "A to C" = "#E7F0FA",
   "B to C" = "#F6EAFE"
 )
 
 bg_base <- tibble(Scenario = c("A to B","A to C","B to C")) %>%
   mutate(
     y    = as.numeric(factor(Scenario, levels = pop_levels)),
     ymin = y - 0.5,
     ymax = y + 0.5,
     fillcol = unname(shade_cols[Scenario])
   )
 
 bg_facet <- tidyr::crossing(
   bg_base,
   Measure = factor(c("IRR","IRD"), levels = c("IRR","IRD"))
 )
 
 # -------------------------
 # 4) Long format for faceting
 # -------------------------
 results_long <- bind_rows(
   results_irr %>% transmute(Population, Model, Measure = "IRR", est = IRR, lcl = IRR_LCL, ucl = IRR_UCL),
   results_ird %>% transmute(Population, Model, Measure = "IRD", est = IRD, lcl = IRD_LCL, ucl = IRD_UCL)
 ) %>%
   mutate(
     Population = factor(Population, levels = pop_levels),
     Model      = factor(Model, levels = model_levels),
     Measure    = factor(Measure, levels = c("IRR","IRD"))
   )
 
 # -------------------------
 # 5) Labels + per-facet x_col (increase IRR padding to avoid clipping)
 # -------------------------
 lab_df <- results_long %>%
   group_by(Measure) %>%
   mutate(
     label = sprintf("%.2f (%.2f, %.2f)", est, lcl, ucl),
     rng   = max(ucl, na.rm = TRUE) - min(lcl, na.rm = TRUE),
     pad   = ifelse(Measure == "IRR", 0.18, 0.06),  # <-- more right space for IRR
     x_col = max(ucl, na.rm = TRUE) + pad * rng
   ) %>%
   ungroup()
 
 # -------------------------
 # 6) Facet-specific null lines
 # -------------------------
 vline_df <- tibble(
   Measure = factor(c("IRR","IRD"), levels = c("IRR","IRD")),
   x0 = c(1, 0)
 )
 
 pd <- position_dodge(width = 0.6)
 
 # -------------------------
 # 7) Plot
 # -------------------------
 facet_plot <- ggplot(lab_df, aes(x = est, y = Population, color = Model)) +
   geom_rect(
     data = bg_facet,
     aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax),
     inherit.aes = FALSE,
     fill = bg_facet$fillcol,
     color = NA
   ) +
   geom_errorbarh(aes(xmin = lcl, xmax = ucl, group = Model),
                  position = pd, height = 0.22) +
   geom_point(aes(group = Model), position = pd, size = 3) +
   geom_vline(data = vline_df, aes(xintercept = x0),
              linetype = "dashed", inherit.aes = FALSE) +
   geom_text(aes(x = x_col, label = label, group = Model),
             position = pd, hjust = 0, size = 3.6, color = "black") +
   facet_wrap(~Measure, scales = "free_x") +
   coord_cartesian(clip = "off") +
   # extra x expansion so there is space after max ucl BEFORE hitting the panel edge
   scale_x_continuous(expand = expansion(mult = c(0.02, 0.25))) +
   scale_color_manual(values = okabe_ito, limits = model_levels, drop = FALSE) +
   scale_y_discrete(drop = FALSE, limits = pop_levels) +
   labs(x = NULL, y = "Population", color = "Model") +
   theme_minimal(base_size = 14) +
   theme(
     strip.text = element_text(size = 18, face = "bold"),
     axis.title = element_text(size = 20),
     axis.text  = element_text(size = 18),
     panel.grid.minor = element_blank(),
     panel.grid.major.x = element_blank(),
     panel.grid.major.y = element_line(color = "gray80"),
     legend.position = "bottom",
     plot.margin = margin(10, 120, 10, 10)  # more right margin for outside labels
   )
 
 # -------------------------
 # 8) TURN OFF FACET PANEL CLIPPING (this is what stops text being cut)
 # -------------------------
 g <- ggplotGrob(facet_plot)
 g$layout$clip[g$layout$name == "panel"] <- "off"
 grid::grid.newpage()
 grid::grid.draw(g)
 
 
 ggsave(
   filename = file.path(path_results, "IRR_IRD_facet_main.png"),
   plot     = g,
   width    = 15,
   height   = 8,
   units    = "in",
   dpi      = 300,
   bg       = "white"
 )
 
 #Sensitivity analysis plot
 
 results_irr <- tribble(
   ~Population, ~Model, ~IRR, ~IRR_LCL, ~IRR_UCL,
   "A", "SIPTW", 1.02, 1.00, 1.05,
   "B", "SIPTW", 1.02, 0.96, 1.08,
   "A to B", "SIOSW + SIPTW", 1.05, 1.02, 1.08,
   "A to B", "Log-linear NB", 1.06, 1.04, 1.07,
   "A to B", "Super Learner", 1.06, 1.04, 1.07,
   "A to B", "BART", 1.05, 1.01, 1.07,
   "C", "SIPTW", 0.95, 0.89, 1.01,
   "A to C", "SIOSW + SIPTW", 1.08, 1.05, 1.13,
   "A to C", "Log-linear NB", 1.06, 1.04, 1.07,
   "A to C", "Super Learner", 1.06, 1.05, 1.07,
   "A to C", "BART", 1.05, 1.01, 1.06,
   "B to C", "SIOSW + SIPTW", 1.04, 0.98, 1.10,
   "B to C", "Log-linear NB", 1.06, 1.04, 1.08,
   "B to C", "Super Learner", 1.06, 1.04, 1.09,
   "B to C", "BART", 1.00, 0.97, 1.03
 )
 
 results_ird <- tribble(
   ~Population, ~Model, ~IRD, ~IRD_LCL, ~IRD_UCL,
   "A", "SIPTW", 1.12, -0.24, 2.49,
   "B", "SIPTW", 1.02, -2.24, 4.36,
   "A to B", "SIOSW + SIPTW", 2.53, 0.82, 3.97,
   "A to B", "Log-linear NB", 3.90, 2.89, 4.97,
   "A to B", "Super Learner", 3.33, 2.42, 4.31,
   "A to B", "BART", 3.55, 0.62, 5.09,
   "C", "SIPTW", -2.20, -5.13, 0.49,
   "A to C", "SIOSW + SIPTW", 4.28, 2.60, 6.46,
   "A to C", "Log-linear NB", 3.73, 2.75, 4.70,
   "A to C", "Super Learner", 3.46, 2.78, 4.59,
   "A to C", "BART", 3.46, 0.62, 4.81,
   "B to C", "SIOSW + SIPTW", 1.96, -1.12, 5.68,
   "B to C", "Log-linear NB", 3.73, 2.17, 5.33,
   "B to C", "Super Learner", 3.44, 2.11, 4.98,
   "B to C", "BART", 0.22, -1.76, 2.20
 )
 
 # -------------------------
 # 2) Orders + colors
 # -------------------------
 pop_levels   <- c("B to C", "A to C", "C", "A to B", "B", "A")
 model_levels <- c("BART", "Super Learner", "Log-linear NB", "SIOSW + SIPTW", "SIPTW")
 
 okabe_ito <- c(
   "SIPTW"          = "#0072B2",
   "SIOSW + SIPTW"  = "#E69F00",
   "Log-linear NB"  = "#009E73",
   "Super Learner"  = "#56B4E9",
   "BART"           = "#D55E00"
 )
 
 # -------------------------
 # 3) Background shading (replicated for facets)
 # -------------------------
 shade_cols <- c(
   "A to B" = "#EAF4D3",
   "A to C" = "#E7F0FA",
   "B to C" = "#F6EAFE"
 )
 
 bg_base <- tibble(Scenario = c("A to B","A to C","B to C")) %>%
   mutate(
     y    = as.numeric(factor(Scenario, levels = pop_levels)),
     ymin = y - 0.5,
     ymax = y + 0.5,
     fillcol = unname(shade_cols[Scenario])
   )
 
 bg_facet <- tidyr::crossing(
   bg_base,
   Measure = factor(c("IRR","IRD"), levels = c("IRR","IRD"))
 )
 
 # -------------------------
 # 4) Long format for faceting
 # -------------------------
 results_long <- bind_rows(
   results_irr %>% transmute(Population, Model, Measure = "IRR", est = IRR, lcl = IRR_LCL, ucl = IRR_UCL),
   results_ird %>% transmute(Population, Model, Measure = "IRD", est = IRD, lcl = IRD_LCL, ucl = IRD_UCL)
 ) %>%
   mutate(
     Population = factor(Population, levels = pop_levels),
     Model      = factor(Model, levels = model_levels),
     Measure    = factor(Measure, levels = c("IRR","IRD"))
   )
 
 # -------------------------
 # 5) Labels + per-facet x_col (increase IRR padding to avoid clipping)
 # -------------------------
 lab_df <- results_long %>%
   group_by(Measure) %>%
   mutate(
     label = sprintf("%.2f (%.2f, %.2f)", est, lcl, ucl),
     rng   = max(ucl, na.rm = TRUE) - min(lcl, na.rm = TRUE),
     pad   = ifelse(Measure == "IRR", 0.18, 0.06),  # <-- more right space for IRR
     x_col = max(ucl, na.rm = TRUE) + pad * rng
   ) %>%
   ungroup()
 
 # -------------------------
 # 6) Facet-specific null lines
 # -------------------------
 vline_df <- tibble(
   Measure = factor(c("IRR","IRD"), levels = c("IRR","IRD")),
   x0 = c(1, 0)
 )
 
 pd <- position_dodge(width = 0.6)
 
 # -------------------------
 # 7) Plot
 # -------------------------
 facet_plot <- ggplot(lab_df, aes(x = est, y = Population, color = Model)) +
   geom_rect(
     data = bg_facet,
     aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax),
     inherit.aes = FALSE,
     fill = bg_facet$fillcol,
     color = NA
   ) +
   geom_errorbarh(aes(xmin = lcl, xmax = ucl, group = Model),
                  position = pd, height = 0.22) +
   geom_point(aes(group = Model), position = pd, size = 3) +
   geom_vline(data = vline_df, aes(xintercept = x0),
              linetype = "dashed", inherit.aes = FALSE) +
   geom_text(aes(x = x_col, label = label, group = Model),
             position = pd, hjust = 0, size = 3.6, color = "black") +
   facet_wrap(~Measure, scales = "free_x") +
   coord_cartesian(clip = "off") +
   # extra x expansion so there is space after max ucl BEFORE hitting the panel edge
   scale_x_continuous(expand = expansion(mult = c(0.02, 0.25))) +
   scale_color_manual(values = okabe_ito, limits = model_levels, drop = FALSE) +
   scale_y_discrete(drop = FALSE, limits = pop_levels) +
   labs(x = NULL, y = "Population", color = "Model") +
   theme_minimal(base_size = 14) +
   theme(
     strip.text = element_text(size = 18, face = "bold"),
     axis.title = element_text(size = 20),
     axis.text  = element_text(size = 18),
     panel.grid.minor = element_blank(),
     panel.grid.major.x = element_blank(),
     panel.grid.major.y = element_line(color = "gray80"),
     legend.position = "bottom",
     plot.margin = margin(10, 120, 10, 10)  # more right margin for outside labels
   )
 
 # -------------------------
 # 8) TURN OFF FACET PANEL CLIPPING (this is what stops text being cut)
 # -------------------------
 g <- ggplotGrob(facet_plot)
 g$layout$clip[g$layout$name == "panel"] <- "off"
 grid::grid.newpage()
 grid::grid.draw(g)
 
 
 ggsave(
   filename = file.path(path_results, "IRR_IRD_facet_sensitivity.png"),
   plot     = g,
   width    = 15,
   height   = 8,
   units    = "in",
   dpi      = 300,
   bg       = "white"
 )
 
 

# Reverse Analysis --------------------------------------------------------

#main normal ci
 
 results_irr <- tribble(
   ~Population, ~Model, ~IRR, ~IRR_LCL, ~IRR_UCL,
   "A", "SIPTW", 1.03, 0.99, 1.06,
   "B", "SIPTW", 1.02, 0.95, 1.09,
   "A to B", "SIOSW + SIPTW", 1.05, 1.01, 1.09,
   "A to B", "Log-linear NB", 1.06, 1.03, 1.08,
   "A to B", "Super Learner", 1.06, 1.03, 1.08,
   "A to B", "BART", 1.04, 0.99, 1.08,
   "C", "SIPTW", 0.96, 0.88, 1.03,
   "A to C", "SIOSW + SIPTW", 1.09, 1.04, 1.15,
   "A to C", "Log-linear NB", 1.06, 1.03, 1.08,
   "A to C", "Super Learner", 1.06, 1.03, 1.08,
   "A to C", "BART", 1.04, 0.98, 1.08,
   "B to C", "SIOSW + SIPTW", 1.04, 0.96, 1.12,
   "B to C", "Log-linear NB", 1.06, 1.02, 1.09,
   "B to C", "Super Learner", 1.06, 1.02, 1.10,
   "B to C", "BART", 1.02, 0.97, 1.06
 )
 
 results_ird <- tribble(
   ~Population, ~Model, ~IRD, ~IRD_LCL, ~IRD_UCL,
   "A", "SIPTW", 1.32, -0.48, 3.09,
   "B", "SIPTW", 1.13, -2.51, 5.06,
   "A to B", "SIOSW + SIPTW", 2.70, 0.50, 4.78,
   "A to B", "Log-linear NB", 3.84, 1.91, 5.70,
   "A to B", "Super Learner", 3.27, 1.80, 4.75,
   "A to B", "BART", 3.34, -0.95, 6.23,
   "C", "SIPTW", -2.13, -5.78, 1.58,
   "A to C", "SIOSW + SIPTW", 4.44, 1.89, 7.52,
   "A to C", "Log-linear NB", 3.67, 1.97, 5.38,
   "A to C", "Super Learner", 3.40, 1.76, 5.02,
   "A to C", "BART", 3.29, -1.17, 6.33,
   "B to C", "SIOSW + SIPTW", 1.98, -1.93, 6.02,
   "B to C", "Log-linear NB", 3.82, 1.54, 5.92,
   "B to C", "Super Learner", 3.51, 1.31, 5.56,
   "B to C", "BART", 1.15, -1.87, 4.03
 )
 
 # -------------------------
 # 2) Orders + colors
 # -------------------------
 pop_levels   <- c("B to C", "A to C", "C", "A to B", "B", "A")
 model_levels <- c("BART", "Super Learner", "Log-linear NB", "SIOSW + SIPTW", "SIPTW")
 
 okabe_ito <- c(
   "SIPTW"          = "#0072B2",
   "SIOSW + SIPTW"  = "#E69F00",
   "Log-linear NB"  = "#009E73",
   "Super Learner"  = "#56B4E9",
   "BART"           = "#D55E00"
 )
 
 # -------------------------
 # 3) Background shading (replicated for facets)
 # -------------------------
 shade_cols <- c(
   "A to B" = "#EAF4D3",
   "A to C" = "#E7F0FA",
   "B to C" = "#F6EAFE"
 )
 
 bg_base <- tibble(Scenario = c("A to B","A to C","B to C")) %>%
   mutate(
     y    = as.numeric(factor(Scenario, levels = pop_levels)),
     ymin = y - 0.5,
     ymax = y + 0.5,
     fillcol = unname(shade_cols[Scenario])
   )
 
 bg_facet <- tidyr::crossing(
   bg_base,
   Measure = factor(c("IRR","IRD"), levels = c("IRR","IRD"))
 )
 
 # -------------------------
 # 4) Long format for faceting
 # -------------------------
 results_long <- bind_rows(
   results_irr %>% transmute(Population, Model, Measure = "IRR", est = IRR, lcl = IRR_LCL, ucl = IRR_UCL),
   results_ird %>% transmute(Population, Model, Measure = "IRD", est = IRD, lcl = IRD_LCL, ucl = IRD_UCL)
 ) %>%
   mutate(
     Population = factor(Population, levels = pop_levels),
     Model      = factor(Model, levels = model_levels),
     Measure    = factor(Measure, levels = c("IRR","IRD"))
   )
 
 # -------------------------
 # 5) Labels + per-facet x_col (increase IRR padding to avoid clipping)
 # -------------------------
 lab_df <- results_long %>%
   group_by(Measure) %>%
   mutate(
     label = sprintf("%.2f (%.2f, %.2f)", est, lcl, ucl),
     rng   = max(ucl, na.rm = TRUE) - min(lcl, na.rm = TRUE),
     pad   = ifelse(Measure == "IRR", 0.18, 0.06),  # <-- more right space for IRR
     x_col = max(ucl, na.rm = TRUE) + pad * rng
   ) %>%
   ungroup()
 
 # -------------------------
 # 6) Facet-specific null lines
 # -------------------------
 vline_df <- tibble(
   Measure = factor(c("IRR","IRD"), levels = c("IRR","IRD")),
   x0 = c(1, 0)
 )
 
 pd <- position_dodge(width = 0.6)
 
 # -------------------------
 # 7) Plot
 # -------------------------
 facet_plot <- ggplot(lab_df, aes(x = est, y = Population, color = Model)) +
   geom_rect(
     data = bg_facet,
     aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax),
     inherit.aes = FALSE,
     fill = bg_facet$fillcol,
     color = NA
   ) +
   geom_errorbarh(aes(xmin = lcl, xmax = ucl, group = Model),
                  position = pd, height = 0.22) +
   geom_point(aes(group = Model), position = pd, size = 3) +
   geom_vline(data = vline_df, aes(xintercept = x0),
              linetype = "dashed", inherit.aes = FALSE) +
   geom_text(aes(x = x_col, label = label, group = Model),
             position = pd, hjust = 0, size = 3.6, color = "black") +
   facet_wrap(~Measure, scales = "free_x") +
   coord_cartesian(clip = "off") +
   # extra x expansion so there is space after max ucl BEFORE hitting the panel edge
   scale_x_continuous(expand = expansion(mult = c(0.02, 0.25))) +
   scale_color_manual(values = okabe_ito, limits = model_levels, drop = FALSE) +
   scale_y_discrete(drop = FALSE, limits = pop_levels) +
   labs(x = NULL, y = "Population", color = "Model") +
   theme_minimal(base_size = 14) +
   theme(
     strip.text = element_text(size = 18, face = "bold"),
     axis.title = element_text(size = 20),
     axis.text  = element_text(size = 18),
     panel.grid.minor = element_blank(),
     panel.grid.major.x = element_blank(),
     panel.grid.major.y = element_line(color = "gray80"),
     legend.position = "bottom",
     plot.margin = margin(10, 120, 10, 10)  # more right margin for outside labels
   )
 
 # -------------------------
 # 8) TURN OFF FACET PANEL CLIPPING (this is what stops text being cut)
 # -------------------------
 g <- ggplotGrob(facet_plot)
 g$layout$clip[g$layout$name == "panel"] <- "off"
 grid::grid.newpage()
 grid::grid.draw(g)
 
 
 ggsave(
   filename = file.path(path_results, "main_normalci.png"),
   plot     = g,
   width    = 15,
   height   = 8,
   units    = "in",
   dpi      = 300,
   bg       = "white"
 )
  
#Reverse normal ci
 
 results_irr <- tribble(
   ~Population, ~Model, ~IRR, ~IRR_LCL, ~IRR_UCL,
   "A", "SIPTW", 1.03, 0.99, 1.06,
   "B", "SIPTW", 1.02, 0.95, 1.09,
   "B to A", "SIOSW + SIPTW", 1.03, 0.97, 1.10,
   "B to A", "Log-linear NB", 1.06, 1.03, 1.10,
   "B to A", "Super Learner", 1.06, 1.03, 1.10,
   "B to A", "BART", 1.02, 0.98, 1.06,
   "C", "SIPTW", 0.96, 0.88, 1.03,
   "C to A", "SIOSW + SIPTW", 0.88, 0.81, 0.97,
   "C to A", "Log-linear NB", 0.90, 0.86, 0.94,
   "C to A", "Super Learner", 0.90, 0.86, 0.94,
   "C to A", "BART", 1.05, 1.03, 1.08,
   "C to B", "SIOSW + SIPTW", 0.92, 0.84, 0.99,
   "C to B", "Log-linear NB", 0.90, 0.86, 0.94,
   "C to B", "Super Learner", 0.90, 0.86, 0.94,
   "C to B", "BART", 1.02, 0.99, 1.06
 )
 
 results_ird <- tribble(
   ~Population, ~Model, ~IRD, ~IRD_LCL, ~IRD_UCL,
   "A", "SIPTW", 1.32, -0.48, 3.09,
   "B", "SIPTW", 1.13, -2.51, 5.06,
   "B to A", "SIOSW + SIPTW", 1.91, -1.69, 5.67,
   "B to A", "Log-linear NB", 3.37, 1.44, 5.53,
   "B to A", "Super Learner", 2.90, 1.26, 4.70,
   "B to A", "BART", 1.11, -1.01, 3.15,
   "C", "SIPTW", -2.13, -5.78, 1.58,
   "C to A", "SIOSW + SIPTW", -5.91, -9.14, -1.62,
   "C to A", "Log-linear NB", -4.76, -6.68, -2.86,
   "C to A", "Super Learner", -4.08, -5.85, -2.52,
   "C to A", "BART", 2.75, 1.33, 4.42,
   "C to B", "SIOSW + SIPTW", -3.95, -7.58, -0.46,
   "C to B", "Log-linear NB", -5.59, -7.85, -3.35,
   "C to B", "Super Learner", -4.64, -6.70, -2.92,
   "C to B", "BART", 1.27, -0.50, 3.33
 )
 
 # -------------------------
 # 2) Orders + colors
 # -------------------------
 pop_levels   <- c("C to B", "C to A", "C", "B to A", "B", "A")
 model_levels <- c("BART", "Super Learner", "Log-linear NB", "SIOSW + SIPTW", "SIPTW")
 
 okabe_ito <- c(
   "SIPTW"          = "#0072B2",
   "SIOSW + SIPTW"  = "#E69F00",
   "Log-linear NB"  = "#009E73",
   "Super Learner"  = "#56B4E9",
   "BART"           = "#D55E00"
 )
 
 # -------------------------
 # 3) Background shading (replicated for facets)
 # -------------------------
 shade_cols <- c(
   "B to A" = "#EAF4D3",
   "C to A" = "#E7F0FA",
   "C to B" = "#F6EAFE"
 )
 
 bg_base <- tibble(Scenario = c("B to A","C to A","C to B")) %>%
   mutate(
     y    = as.numeric(factor(Scenario, levels = pop_levels)),
     ymin = y - 0.5,
     ymax = y + 0.5,
     fillcol = unname(shade_cols[Scenario])
   )
 
 bg_facet <- tidyr::crossing(
   bg_base,
   Measure = factor(c("IRR","IRD"), levels = c("IRR","IRD"))
 )
 
 # -------------------------
 # 4) Long format for faceting
 # -------------------------
 results_long <- bind_rows(
   results_irr %>% transmute(Population, Model, Measure = "IRR", est = IRR, lcl = IRR_LCL, ucl = IRR_UCL),
   results_ird %>% transmute(Population, Model, Measure = "IRD", est = IRD, lcl = IRD_LCL, ucl = IRD_UCL)
 ) %>%
   mutate(
     Population = factor(Population, levels = pop_levels),
     Model      = factor(Model, levels = model_levels),
     Measure    = factor(Measure, levels = c("IRR","IRD"))
   )
 
 # -------------------------
 # 5) Labels + per-facet x_col (increase IRR padding to avoid clipping)
 # -------------------------
 lab_df <- results_long %>%
   group_by(Measure) %>%
   mutate(
     label = sprintf("%.2f (%.2f, %.2f)", est, lcl, ucl),
     rng   = max(ucl, na.rm = TRUE) - min(lcl, na.rm = TRUE),
     pad   = ifelse(Measure == "IRR", 0.18, 0.06),  # <-- more right space for IRR
     x_col = max(ucl, na.rm = TRUE) + pad * rng
   ) %>%
   ungroup()
 
 # -------------------------
 # 6) Facet-specific null lines
 # -------------------------
 vline_df <- tibble(
   Measure = factor(c("IRR","IRD"), levels = c("IRR","IRD")),
   x0 = c(1, 0)
 )
 
 pd <- position_dodge(width = 0.6)
 
 # -------------------------
 # 7) Plot
 # -------------------------
 facet_plot <- ggplot(lab_df, aes(x = est, y = Population, color = Model)) +
   geom_rect(
     data = bg_facet,
     aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax),
     inherit.aes = FALSE,
     fill = bg_facet$fillcol,
     color = NA
   ) +
   geom_errorbarh(aes(xmin = lcl, xmax = ucl, group = Model),
                  position = pd, height = 0.22) +
   geom_point(aes(group = Model), position = pd, size = 3) +
   geom_vline(data = vline_df, aes(xintercept = x0),
              linetype = "dashed", inherit.aes = FALSE) +
   geom_text(aes(x = x_col, label = label, group = Model),
             position = pd, hjust = 0, size = 3.6, color = "black") +
   facet_wrap(~Measure, scales = "free_x") +
   coord_cartesian(clip = "off") +
   # extra x expansion so there is space after max ucl BEFORE hitting the panel edge
   scale_x_continuous(expand = expansion(mult = c(0.02, 0.25))) +
   scale_color_manual(values = okabe_ito, limits = model_levels, drop = FALSE) +
   scale_y_discrete(drop = FALSE, limits = pop_levels) +
   labs(x = NULL, y = "Population", color = "Model") +
   theme_minimal(base_size = 14) +
   theme(
     strip.text = element_text(size = 18, face = "bold"),
     axis.title = element_text(size = 20),
     axis.text  = element_text(size = 18),
     panel.grid.minor = element_blank(),
     panel.grid.major.x = element_blank(),
     panel.grid.major.y = element_line(color = "gray80"),
     legend.position = "bottom",
     plot.margin = margin(10, 120, 10, 10)  # more right margin for outside labels
   )
 
 # -------------------------
 # 8) TURN OFF FACET PANEL CLIPPING (this is what stops text being cut)
 # -------------------------
 g <- ggplotGrob(facet_plot)
 g$layout$clip[g$layout$name == "panel"] <- "off"
 grid::grid.newpage()
 grid::grid.draw(g)
 
 
 ggsave(
   filename = file.path(path_results, "reverse_normalci.png"),
   plot     = g,
   width    = 15,
   height   = 8,
   units    = "in",
   dpi      = 300,
   bg       = "white"
 )
 
 
 #Reverse 
 
 
 results_irr <- tribble(
   ~Population, ~Model, ~IRR, ~IRR_LCL, ~IRR_UCL,
   "A", "SIPTW", 1.03, 1.00, 1.05,
   "B", "SIPTW", 1.02, 0.96, 1.08,
   "B to A", "SIOSW + SIPTW", 1.03, 0.98, 1.09,
   "B to A", "Log-linear NB", 1.06, 1.04, 1.08,
   "B to A", "Super Learner", 1.06, 1.04, 1.08,
   "B to A", "BART", 1.02, 1.00, 1.04,
   "C", "SIPTW", 0.96, 0.89, 1.02,
   "C to A", "SIOSW + SIPTW", 0.88, 0.83, 0.95,
   "C to A", "Log-linear NB", 0.90, 0.89, 0.92,
   "C to A", "Super Learner", 0.90, 0.89, 0.92,
   "C to A", "BART", 1.05, 1.045, 1.06,
   "C to B", "SIOSW + SIPTW", 0.92, 0.86, 0.97,
   "C to B", "Log-linear NB", 0.90, 0.88, 0.92,
   "C to B", "Super Learner", 0.90, 0.88, 0.92,
   "C to B", "BART", 1.02, 1.00, 1.04
 )
 
 results_ird <- tribble(
   ~Population, ~Model, ~IRD, ~IRD_LCL, ~IRD_UCL,
   "A", "SIPTW", 1.32, 0.07, 2.58,
   "B", "SIPTW", 1.13, -2.14, 4.42,
   "B to A", "SIOSW + SIPTW", 1.91, -1.13, 5.03,
   "B to A", "Log-linear NB", 3.37, 2.27, 4.60,
   "B to A", "Super Learner", 2.90, 1.98, 4.06,
   "B to A", "BART", 1.11, -0.12, 2.33,
   "C", "SIPTW", -2.13, -5.78, 1.58,
   "C to A", "SIOSW + SIPTW", -5.91, -9.26, -2.55,
   "C to A", "Log-linear NB", -4.76, -5.32, -4.18,
   "C to A", "Super Learner", -4.08, -4.61, -3.58,
   "C to A", "BART", 2.75, 2.33, 3.27,
   "C to B", "SIOSW + SIPTW", -3.95, -6.74, -1.27,
   "C to B", "Log-linear NB", -5.59, -6.73, -4.48,
   "C to B", "Super Learner", -4.64, -5.55, -3.89,
   "C to B", "BART", 1.27, 0.24, 2.60
 )
 
 # -------------------------
 # 2) Orders + colors
 # -------------------------
 pop_levels   <- c("C to B", "C to A", "C", "B to A", "B", "A")
 model_levels <- c("BART", "Super Learner", "Log-linear NB", "SIOSW + SIPTW", "SIPTW")
 
 okabe_ito <- c(
   "SIPTW"          = "#0072B2",
   "SIOSW + SIPTW"  = "#E69F00",
   "Log-linear NB"  = "#009E73",
   "Super Learner"  = "#56B4E9",
   "BART"           = "#D55E00"
 )
 
 # -------------------------
 # 3) Background shading (replicated for facets)
 # -------------------------
 shade_cols <- c(
   "B to A" = "#EAF4D3",
   "C to A" = "#E7F0FA",
   "C to B" = "#F6EAFE"
 )
 
 bg_base <- tibble(Scenario = c("B to A","C to A","C to B")) %>%
   mutate(
     y    = as.numeric(factor(Scenario, levels = pop_levels)),
     ymin = y - 0.5,
     ymax = y + 0.5,
     fillcol = unname(shade_cols[Scenario])
   )
 
 bg_facet <- tidyr::crossing(
   bg_base,
   Measure = factor(c("IRR","IRD"), levels = c("IRR","IRD"))
 )
 
 # -------------------------
 # 4) Long format for faceting
 # -------------------------
 results_long <- bind_rows(
   results_irr %>% transmute(Population, Model, Measure = "IRR", est = IRR, lcl = IRR_LCL, ucl = IRR_UCL),
   results_ird %>% transmute(Population, Model, Measure = "IRD", est = IRD, lcl = IRD_LCL, ucl = IRD_UCL)
 ) %>%
   mutate(
     Population = factor(Population, levels = pop_levels),
     Model      = factor(Model, levels = model_levels),
     Measure    = factor(Measure, levels = c("IRR","IRD"))
   )
 
 # -------------------------
 # 5) Labels + per-facet x_col (increase IRR padding to avoid clipping)
 # -------------------------
 lab_df <- results_long %>%
   group_by(Measure) %>%
   mutate(
     label = sprintf("%.2f (%.2f, %.2f)", est, lcl, ucl),
     rng   = max(ucl, na.rm = TRUE) - min(lcl, na.rm = TRUE),
     pad   = ifelse(Measure == "IRR", 0.18, 0.06),  # <-- more right space for IRR
     x_col = max(ucl, na.rm = TRUE) + pad * rng
   ) %>%
   ungroup()
 
 # -------------------------
 # 6) Facet-specific null lines
 # -------------------------
 vline_df <- tibble(
   Measure = factor(c("IRR","IRD"), levels = c("IRR","IRD")),
   x0 = c(1, 0)
 )
 
 pd <- position_dodge(width = 0.6)
 
 # -------------------------
 # 7) Plot
 # -------------------------
 facet_plot <- ggplot(lab_df, aes(x = est, y = Population, color = Model)) +
   geom_rect(
     data = bg_facet,
     aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax),
     inherit.aes = FALSE,
     fill = bg_facet$fillcol,
     color = NA
   ) +
   geom_errorbarh(aes(xmin = lcl, xmax = ucl, group = Model),
                  position = pd, height = 0.22) +
   geom_point(aes(group = Model), position = pd, size = 3) +
   geom_vline(data = vline_df, aes(xintercept = x0),
              linetype = "dashed", inherit.aes = FALSE) +
   geom_text(aes(x = x_col, label = label, group = Model),
             position = pd, hjust = 0, size = 3.6, color = "black") +
   facet_wrap(~Measure, scales = "free_x") +
   coord_cartesian(clip = "off") +
   # extra x expansion so there is space after max ucl BEFORE hitting the panel edge
   scale_x_continuous(expand = expansion(mult = c(0.02, 0.25))) +
   scale_color_manual(values = okabe_ito, limits = model_levels, drop = FALSE) +
   scale_y_discrete(drop = FALSE, limits = pop_levels) +
   labs(x = NULL, y = "Population", color = "Model") +
   theme_minimal(base_size = 14) +
   theme(
     strip.text = element_text(size = 18, face = "bold"),
     axis.title = element_text(size = 20),
     axis.text  = element_text(size = 18),
     panel.grid.minor = element_blank(),
     panel.grid.major.x = element_blank(),
     panel.grid.major.y = element_line(color = "gray80"),
     legend.position = "bottom",
     plot.margin = margin(10, 120, 10, 10)  # more right margin for outside labels
   )
 
 # -------------------------
 # 8) TURN OFF FACET PANEL CLIPPING (this is what stops text being cut)
 # -------------------------
 g <- ggplotGrob(facet_plot)
 g$layout$clip[g$layout$name == "panel"] <- "off"
 grid::grid.newpage()
 grid::grid.draw(g)
 
 
 ggsave(
   filename = file.path(path_results, "reverse_analysis.png"),
   plot     = g,
   width    = 15,
   height   = 8,
   units    = "in",
   dpi      = 300,
   bg       = "white"
 )
 