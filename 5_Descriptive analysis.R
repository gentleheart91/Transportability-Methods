#Load packages
library(gtsummary)
library(dplyr)
library(stringr)
library(labelled)
library(gt)
library(forcats)
library(tidysmd)



#clear R studio environment

gdata::keep(Final_cohort, sure = TRUE)

rm(list = ls())

#load varriable lists
var_list <- readRDS("Z:/RPLATT/NKASIOBI/Transportability-Methods/variable_groups.rds")

baseline_covariates <- var_list$baseline_covariates
medications <- var_list$medications
comorbidities <- var_list$comorbidities

str(Final_cohort)

# Convert numeric binary variables (with 0/1) to factor with levels "0", "1"
Final_cohort <- Final_cohort %>%
  mutate(across(
    c("Dementia", "Suicidal ideations", "Heart failure","Sex", "Hypertension", "Hypoglycemia", "Cancer", "Diabetic neuropathy-v1" , "Diabetes retinopathy", "COPD","Insulin", "Peripheral arterial diseases", "Atrial fibrillation","Cerebrovascular_disease", "Aortic aneurysm and dissection", "Cirrhosis", "Dialysis", "Atherosclerosis", "Hyperlipidemia","Kidney disease",), 
    ~ factor(.x, levels = c(0, 1), labels = c("0", "1"))
  ))
# Convert 'Deprivation index' to factor with specified levels including "Unknown"
Final_cohort <- Final_cohort %>%
  mutate(
    `Deprivation index` = factor(
      `Deprivation index`,
      levels = c("1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "Unknown")
    )
  )


#subdivide study cohort into 3 (Population A, B and C)

# Ensure Index_month_year is character or factor, then extract the year
Final_cohort <- Final_cohort %>%
  mutate(
    Index_year = as.numeric(str_sub(Index_month_year, 1, 4)),  # Extract year from "YYYY-MM"
    Population = case_when(
      Index_year >= 2006 & Index_year <= 2012 ~ "A",
      Index_year >= 2013 & Index_year <= 2017 ~ "B",
      Index_year >= 2018 & Index_year <= 2023 ~ "C",
      TRUE ~ NA_character_
    )
  )

#convert NA kidney disease to 0
Final_cohort$`Kidney disease` <- Final_cohort$`Kidney disease` %>%
  fct_explicit_na(na_level = "0") %>%
  fct_drop() %>%
  fct_relevel("0", after = 0)  # Ensure "0" comes first



# Recode Sex: 0 = Female, 1 = Male
Final_cohort$Sex <- fct_recode(Final_cohort$Sex,
                               "Female" = "0",
                               "Male" = "1")

# Recode BMI: 0 = <30 kg/m2, 1 = ≥30 kg/m2, 2 = Unknown
Final_cohort$bmi <- fct_recode(Final_cohort$bmi,
                               "<30 kg/m²" = "0",
                               "≥30 kg/m²" = "1",
                               "Unknown" = "2")

# Recode smoking_status: 0 = Never smoker, 1 = Current smoker, 2 = Former smoker, 3 = Unknown

Final_cohort$smoking_status <- fct_recode(Final_cohort$smoking_status,
                                          "Never smoker" = "0",
                                          "Current smoker" = "1",
                                          "Former smoker" = "2",
                                          "Unknown" = "3")

Final_cohort <- Final_cohort %>%
  rename(
    BMI_C = BMI,
    BMI = bmi,
    BMI2 = bmi2
  )


# Relevel Treatment so GLP1 is the reference (comes first)
Final_cohort$Treatment <- factor(Final_cohort$Treatment, levels = c("GLP1", "DPP4"))

Final_cohort <- Final_cohort  %>%
  mutate(Treatment = fct_relevel(Treatment, "DPP4"))

#Replace NA in insulin with 0
Final_cohort$Insulin <- as.character(Final_cohort$Insulin)  # Temporarily convert to character
Final_cohort$Insulin[is.na(Final_cohort$Insulin)] <- "0"    # Replace NA with "0"
Final_cohort$Insulin <- factor(Final_cohort$Insulin, levels = c("0", "1"))  # Re-factor

#rename SGLT
Final_cohort <- Final_cohort %>%
  rename(SGLT2 = sglt2_complete)

names(Final_cohort) <- names(Final_cohort) %>%
  gsub(" ", "_", .) %>%
  make.names()
#save data
saveRDS(Final_cohort,"Z:/RPLATT/NKASIOBI/Transportability-Methods/Final_cohort308.rds")

Final_cohort <- read_rds("Z:/RPLATT/NKASIOBI/Transportability-Methods/Final_cohort308.rds")
Final_cohort <- Final_cohort %>%
  left_join(
    bmi_combined %>% dplyr::select(id, BMI_C),
    by = "id"
  )

#Create different population dataset General without restriction to type 2 diabetes
PopulationA <- Final_cohort %>% 
  filter(Population == "A")

PopulationB <- Final_cohort %>% 
  filter(Population == "B")

PopulationC <- Final_cohort %>% 
  filter(Population == "C")


#save data
saveRDS(PopulationA, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population A/Final_cohort.rds")
saveRDS(PopulationB, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population B/Final_cohort.rds")
saveRDS(PopulationC, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population C/Final_cohort.rds")

#For sensitivity analysis; exclude all clients with events occurrence less than 30 days after cohort entry 
# population AR, BR and C2
#Exclude patients with days from index less than 30 

Final_cohort2 <- Final_cohort %>% 
  filter(!days_from_index < 30)

#Create different population dataset
PopulationARS <- Final_cohort2 %>% 
  filter(Population == "A")

PopulationBRS <- Final_cohort2 %>% 
  filter(Population == "B")

PopulationC2S <- Final_cohort2 %>% 
  filter(Population == "C")


#save data
saveRDS(PopulationARS, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population AR/Final_cohort.rds")
saveRDS(PopulationBRS, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population BR/Final_cohort.rds")
saveRDS(PopulationC2S, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population C2/Final_cohort.rds")

#for T2D restricted population C population excluding events that occurred in less than 30 days as Population CR2
Final_T2D_cohort <- read_rds("Z:/RPLATT/NKASIOBI/Transportability-Methods/Final_T2D_cohort2.rds")
#Exclude patients with days from index less than 30 

#Final_T2D_cohort_new <- Final_cohort %>%
  #filter(id %in% Final_T2D_cohort$id)



#all(Final_T2D_cohort$id %in% Final_T2D_cohort_new$id)


Final_T2D_cohort2 <- Final_T2D_cohort  %>% 
  filter(!days_from_index < 30)

PopulationCR <- Final_T2D_cohort%>% 
  filter(Population == "C")

PopulationAR <- Final_T2D_cohort%>% 
  filter(Population == "A")
PopulationBR <- Final_T2D_cohort%>% 
  filter(Population == "B")
PopulationCR2 <- Final_T2D_cohort2%>% 
  filter(Population == "C")

PopulationBR2 <- Final_T2D_cohort2%>% 
  filter(Population == "B")
PopulationAR2 <- Final_T2D_cohort2%>% 
  filter(Population == "A")

#SAVE cohort
saveRDS(PopulationCR, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population CN/Final_cohort.rds")
saveRDS(PopulationAR, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population AN/Final_cohort.rds")
saveRDS(PopulationBR, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population BN/Final_cohort.rds")
saveRDS(PopulationCR2, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population CN2/Final_cohort.rds")
saveRDS(PopulationAR2, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population AN2/Final_cohort.rds")
saveRDS(PopulationBR2, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population BN2/Final_cohort.rds")


#exclude patients with outcome in less than 30 daysfollowing cohort engry
a30 <- PopulationAR2  %>% 
  filter(!days_from_index < 30)

b30 <- PopulationBR2  %>% 
  filter(!days_from_index < 30)

saveRDS(a30 , file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population AR2S/Final_cohort.rds")
saveRDS(b30, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population BR2S/Final_cohort.rds")

# Create Table 1 for population A


table1A <- PopulationA %>%
  select(Treatment,
         all_of(baseline_covariates), 
         all_of(medications),
         all_of(comorbidities)) %>%
  tbl_summary(
    by = Treatment,  # Stratify by treatment group
    type = all_categorical() ~ "categorical",
    statistic = list(
      all_continuous() ~ "{mean} ({sd})",
      all_categorical() ~ "{n} ({p}%)"
    ),
    digits = list(
      all_continuous() ~ 1,
      all_categorical() ~ c(0, 1)  # 0 decimals for counts, 1 for percentages
    ),
    missing = "ifany"
  ) %>%
  add_overall() %>%
  add_difference()


#save table
#gtsave(as_gt(table1A), "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/table1A.html")
gtsave(as_gt(table1A), "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/table1A2.docx")


# Create Table 1 for population B
table1B <- PopulationB %>%
  select(Treatment,
         all_of(baseline_covariates), 
         all_of(medications),
         all_of(comorbidities)) %>%
  tbl_summary(
    by = Treatment,  # Stratify by treatment group
    type = all_categorical() ~ "categorical",
    statistic = list(
      all_continuous() ~ "{mean} ({sd})",
      all_categorical() ~ "{n} ({p}%)"
    ),
    digits = list(
      all_continuous() ~ 1,
      all_categorical() ~ c(0, 1)  # 0 decimals for counts, 1 for percentages
    ),
    missing = "ifany"
  ) %>%
  add_overall() %>%
  add_difference()

#save table
gtsave(as_gt(table1B), "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/table1B2.docx")

# Create Table 1 for population B
table1C <- PopulationC %>%
  select(Treatment,
         all_of(baseline_covariates), 
         all_of(medications),
         all_of(comorbidities)) %>%
  tbl_summary(
    by = Treatment,  # Stratify by treatment group
    type = all_categorical() ~ "categorical",
    statistic = list(
      all_continuous() ~ "{mean} ({sd})",
      all_categorical() ~ "{n} ({p}%)"
    ),
    digits = list(
      all_continuous() ~ 1,
      all_categorical() ~ c(0, 1)  # 0 decimals for counts, 1 for percentages
    ),
    missing = "ifany"
  ) %>%
  add_overall() %>%
  add_difference()

#save table
gtsave(as_gt(table1C), "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/table1C2.docx")


#Check description of baseline covariates to see how they have evolved with time


# Combine all covariates into one vector
all_covariates <- c(baseline_covariates, medications, comorbidities)

# Create summary table stratified by Population A, B, C
table_by_population <- Final_cohort %>%
  select(Population, all_of(all_covariates)) %>%
  tbl_summary(
    by = Population,
    missing = "ifany",
    statistic = list(
      all_continuous() ~ "{mean} ({sd})",
      all_categorical() ~ "{n} ({p}%)"
    ),
    digits = list(
      all_continuous() ~ 1,
      all_categorical() ~ c(0, 1)
    )
  ) %>%
  add_overall() %>%
  add_p()  # Add p-values for differences across 3 groups

#save table
gtsave(as_gt(table_by_population), "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/table_by_population.docx")


#Second method
# Baseline covariates
baseline_covariates <- c( "cohort_entry_age" ,"Age_group2", "Ethnicity", "Deprivation_index", 
                         "Sex", "BMI", "smoking_status")

# Medication use
medications <- c(
  "Calcium_channel_blockers", "Metformin", "Angiotensin_Receptor_Blockers",
  "Diuretics", "Thiazides_diuretics", "antiplatelets", "Beta_Blockers",
  "sulfonylureas", "ACE_inhibitors", "Corticosteroids.oral",
  "Loop_diuretics", "NSAID_sans_aspirin", "Thiazolidinediones",
  "Aldosterone_antagonists", "Meglitinides", "Alpha_glucosidase_inhibitors",
  "Insulin"
)

# Co-morbidities
comorbidities <- c( "Dementia", "Suicidal_ideations", "Heart_failure", "Coronary_Artery_Disease", 
                    "Hypertension", "Hypoglycemia", "Cancer", "Diabetes_retinopathy", 
                    "Diabetic_neuropathy.v1", "COPD", "Atrial_fibrillation", 
                    "Cerebrovascular_disease", "Transient_ischemic_attack",
                    "Peripheral_arterial_diseases", "Aortic_aneurysm_and_dissection",
                    "diabetic_nephropathy", "Cirrhosis", "Dialysis", "Atherosclerosis",
                    "alcohol_disorder", "Hyperlipidemia", "Kidney_disease", "MACE_Death")





# Calculate SMDs before and after weighting
smd_long <- tidy_smd(
  cohort,
  c(baseline_covariates, medications, comorbidities),
  .group = trt_dummy,
  .wts = c("iptw", "siptw")
)

# Reshape to wide format
smd_wide <- smd_long %>%
  select(variable, method, smd) %>%
  pivot_wider(names_from = method, values_from = smd) %>%
  arrange(variable)

# Save as Excel
write_xlsx(smd_wide, path = file.path(path_results, "smd_summary_table.xlsx"))


# Restricted population Analysis ------------------------------------------


#load varriable lists
var_list <- readRDS("Z:/RPLATT/NKASIOBI/Transportability-Methods/variable_groups.rds")

baseline_covariates <- var_list$baseline_covariates
medications <- var_list$medications
comorbidities <- var_list$comorbidities


#Create different population dataset
PopulationAR <- Final_T2D_cohort %>% 
  filter(Population == "A")

PopulationBR <- Final_T2D_cohort %>% 
  filter(Population == "B")

PopulationCR <- Final_T2D_cohort %>% 
  filter(Population == "C")


#save data
saveRDS(PopulationAR, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population AR/Final_cohortR.rds")
saveRDS(PopulationBR, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population BR/Final_cohortR.rds")
saveRDS(PopulationCR, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population CR/Final_cohortR.rds")

# Create Table 1 for population A


table1AR <- PopulationAR %>%
  select(Treatment,
         all_of(baseline_covariates), 
         all_of(medications),
         all_of(comorbidities)) %>%
  tbl_summary(
    by = Treatment,  # Stratify by treatment group
    type = all_categorical() ~ "categorical",
    statistic = list(
      all_continuous() ~ "{mean} ({sd})",
      all_categorical() ~ "{n} ({p}%)"
    ),
    digits = list(
      all_continuous() ~ 1,
      all_categorical() ~ c(0, 1)  # 0 decimals for counts, 1 for percentages
    ),
    missing = "ifany"
  ) %>%
  add_overall() %>%
  add_difference()


#save table
#gtsave(as_gt(table1A), "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/table1A.html")
gtsave(as_gt(table1AR), "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/table1AR.docx")


# Create Table 1 for population B
table1BR <- PopulationBR %>%
  select(Treatment,
         all_of(baseline_covariates), 
         all_of(medications),
         all_of(comorbidities)) %>%
  tbl_summary(
    by = Treatment,  # Stratify by treatment group
    type = all_categorical() ~ "categorical",
    statistic = list(
      all_continuous() ~ "{mean} ({sd})",
      all_categorical() ~ "{n} ({p}%)"
    ),
    digits = list(
      all_continuous() ~ 1,
      all_categorical() ~ c(0, 1)  # 0 decimals for counts, 1 for percentages
    ),
    missing = "ifany"
  ) %>%
  add_overall() %>%
  add_difference()

#save table
gtsave(as_gt(table1BR), "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/table1BR.docx")

# Create Table 1 for population B
table1CR <- PopulationCR %>%
  select(Treatment,
         all_of(baseline_covariates), 
         all_of(medications),
         all_of(comorbidities)) %>%
  tbl_summary(
    by = Treatment,  # Stratify by treatment group
    type = all_categorical() ~ "categorical",
    statistic = list(
      all_continuous() ~ "{mean} ({sd})",
      all_categorical() ~ "{n} ({p}%)"
    ),
    digits = list(
      all_continuous() ~ 1,
      all_categorical() ~ c(0, 1)  # 0 decimals for counts, 1 for percentages
    ),
    missing = "ifany"
  ) %>%
  add_overall() %>%
  add_difference()

#save table
gtsave(as_gt(table1CR), "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/table1CR.docx")



#Second method
# Baseline covariates
baseline_covariates <- c( "cohort_entry_age" ,"Age_group2", "Ethnicity", "Deprivation_index", 
                          "Sex", "BMI", "smoking_status", "MACE_Death","follow_up_time")

# Medication use
medications <- c(
  "Calcium_channel_blockers", "Metformin", "Angiotensin_Receptor_Blockers",
  "Diuretics", "Thiazides_diuretics", "antiplatelets", "Beta_Blockers",
  "sulfonylureas", "ACE_inhibitors", "Corticosteroids.oral",
  "Loop_diuretics", "NSAID_sans_aspirin", "Thiazolidinediones",
  "Aldosterone_antagonists", "Meglitinides", "Alpha_glucosidase_inhibitors",
  "Insulin"
)

# Co-morbidities
comorbidities <- c( "days_from_index", "MACE_Death","Dementia", "Suicidal_ideations", "Heart_failure", "Coronary_Artery_Disease", 
                    "Hypertension", "Hypoglycemia", "Cancer", "Diabetes_retinopathy", 
                    "Diabetic_neuropathy.v1", "COPD", "Atrial_fibrillation", 
                    "Cerebrovascular_disease", "Transient_ischemic_attack",
                    "Peripheral_arterial_diseases", "Aortic_aneurysm_and_dissection",
                    "diabetic_nephropathy", "Cirrhosis", "Dialysis", "Atherosclerosis",
                    "alcohol_disorder", "Hyperlipidemia", "Kidney_disease")







# Updated descriptive table (T@d cohort = AR2, BR2 and CR)  -----------------------------------------------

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
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population C2",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population C2"
  ),
  C2 = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population C",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population C"
  ),
  D = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population CR",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population CR"
  ),
  E = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population BR2",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population BR2"
  ),
  C3 = list(
    path_data    = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Population AR2",
    path_results = "Z:/RPLATT/NKASIOBI/Transportability-Methods/3_Output/Population AR2"
  )
  
)

# Loop over populations


for (pop_name in names(populations)) {
  
  # Paths
  data_path    <- populations[[pop_name]]$path_data
  results_path <- populations[[pop_name]]$path_results
  
  # Read the cohort data
  cohort_path <- file.path(data_path, "Final_cohort.rds")
  pop_data <- readRDS(cohort_path)
  
  # Create descriptive table
  tab <- pop_data %>%
    select(
      Treatment,
      all_of(baseline_covariates),
      all_of(medications),
      all_of(comorbidities)
    ) %>%
    tbl_summary(
      by = Treatment,
      type = all_categorical() ~ "categorical",
      statistic = list(
        all_continuous() ~ "{mean} ({sd})",
        all_categorical() ~ "{n} ({p}%)"
      ),
      digits = list(
        all_continuous() ~ 1,
        all_categorical() ~ c(0, 1)
      ),
      missing = "ifany"
    ) %>%
    add_overall() %>%
    add_difference()
  
  # Convert to gt before saving
  gt_tab <- as_gt(tab)
  
  # Save as HTML (or Word)
  save_file_html <- file.path(results_path, paste0("Descriptive_Table_", pop_name, ".html"))
  gtsave(gt_tab, filename = save_file_html)
  
  save_file_docx <- file.path(results_path, paste0("Descriptive_Table_", pop_name, ".docx"))
  gtsave(gt_tab, filename = save_file_docx)
  
  message("Saved descriptive table for population ", pop_name)
}


