
# =============================================================================
# Author: Nkasiobi Nwobi
# Date: 17th June, 2025
# Objective:
# This script defines baseline covariates for eligible study participants 
# using the CPRD Aurum database based on:
# (1) Medication use (extracted from therapy files), 
#(2) Comorbidities, and Laboratory/clinical observations (extracted from observation files).
#
# The script performs the following tasks:
# ---------------------------------------------------------------------------
# 1. Load required packages and set the working directory.
#
# 2. Define baseline covariates based on **medication use**:
#    - Load drug definition files from a specified folder.
#    - Harmonize different naming conventions for product codes.
#    - Merge and deduplicate the drug definitions.
#    - Extract drug records from therapy files only for study-eligible patients.
#    - Filter drugs of interest based on predefined product codes.
#    - Save the cleaned and combined medication use data for downstream analysis.
#
# 3. Define baseline covariates based on **comorbidities and medical observations**:
#    - Load and merge Read code definitions for comorbidities (from multiple folders).
#    - Include smoking status and BMI definitions as part of comorbidity info.
#    - Select relevant fields and combine all definitions into a single reference table.
#    - Extract medical records for eligible patients from the observation files,
#      using predefined medical codes of interest.
#    - Merge extracted data with definition file to label the type of each record.
#    - Save the cleaned observation-based covariate dataset.
#
# 4. Attempt to define additional comorbidity covariates from **consultation files**:
#    - Process consultation files similarly to observation files.
#    - Filter based on relevant medical codes and study IDs.
#    - Merge with definitions and save output.
#    - No relevant comorbidity records were found in consultation files.
#
# =============================================================================


#Load packages
library(purrr)
library(readr)
library(readxl)
library(haven)
library(openxlsx)
library(dplyr)
library(lubridate)
library(magrittr)
library(parallel)
library(data.table)
library(tidyr)
library(stringr)

options(scipen = 999)

#set working directory
setwd("Z:/RPLATT/NKASIOBI/25_005053 data")

#clear R studio environment

gdata::keep(path, sure = TRUE)

# Define covariates based on medication use -------------------------------

# Path to drug folder
path <- "C:/Users/nkasiobi.nwobi/Downloads/definitions/drug"


# Get all .txt files in the drug folder
file_list <- list.files(path = path, pattern = "\\.txt$", full.names = TRUE)

# Read all the files into a named list
all_drug_defs <- map(file_list, read_tsv)

# Name each list element after the file (without path and .txt extension)
names(all_drug_defs) <- tools::file_path_sans_ext(basename(file_list))

# Combine the list into one data.table with a 'type' column
drug_definitions <- map2_dfr(all_drug_defs, names(all_drug_defs), ~ mutate(.x, type = .y)) %>%
  as.data.table()
unique(drug_definitions$productname)
names(drug_definitions)

#merge duplicate columns into single column
#confirm that no single row has value on both columns
drug_definitions[!is.na(ProdCodeId) & !is.na(prodcodeid), .N]
drug_definitions[!is.na(ProductName) & !is.na(productname), .N]


#merge
drug_definitions <- drug_definitions %>%
  mutate(
    product_code = coalesce(ProdCodeId, prodcodeid),
    product_name = coalesce(ProductName, productname)
  ) %>%
  select(-ProdCodeId, -prodcodeid, -ProductName, -productname) %>%
  as.data.table()

#check duplicate drug codes
dup<-drug_definitions %>%
  group_by(product_code) %>%
  filter(n() > 1) %>%
  arrange(product_code) %>%
  distinct(product_code, product_name, type)


drug_definitions2<- drug_definitions %>%
  select(product_code,product_name,type)
drug_definitions2 <- drug_definitions2 %>%
  mutate(product_code = as.character(product_code)) %>%
  as.data.table()

str(drug_definitions2)

drug_list <- drug_definitions2$product_code




library(openxlsx)

# Save to Excel
write.xlsx(drug_definitions2, file = "C:/Users/nkasiobi.nwobi/Downloads/definitions/drug/Insulin.xlsx")

#read in eligible study cohort data

study_cohort <- readRDS("Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/main_study_cohort.rds")

patients_list <- study_cohort$id
#Read in all therapy files
trp_lst <- list.files('Z:/RPLATT/NKASIOBI/25_005053 data', pattern = 'therapy')


drug_lst <- list()

for(i in 3:295){
  anti <- trp_lst[i]
  drugdat <- haven::read_sas(anti)
  drugdat <- drugdat %>% select(id, product_code, date)  %>%
    filter(product_code %in% drug_list) %>%
    filter(id %in% patients_list)
  drugdat <- drugdat %>%
    left_join(drug_definitions2, relationship = "many-to-many")
  drug_lst[[i]] <- drugdat
  
  print(paste(i, 'of 295 done'))
}

#combine medication use list
final_med_data <- bind_rows(drug_lst)
min(final_med_data$date)

#Save file
saveRDS(final_med_data, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/final_med_use_data.rds")

#Insulin

# Set the working directory to the folder
folder_path <- "C:/Users/nkasiobi.nwobi/Downloads/insulin (1)"

# List all .txt files in the folder (change pattern if needed, e.g., "*.csv")
files <- list.files(path = folder_path, pattern = "\\.txt$", full.names = TRUE)

# Read all the files into a named list

text_data_list2 <- map(files, ~ read_tsv(.x, col_types = cols(.default = col_character())))


# Name each list element after the file (without path and .txt extension)
names(text_data_list2) <- tools::file_path_sans_ext(basename(files))

# Combine the list into one data.table with a 'type' column
drug_definitions <- map2_dfr(text_data_list2, names(text_data_list2), ~ mutate(.x, type = .y)) %>%
  as.data.table()

str(drug_definitions)

drug_definitions2<- drug_definitions %>%
  select(ProdCodeId, ProductName ,type)

drug_definitions2 <- drug_definitions2 %>%
  mutate(product_code = as.character(ProdCodeId)) %>%
  as.data.table()

str(drug_definitions2)

drug_list <- drug_definitions2$product_code

#read in eligible study cohort data

study_cohort <- readRDS("Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/main_study_cohort.rds")

patients_list <- study_cohort$id
#Read in all therapy files
trp_lst <- list.files('Z:/RPLATT/NKASIOBI/25_005053 data', pattern = 'therapy')


drug_lst <- list()

for(i in 1:295){
  anti <- trp_lst[i]
  drugdat <- haven::read_sas(anti)
  drugdat <- drugdat %>% select(id, product_code, date)  %>%
    filter(product_code %in% drug_list) %>%
    filter(id %in% patients_list)
  drugdat <- drugdat %>%
    left_join(drug_definitions2, relationship = "many-to-many")
  drug_lst[[i]] <- drugdat
  
  print(paste(i, 'of 295 done'))
}

#combine medication use list
final_insulin_data <- bind_rows(drug_lst)
min(final_med_data$date)

#Save file
saveRDS(final_insulin_data, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/final_insulin_data.rds")



# Define covariates based on comorbidities and medical observations (Labs) ----------------------------------

# Path to comorbidity folder
path <- "C:/Users/nkasiobi.nwobi/Downloads/definitions/comorb"

# Get all .txt files in the drug folder
file_list <- list.files(path = path, pattern = "\\.txt$", full.names = TRUE)

# Read all the files into a named list
all_comob_defs <- map(file_list, ~ read_tsv(.x, col_types = cols(.default = col_character())))

#Check column names of all files
map(all_comob_defs, ~ names(.x))

map(all_comob_defs, problems)
# Name each list element after the file (without path and .txt extension)
names(all_comob_defs) <- tools::file_path_sans_ext(basename(file_list))

# Combine the list into one data.table with a 'type' column
comob_definitions <- map2_dfr(all_comob_defs, names(all_comob_defs), ~ mutate(.x, type = .y)) %>%
  as.data.table()

unique(comob_definitions$MedCodeId )
names(comob_definitions )

# Path to 2nd set of comorbidity  folder
path2 <- "C:/Users/nkasiobi.nwobi/Downloads/definitions/dit"

# Get all .txt files in the drug folder
file_list <- list.files(path = path2, pattern = "\\.txt$", full.names = TRUE)

# Read all the files into a named list
all_comob_defs <- map(file_list, ~ read_tsv(.x, col_types = cols(.default = col_character())))

#Check column names of all files
map(all_comob_defs, ~ names(.x))

map(all_comob_defs, problems)
# Name each list element after the file (without path and .txt extension)
names(all_comob_defs) <- tools::file_path_sans_ext(basename(file_list))

# Combine the list into one data.table with a 'type' column
comob_definitions2 <- map2_dfr(all_comob_defs, names(all_comob_defs), ~ mutate(.x, type = .y)) %>%
  as.data.table()

#Read in BMI and smoking 
# Step 1: Read the Smoking-v2 file
smoking_path <- "C:/Users/nkasiobi.nwobi/Downloads/definitions/Smoking-v2.txt"
# Define the correct column names as a vector (without merged names)
col_names <- c("Category", "MedCodeId", "Observations", "OriginalReadCode", "CleansedReadCode", "Term", "SnomedCTConceptId", "SnomedCTDescriptionId", "EmisCodeCategoryId")

# Read the file skipping the first header line (skip = 1)
smoking_defs <- read_tsv("C:/Users/nkasiobi.nwobi/Downloads/definitions/Smoking-v2.txt",
                         skip = 1,
                         col_names = col_names,
                         col_types = cols(.default = col_character()))

#rename category levels for clarity
smoking_defs <- smoking_defs %>%
  mutate(Category = recode(Category,
                           "Current" = "Current smoker",
                           "Former" = "Former smoker",
                           "Never" = "Never smoked",
                           "Missing" = "Missing smoke"))
#Rename category as type
smoking_defs <- smoking_defs %>%
  rename(type = Category)
unique(smoking_defs$type)

##BMI



# Define the correct column names as a vector (without merged names)
col_names <- c("Category", "MedCodeId", "Observations", "OriginalReadCode", "CleansedReadCode", "Term", "SnomedCTConceptId", "SnomedCTDescriptionId", "EmisCodeCategoryId")

# Read the file skipping the first header line (skip = 1)
bmi_defs <- read_tsv("C:/Users/nkasiobi.nwobi/Downloads/definitions/BMI-v2.txt",
                         skip = 1,
                         col_names = col_names,
                         col_types = cols(.default = col_character()))

names(smoking_defs)

#Rename category as type
bmi_defs <-bmi_defs %>%
  rename(type = Category)
unique(bmi_defs$type)

#Rename All
bmi_defs <- bmi_defs %>%
  mutate(type = case_when(
    type == "All" ~ "All (H, W & BMI)",
    TRUE ~ type
  ))


#Extract relevant columns from all comb data

# For Smoking data
smoking_extract <- smoking_defs %>%
  select(MedCodeId, Term, type)

# For BMI data
bmi_extract <- bmi_defs %>%
  select(MedCodeId, Term, type)

#First set of comorbidities
comob_definitions_extract <- comob_definitions %>%
  select(MedCodeId, Term, type)

#Second set of comorbidities
comob_definitions_extract2 <- comob_definitions2 %>%
  select(MedCodeId, Term, type)

# Combine all four extracts
all_defs <- bind_rows(
  comob_definitions_extract,
  comob_definitions_extract2,
  smoking_extract,
  bmi_extract
)

# Convert to data.table
all_defs_dt <- as.data.table(all_defs)

#Rename MedCodeId to medical_code
all_defs_dt <- all_defs_dt %>% rename(medical_code = MedCodeId)




#Save file
saveRDS(all_defs_dt, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/comorbidity_defs_dt.rds")
#Save file
all_defs_dt <- readRDS("Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/comorbidity_defs_dt.rds")

str(all_defs_dt2)

write.xlsx(all_defs_dt2, file = "C:/Users/nkasiobi.nwobi/Downloads/definitions/drug/Comorbidity_definitions2.xlsx")


#Create a list of covariates medical codes
comob_list <- all_defs_dt$medical_code
#Read in all Observation files

obs_lst <- list.files('Z:/RPLATT/NKASIOBI/25_005053 data', pattern = 'observation', full.names = TRUE)


comorb_lst <- list()

# extract all observation information for all study particiipants from the observation files
for(i in 1:308){
  obs <- obs_lst[i]
  comorbdat <- haven::read_sas(obs)
  comorbdat <- comorbdat %>% select(id, medical_code, date, value, unit, rangelow, rangehigh)  %>%
    filter(medical_code %in% comob_list) %>%
    filter(id %in% patients_list)
  comorbdat <-comorbdat %>%
    left_join(all_defs_dt, relationship = "many-to-many")
  comorb_lst[[i]] <- comorbdat
  
  print(paste(i, 'of 308 done'))
}


#combine observation list
final_obs_data <- bind_rows(comorb_lst)


#Save file
saveRDS(final_obs_data, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/final_observation_data308.rds")

final_obs_data2 <- read_rds("Z:/RPLATT/NKASIOBI/Transportability-Methods/final_observation_data.rds")



#Consultation File

#Read in all Consultation files

obs_lst <- list.files('Z:/RPLATT/NKASIOBI/25_005053 data', pattern = 'consultation', full.names = TRUE)


comorb_lst <- list()


for(i in 4:70){
  obs <- obs_lst[i]
  comorbdat <- haven::read_sas(obs)
  comorbdat2 <- comorbdat %>% select(id, medical_code, date)  %>%
    filter(medical_code %in% comob_list) %>%
    filter(id %in% patients_list)
  comorbdat2 <-comorbdat2 %>%
    left_join(all_defs_dt, relationship = "many-to-many")
  comorb_lst[[i]] <- comorbdat2
  
  print(paste(i, 'of 70 done'))
}

# no co-morbidity information was found in the consultation files


# Prepare Covariate data to include events within the look-back period(within 365days before index date)---------------------------------

#Load files
med_use_data <- readRDS("Z:/RPLATT/NKASIOBI/Transportability-Methods/final_med_use_data.rds")
obs_data2 <- read_rds("Z:/RPLATT/NKASIOBI/Transportability-Methods/final_observation_data.rds")

obs_data <- final_obs_data
unique(obs_data2$type)

str(med_use_data)

 #Create the look back start date defined as one year before index date

study_cohort <- study_cohort %>%
  mutate(lookback_date = index_date - 365)

# Quick check
study_cohort %>% select(id, index_date, lookback_date) %>% head()

#select desired columns
study_dates <- study_cohort %>%
  select(id, lookback_date, index_date)

#join med use data with study dates
med_use_joined <- med_use_data %>%
  left_join(study_dates, by = "id")

#Exclude all medication use before the lookback period
med_use_filtered <- med_use_joined %>%
  filter(date >= lookback_date)

#Select medication use within lookback period only
med_use_filtered <- med_use_filtered %>%
  filter(date < index_date)
 
#Validate 
summary(med_use_filtered$date > med_use_filtered$index_date)  # Should return FALSE only



# Summarize to binary use (1 if used)
med_use_summary <- med_use_filtered %>%
  distinct(id, type) %>%
  mutate(used = 1)

# Pivot to wide binary format
med_use_wide <- med_use_summary %>%
  pivot_wider(
    names_from = type,
    values_from = used,
    values_fill = list(used = 0)
  )


# Save as .RDS
saveRDS(med_use_wide, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/med_use_binary.rds")

med_use_binary <- readRDS("Z:/RPLATT/NKASIOBI/Transportability-Methods/med_use_binary.rds")

# Left join medication information to the study cohort table
study_cohort_joined <- study_cohort %>%
  left_join(med_use_wide, by = "id")


#Extract Insulin use information from final insulin data

#select desired columns
study_dates <- study_cohort_joined %>%
  select(id, lookback_date, index_date)

#join med use data with study dates
med_use_joined <- final_insulin_data %>%
  left_join(study_dates, by = "id")

#Exclude all medication use before the lookback period
med_use_filtered <- med_use_joined %>%
  filter(date >= lookback_date)

#Select medication use within lookback period only
med_use_filtered <- med_use_filtered %>%
  filter(date < index_date)

#Validate 
summary(med_use_filtered$date > med_use_filtered$index_date)  # Should return FALSE only

# Select only the unique 'id' values from the med_use_filtered dataset
# Add a new column named 'Insulin' and assign the value 1 to all rows
insulin_ids <- med_use_filtered %>%
  distinct(id) %>%      # Extract unique IDs to avoid duplicates
  mutate(Insulin = 1)   # Create a new column 'Insulin' with value 1 for each unique ID
# Perform a left join to add the 'Insulin' column to study_cohort_joined
# based on matching 'id's
study_cohort_joined <- study_cohort_joined %>%
  left_join(insulin_ids, by = "id")


#Extract covariate information from observational data
names(obs_data)

#join observation data with study dates
obs_data <-obs_data %>%
  left_join(study_dates, by = "id")
unique(obs_data$type)

#Exclude all observations before the lookback period
obs_data_filtered <- obs_data %>%
  filter(date >= lookback_date)

#exclude all observations after index date 
obs_data_filtered <- obs_data_filtered %>%
  filter(date <= index_date)

#Validate 
summary(obs_data_filtered$date > obs_data_filtered$index_date)  # Should return FALSE only

#confirm observation types with thier individual low and high range
summary_table <- obs_data_filtered %>%
  group_by(type) %>%
  summarise(
    range_low = if (all(is.na(rangelow))) NA_real_ else min(rangelow, na.rm = TRUE),
    range_high = if (all(is.na(rangehigh))) NA_real_ else max(rangehigh, na.rm = TRUE)
  ) %>%
  arrange(type)


# Prepare Lab observations individually because of interest in value and range
# Alcohol
alcohol_data <- obs_data_filtered %>%
  filter(type == "Alcohol")

# restrict alcoholdata to include only acoholrelated disorders
alcohol_codes <- read_excel("C:/Users/nkasiobi.nwobi/Downloads/Alcohol_Aurum.xlsx")


#Filter alcohol_data to keep only rows with medical_code present in alcohol disorder list
alcohol_data_filtered <- alcohol_data %>%
  filter(medical_code %in% alcohol_codes$MedCodeId)

# Create a binary indicator column for alcohol disorder presence by id
alcohol_disorder_flag <- alcohol_data_filtered %>%
  distinct(id) %>%                    # Keep only unique IDs
  mutate(alcohol_disorder = 1) 


# Left join the alcohol disorder flag to the main study cohort
study_cohort_joined <- study_cohort %>%
  left_join(alcohol_disorder_flag, by = "id") %>%
  mutate(
    alcohol_disorder = if_else(is.na(alcohol_disorder), 0, alcohol_disorder)
  )


# Blood pressure
bp_data <- obs_data_filtered %>%
  filter(type == "Blood pressure-v1")


# Remove rows where the blood pressure value is missing (NA)
bp_data <- bp_data %>%
  filter(!is.na(value))


#Select the latest measurement before cohort entry

bp_latest<- bp_data %>%
  group_by(id) %>%
  filter(date == max(date, na.rm = TRUE)) %>%
  slice(1) %>%         # Pick the first row in case of ties
  ungroup()

#Blood pressure (mm Hg) only 16, 559 participants have valid BP values recorded before cohort entry
#suggest not including this in the covariate list

# H & W
hw_data <- obs_data_filtered %>%
  filter(type == "H & W")
unique(hw_data$value)
#contains all NA values will not be used


# Height and Weight together
height_weight_data <- obs_data_filtered %>%
  filter(type %in% c("Height", "Weight"))

saveRDS(height_weight_data, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/height_weight_data308.rsd")
height_weight_data <- read_rds("Z:/RPLATT/NKASIOBI/Transportability-Methods/height_weight_data.rsd")


#correct for mis-classified weight type
height_weight_data <- height_weight_data %>%
  mutate(
    type = if_else(unit == 156, "Weight", type)
  )

height_data <- height_weight_data %>%
  filter(type =="Height")
table(height_data$unit)

#convert all heights in cm to meter

height_data <- height_data %>%
  mutate(
    value = if_else(unit %in% c(122, 408), value / 100, value),
    unit = if_else(unit %in% c(122, 408), 173L, unit)  # set unit to meters
  )

#ft to meter
height_data <- height_data %>%
  mutate(
    value = if_else(unit == 3424, value * 0.3048, value),
    unit = if_else(unit == 3424, 173L, unit)  # set unit to meters
  )

summary(height_data$value)

#Exclude height values less than 1 meters
height_data_filtered <- height_data %>%
  filter(value >= 1)



#select the highest height recorded within one year prior to cohort entry

height_max <- height_data_filtered%>%
  group_by(id) %>%
  filter(value == max(value, na.rm = TRUE)) %>%
  slice(1) %>%
  ungroup()

#Weight 

Weight_data <- height_weight_data %>%
  filter(type =="Weight")

#exclude error or unknown units of measurement
Weight_data<- Weight_data %>% 
  filter(!unit %in% c(122,292))

#convert all weight measured in stone to kg
Weight_data <- Weight_data %>%
  mutate(
    value = if_else(unit %in% c(1691, 3381, 6265), value * 6.35029, value),
    unit = if_else(unit %in% c(1691, 3381, 6265), 156, unit)  # set to kg
  )

#exclude entries with "Target weight", "Target body weight", "Standing height", 
#and "Estimated weight" from your Weight_data.
Weight_data_clean <- Weight_data[!Weight_data$Term %in% c(
  "Target weight", 
  "Target body weight", 
  "Standing height", 
  "Estimated weight"
), ]

#Exclude all weight entries less than 30kg
Weight_data_clean <- Weight_data_clean %>% 
  filter(value >= 30)

#Select the last weight measurement before cohort entry

latest_weight <- Weight_data_clean %>%
  group_by(id) %>%
  filter(date == max(date, na.rm = TRUE)) %>%
  slice(1) %>%  # in case multiple entries on the same date
  ungroup()


# Merge latest weight with latest height by id
bmi_data <- latest_weight %>%
  select(id, weight_value = value, weight_date = date) %>%
  left_join(
    height_max %>% select(id, height_value = value),
    by = "id"
  )

#manually calculate BMI from weight(kg) and height(meters)

bmi_data <- bmi_data %>%
  mutate(bmi = weight_value / (height_value^2))

sum(is.na(bmi_data$bmi))

#exclude NAs
bmi_data <- bmi_data %>% 
  filter(!is.na(bmi))


# BMI
bmi_data2 <- obs_data_filtered %>%
  filter(type == "BMI")

saveRDS(bmi_data, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/BMI.rsd")

bmi_data2 <- read_rds("Z:/RPLATT/NKASIOBI/Transportability-Methods/BMI.rsd")

#Exclude negative bmi values
bmi_data3 <- bmi_data2 %>% 
  filter(unit > 0)
#Select Most Recent BMI Measurement by ID
bmi_data3_max <- bmi_data3 %>%
  group_by(id) %>%
  filter(date == max(date, na.rm = TRUE)) %>%
  arrange(id, desc(value)) %>%  #  prioritize highest BMI on same date
  slice(1) %>%
  ungroup() 

#join the two bmi data
bmi_selected <- bmi_data[, c("id", "weight_date", "bmi")]

bmi_joined <- full_join(
  bmi_selected,
  bmi_data3_max %>%
    select(id, bmi2 = value, bmi2_date = date),
  by = "id"
)
ids_not_in_bmi <- anti_join(study_cohort, bmi_joined, by = "id")
ids_only <- ids_not_in_bmi %>%
  select(id)

result <- ids_only %>%
  left_join(bmi_data2, by = "id")

result_max <- result %>%
  group_by(id) %>%
  filter(date == max(date, na.rm = TRUE)) %>%
  arrange(id, desc(value)) %>%  #  prioritize highest BMI on same date
  slice(1) %>%
  ungroup() 

result <- result %>% 
  filter(!is.na(value))

common_ids <- result %>%
  filter(id %in% bmi_joined$id)

bmi_info_for_ids <- semi_join(bmi_data2, ids_not_in_bmi, by = "id")


bmi_combined <- full_join(
  bmi_joined,
  result_max %>% select(id, bmi2 = value, bmi2_date = date),
  by = "id"
)





# Create a new column 'BMI' in the bmi_combined dataset, which represents the most recent BMI value 
# among the possible BMI sources (Manual bmi calculation, bmi recorded in the dataset) based on their corresponding dates 

bmi_combined <- bmi_combined %>%
  mutate(
    # Convert date columns to Date
    weight_date = as.Date(weight_date),
    bmi2_date.x = as.Date(bmi2_date.x),
    bmi2_date.y = as.Date(bmi2_date.y),
    # Find the latest available date
    latest_date = pmax(weight_date, bmi2_date.x, bmi2_date.y, na.rm = TRUE),
    # For BMI values, create a column for each logic
    bmi_from_weight = ifelse(weight_date == latest_date, bmi, NA),
    bmi_from_bmi2x = ifelse(bmi2_date.x == latest_date, bmi2.x, NA),
    bmi_from_bmi2y = ifelse(bmi2_date.y == latest_date, bmi2.y, NA),
    # Coalesce will grab the first non-NA in order; only one will be non-NA per row
    BMI = coalesce(bmi_from_weight, bmi_from_bmi2x, bmi_from_bmi2y)
  ) %>%
  select(-bmi_from_weight, -bmi_from_bmi2x, -bmi_from_bmi2y, -latest_date)


bmi_combined <- bmi_combined %>%
  mutate(
    # If BMI is still missing, use the original bmi value as fallback
    BMI = if_else(is.na(BMI), bmi, BMI)
  )



  

ids_only <- bmi_missing2 %>%
  select(id)

result <- ids_only %>%
  left_join(bmi_data2, by = "id")


#take the available BMI value
result_max <- result %>%
  group_by(id) %>%
  group_modify(~ {
    df <- .x
    if (all(is.na(df$value))) {
      return(df[0, ])  # return empty if all values are NA
    } else {
      df %>%
        filter(value == max(value, na.rm = TRUE)) %>%
        slice(1)
    }
  }) %>%
  ungroup()

sum(is.na(result_max$value))

#Join result_max to bmi_combined by id
bmi_combined_updated <- bmi_combined %>%
  left_join(result_max %>% select(id, new_BMI = value), by = "id") %>%
  mutate(
    # Replace BMI with new_BMI where new_BMI is not NA
    BMI = coalesce(new_BMI, BMI)
  ) %>%
  select(-new_BMI)  # Clean up by removing the temporary column
bmi_combined_updated <- bmi_combined_updated %>% 
  select(id,BMI)

bmi_missing <- bmi_combined_updated%>%
  filter(is.na(BMI))

saveRDS(bmi_combined_updated, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/bmi_combined308.rsd")
bmi_combined2 <- read_rds("Z:/RPLATT/NKASIOBI/Transportability-Methods/bmi_combined.rsd")


#create a binary bmi variable <30 bmi = 0, >=30 bmi = 1


bmi_combined_updated <- bmi_combined_updated %>%
  mutate(
    bmi2 = if_else(BMI >= 30, 1, 0)
  )

#create 3 category bmi <25 = 0, 25-35 = 1, >35 = 2

bmi_combined_updated <- bmi_combined_updated %>%
  mutate(
    bmi = case_when(
      BMI < 25 ~ 0,
      BMI >= 25 & BMI <= 35 ~ 1,
      BMI > 35 ~ 2
    )
  )

sum(is.na(bmi_combined_updated$BMI))

#Left join bmi values to study cohiort converting NA(missing BMI) to 2


study_cohort_joined <- study_cohort_joined %>%
  left_join(
    bmi_combined_updated %>% select(id, bmi, BMI, bmi2),
    by = "id"
  ) 
names(study_cohort_joined)


# dyslipidemia
dyslipidemia_data <- obs_data_filtered %>%
  filter(type == "dyslipidemia")
saveRDS(dyslipidemia_data, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/dyslipidemia_data308.rsd")
dyslipidemia_data <- read_rds("Z:/RPLATT/NKASIOBI/Transportability-Methods/dyslipidemia_data308.rsd")


# For each Term, find the maximum 'rangehigh' value recorded
max_rangehigh_per_term <- dyslipidemia_data %>%
  group_by(Term) %>%                 # Group data by each unique term
  summarise(
    max_rangehigh = max(rangehigh, na.rm = TRUE)  # Get max of rangehigh ignoring NAs
  ) %>%
  mutate(
    max_rangehigh = ifelse(is.infinite(max_rangehigh), NA, max_rangehigh)
  )%>%
  arrange(desc(max_rangehigh))       # Optional: order descending by max_rangehigh




# Vector of terms to exclude
terms_to_exclude <- c(
  "Cholesterol reduction program - attended",
  "Cholesterol reduction program - declined",
  "Cholesterol reduction programme",
  "Cholesterol reduction programme - invited",
  "Disorder of cholesterol metabolism",
  "FH: Hypercholesterolaemia in first degree relative",
  "Familial defective apolipoprotein B-100",
  "Familial hypercholesterolaemia",
  "Fredrickson type IIa lipidaemia",
  "Fredrickson's hyperlipoproteinaemia, type IIa",
  "Hypercholesterolaemia",
  "Hyperlipidaemia, group A",
  "Low-density-lipoprotein-type (LDL) hyperlipoproteinaemia",
  "Other specified pure hypercholesterolaemia",
  "Patient advised re low cholesterol diet",
  "Polygenic hypercholesterolaemia",
  "Possible familial hypercholesterolaemia",
  "Pure hypercholesterolaemia",
  "Pure hypercholesterolaemia NOS",
  "Seen in cholesterol clinic",
  "Serum cholesterol borderline",
  "Serum cholesterol very high",
  "Serum triglycerides borderline"
)

# Filter dyslipidemia_data to exclude these terms
filtered_dyslipidemia_data <- dyslipidemia_data %>%
  filter(Term %in% terms_to_exclude)

#Correct for abnormal high range serum cholesterol measure 


dyslipidemia_data <- dyslipidemia_data %>%
  mutate(
    rangehigh = if_else(
      Term == "Serum cholesterol" & (is.na(rangehigh) | rangehigh > 6.5),
      6.5,    # Replace with 6.5
      rangehigh   # Otherwise keep original value
    )
  )

#Correct for abnormal high range Serum cholesterol raise measure 

dyslipidemia_data <- dyslipidemia_data %>%
  mutate(
    rangehigh = if_else(
      Term == "Serum cholesterol raised" & (is.na(rangehigh) | rangehigh > 5.5),
      5.5,    # Replace with 5.5
      rangehigh   # Otherwise keep original value
    )
  )

#create a flag for dyslipidemia for all terms in the dyslipidemia data except serum cholesterol

# Define all relevant terms
dyslipidemia_terms <- c(
  "Serum cholesterol raised",
  "Serum triglycerides raised",
  "Cholesterol reduction program - attended",
  "Cholesterol reduction program - declined",
  "Cholesterol reduction programme",
  "Cholesterol reduction programme - invited",
  "Disorder of cholesterol metabolism",
  "FH: Hypercholesterolaemia in first degree relative",
  "Familial defective apolipoprotein B-100",
  "Familial hypercholesterolaemia",
  "Fredrickson type IIa lipidaemia",
  "Fredrickson's hyperlipoproteinaemia, type IIa",
  "Hypercholesterolaemia",
  "Hyperlipidaemia, group A",
  "Low-density-lipoprotein-type (LDL) hyperlipoproteinaemia",
  "Other specified pure hypercholesterolaemia",
  "Patient advised re low cholesterol diet",
  "Polygenic hypercholesterolaemia",
  "Possible familial hypercholesterolaemia",
  "Pure hypercholesterolaemia",
  "Pure hypercholesterolaemia NOS",
  "Seen in cholesterol clinic",
  "Serum cholesterol borderline",
  "Serum cholesterol very high",
  "Serum triglycerides borderline"
)

# Create new column
dyslipidemia_data <- dyslipidemia_data %>%
  mutate(
    dyslipidemia = if_else(Term %in% dyslipidemia_terms, 1, 0)
  )

#updates the dyslipidemia column based on lab result values.
# for rows where the term is "Serum cholesterol",
# if the value is greater than the upper reference range (rangehigh),
# it flags the row as 1 (indicating dyslipidemia).
# For all other rows, it retains the previously existing flag value.

dyslipidemia_data <- dyslipidemia_data %>%
  mutate(
    dyslipidemia = case_when(
      Term == "Serum cholesterol" & !is.na(value) & !is.na(rangehigh) & value > rangehigh ~ 1,
      TRUE ~ dyslipidemia  # Retain existing flag
    )
  )


# Removes rows from the dyslipidemia dataset where:
#  - Term is  "Serum cholesterol"
#  - AND the value is missing (NA)
# These are incomplete lab records not useful for analysis.

dyslipidemia_data <- dyslipidemia_data %>%
  filter(!(Term == "Serum cholesterol" & is.na(value)))

#filter the dyslipidemia dataset to keep only one row per unique patient ID.
# For each ID, select the row corresponding to the most recent 'date' recorded.
# If multiple records share the latest date, prefer the row where dyslipidemia == 1.
# If no such row exists, keep the first row among the tied ones.
# This ensures one record per patient, prioritizing dyslipidemia presence on latest date.
latest_dyslipidemia <- dyslipidemia_data %>%
  group_by(id) %>%                                         # Group by patient id
  filter(date == max(date, na.rm = TRUE)) %>%              # Keep rows with the max date per id
  arrange(desc(dyslipidemia)) %>%                      # Sort descending by dyslipidemia_flag (1 first)
  slice(1) %>%                                              # Keep only the first row (highest flag)
  ungroup()                                             # Remove grouping to return to normal dataframe

#Perform a left join to merge dyslipidemia info into the study cohort dataset.

study_cohort_joined <- study_cohort_joined %>%
  left_join(latest_dyslipidemia %>% select(id, dyslipidemia), 
            by = "id"
            )
  

#Select all smoking-related records from the dataset to handle smoking separately.
# Smoking-related types include: "Never smoked", "Former smoker", "Current smoker", and "Missing smoke".
# The filtered dataset will contain all rows except those with these smoking types.

# Define the smoking-related types to exclude
smoking_types <- c("Never smoked", "Former smoker", "Current smoker", "Missing smoke")

# Filter out smoking-related rows from obs_data_filtered and save to a new dataframe
smoking_data <- obs_data_filtered %>%
  filter(type %in% smoking_types)
saveRDS(smoking_data, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/smoking_data308.rsd")

smoking_data2 <- read_rds("Z:/RPLATT/NKASIOBI/Transportability-Methods/smoking_data.rsd")


#creates a new numeric column 'smoking_status' based on the 'type' column.
# - Never smoked → 0
# - Current smoker → 1
# - Former smoker → 2
# - Missing smoke → 3

smoking_data <- smoking_data %>%
  mutate(
    smoking_status = case_when(
      type == "Never smoked"   ~ 0,
      type == "Current smoker" ~ 1,
      type == "Former smoker"  ~ 2,
      type == "Missing smoke"  ~ 3,
      TRUE ~ NA_real_  # Just in case there are other categories
    )
  )




# Cleaned smoking data with logic applied
smoking_data_cleaned <- smoking_data %>%
  filter(!is.na(type)) %>%
  arrange(id, desc(date)) %>%  # First sort by id and descending date
  group_by(id) %>%
  mutate(priority = ifelse(type != "Missing smoke", 1, 2)) %>%
  arrange(priority, .by_group = TRUE) %>%  # Within each id, prioritize non-missing smoke
  slice(1) %>%  # Take the top row per person (i.e., latest good info or fallback to latest missing)
  ungroup() %>%
  select(-priority)  # Optional: remove the helper column

# Add smoking_status from the cleaned smoking data to the study cohort
# Keeps all original rows in study_cohort_joined and adds the corresponding smoking_status by id
study_cohort_joined <- study_cohort_joined %>%
  left_join(smoking_data_cleaned %>% select(id, smoking_status), by = "id")

# Replace NA values in smoking_status with 3 (meaning missing smoke)
study_cohort_joined <- study_cohort_joined %>%
  mutate(smoking_status = tidyr::replace_na(smoking_status, 3))


#Exclude these variables from the overall observation data
obs_data_filtered <- obs_data_filtered %>%
  filter(!type %in% c("Alcohol", "BMI", "Blood pressure-v1", "H & W", "Height", "Weight",  "dyslipidemia", smoking_types))
unique(obs_data_filtered$type)
names(obs_data_filtered)
# Create a wide-format binary matrix: one row per id, one column per type (type represents each comorbidity), with 1 if type is present and 0 if not

binary_matrix <- obs_data_filtered %>%
  distinct(id, type) %>%              # One row per id-type pair
  mutate(has_type = 1) %>%           # Add a 1 for presence
  pivot_wider(
    names_from = type,
    values_from = has_type,
    values_fill = list(has_type = 0) # Fill missing combinations with 0
  )

names(binary_matrix)

# Combine kidney-related condition flags into a single 'kidney_disease' column,
# where kidney_disease = 1 if any of the following are 1:
# - CKD - Stage 4_5
# - CKD-Stage 3
# - CKD
# - Diabetic CKD
# - AKI
# - Renal disease
# Otherwise, set kidney_disease = 0

binary_matrix <- binary_matrix %>%
  mutate(
    kidney_disease = if_else(
      `CKD - Stage 4_5` == 1 | `CKD-Stage 3` == 1 | CKD == 1 |
        `Diabetic CKD` == 1 | AKI == 1 | `Renal disease` == 1,
      1, 0
    )
  )

# Remove the individual kidney condition columns used to create the composite variable
binary_matrix <- binary_matrix %>%
  select(
    -`CKD - Stage 4_5`, -`CKD-Stage 3`, -CKD,
    -`Diabetic CKD`, -AKI, -`Renal disease`
  )


# Left join binary_matrix (comorbidities) to study_cohort_joined using 'id' as the key

study_cohort_joined <- study_cohort_joined %>%
  left_join(binary_matrix, by = "id")



# Identify new columns added in study_cohort_joined
new_columns <- setdiff(names(study_cohort_joined), names(study_cohort))

#Check which new columns have any NA values
na_summary <- sapply(study_cohort_joined[new_columns], function(col) any(is.na(col)))

# Show new columns and whether they contain NAs
na_summary

#Exclude BMI columns from the list
cols_to_fill <- setdiff(new_columns, c("BMI", "bmi", "bmi2"))

#Replace NA with 0 only in those selected columns

study_cohort_joined[cols_to_fill] <- lapply(study_cohort_joined[cols_to_fill], function(x) {
  x[is.na(x)] <- 0
  x
})


# Replace NA with 0 only in the new_columns
#study_cohort_joined[new_columns] <- lapply(study_cohort_joined[new_columns], function(x) {
 # x[is.na(x)] <- 0
  #return(x)
#})

# Convert to factor 
study_cohort_joined[cols_to_fill] <- lapply(study_cohort_joined[cols_to_fill], factor)
names(study_cohort_joined)

#rename varriables
study_cohort_joined <- study_cohort_joined %>%
  rename(
    `Coronary Artery Disease` = CAD_AD,
    `Transient ischemic attack` = TIA,
    Dialysis = `Dialysis-v1`,
    Cancer = Cancer_AD
  )


# Save as .RDS (delete these tables later)
saveRDS(obs_data_filtered, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/obs_data_filtered308.rsd")
obs_data_filtered2 <- read_rds("Z:/RPLATT/NKASIOBI/Transportability-Methods/obs_data_filtered.rsd")
# Save as .RDS
saveRDS(summary_table, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/summary_table308.rsd")
summary_table <- read_rds("Z:/RPLATT/NKASIOBI/Transportability-Methods/summary_table.rsd")


# Save as .RDS
saveRDS(study_cohort_joined, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/study_cohort_joined308.rsd")

study_cohort_joined <- read_rds("Z:/RPLATT/NKASIOBI/Transportability-Methods/study_cohort_joined2.rsd")

names(study_cohort_joined)
# Update covariartes from the linked data ---------------------------------

#Read in the HES linkage data

# List file paths
file_paths <- c(
  "Z:/RPLATT/NKASIOBI/25_005053 Linkage Results/Aurum_linked/Final/Needed/hes_diagnosis_epi_25_005053.txt",
  "Z:/RPLATT/NKASIOBI/25_005053 Linkage Results/Aurum_linked/Final/Needed/hes_diagnosis_hosp_25_005053.txt",
  "Z:/RPLATT/NKASIOBI/25_005053 Linkage Results/Aurum_linked/Final/Needed/hes_patient_25_005053.txt",
  "Z:/RPLATT/NKASIOBI/25_005053 Linkage Results/Aurum_linked/Final/Needed/hes_procedures_epi_25_005053.txt",
  "Z:/RPLATT/NKASIOBI/25_005053 Linkage Results/Aurum_linked/Final/Needed/death_patient_25_005053.txt",
  "Z:/RPLATT/NKASIOBI/25_005053 Linkage Results/Aurum_linked/Final/Needed/patient_2019_imd_25_005053.txt"
)

# Extract clean names from file names (without .txt extension)
file_names <- file_path_sans_ext(basename(file_paths))

# Read each file and assign to the global environment as its own dataframe
walk2(file_paths, file_names, ~{
  df <- fread(.x, sep = "\t", colClasses = "character")
  assign(.y, df, envir = .GlobalEnv)
})

#creates a new column `ICD10_code in the hospitalization and episode data`.
# This column appends the ICDx value to the base ICD code while preserving the original 
# dot placement (e.g., ICD = "I21.1", ICDx = "7" → ICD10_code = "I21.17").
# If ICDx is missing or empty, the ICD10_code simply retains the original ICD value.

#HES_episode
# Ensure it's a data.table
setDT(hes_diagnosis_epi_25_005053)

# Create the ICD10_code column, preserving the dot
hes_diagnosis_epi_25_005053[, ICD10_code := ifelse(
  ICDx != "" & !is.na(ICDx),
  paste0(ICD, ICDx),
  ICD
)]

#select desired columns
Episode <- hes_diagnosis_epi_25_005053 %>%
  select(
    id = patid,
    startdate = epistart,
    enddate = epiend,
    ICD10_code
  )
#HES_hospitalization

# Ensure it's a data.table
setDT(hes_diagnosis_hosp_25_005053)

# Create the ICD10_code column.
hes_diagnosis_hosp_25_005053[, ICD10_code := ifelse(
  ICDx != "" & !is.na(ICDx),
  paste0(ICD, ICDx),
  ICD
)]

#select desired columns
hospitalization <- hes_diagnosis_hosp_25_005053 %>%
  select(
    id = patid,
    startdate = admidate,
    enddate =  discharged,
    ICD10_code
  )


# Combine hospitalization and Episode data:
linkage_data <- bind_rows(hospitalization, Episode)

str(linkage_data)
#convert start and end date to date format
linkage_data[, startdate := as.Date(startdate, format = "%Y/%m/%d")]
linkage_data[, enddate := as.Date(enddate, format = "%Y/%m/%d")]

#read in excel file containing ICD10 codes for both comorbidities and outcome

# Define the file path
file_path <- "C:/Users/nkasiobi.nwobi/Desktop/Data/ICD10 codes.xlsx"


icd10_data <- read_excel(file_path, col_types = "text")

#check for duplicate ICD10 codes for different indications


icd10_data %>%
  group_by(ICD10Code) %>%
  summarize(
    types = n_distinct(Type),
    type_values = paste(unique(Type), collapse = "; ")
  ) %>%
  filter(types > 1)


# Clean and get unique ICD10 prefixes
# - Remove leading/trailing spaces from the ICD10 codes in the reference list (icd10_data)

icd10_data$ICD10Code <- unique(str_trim(icd10_data$ICD10Code))

# Extract all code prefixes (can be "I70", "I71.1", etc.)
prefixes <- icd10_data$ICD10Code

# Match and return rows where ICD10_code starts with any prefix AND add matched prefix
filtered_data <- map_dfr(prefixes, function(prefix) {
  linkage_data %>%
    filter(str_starts(ICD10_code, prefix)) %>%
    mutate(matched_prefix = prefix)
})

#left join ICD10 data to the filtered data to obtain description and indication for each code
final_linked_data <- filtered_data %>%
  left_join(icd10_data, by = c("matched_prefix" = "ICD10Code"))

#add lookback date and indeex date from study cohort data
final_linked_data <- final_linked_data %>%
  left_join(
    study_cohort_joined %>% select(id, lookback_date_365 = lookback_date, index_date),
    by = "id"
  )
#check for missing dates
missing_startdate_data <- final_linked_data %>%
  filter(is.na(startdate))

#replace missing start date with end date if available as prxy
final_linked_data <- final_linked_data %>%
  mutate(startdate = if_else(is.na(startdate) & !is.na(enddate), enddate, startdate))

#exclude observations with no start and end dates (only 3 observations)
final_linked_data <- final_linked_data %>%
  filter(!(is.na(startdate) & is.na(enddate)))



#save data
saveRDS(final_linked_data, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/final_linked_data.rds" )

#Separate outcome from other baseline covariates in the linked data
#outcome
linked_outcome_data <- final_linked_data %>%
  filter(Type %in% c("Revascularization", "Stroke", "Myocardial infarction"))
#covariates
linked_covariate_data <- final_linked_data %>%
  filter(!Type %in% c("Revascularization", "Stroke", "Myocardial infarction"))
#exclude observations before lookback date
linked_covariate_data2 <- linked_covariate_data %>%
  filter(startdate >= lookback_date_365)

linked_covariate_data2 <- linked_covariate_data2 %>%
  filter(startdate <= index_date)

linked_covariate_data_first <- linked_covariate_data2 %>%
  arrange(id, Type, startdate) %>%  # ensure sorted by startdate
  group_by(id, Type) %>%
  slice_head(n = 1) %>%
  ungroup()
#convert data to wide format
wide_cov_data <- linked_covariate_data_first %>%
  mutate(has_type = 1) %>%  # Indicator: 1 means this id has this type
  pivot_wider(
    id_cols = id,
    names_from = Type,
    values_from = has_type,
    values_fill = list(has_type = 0)  # Fill missing combinations with 0
  )

# Save as .RDS (delete these tables later)
saveRDS(wide_cov_data, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/wide_cov_data.rds")

saveRDS(linked_outcome_data, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/linked_outcome_data.rds")
saveRDS(death_patient_25_005053, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/death_patient_25_005053.rds")
saveRDS(hes_patient_25_005053, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/hes_patient_25_005053.rds")
saveRDS(hes_procedures_epi_25_005053, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/hes_procedures_epi_25_005053.rds")




# Update covariate information in the study cohort data with the i --------

wide_cov_data <- read_rds("Z:/RPLATT/NKASIOBI/Transportability-Methods/wide_cov_data.rds")

wide_cov_data <- wide_cov_data %>% 
  select(- "Ischemic heart disease")


#correct variable names in study cohort to match the names in the wide data

study_cohort_joined <- study_cohort_joined %>%
  rename(
    `Kidney disease  `  = kidney_disease,
    `Aortic aneurysm and dissection` = `Aortic aneurysm`,
    `Hyperlipidemia` = dyslipidemia,
    `Peripheral arterial diseases` = `Peripheral Arterial Revascularization`,
    `Dementi` = Dementia,
    `Cerebrovascular_disease` = `Cerebrovascular disease`,
    `Suicidal ideations` = suicidal_ideation_self_harm,
    `Diabetes retinopathy` = `Diabetic retinopathy`
  )


#ids cor checking update
# Join only the relevant columns for inspection
check_df <- merged_data2 %>%
  select(id, Hypertension) %>%
  left_join(wide_cov_data %>% select(id, Hypertension), by = "id", suffix = c("_merge", "_wide"))

# Filter IDs where value was 0 in study cohort and 1 in wide data
updated_ids <- check_df %>%
  filter(Hypertension_study == 0 & Hypertension_wide == 1)

# View the result
updated_ids



# Join wide_data into study_cohort_joined
merged_data <- study_cohort_joined %>%
  left_join(wide_cov_data , by = "id", suffix = c("", "_wide"))

# Identify columns to update
wide_cols <- setdiff(names(wide_cov_data ), "id")

# Loop through each wide_data column and update the matching column in study cohort
for (col in wide_cols) {
  col_wide <- paste0(col, "_wide")
  
  if (col %in% names(merged_data) && col_wide %in% names(merged_data)) {
    
    # Convert only the column being updated FROM factor to numeric if needed
    if (is.factor(merged_data[[col]])) {
      merged_data[[col]] <- as.numeric(as.character(merged_data[[col]]))
    }
    
    if (is.factor(merged_data[[col_wide]])) {
      merged_data[[col_wide]] <- as.numeric(as.character(merged_data[[col_wide]]))
    }
    
    # Safely perform the update: set to 1 if _wide version is 1
    merged_data[[col]] <- ifelse(
      !is.na(merged_data[[col_wide]]) & merged_data[[col_wide]] == 1,
      1,
      merged_data[[col]]
    )
  }
}

# Drop the _wide columns
merged_data2 <- merged_data %>% select(-ends_with("_wide"))

#Check the two kidney disease columns
KD2 <- merged_data2 %>% 
  select(id,`Kidney disease`)

# coerce both columns safely to numeric 
merged_data2[["Kidney disease  "]] <- as.numeric(as.character(merged_data2[["Kidney disease  "]]))
merged_data2[["Kidney disease  "]] <- as.numeric(as.character(merged_data2[["Kidney disease  "]]))

# Create a unified kidney disease  column
merged_data2$`Kidney disease` <- ifelse(
  merged_data2[["Kidney disease  "]] == 1 | merged_data2[["Kidney disease  "]] == 1,
  1,
  0
)

#remove the old duplicated versions
merged_data2 <- merged_data2 %>%
  select(-`Kidney disease  `, -`Kidney disease  `)

#save data

saveRDS(merged_data2, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/Updated_study_cohort.rds")


# Ethnicity, English Multiple deprivation Index and Age group defi --------


#Load data
# Study cohort
Updated_study_cohort <- read_rds("Z:/RPLATT/NKASIOBI/Transportability-Methods/Updated_study_cohort.rds")

# Patient ethnicity data
Patient_data <- read_rds("Z:/RPLATT/NKASIOBI/Transportability-Methods/hes_patient_25_005053.rds")

# Deprivation index (IMD)
patientIMD_data <- fread(
  "Z:/RPLATT/NKASIOBI/25_005053 Linkage Results/Aurum_linked/Final/Needed/patient_2019_imd_25_005053.txt",
  sep = "\t",
  colClasses = "character"
)

# Harmonize ethnicity coding
Patient_data <- Patient_data %>%
  mutate(gen_ethnicity = recode(
    gen_ethnicity,
    "Bangladesi"  = "Bangladeshi",
    "Bl_Afric"    = "Black African",
    "Bl_Carib"    = "Black Caribbean",
    "Bl_Other"    = "Black Other",
    "Oth_Asian"   = "Other Asian"
  )) %>%
  rename(id = patid, Ethnicity = gen_ethnicity)

# Join ethnicity onto the cohort
Updated_study_cohort <- Updated_study_cohort %>%
  left_join(Patient_data %>% select(id, Ethnicity), by = "id") %>%
  mutate(Ethnicity = ifelse(is.na(Ethnicity), "Unknown", Ethnicity))

# Rename IMD variable, ensure ID as character
patientIMD_data <- patientIMD_data %>%
  rename(id = patid, `Deprivation index` = e2019_imd_10)

# Join IMD onto cohort
Updated_study_cohort <- Updated_study_cohort %>%
  left_join(patientIMD_data %>% select(id, `Deprivation index`), by = "id") %>%
  mutate(`Deprivation index` = ifelse(is.na(`Deprivation index`) | `Deprivation index` == "", "Unknown", `Deprivation index`))

# Define age group function
age_group_fun <- function(age) {
  case_when(
    age >= 18 & age < 25  ~ "18-24",
    age >= 25 & age < 35  ~ "25-34",
    age >= 35 & age < 45  ~ "35-44",
    age >= 45 & age < 55  ~ "45-54",
    age >= 55 & age < 65  ~ "55-64",
    age >= 65 & age < 75  ~ "65-74",
    age >= 75 & age < 85  ~ "75-84",
    age >= 85             ~ "85+",
    TRUE                  ~ NA_character_
  )
}

# Apply age group
Updated_study_cohort <- Updated_study_cohort %>%
  mutate(`Age group` = factor(age_group_fun(cohort_entry_age),
                              levels = c("18-24", "25-34", "35-44", "45-54", "55-64", "65-74", "75-84", "85+")
  ))

table(Updated_study_cohort$Ethnicity)
table(Updated_study_cohort$`Deprivation index`)
table(Updated_study_cohort$`Age group`)

#Create a month-year variable for indication of cohort entry year

Updated_study_cohort <- Updated_study_cohort %>%
  # create a new variable giving calendar year-month of index date
  mutate(Index_month_year = format(index_date, "%Y-%m")) 

#rename male to sex for clarity (Male = 1, female = 0)
Updated_study_cohort <- Updated_study_cohort %>% 
  rename(Sex = male)
#Exclude Na sex (n= 1)
Updated_study_cohort <-Updated_study_cohort %>% 
filter(!is.na(Sex))


#Categorize Ethnicity into White , Black, Others and Unknown

Updated_study_cohort$Ethnicity_main <- Updated_study_cohort$Ethnicity
Updated_study_cohort <- Updated_study_cohort %>%
  mutate(
    Ethnicity = case_when(
      Ethnicity == "White" ~ "White",
      Ethnicity %in% c("Black African", "Black Caribbean", "Black Other") ~ "Black",
      Ethnicity == "Unknown" ~ "Unknown",
      TRUE ~ "Other"
    ),
    Ethnicity = factor(Ethnicity, levels = c("White", "Black", "Other", "Unknown"))
  )


saveRDS(Updated_study_cohort, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/Updated_study_cohort.rds")

# Baseline covariates
baseline_covariates <- c("Age_group", "Ethnicity", "Deprivation_index", 
                         "Sex", "BMI", "smoking_status")

# Medication use
medications <- c(
  "Calcium_channel_blockers", "Metformin", "Angiotensin_Receptor_Blockers",
  "Diuretics", "Thiazides_diuretics", "antiplatelets", "Beta_Blockers",
  "sulfonylureas", "SGLT2", "ACE_inhibitors", "Corticosteroids.oral",
  "Loop_diuretics", "NSAID_sans_aspirin", "Thiazolidinediones",
  "Aldosterone_antagonists", "Meglitinides", "Alpha_glucosidase_inhibitors",
  "Insulin"
)

# Comorbidities
comorbidities <- c( "Dementia", "Suicidal_ideations", "Heart_failure", "Coronary_Artery_Disease", 
                    "Hypertension", "Hypoglycemia", "Cancer", "Diabetes_retinopathy", 
                    "Diabetic_neuropathy.v1", "COPD", "Atrial_fibrillation", 
                    "Cerebrovascular_disease", "Transient_ischemic_attack",
                    "Peripheral_arterial_diseases", "Aortic_aneurysm_and_dissection",
                    "diabetic_nephropathy", "Cirrhosis", "Dialysis", "Atherosclerosis",
                    "alcohol_disorder", "Hyperlipidemia", "Kidney_disease")


#save lists
saveRDS(list(
  baseline_covariates = baseline_covariates,
  medications = medications,
  comorbidities = comorbidities
), file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/variable_groups2.rds")




# Update the final cohort with new covariate information ------------------


study_cohort_joined$smoking_status <- factor(
  study_cohort_joined$smoking_status,
  levels = c(0, 1, 2, 3),
  labels = c("Never smoker", "Current smoker", "Former smoker", "Unknown")
)

#Extract clean smoking status update
smoking_update <- study_cohort_joined[, c("id", "smoking_status")]

#Replace smoking status in the final cohort with updated smoking status
Final_cohort <- Final_cohort |>
  dplyr::select(-smoking_status) |>     # remove old version
  dplyr::left_join(smoking_update, by = "id")

study_cohort_joined$bmi2 <- factor(
  study_cohort_joined$bmi2,
  levels = c(0, 1),
  labels = c("<30 kg/m²", "≥30 kg/m²")
)

# Replace NA level explicitly
study_cohort_joined$bmi2 <- forcats::fct_explicit_na(
  study_cohort_joined$bmi2, na_level = "Unknown"
)

#BMI
library(forcats)

study_cohort_joined$bmi <- factor(
  study_cohort_joined$bmi,
  levels = c(0, 1, 2),
  labels = c("<25 kg/m²", "25–35 kg/m²", ">35 kg/m²")
)

study_cohort_joined$bmi <- fct_na_value_to_level(
  study_cohort_joined$bmi,
  level = "Unknown"
)

#select updated BMI
bmi_update <- study_cohort_joined[, c("id", "BMI", "bmi", "bmi2")]


#exclude old bmi from final data
Final_cohort <- Final_cohort |>
  dplyr::select(-BMI, -BMI_C)

#update final cohort with updated bmi information
Final_cohort <- Final_cohort |>
  dplyr::left_join(bmi_update, by = "id")

#REname colums in study cohort to match column names in final cohort

study_cohort_joined <- study_cohort_joined %>%
  dplyr::rename(
    Sex = male,
    Treatment = type,
    Dementia = Dementi,
    Suicidal_ideations = `Suicidal ideations`,
    Heart_failure = `Heart failure`,
    Coronary_Artery_Disease = `Coronary Artery Disease`,
    Hypertension = Hypertension,
    Hypoglycemia = Hypoglycemia,
    Cancer = Cancer,
    Diabetes_retinopathy = `Diabetes retinopathy`,
    Diabetic_neuropathy.v1 = `Diabetic neuropathy-v1`,
    Atrial_fibrillation = `Atrial fibrillation`,
    Cerebrovascular_disease = Cerebrovascular_disease,
    Transient_ischemic_attack = `Transient ischemic attack`,
    Peripheral_arterial_diseases = `Peripheral arterial diseases`,
    Aortic_aneurysm_and_dissection = `Aortic aneurysm and dissection`,
    diabetic_nephropathy = `diabetic nephropathy`,
    Kidney_disease = `Kidney disease  `
  )

#Update other variables in the final cohort
names(study_cohort_joined)

vars_to_update <- c(
  "alcohol_disorder",
  "Hyperlipidemia",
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
  "Kidney_disease"
)

before <- Final_cohort[vars_to_update]


#convert variable to be updated in final cohort from factor to  numeric
Final_cohort[vars_to_update] <- lapply(Final_cohort[vars_to_update], function(x) {
  x <- as.numeric(as.character(x))   # factor → numeric
  x[x == 2] <- 1                     # if 2 meant yes, recode to 1
  x
})

str(Final_cohort$Cirrhosis)


# Subset study cohort
study_subset <- study_cohort_joined[c("id", vars_to_update)]

# Match by ID
idx <- match(Final_cohort$id, study_subset$id)

# Update each variable
for (v in vars_to_update) {
  study_vals <- study_subset[[v]][idx]   # align by id
  Final_cohort[[v]] <- ifelse(
    study_vals == 1,                      # only update if study = 1
    1,
    Final_cohort[[v]]                     # otherwise keep original 0/1
  )
}

# Number of 0 → 1 changes for each variable
sapply(vars_to_update, function(v) {
  sum(Final_cohort[[v]] == 1 & before[[v]] == 0)
})

#convert back to factors
Final_cohort[vars_to_update] <- lapply(Final_cohort[vars_to_update], function(x) {
  factor(x, levels = c(0, 1), labels = c("0", "1"))
})






















































































































