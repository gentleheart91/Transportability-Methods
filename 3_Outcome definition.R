
# =============================================================================
# Author: Nkasiobi Nwobi
# Date: 21st July, 2025
# Objective: to extract outcomes from CPRD Aurunm observation files and the hospitalization and episode linkage data se

##Description#
#*PRIMARY OUTCOME: COMPOSITE OF All cause mortality and MACE (M.I,Stroke and Coronary revascularization)
#*hospitalization and episode for data*
#*https://www.icd10data.com/ICD10CM/Codes/I00-I99/I20-I25*/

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
library(tools) 

options(scipen = 999)

#set working directory
setwd("Z:/RPLATT/NKASIOBI/25_005053 data")

#clear R studio environment

gdata::keep(study_cohort_joined, outcome_data, Final_cohort, sure = TRUE)

rm(list = ls())

#Load data
#Outcome medical codes
outcome_data <- read_excel("Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/Medical code Outcome.xlsx", col_types = "text")

names(outcome_data)

# From CPRD observational data --------------------------------------------


#rename medcodeid to medical code
outcome_data <- outcome_data %>%
  rename(medical_code = MedCodeId)

#Create a list of covariates medical codes
outcome_list <- outcome_data$medical_code

#study cohort
Updated_study_cohort <- read_rds("Z:/RPLATT/NKASIOBI/Transportability-Methods/Updated_study_cohort.rds")


#Extract patient id from study cohort data
patients_list <- study_cohort_joined$id

# Extract all outcome records in the Observation data using Aurum medical code

#Read in all Observation files

obs_lst <- list.files('Z:/RPLATT/NKASIOBI/25_005053 data', pattern = 'observation', full.names = TRUE)

#create an empty list to store results
outcome_lst <- list()

# extract all observation information for all study participants from the observation files
for(i in 1:308){
  obs <- obs_lst[i]
  outcomedat <- haven::read_sas(obs)
  outcomedat <-  outcomedat %>% select(id, medical_code, date)  %>%
    filter(medical_code %in% outcome_list) %>%
    filter(id %in% patients_list)
  outcomedat <- outcomedat %>%
    left_join(outcome_data, relationship = "many-to-many")
  outcome_lst[[i]] <-  outcomedat
  
  print(paste(i, 'of 308 done'))
}


#combine observation list
final_outcome_data <- bind_rows( outcome_lst)



#Save file
saveRDS(final_outcome_data, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/final_outcome_data308.rds")
#select columns of interest
CPRD_outcome <- final_outcome_data %>% 
  select(id,date,Type)

# From Linked data --------------------------------------------------------


Death_data <-  read_rds("Z:/RPLATT/NKASIOBI/Transportability-Methods/death_patient_25_005053.rsd")
linked_death <- Death_data %>% 
  select(id = patid,
         linked_d = reg_date_of_death)

#Check for duplicate records
linked_death %>%
  count(id) %>%
  filter(n > 1) %>%
  summarise(
    patients_with_multiple_rows = n(),
    excess_rows = sum(n - 1)
  )


# Retain the earliest ONS death date per patient
linked_death <- linked_death %>%
  filter(!is.na(id), !is.na(linked_d)) %>%
  group_by(id) %>%
  summarise(
    linked_d = min(linked_d),
    .groups = "drop"
  )

#Get CPRD recorded death information
CPRD_death <- Updated_study_cohort %>% 
  select(id,emis_dod,cprd_dod)

#Left join linked_death data to the CPRD death data
processed_death_data <- CPRD_death %>% 
  left_join(linked_death, by = "id")

# Convert linked_d to Date format
processed_death_data <- processed_death_data %>%
  mutate(linked_d = as.Date(linked_d))

#coalesce the 3 date of death sources prioritizing the linked date of death from ONS


processed_death_data <- processed_death_data %>%
  mutate(date = coalesce(linked_d, cprd_dod, emis_dod))

#Add Type to the data
processed_death_data$Type <- "Death"

#Exclude NA date

processed_death_data <- processed_death_data %>% 
  filter(!is.na(date))

#select desired columns
processed_death_data <- processed_death_data %>% 
  select(id, date, Type)


#check duplicated

processed_death_data %>%
  count(id, date, Type) %>%
  filter(n > 1) %>%
  summarise(
    duplicated_combinations = n(),
    excess_duplicate_rows = sum(n - 1)
  )

#Save
saveRDS(
  processed_death_data,
  file = paste0(
    "Z:/RPLATT/NKASIOBI/Transportability-Methods/",
    "processed_death_outcome_data.rds"
  )
)

#Read in outcome date from epiosde and hospitalization files
linked_outcome_data <- read_rds("Z:/RPLATT/NKASIOBI/Transportability-Methods/linked_outcome_data.rsd")

#filter out coronary revascularization
Epi_Hosp_CR <- linked_outcome_data %>% 
  filter(Type == "Revascularization")

#Exclude these from the linked outcome data

linked_outcome_data <- linked_outcome_data %>% 
  filter(!Type == "Revascularization")

#Select desired columns
HES_outcome <- linked_outcome_data %>% 
  select(id,
         date = startdate,
         Type)

# From Linked procedure file for coronary revascularization ---------------


hes_procedures_epi_25_005053 <-  read_rds("Z:/RPLATT/NKASIOBI/Transportability-Methods/hes_procedures_epi_25_005053.rsd")

#select desired columns
Procedure <- hes_procedures_epi_25_005053 %>%
  select(
    id = patid,
    startdate = evdate,
    enddate =  epiend,
    OPCS
  )

# Readin procedure codes for coronary revascularization
opcs_data <- read_excel("C:/Users/nkasiobi.nwobi/OneDrive - Lady Davis Institute/Desktop/Data/OPCS-4 codes for procedure.xlsx")


# - Remove leading/trailing spaces from the OPCS codes in the OPCS_data

opcs_data$`OPCS-4 Code` <- unique(str_trim(opcs_data$`OPCS-4 Code`))

# Extract all code prefixes 
prefixes <- opcs_data$`OPCS-4 Code`

# Match and return rows where OPCS_code starts with any prefix AND add matched prefix
filtered_data <- map_dfr(prefixes, function(prefix) {
  Procedure %>%
    filter(str_starts(OPCS, prefix)) %>%
    mutate(matched_prefix = prefix)
})

#left join ICD10 data to the filtered data to obtain description and indication for each code
final_linked_data <- filtered_data %>%
  left_join(opcs_data, by = c("matched_prefix" =  "OPCS-4 Code"))

#select desired column
Revascularization_data <- final_linked_data %>% 
  select(id,
         date = startdate,
         enddate,
         Type)


# Convert date to Date format
Revascularization_data <- Revascularization_data %>%
  mutate(date2 = as.Date(date))

Revascularization_data <- Revascularization_data %>%
  mutate(enddate = as.Date(enddate))


#replace NA date with end date as proxy
Revascularization_data <- Revascularization_data %>%
  mutate(date = coalesce(date2, enddate))

#select variables
Revascularization_data <- Revascularization_data %>%
  select(id, date, Type)

#Row bind all outcome data sources into one data

merged_outcome_data <- bind_rows(CPRD_outcome, HES_outcome, Revascularization_data, processed_death_data)

#Exclude NA date
merged_outcome_data <- merged_outcome_data %>% filter(!is.na(date))


#add lookback date and index date from study cohort data
merged_outcome_data <- merged_outcome_data %>%
  left_join(
    Updated_study_cohort %>% select(id,lookback_date, index_date),
    by = "id"
  )

#save this data
saveRDS(merged_outcome_data, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/merged_outcome_data308.rds")



merged_outcome_data2 <- merged_outcome_data %>%
  filter(date >= lookback_date)

#Extract events within the baseline lookback period
Baseline_outcome <- merged_outcome_data2%>%
  filter(date <= index_date)

#Extract Unique Id

Baseline_MACE_ids <- Baseline_outcome %>%
  distinct(id) %>%                      # Get unique IDs
  mutate(Baseline_MACE = 1)            # Add flag column


# Left join Baseline_MACE column to updated study cohort
Updated_study_cohort <- Updated_study_cohort %>%
  left_join(Baseline_MACE_ids, by = "id") %>%
  mutate(Baseline_MACE = ifelse(is.na(Baseline_MACE), 0, Baseline_MACE))
names(updated_study_cohort)

#Incident outcome after cohort entry

merged_outcome_data3 <- merged_outcome_data2b %>%
  filter(date > index_date) 

#select first event per id
min_outcome_by_id <- merged_outcome_data3 %>%
  filter(!is.na(date)) %>%                # remove NA dates
  group_by(id) %>%
  slice_min(order_by = date, with_ties = FALSE) %>%  # keep only 1 row per id
  ungroup()

#calculate the days until first event

min_outcome_by_id <- min_outcome_by_id %>%
  mutate(days_from_index = as.numeric(date - index_date))

max(min_outcome_by_id$days_from_index)

min(min_outcome_by_id$days_from_index)


# Prepare composite outcome with MACE_Death = 1
MACE_Death_data <- min_outcome_by_id %>%
  select(id, days_from_index) %>%     # Keep only id and days_from_index
  mutate(MACE_Death = 1)              # Add flag column

#Left join to Updated_study_cohort
Updated_study_cohort <- Updated_study_cohort %>%
  left_join(MACE_Death_data, by = "id")%>%
  mutate(MACE_Death = ifelse(is.na(MACE_Death), 0, MACE_Death))



#save updated study cohort


saveRDS(Updated_study_cohort, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/Updated_study_cohort.rds")
Updated_study_cohort <- read_rds("Z:/RPLATT/NKASIOBI/Transportability-Methods/Updated_study_cohort.rds")



#Exclude patients with base-line Mace events

Final_cohort <- Updated_study_cohort %>% 
  filter(!Baseline_MACE==1)

#Create follow up time in years
Final_cohort2 <- Final_cohort %>%
  mutate(follow_up_time = days_from_index / 365.25)  # create new column


saveRDS(Final_cohort,"Z:/RPLATT/NKASIOBI/Transportability-Methods/Final_cohort.rds")

rem <- Updated_study_cohort %>% 
  filter(Baseline_MACE==1)

names(Final_cohort)
names(Final_cohort2)



#Update the outcome

# keep only MACE_Death and id from Final_cohort2
fc2_mace <- Final_cohort2[, c("id", "MACE_Death")]

# merge so that rows align by id
merged <- merge(
  Final_cohort[, c("id", "MACE_Death")],
  fc2_mace,
  by = "id",
  all.x = TRUE,
  suffixes = c("_final", "_fc2")
)

# Step 3: apply your rule
merged$MACE_Death_updated <- ifelse(
  merged$MACE_Death_final == 0 & merged$MACE_Death_fc2 == 1,
  1,
  merged$MACE_Death_final
)

Final_cohort3 <-Final_cohort
# write back into Final_cohort
Final_cohort$MACE_Death <- merged$MACE_Death_updated

sum(merged$MACE_Death_updated != merged$MACE_Death_final)

sum(Final_cohort3$MACE_Death)

#update time from index and follow up time

updated_ids <- merged$id[merged$MACE_Death_updated != merged$MACE_Death_final]
length(updated_ids)   # should be 49


df1_49 <- Final_cohort %>% 
  filter(id %in% updated_ids) %>%
  select(id, follow_up_time, days_from_index)

df2_49 <- Final_cohort2 %>% 
  filter(id %in% updated_ids) %>%
  select(id, follow_up_time, days_from_index)

check_df <- df1_49 %>%
  inner_join(df2_49, by = "id", suffix = c("_old", "_new"))

all(check_df$follow_up_time_new < check_df$follow_up_time_old)


# subset Final_cohort2 for only the updated IDs
temp_updates <- Final_cohort2[Final_cohort2$id %in% updated_ids,
                              c("id", "follow_up_time", "days_from_index")]

# merge to align indices
Final_cohort <- Final_cohort |>
  left_join(temp_updates, by = "id", suffix = c("", "_new")) |>
  mutate(
    follow_up_time = ifelse(!is.na(follow_up_time_new), follow_up_time_new, follow_up_time),
    days_from_index = ifelse(!is.na(days_from_index_new), days_from_index_new, days_from_index)
  ) |>
  select(-follow_up_time_new, -days_from_index_new)


Final_cohort[Final_cohort$id %in% head(updated_ids, 10),
             c("id", "follow_up_time", "days_from_index")]
