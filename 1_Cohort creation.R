#Author: Nkasiobi Nwobi 
#Date: 17th June, 2025

# Cohort Creation ---------------------------------------------------------

# Purposes:
# - Specify study design, including study period (start, recruitment end, follow-up end)
# and codes for exposures of interest in CPRD Aurum. 
# - Create a 'cohort' dataframe of first-time users for specified exposure meeting inclusion and exclusion criteria.
# Inclusion criteria:
# - Prescription for exposure of interest during specified study period. 

## Exclusion criteria:
# - Initiation of both exposure group on thesame day
# - Less than 18 years old at cohort entry
# - Less than 365 days of look-back available in the database from cohort entry (based on regstart - patient regiment start)
# - Less than 365 days of follow-up available in the database since cohort entry (based on lcd - last practice collection date)
# - No linkage to HES or ONS


#Load packages
library(readxl)
library(haven)
library(openxlsx)
library(dplyr)
library(lubridate)
library(magrittr)
library(parallel)
library(data.table)
library(tidyr)

options(scipen = 999)

#set working directory
setwd("Z:/RPLATT/NKASIOBI/25_005053 data")

#Data wangling, checking data structure
practice <- haven::read_sas('Z:/RPLATT/NKASIOBI/25_005053 data/practice1.sas7bdat')
patient_data <- read_sas("Z:/RPLATT/NKASIOBI/25_005053 data/patient1.sas7bdat")
consultation <- read_sas('Z:/RPLATT/NKASIOBI/25_005053 data/consultation1.sas7bdat')
observation <- read_sas('Z:/RPLATT/NKASIOBI/25_005053 data/observation1.sas7bdat')
therapy <- read_sas('Z:/RPLATT/NKASIOBI/25_005053 data/therapy1.sas7bdat')


write.csv(practice,"Z:/RPLATT/NKASIOBI/practice.csv")

# Read in code  books for exposure (GLP!_RA and DPP4_I)
GLP1 <- read.xlsx("C:/Users/nkasiobi.nwobi/Desktop/Data/25_005053_Inclusion 1(GLP1).xlsx", sheet = 1)

DPP4 <- read.xlsx("C:/Users/nkasiobi.nwobi/Desktop/Data/25_005053_Inclusion 2(DPP4).xlsx", sheet = 1)

library(dplyr)
GLP1 <- bind_cols(GLP1, type = 'GLP1')
DPP4 <- bind_cols(DPP4, type = 'DPP4')
antidiabetic <- bind_rows(GLP1, DPP4)
colnames(antidiabetic) <- c('product_code', 'prodname', 'type')
antidiabetic <- antidiabetic %>% select(-prodname)

gdata::keep(antidiabetic, sure = TRUE)

save(antidiabetic, file = 'antidiabteic.rda')
names(antidiabetic)

anti_list <- antidiabetic$product_code

#create therapy list to find all therapy files automatically
trp_lst <- list.files('Z:/RPLATT/NKASIOBI/25_005053 data', pattern = 'therapy')
anti_lst <- list()

#loop through all the therapy files and extract all GLP1 and DPP4 prescriptions
for(i in 1:295){
  anti <- trp_lst[i]
  antidat <- haven::read_sas(anti)
  antidat <- antidat %>% select(id, product_code, date) %>% filter(product_code %in% anti_list)
  antidat <- antidat %>% left_join(antidiabetic)
  anti_lst[[i]] <- antidat
  print(paste(i, 'of 295 done'))
}

# View the null list (if any)
# Check which elements are NULL
which_nulls <- which(sapply(anti_lst, is.null))

# Print the indices of NULL elements (if any)
print(which_nulls)


# Combine all data frames into one
final_anti_data <- bind_rows(anti_lst)
min(final_anti_data$date)

#Exclude all prescription date less than the study start date(DPP4 and GLP1 was approved in the UK after the study start)
final_anti_data <- final_anti_data %>%
  mutate(date = as.Date(date)) %>%
  filter(date >= as.Date("2006-01-01"))

#Save file
saveRDS(final_anti_data, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/final_antidiabetic_data.rds")

#Load file
#final_anti_data <- readRDS("Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/final_antidiabetic_data.rds")

names(final_anti_data)

#flag the first prescription for each patient


final_anti_data_flagged <- final_anti_data %>%
  group_by(id) %>%
  arrange(date, .by_group = TRUE) %>%
  mutate(first_prescription = if_else(date == min(date), 1, 0)) %>%
  ungroup()


#count the total number of flagged first prescription
first_prescription_count <- final_anti_data_flagged %>%
  filter(first_prescription == 1) %>%
  summarise(total = n())

print(first_prescription_count)


#count the total number of unique ids
n_distinct_ids <- final_anti_data_flagged %>%
  summarise(unique_ids = n_distinct(id))

print(n_distinct_ids)



# check patients with multiple prescriptions on their index date

# Filter only first prescriptions
first_prescriptions <- final_anti_data_flagged %>%
  filter(first_prescription == 1) %>%
  arrange(id, date) %>%
  group_by(id) %>%
  mutate(first_rx_number = row_number()) %>%
  ungroup()

unique(first_prescriptions$first_rx_number)

# Reshape to wide format
wide_first_prescriptions <- first_prescriptions %>%
  select(id, first_rx_number, date, type) %>%
  pivot_wider(
    names_from = first_rx_number,
    values_from = c(date, type),
    names_glue = "first_date_{first_rx_number}_{.value}"
  )

#check the patients with multiple medications on their index date
multi_first_rx_patients <- wide_first_prescriptions %>%
  filter(!is.na(first_date_2_date))
unique(multi_first_rx_patients$first_date_2_type)

#check for DPP4 and GLP1 prescription on the same day


# Get only type columns
type_cols <- grep("^first_date_\\d+_type$", names(multi_first_rx_patients), value = TRUE)

#Flag rows where both "DPP4" and "GLP1" are present
multi_first_rx_patients <- multi_first_rx_patients %>%
  rowwise() %>%
  mutate(has_DPP4_and_GLP1 = all(c("DPP4", "GLP1") %in% c_across(all_of(type_cols)))) %>%
  ungroup()

#  View only those rows
both_types_on_same_day <- multi_first_rx_patients %>%
  filter(has_DPP4_and_GLP1)

# Optional: see how many
nrow(both_types_on_same_day)
unique(both_types_on_same_day$first_date_2_type)

#exclude patients who initiated both drugs on the same day

#get ids
ids_with_both <- both_types_on_same_day$id

#exclude them from the data 
first_prescriptions_filtered <- first_prescriptions %>%
  filter(!id %in% ids_with_both)

#keep only one index date for patients with multiple entries



first_prescriptions_unique <- first_prescriptions_filtered %>%
  group_by(id) %>%
  slice(1) %>%
  ungroup()

names(patient_data)

# Merge patient info into the first_prescriptions_unique data set
study_cohort <- first_prescriptions_unique %>%
  left_join(patient_data, by = "id")

#exclude those with less than one year look back period
names(study_cohort)

#Change date to index date for clarity
study_cohort <- study_cohort %>%
  rename(index_date = date)

#Save file
#saveRDS(study_cohort, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/study_cohort.rds")

#Load data

study_cohort <- readRDS("Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/study_cohort.rds")

#Convert date to date format
study_cohort <- study_cohort %>%
  mutate(
    regstart = as.Date(regstart),
    index_date = as.Date(index_date),
    regend = as.Date(regend),
    cprd_dod = as.Date(cprd_dod)
  )

min(study_cohort$regstart)
min(study_cohort$regend, na.rm = TRUE)
min(study_cohort$index_date)
#Calculate difference in days between index date and regstart
study_cohort <- study_cohort %>%
  mutate(days_registered = as.numeric(index_date - regstart))

#count the total number of patients with less than 365 days look back
sum(study_cohort$days_registered < 365, na.rm = TRUE)

#check prescriptions before registration start date
U<-study_cohort %>%
  filter(days_registered < 0)

#Exclude patients with less than 365 days look back 150,0153

study_cohort_filtered <- study_cohort %>%
  filter(days_registered >= 365)
#Save file
saveRDS(study_cohort_filtered, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/study_cohort2.rds")

#Load data

study_cohort_filtered <- readRDS("Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/study_cohort2.rds")



#investigating patients with prescriptions before the CPRD reg start date
names(study_cohort)
names(study_cohort_filtered)

excluded_ids <- setdiff(study_cohort$id, study_cohort_filtered$id)
excluded_ids_data <- anti_join(study_cohort, study_cohort_filtered, by = "id")
# Convert to data.table
excluded_ids_data_dt <- as.data.table(excluded_ids_data)

# View result
excluded_ids_data_dt
names(excluded_ids_data_dt)

min(excluded_ids_data_dt$index_date)
min(excluded_ids_data_dt$regstart)

#check 1st to 3rd prescription dates for these patients

# Ensure `date` column is Date type
final_anti_data$date <- as.Date(final_anti_data$date)


# Filter and arrange
top3_long <- final_anti_data %>%
  filter(id %in% excluded_ids_data_dt$id) %>%
  arrange(id, date) %>%
  group_by(id) %>%
  slice_head(n = 3) %>%
  mutate(rx_order = row_number()) %>%
  ungroup()

#Reshape to wide format
top3_wide <- top3_long %>%
  select(id, rx_order, date, product_code) %>%
  pivot_wider(
    names_from = rx_order,
    values_from = c(date, product_code),
    names_glue = "rx{rx_order}_{.value}"
  )

# Convert to data.table (if needed)
top3_dt <- as.data.table(top3_wide)

# View result
top3_dt
# Perform left join using data.table syntax
top3_dt <- merge(top3_dt, excluded_ids_data_dt[, .(id, regstart, regend)], by = "id", all.x = TRUE)

# View updated table
top3_dt

# the regstart date in the CPRD AURUM file contains date of initial registration or date of return in the case of discontinuation 
#reference: https://www.cprd.com/sites/default/files/2022-02/CPRD%20Aurum%20Data%20Specification%20v2.7%20%28002%29.pdf: "Registration start date -regstartdate (The date that the patient registered with the CPRD contributing practice. 
#Most recent date the patient is recorded as having registered at the practice. If a patient deregistered for a period of time and returned, the 
#return date would be recorded) based on this the 150149 with first prescription date less than the regstart date could be that the actual date recorded in the regstart date is the return date instead of the initial registration start date
# A better proxy to the actual initial registration for these patients would be to extract all prescription and consultation information for these patients (no exclusions). Use the minimum date between the fist ever prescription and consultation date as proxy for initial regstart date.

#Extract consultation information for these patients

con_lst <- list.files('Z:/RPLATT/NKASIOBI/25_005053 data', pattern = 'consultation')

# Initialize list to store results
excluded_cons_list <- list()

# Loop through all 295 therapy files
for (i in 4:70) {
  cons <- con_lst[i]
  
  # Read the full therapy data set
  consdat <- haven::read_sas(cons)
  
  # filter only excluded patient IDs
  consdat <-  consdat %>% select(id, medical_code, date)%>%
    filter(id %in% excluded_ids)
  
  # Store filtered data set
  excluded_cons_list[[i]] <-  consdat
  
  print(paste(i, "of 70 done"))
}

# Combine all therapy records into one data.table or data.frame
excluded_cons_data <- bind_rows(excluded_cons_list)

#flag the first prescription for each patient


excluded_cons_data_flagged <- excluded_cons_data %>%
  group_by(id) %>%
  arrange(date, .by_group = TRUE) %>%
  mutate(first_cons = if_else(date == min(date), 1, 0)) %>%
  ungroup()

#Extract first consultation dates
first_con_dates <- excluded_cons_data_flagged %>%
  group_by(id) %>%
  summarise(first_cons_date = min(date, na.rm = TRUE)) %>%
  ungroup()

# Left join only the first prescription date to the full data set
excluded_ids_data_dt <- excluded_ids_data_dt %>%
  left_join(first_con_dates, by = "id")
names(excluded_ids_data_dt)




# Extract therapy list of excluded IDs

# Initialize list to store results
excluded_therapy_list <- list()

# Loop through all 295 therapy files
for (i in 151:295) {
  anti <- trp_lst[i]
  
  # Read the full therapy data set
  antidat <- haven::read_sas(anti)
  
  # filter only excluded patient IDs
  antidat <- antidat %>% select(id, product_code, date)%>%
    filter(id %in% excluded_ids)
  
  # Store filtered data set
  excluded_therapy_list[[i]] <- antidat
  
  print(paste(i, "of 295 done"))
}

# Combine all therapy records into one data.table or data.frame
excluded_therapy_data <- bind_rows(excluded_therapy_list)

#Save file
saveRDS(excluded_therapy_data, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/excluded_therapy_data.rds")
#excluded_therapy_data <- readRDS("Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/excluded_therapy_data.rds")



#flag the first prescription for each patient


excluded_therapy_data_flagged <- excluded_therapy_data %>%
  group_by(id) %>%
  arrange(date, .by_group = TRUE) %>%
  mutate(first_prescription = if_else(date == min(date), 1, 0)) %>%
  ungroup()


#count the total number of flagged first prescription
first_prescription_count <- excluded_therapy_data_flagged %>%
  filter(first_prescription == 1) %>%
  summarise(total = n())

print(first_prescription_count)


#count the total number of unique ids
n_distinct_ids <- excluded_therapy_data_flagged %>%
  summarise(unique_ids = n_distinct(id))

print(n_distinct_ids)

# Select only the first prescription date per id
first_prescription_dates <- excluded_therapy_data_flagged %>%
  filter(first_prescription == 1) %>%
  group_by(id) %>%
  slice_head(n = 1) %>%           # Pick just one row per id
  ungroup() %>%
  select(id, first_prescription_date = date)  # Rename date for clarity

# Left join only the first prescription date to the other dataset
excluded_ids_data_dt <- excluded_ids_data_dt %>%
  left_join(first_prescription_dates, by = "id")
names(excluded_ids_data_dt)

#reorder columns
excluded_ids_data_dt <- excluded_ids_data_dt %>%
  select(
    id,
    product_code,
    index_date,
    regstart,
    first_prescription_date,
    first_cons_date,
    everything()  # brings in all the other columns in their existing order
  )


#Save file for reference
saveRDS(excluded_ids_data_dt, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/initial_exclusions.rds")
#excluded_ids_data_dt <- readRDS("Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/initial_exclusions.rds")

#select the minimum date between the CPRD regstart date and the ever first prescription date for each patient as proxy for the very first registration start date to
#make up for patients whose registration on CPRD is the return date other than the actual initial registration in the CPRD database.
 
#create the restart proxy variable
excluded_ids_data_dt <- excluded_ids_data_dt %>%
  mutate(regstart_proxy = pmin(regstart, first_prescription_date, first_cons_date, na.rm = TRUE))

#calculate in days the difference between the index date and the restart_proxy date
excluded_ids_data_dt <- excluded_ids_data_dt %>%
  mutate(days_registered_proxy = as.numeric(index_date - regstart_proxy))

#Check for reg-proxy dates less than the index date
excluded_ids_data_dt %>%
  filter(days_registered_proxy < 0) %>%
  summarise(count = n())


# filter out ids with less than 365 look back period

excluded_lessthsn365dys_dt <- excluded_ids_data_dt %>%
  filter(days_registered_proxy < 365)
#using this approach reduced exclusions due to lack of up to 365 days look back period from 150,149 to 48,778 patients

#Exclude these patients from the original study cohort data

#  Extract the IDs to exclude
ids_to_exclude <- excluded_lessthsn365dys_dt$id

# Filter study_cohort to remove those IDs
study_cohort2 <- study_cohort %>%
  filter(!id %in% ids_to_exclude)


#Add the regstart proxy column too the study cohort
study_cohort2 <- study_cohort2 %>%
  left_join(
    excluded_ids_data_dt %>% select(id, regstart_proxy),
    by = "id"
  )

#Replace columns with NA regstart_proxy with regstart value

study_cohort2 <- study_cohort2 %>%
  mutate(regstart_proxy = coalesce(regstart_proxy, regstart))

# Exclusion 3: <365 days follow up period using minimum date among lcd, regend, cprd_dod, study_end as the follow up end date.---------------------------------

names(study_cohort2)
names(study_cohort_filtered)
names(practice)

#left join practice data to get the lcd(last collection date variable)
#2nd level filtered data (study_cohort2 )
study_cohort2 <- study_cohort2 %>%
  left_join(practice %>% select(practice, lcd), by = "practice")

#for study_cohort_filtered
study_cohort_filtered <- study_cohort_filtered %>%
  left_join(practice %>% select(practice, lcd), by = "practice")


# Define fixed study end date
study_end_date <- as.Date("2024-12-18")

# Create follow_up_end_date in study_cohort2 as the earliest of lcd, cprd_dod, regend, or study_end_date
study_cohort2 <- study_cohort2 %>%
  mutate(follow_up_end_date = pmin(lcd, cprd_dod, regend, study_end_date, na.rm = TRUE))

# Repeat the same for study_cohort_filtered
study_cohort_filtered <- study_cohort_filtered %>%
  mutate(follow_up_end_date = pmin(lcd, cprd_dod, regend, study_end_date, na.rm = TRUE))

# Calculate follow-up days for study_cohort2
study_cohort2 <- study_cohort2 %>%
  mutate(follow_up_days = as.numeric(follow_up_end_date - index_date))

# Calculate follow-up days for study_cohort_filtered
study_cohort_filtered <- study_cohort_filtered %>%
  mutate(follow_up_days = as.numeric(follow_up_end_date - index_date))

#Check for less than 365 days follow up period
# Check in study_cohort2
study_cohort2 %>%
  filter(follow_up_days < 365) %>%
  summarise(count = n())

# Check in study_cohort_filtered
study_cohort_filtered %>%
  filter(follow_up_days < 365) %>%
  summarise(count = n())
 


#investigate negative follow up period
   negative_follow_up <- study_cohort2 %>%
     filter(follow_up_days < 
              0) %>%
     select(id, regstart, emis_dod,index_date, lcd, cprd_dod, regend, follow_up_end_date, follow_up_days)
   
#Exclude patients with less than 365 days follow up perid
   # Exclude from study_cohort2
   study_cohort2 <- study_cohort2 %>%
     filter(follow_up_days >= 365)
   
   # Exclude from study_cohort_filtered
   study_cohort_filtered <- study_cohort_filtered %>%
     filter(follow_up_days >= 365)
   
   

# Exclusion 4: less than 18 years at cohort entry -------------------------

   # Calculate cohort entry age for study_cohort2
   study_cohort2 <- study_cohort2 %>%
     mutate(cohort_entry_age = as.numeric(format(index_date, "%Y")) - yob)
   
   # Calculate cohort entry age for study_cohort_filtered
   study_cohort_filtered <- study_cohort_filtered %>%
     mutate(cohort_entry_age = as.numeric(format(index_date, "%Y")) - yob)

   # Count patients under 18 in study_cohort2
   study_cohort2 %>%
     filter(cohort_entry_age < 18) %>%
     summarise(count = n())
   
   # Count patients under 18 in study_cohort_filtered
   study_cohort_filtered %>%
     filter(cohort_entry_age < 18) %>%
     summarise(count = n())
   
   # Exclude from study_cohort2
   study_cohort2 <- study_cohort2 %>%
     filter(cohort_entry_age >= 18)
   
   # Exclude from study_cohort_filtered
   study_cohort_filtered <- study_cohort_filtered %>%
     filter(cohort_entry_age >= 18)
   
   # Save study_cohort2
  # saveRDS(study_cohort2, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/study_cohort_2ndlevel_cleaned.rds")
   
   # Save study_cohort_filtered
  # saveRDS(study_cohort_filtered, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/study_cohort_1stlevel_cleaned.rds")
   

# Exclusion 5: No linkage HES Admitted Patient Care and ONS Death  --------

   #load Aurum linkage eligibility file
   linkage_file <- read.delim(
     "Z:/RPLATT/NKASIOBI/Aurum Linkage Set 23/November_2024_Source_Aurum/November_2024_Source_Aurum/Aurum_enhanced_eligibility_November_2024.txt",
     stringsAsFactors = FALSE,
     colClasses = "character"
   )
   
   names(linkage_file)

   
  study_cohort2 <- readRDS("Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/study_cohort_2ndlevel_cleaned.rds")
   
   #study_cohort_filtered <- readRDS("Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/study_cohort_1stlevel_cleaned.rds")
   


#Exclude patients not found in the linkage set data
# Convert patid to character and select needed columns
linkage_flags <- linkage_file %>%
  mutate(id = patid) %>%
  select(id, hes_apc_e, ons_death_e, lsoa_e)

# Inner join with study_cohort2 using id
study_cohort2_linkage_eligible <- study_cohort2 %>%
  inner_join(linkage_flags, by = "id")

# Inner join with study_cohort2 using character id
study_cohort_filtered_linkage_eligible <- study_cohort_filtered %>%
  inner_join(linkage_flags, by = "id")
   
#Check patients not linked to ONS or HES_APC data
study_cohort2_linkage_eligible %>%
  filter(hes_apc_e == 0) %>%
  summarise(count = n())
study_cohort2_linkage_eligible %>%
  filter(ons_death_e == 0) %>%
  summarise(count = n())


study_cohort_filtered_linkage_eligible %>%
  filter(hes_apc_e == 0) %>%
  summarise(count = n())
study_cohort_filtered_linkage_eligible %>%
  filter(ons_death_e == 0) %>%
  summarise(count = n())
#Exclude the patients

study_cohort2_linkage_eligible <- study_cohort2_linkage_eligible %>%
  filter(hes_apc_e == 1)

study_cohort_filtered_linkage_eligible <- study_cohort_filtered_linkage_eligible %>%
  filter(hes_apc_e == 1)
#Extract relevant columns for linkage request
patientlist_to_submit <- study_cohort2_linkage_eligible %>%
  select(patid = id, hes_apc_e, ons_death_e,lsoa_e)

patientlist_to_submit2 <- study_cohort_filtered_linkage_eligible %>%
  select(patid = id, hes_apc_e, ons_death_e)


#save patients as text file
write.table(
  patientlist_to_submit,
  file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/25_005053_Lady_Davis_Institute_patients.txt",
  sep = "\t",               # Tab-delimited
  row.names = FALSE,
  quote = FALSE
)


#save patients as text file
write.table(
  patientlist_to_submit2,
  file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/25_005053_Lady_Davis_Institute_patients_reduced.txt",
  sep = "\t",               # Tab-delimited
  row.names = FALSE,
  quote = FALSE
)

#patientlist_loaded <- read.delim(
  #"Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/25_005053_Lady_Davis_Institute_patients.txt",
 # stringsAsFactors = FALSE
#)
# Save study_cohort2
saveRDS(study_cohort2_linkage_eligible, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/main_study_cohort.rds")

# Save study_cohort_filtered
saveRDS(study_cohort_filtered_linkage_eligible, file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/reduced_study_cohort.rds")


