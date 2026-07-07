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


#clear R studio environment

gdata::keep(Updated_study_cohort, final_outcome_data, sure = TRUE)

#Read in data
Final_cohort <- read_rds("Z:/RPLATT/NKASIOBI/Transportability-Methods/Final_cohort.rds")
T2D_data <- read_rds("Z:/RPLATT/NKASIOBI/Transportability-Methods/final_T2D_data.rds")

#Extract all Patients nt in the Type 2 diabetes patient list
Not_T2D_data <- Final_cohort %>% 
  filter(!id %in% T2D_data$id )

#For the patients identifiesd as not having T2D diagnosis code check ever HbA1C value greater than range high (6%)
#read in data
# For tab-delimited file
HbA1c_data2 <- read.table(
  "C:/Users/nkasiobi.nwobi/Downloads/Diabetes Pop description/HbA1c.txt",
  header = TRUE,
  sep = "\t",
  colClasses = "character"   # makes all columns character
)

# Check
str(HbA1c_data)

HbA1C_data <- read_rds("Z:/RPLATT/NKASIOBI/Transportability-Methods/HbA1c_lst_data2.rds")

HbA1C_data <- HbA1C_data %>% 
  left_join(
    HbA1c_data2 %>% select( MedCodeId,Term),
    by = c("medical_code" = "MedCodeId")
  )

#filter all HbA1c information of patients in the Not_T2D_data

HbA1c_matched <- HbA1C_data %>%
  semi_join(Not_T2D_data, by = "id")

#filter ids for patients with ever high HbA1C values
High_id <- HbA1c_matched %>% 
  group_by(id) %>% 
  filter(any(value > rangehigh, na.rm = TRUE)) %>% 
  distinct(id)

Not_High_id <- HbA1c_matched %>% 
  filter(!id %in% High_id$id)

#select cases where Values or range high = NA
Not_High_id2 <- Not_High_id %>% 
  filter(is.na(value) | is.na(rangehigh))

# List all unique units under each Term and their rangehigh
unique_terms_units2 <- HbA1C_data %>%
  select(Term, unit, rangehigh) %>%
  group_by(Term, unit) %>%
  summarize(
    min_rangehigh = min(rangehigh, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(Term, unit)


# View the result
unique_terms_units

#replace na(highrange) with the corresponding rangehigh value from the unique_terms_units data

# Join to get the min_rangehigh for each Term + unit
Not_High_id2 <- Not_High_id2 %>%
  left_join(
    unique_terms_units %>% select(Term, unit, min_rangehigh),
    by = c("Term", "unit")
  ) %>%
  # Replace NA rangehigh with min_rangehigh
  mutate(
    rangehigh = if_else(is.na(rangehigh), min_rangehigh, rangehigh)
  ) %>%
  select(-min_rangehigh)

#Check for High Id again
High_id2 <- Not_High_id2 %>% 
  group_by(id) %>% 
  filter(any(value > rangehigh, na.rm = TRUE)) %>% 
  distinct(id)

#select cases where Values or range high = NA
Not_High_id4 <- Not_High_id2 %>% 
  filter(is.na(value) | is.na(rangehigh))

#Extract patient ids for patients with any of the diabetes HbA1c monitoring terms 

# Define monitoring terms
monitoring_terms <- c(
  "HbA1c target level – IFCC standardised",
  "Raised HbA1c level",
  "HbA1c level (monitoring ranges) – IFCC standardised",
  "Haemoglobin A1c (monitoring ranges)","HbA1c target level - IFCC standardised",
  "HbA1c level (monitoring ranges) - IFCC standardised"
)


# Filter for these terms and get unique ids
High_id4 <- Not_High_id4 %>%
  filter(Term %in% monitoring_terms) %>%
  distinct(id) 

Not_High_id6 <- Not_High_id5 %>% 
  filter(!id %in% High_id4$id)

#replace na(highrange) with the corresponding rangehigh value from the unique_terms_units data

# Join to get the min_rangehigh for each Term + unit
Not_High_id6  <- Not_High_id6  %>%
  left_join(
    unique_terms_units2 %>% select(Term, unit, min_rangehigh),
    by = c("Term", "unit")
  ) %>%
  # Replace NA rangehigh with min_rangehigh
  mutate(
    rangehigh = if_else(is.na(rangehigh), min_rangehigh, rangehigh)
  ) %>%
  select(-min_rangehigh)

#Check for High Id again
High_id5 <- Not_High_id6 %>% 
  group_by(id) %>% 
  filter(any(value > rangehigh, na.rm = TRUE)) %>% 
  distinct(id)

Not_High_id7 <- Not_High_id6 %>% 
  filter(!id %in% High_id5$id)

Not_High_id7_noNA <- Not_High_id7 %>% 
  filter(!is.na(value))

#replace inf value with the appropriate highrange value
Not_High_id7_noNA<- Not_High_id7_noNA %>%
  mutate(rangehigh = case_when(
    unit == 218 ~ 7.0,     # mmol/L – Glycated haemoglobin
    unit == 1905 ~ 6.5,    # % HbA0 – DCCT aligned
    TRUE ~ rangehigh       # keep existing values for all other units
  )) 

#Check for High Id again
High_id6 <- Not_High_id7_noNA %>% 
  group_by(id) %>% 
  filter(any(value >= rangehigh, na.rm = TRUE)) %>% 
  distinct(id)


Not_High_id8 <- Not_High_id7 %>% 
  filter(!id %in% High_id6$id)

Not_High_id7_NA <- Not_High_id7 %>% 
  filter(is.na(value))

#Join all ids with confirmed high HbA1c value to the original T2D_data


All_High_ids <- bind_rows(
 High_id,
 High_id2,
 High_id3,
 High_id4,
 High_id5,
 High_id6
) %>%
  distinct(id) %>% 
  mutate(
    medical_code = NA_character_,
    date = as.Date(NA)
  )

# Combine T2D_data and All_High_ids
T2D_data_combined <- bind_rows(T2D_data, All_High_ids) %>%
  distinct(id, .keep_all = TRUE)  # keep only one row per id

#save the data
saveRDS(T2D_data_combined , file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/final_T2D_data.rds")



#Extract all Patients nt in the Type 2 diabetes patient list
Not_T2D_data <- Final_cohort %>% 
  filter(!id %in% T2D_data$id )


#3rd level definition Patients with two consecutive  glycemic lab values in the diabetic range within 12 weeks period

obs_lst <- list.files('Z:/RPLATT/NKASIOBI/25_005053 data', pattern = 'observation', full.names = TRUE)

glucose_data<- read.table(
  "C:/Users/nkasiobi.nwobi/Downloads/Diabetes Pop description/lab_code_glucose.txt",
  header = TRUE,      # first row contains column names
  sep = "\t",         # tab-delimited
  colClasses = "character"   # keeps character columns as character
)

glucose_code <-glucose_data$MedCodeId


glu_lst <- list()
# extract all glucose measurement information from observational files
for(i in 4:308){
  obs <- obs_lst[i]
  obsbdat <- haven::read_sas(obs)
  obsbdat <-  obsbdat %>% select(id, medical_code, date, value, unit, rangelow, rangehigh)  %>%
    filter(medical_code %in% glucose_code)
  glu_lst[[i]] <- obsbdat
  print(paste(i, 'of 308 done'))
}
View(glu_lst)


#combine glucose test list
glu_lst_data <- bind_rows( glu_lst)

#filter all glycemic lab value information of patients in the Not_T2D_data

glu_matched <- glu_lst_data %>%
  semi_join(Not_T2D_data, by = "id")

#Left join medical term by medical code
glu_matched<- glu_matched %>%
  left_join(glucose_data %>%
              select(MedCodeId, Term), by = c("medical_code" = "MedCodeId"))

# Arrange by patient and date, flag above high
glu_flagged <- glu_matched %>%
  group_by(id) %>%
  arrange(date, .by_group = TRUE) %>%
  mutate(above_high = value >= rangehigh) %>%
  ungroup()

glu_flagged <- glu_flagged %>%
  mutate(above_high = if_else(is.na(above_high), FALSE, above_high))

glu_flagged <- glu_flagged %>%
  arrange(id, date) %>%      # ensure chronological order
  group_by(id) %>%
  mutate(
    prev_high = lag(above_high, default = FALSE),          # previous row above_high
    flag = if_else(above_high & prev_high, 1, 0),         # flag only if consecutive high
    days_diff = if_else(flag == 1,
                        as.numeric(difftime(date, lag(date), units = "days")),
                        NA_real_)                          # calculate days_diff only for flagged rows
  ) %>%
  ungroup() %>%
  select(-prev_high)  # remove helper column if you like

# Identify consecutive high runs and assign a run ID



# Step 3: Keep only runs where above_high = TRUE and run length >= 2
consec_high_rows3 <- glu_flagged %>%
  filter(days_diff <= 84) 

consec_high_rows2 <- glu_flagged %>%
  filter(flag ==1) 
High_ids2 <- consec_high_rows3 %>% 
  distinct(id)

Not_High_id <- glu_matched %>% 
  filter(!id %in% consec_high_rows3$id)

# Terms of interest
monitoring_terms <- c("High glucose level in blood", "[D]Glucose, blood level abnormal")

# Extract IDs
High_ids <- Not_High_id %>%
  filter(Term %in% monitoring_terms) %>%
  distinct(id)

Not_High_id2 <- Not_High_id%>% 
  filter(!id %in% High_ids$id)


# List all unique units under each Term and their rangehigh
#Left join medical term by medical code
glu_lst_data <- glu_lst_data %>%
  left_join(glucose_data %>%
              select(MedCodeId, Term), by = c("medical_code" = "MedCodeId"))


unique_terms <- glu_lst_data %>%
  select(Term, unit, rangehigh) %>%
  group_by(Term, unit) %>%
  summarize(
    min_rangehigh = min(rangehigh, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(Term, unit)

PfGL <- glu_lst_data %>%
  filter(Term == "Plasma fasting glucose level", unit == 218) %>%
  count(rangehigh, sort = TRUE)


#Serum fasting glucose level
serum <- glu_lst_data %>%
  filter(Term == "Serum fasting glucose level", unit == 218) %>%
  count(rangehigh, sort = TRUE)

#replace na(highrange) with the corresponding rangehigh value from the unique_terms_units data

# Join to get the min_rangehigh for each Term + unit
Not_High_id2 <- Not_High_id2 %>%
  left_join(
    unique_terms %>% select(Term, unit, min_rangehigh),
    by = c("Term", "unit")
  ) %>%
  # Replace NA rangehigh with min_rangehigh
  mutate(
    rangehigh = if_else(is.na(rangehigh), min_rangehigh, rangehigh)
  ) %>%
  select(-min_rangehigh)

#min highrange value for Plasma fasting glucose level = 0: use most frequent captured highrange value instead which is 6.0
Not_High_id2 <- Not_High_id2 %>%
mutate(
  rangehigh = if_else(
    Term == "Plasma fasting glucose level" & unit == 218,
    6.0,
    rangehigh
  )
)


Not_High_id2 <- Not_High_id2 %>%
  mutate(
    rangehigh = if_else(
      Term == "Serum fasting glucose level" & unit == 218,
      6.0,
      rangehigh
    )
  )


# Arrange by patient and date, flag above high
glu_flagged2 <- Not_High_id2 %>%
  group_by(id) %>%
  arrange(date, .by_group = TRUE) %>%
  mutate(above_high = value >= rangehigh) %>%
  ungroup()

glu_flagged2 <- glu_flagged2 %>%
  mutate(above_high = if_else(is.na(above_high), FALSE, above_high))

glu_flagged2 <- glu_flagged2 %>%
  arrange(id, date) %>%      # ensure chronological order
  group_by(id) %>%
  mutate(
    prev_high = lag(above_high, default = FALSE),          # previous row above_high
    flag = if_else(above_high & prev_high, 1, 0),         # flag only if consecutive high
    days_diff = if_else(flag == 1,
                        as.numeric(difftime(date, lag(date), units = "days")),
                        NA_real_)                          # calculate days_diff only for flagged rows
  ) %>%
  ungroup() %>%
  select(-prev_high)  # remove helper column if you like

# Identify consecutive high runs and assign a run ID



# Keep only runs where above_high = TRUE and flag = 1
consec_high_rows6 <- glu_flagged2 %>%
  filter(flag ==1) 

consec_high_rows5 <-consec_high_rows6  %>%
  filter(days_diff <= 84) 


High_ids3 <- consec_high_rows5 %>% 
  distinct(id)

Not_High_id3 <- Not_High_id2%>% 
  filter(!id %in% High_ids3$id)

#combine all identified ids 
All_High_ids2 <- bind_rows(
  High_ids,
  High_ids2,
  High_ids3
) %>%
  distinct(id) %>% 
  mutate(
    medical_code = NA_character_,
    date = as.Date(NA)
  )

# Combine T2D_data and All_High_ids
T2D_data_combined <- bind_rows(T2D_data, All_High_ids2) %>%
  distinct(id, .keep_all = TRUE)  # keep only one row per id


#Extract all Patients n0t in the Type 2 diabetes patient list
Not_T2D_data <- Final_cohort %>% 
  filter(!id %in% T2D_data$id )

# forth criteria chck for any dibetic comobidity/ other glucose lowering medication
# Columns indicating diabetes
diabetes_cols <- c(
  "Metformin",
  "sulfonylureas",
  "SGLT2",
  "Thiazolidinediones",
  "Meglitinides",
  "Alpha_glucosidase_inhibitors",
  "Insulin",  # add this if present
  "Diabetes_retinopathy",
  "Diabetic_neuropathy.v1",
  "diabetic_nephropathy"
)

# Create a flag for patients with any of these columns = 1
Not_T2D_data <- Not_T2D_data %>%
  mutate(
    diabetes_flag = if_any(all_of(diabetes_cols), ~ . == 1)
  )

# Extract all patients flagged as having diabetes
patients_with_diabetes <- Not_T2D_data%>%
  filter(diabetes_flag) %>%
  select(id, all_of(diabetes_cols), diabetes_flag)
names(patients_with_diabetes)

#combine all identified ids 
All_High_ids3 <- patients_with_diabetes %>%
  distinct(id) %>% 
  mutate(
    medical_code = NA_character_,
    date = as.Date(NA)
  )

# Combine T2D_data and All_High_ids
T2D_data_combined <- bind_rows(T2D_data, All_High_ids3) %>%
  distinct(id, .keep_all = TRUE)  # keep only one row per id


#Extract all Patients n0t in the Type 2 diabetes patient list
Not_T2D_data <- Final_cohort %>% 
  filter(!id %in% T2D_data$id )

# include all DPP4 initiators

 
All_High_ids4 <- Not_T2D_data %>% 
  filter(Treatment== "DPP4")%>%
  distinct(id) %>% 
  mutate(
    medical_code = NA_character_,
    date = as.Date(NA)
  )

# Combine T2D_data and All_High_ids
T2D_data_combined <- bind_rows(T2D_data, All_High_ids4) %>%
  distinct(id, .keep_all = TRUE)  # keep only one row per id

# Include all patients initiated on GLP1 before the official approval date for obesity management in the UK (December 9th 2020)
All_High_ids4 <- Not_T2D_data %>% 
  filter(index_date <= "2020-12-9")%>%
  distinct(id) %>% 
  mutate(
    medical_code = NA_character_,
    date = as.Date(NA)
  )

# Combine T2D_data and All_High_ids
T2D_data_combined <- bind_rows(T2D_data, All_High_ids4) %>%
  distinct(id, .keep_all = TRUE)  # keep only one row per id


# Create the Final restricted cohort of patients with confirmed T2D -------

#Extract all Patients nt in the Type 2 diabetes patient list
Final_T2D_cohort <- Final_cohort %>% 
  filter(id %in% T2D_data$id )

#save the data
saveRDS(Final_T2D_cohort , file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/Final_T2D_cohort.rds")



#Check dosage

# The ONLY obesity GLP-1 drug
saxenda_code <- "11919041000033113"

# List all therapy files
trp_lst <- list.files(
  'Z:/RPLATT/NKASIOBI/25_005053 data',
  pattern = 'therapy',
  full.names = TRUE
)

# Empty list to store results
saxenda_lst <- list()

for(i in seq_along(trp_lst)) {
  
  # Read file
  dat <- haven::read_sas(trp_lst[i])
  
  # Keep only the variables you need + filter Saxenda
  dat <- dat %>%
    select(id, product_code, date, quantunit, duration, dosageid) %>%
    filter(product_code == saxenda_code)
  
  saxenda_lst[[i]] <- dat
  
  print(paste(i, "of", length(trp_lst), "done"))
}

# Combine all extracted Saxenda rows
saxenda_data <- bind_rows(saxenda_lst)

# Convert date and remove prescriptions before Jan 1, 2006
saxenda_data <- saxenda_data %>%
  mutate(date = as.Date(date)) 

min(saxenda_data$date)
names(saxenda_data)


sum(unique(saxenda_data$id) %in% Final_T2D_cohort$id)
#1541 patients with saxenda prescription found in T2D cohort

#check their life GLP1 prescription

library(readxl)
glp1_diabetes_codes <- read_excel("Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/25_005053_Inclusion 1(GLP1).xlsx")

glp1_diabetes_codes <- glp1_diabetes_codes %>%
  rename(product_code = ProdCodeId) %>%
  select(product_code, ProductName)


glp1_list <- unique(glp1_diabetes_codes$product_code)   # or the correct column name

#exclude sexanda code from the list

glp1_diabetes_codes <- glp1_diabetes_codes %>%
  filter(product_code != saxenda_code)

saxenda_ids <- saxenda_data$id

trp_lst <- list.files('Z:/RPLATT/NKASIOBI/25_005053 data', pattern = 'therapy')
glp1_saxenda_list <- list()

for (i in seq_along(trp_lst)) {
  
  f <- trp_lst[i]
  dat <- haven::read_sas(f) %>% 
    select(id, product_code, date) %>%
    filter(id %in% saxenda_ids,
           product_code %in% glp1_list)
  
  glp1_saxenda_list[[i]] <- dat
  
  print(paste(i, "of", length(trp_lst), "done"))
}

glp1_for_saxenda_users <- bind_rows(glp1_saxenda_list)

#Join product name
glp1_for_saxenda_users <- glp1_for_saxenda_users %>% left_join(glp1_diabetes_codes, by = "product_code")

#check total number of unique ids in the other glp1 medication users
length(unique(glp1_for_saxenda_users$id))


#Save for future reference
saveRDS(glp1_for_saxenda_users, "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/glp1_for_saxenda_users.rds")

#check unique product names.

unique(glp1_for_saxenda_users$ProductName)

#extract saxenda users id not found in glp1 for saxenda

saxenda_not_in_glp1 <- saxenda_ids[!saxenda_ids %in% glp1_for_saxenda_users$id]
saxenda_not_in_glp1_df <- data.frame(id = saxenda_not_in_glp1)

length(unique(glp1_for_saxenda_users$id))
length(saxenda_ids)

#Save for future reference
saveRDS(saxenda_not_in_glp1_df, "Z:/RPLATT/NKASIOBI/Transportability-Methods/1_Data/saxenda_not_in_glp1.rds")

#Recreate T2D cohort based on drug use

Final_cohort_filtered <- Final_cohort %>%
  filter(!id %in% saxenda_not_in_glp1)

#save the data
saveRDS(Final_cohort_updated , file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/Final_T2D_cohort2.rds")

#Update index date for the T2D cohort
glp1_first_rx <- glp1_for_saxenda_users %>%
  arrange(id, date) %>%          # sort
  group_by(id) %>%               # group by patient
  slice_min(order_by = date, n = 1) %>%   # keep earliest date
  ungroup()


# Count number of times each ID appears
dup_check <- table(glp1_first_rx2$id)

# How many IDs appear more than once?
sum(dup_check > 1)


# Keep only the first row per ID in the RX data
glp1_first_rx_clean <- glp1_first_rx %>%
  arrange(id, date) %>%         # optional: sort by date so "first" is earliest
  group_by(id) %>%
  slice(1) %>%                  # keep the first row per group
  ungroup()

# rename date column 
glp1_first_rx2 <- glp1_first_rx_clean %>%
  select(id, min_glp1_date = date)



# Update index date only for Treatment = GLP1
Final_cohort_updated <- Final_cohort_filtered %>%
  left_join(glp1_first_rx2, by = "id") %>%
  mutate(
    index_date = case_when(
      # Rule 3: if user is GLP1 and has a minimum GLP1 RX date
      Treatment == "GLP1" & !is.na(min_glp1_date) ~ min_glp1_date,
      
      # Otherwise keep the original index date
      TRUE ~ index_date
    )
  ) %>%
  select(-min_glp1_date)


sum(Final_cohort_updated$index_date != Final_cohort_filtered$index_date)
sum(is.na(Final_cohort_updated$index_date))


glp1_first_rx_clean2 <- glp1_first_rx_clean %>%
  left_join(Final_cohort_filtered %>% select(id, Treatment), by = "id")
table(glp1_first_rx_clean2$Treatment)



# Recreate the population in the restricted cohort based on the updated index date
Final_cohort_updated <- Final_cohort_updated %>%
  mutate(
    Index_year = as.numeric(format(index_date, "%Y")),   # extract year from updated index_date
    Population = case_when(
      Index_year >= 2006 & Index_year <= 2012 ~ "A",
      Index_year >= 2013 & Index_year <= 2017 ~ "B",
      Index_year >= 2018 & Index_year <= 2023 ~ "C",
      TRUE ~ NA_character_
    )
  )

#save the data
saveRDS(Final_cohort_updated , file = "Z:/RPLATT/NKASIOBI/Transportability-Methods/Final_T2D_cohort2.rds")

