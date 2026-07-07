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


# Intention to treat analysis (ITT) ---------------------------------------


Final_cohort <- read_rds("Z:/RPLATT/NKASIOBI/Transportability-Methods/Final_cohort.rds")

#clear R studio environment

gdata::keep(Final_cohort, sure = TRUE)

#Rename Exposure coded as type to Treatment

Final_cohort <- Final_cohort %>% 
  rename(Treatment = type)

Final_cohort <- Final_cohort %>% 
  rename(Dementia = Dementi)

#Update follow up time for those who do not experience outcome
Final_cohort <- Final_cohort %>%
  mutate(days_from_index = if_else(is.na(days_from_index), follow_up_days, days_from_index))

#Exclude MI column since its all 0
Final_cohort<- Final_cohort <- Final_cohort %>%
  select(- MI)
names(Final_cohort)
