
library(dplyr)
library(lmerTest)
library(data.table)

# raw data stored in labmates' folder
setwd("/u/project/xyang123/rainyliu/EHR_OneFlorida_V1/")
# required number of datapoints for a patient, used line 82
num_measurement <- 1
saving_dir = "/u/home/o/obriscoe/project-xyang123/T1D_EHR/OneFlorida/V1/mixed_paired/result_files/"

# read in data
T1D_info <- read.table('./intermediate_data/T1D_raw_data/T1D_lab_hba1c_info_avg.txt', header = TRUE)
T1D_medication <- read.table("./intermediate_data/T1D_raw_data/T1D_meds_prescribing_info_processed.txt", header = TRUE)

T1D_patients <- T1D_info$ID

# read in preprocessed BMI data
T1D_BMI <- read.table("/u/home/o/obriscoe/project-xyang123/T1D_EHR/OneFlorida/V1/T1D_BMI_V1.txt", header = TRUE)
T1D_BMI <- T1D_BMI[T1D_BMI$ID %in% T1D_patients, ]

# simple reductions for clarity; BMI below 10 or above 50 is indicative of outlying data
T1D_BMI$VITALID <- NULL
T1D_BMI$ENCOUNTERID <- NULL
T1D_BMI <- unique(T1D_BMI)
T1D_BMI <- subset(T1D_BMI, ORIGINAL_BMI >= 10 & ORIGINAL_BMI <=50)

# create framework for med data
T1D_medication_summary <- T1D_medication %>%
  group_by(ID, PROCESSED_MED_NAME) %>%
  summarise(
    Earliest_Start_Date = min(START_DATE_OFFSET_RELATIVE, na.rm = TRUE),
    Latest_End_Date = if (all(is.na(START_DATE_OFFSET_RELATIVE)) && all(is.na(END_DATE_OFFSET_RELATIVE))) NA else max(START_DATE_OFFSET_RELATIVE, END_DATE_OFFSET_RELATIVE, na.rm = TRUE),
    .groups = 'drop'
  ) %>%
  filter(! is.na(Latest_End_Date))
T1D_medication_summary <- T1D_medication_summary[T1D_medication_summary$Latest_End_Date - T1D_medication_summary$Earliest_Start_Date > 30,]

# Form a data frame with hba1c level before and after drug use
T1D_drug_time <- data.frame(PROCESSED_MED_NAME = character(0),
                            ID = character(0), 
                            timepoint = character(0),
                            result = numeric(0))
colnames(T1D_drug_time) <- c('PROCESSED_MED_NAME','ID', 'timepoint', 'result')

system.time({
  # Convert to data.table
  meds <- as.data.table(T1D_medication_summary)
  BMI <- as.data.table(T1D_BMI)
  
  # Set keys for fast joining
  setkey(meds, ID)
  setkey(BMI, ID)
  
  # Initialize result list
  all_drug_time <- list()
  
  # Loop over all unique drugs
  for (drug_name in unique(meds$PROCESSED_MED_NAME)) {
    cat("Processing:", drug_name, "\n")
    
    # Filter to the drug
    meds_drug <- meds[PROCESSED_MED_NAME == drug_name]
    
    # Join once
    BMI_joined <- BMI[meds_drug, nomatch = 0, allow.cartesian = TRUE]
    
    # Skip if no lab records
    if (nrow(BMI_joined) == 0) next
    
    # Compute time windows
    BMI_joined[, before := MEASURE_DATE_OFFSET_RELATIVE < Earliest_Start_Date &
                  MEASURE_DATE_OFFSET_RELATIVE > (Earliest_Start_Date - 90)]
    BMI_joined[, after := MEASURE_DATE_OFFSET_RELATIVE > Latest_End_Date &
                  MEASURE_DATE_OFFSET_RELATIVE < (Latest_End_Date + 90)]
    
    # Count measurements
    BMI_joined[, count_before := sum(before), by = ID]
    BMI_joined[, count_after := sum(after), by = ID]
    
    # Filter patients with enough measurements
    valid_patients <- BMI_joined[count_before >= num_measurement & count_after >= num_measurement, unique(ID)]
    
    # Skip if no valid patients
    if (length(valid_patients) == 0) next
    
    # Filter again to just valid patients
    valid_data <- BMI_joined[ID %in% valid_patients]
    
    # Collect results
    drug_time <- valid_data[
      before == TRUE | after == TRUE,
     .(drug = drug_name,
       patient = ID,
        timepoint = ifelse(before, "0", "1"),
        result = ORIGINAL_BMI)
    ]
    
    
    # Store to list
    all_drug_time[[drug_name]] <- drug_time
  }
  
  # Combine all into one data.table
  drug_time <- rbindlist(all_drug_time, use.names = TRUE, fill = TRUE)
  
  # Convert to data.frame if needed
  drug_time <- as.data.frame(drug_time)
})


colnames(drug_time) <- c('PROCESSED_MED_NAME','ID', 'timepoint', 'result')
drug_time$result <- as.numeric(drug_time$result)
drug_time$timepoint <- as.numeric(drug_time$timepoint)


write.csv(drug_time, "/u/project/xyang123/obriscoe/T1D_EHR/OneFlorida/V1/mixed_paired/result_files/BMI_drug_time_30_day_measurements.csv")



################################################################################
####################### run paired t-test ######################################
################################################################################


T1D_drug_time <- read.csv("/u/project/xyang123/obriscoe/T1D_EHR/OneFlorida/V1/mixed_paired/result_files/BMI_drug_time_30_day_measurements.csv", row.names=1)

paired_t_Result <- data.frame(PROCESSED_MED_NAME = character(0), beta = numeric(0),
                              p_value = numeric(0), p_adj = numeric(0),
                              num_on_drug = numeric(0), lower = numeric(0), upper=numeric(0))

for (drug in unique(T1D_drug_time$PROCESSED_MED_NAME)) {
  print(drug)
  T1D_BMI_drug_time <- T1D_drug_time[T1D_drug_time$PROCESSED_MED_NAME == drug,]
  if (length(unique(T1D_BMI_drug_time$ID)) >= 2){
    model <- lmer(result ~ timepoint + (1 | ID), data = T1D_BMI_drug_time)
    coefficient <- summary(model)$coefficients
    beta <- coefficient["timepoint","Estimate"]
    p.val <- coefficient["timepoint","Pr(>|t|)"]
    se <- coefficient["timepoint", "Std. Error"]
    num_on_drug <- length(unique(T1D_BMI_drug_time$ID))
    
    lower <- beta - 1.96*se
    upper <- beta + 1.96*se
    
    summary <- setNames(c(drug, beta, p.val, 1, num_on_drug, lower, upper),
                        c('PROCESSED_MED_NAME', 'beta', 'p_value', 'p_adj', "num_on_drug", 'lower', 'upper' ))
    paired_t_Result <- rbind(paired_t_Result, summary)
  }
}

colnames(paired_t_Result) <- c('epic_medication_name_general', 'beta', 'p_value', 'p_adj', "num_on_drug", 'lower', 'upper' )
paired_t_Result$num_on_drug <- as.numeric(paired_t_Result$num_on_drug)
paired_t_Result$p_value <- as.numeric(paired_t_Result$p_value)
paired_t_Result$beta <- as.numeric(paired_t_Result$beta)
paired_t_Result$p_adj <- p.adjust(paired_t_Result$p_value, method = 'bonferroni')
paired_t_Result$lower <- as.numeric(paired_t_Result$lower)
paired_t_Result$upper <- as.numeric(paired_t_Result$upper)

write.table(paired_t_Result, paste0("/u/project/xyang123/obriscoe/T1D_EHR/OneFlorida/V1/mixed_paired/result_files/", num_measurement, "BMI_measurements.txt"), row.names = FALSE, 
            quote = TRUE, sep = "\t")
print("done")

paired_t_Result <- read.csv(paste0("/u/project/xyang123/obriscoe/T1D_EHR/OneFlorida/V1/mixed_paired/result_files/1BMI_measurements.txt"), 
                            sep = "\t")

# prefer drugs to lower BMI for this project
paired_t_Result <- subset(paired_t_Result, beta < 0)
paired_t_Result <- subset(paired_t_Result, p_value < 0.05)
paired_t_Result <- subset(paired_t_Result, num_on_drug > 10)

write.table(paired_t_Result, paste0("/u/project/xyang123/obriscoe/T1D_EHR/OneFlorida/V1/mixed_paired/result_files/BMI_sig_measurements.txt"), row.names = FALSE, 
            quote = TRUE, sep = "\t")
