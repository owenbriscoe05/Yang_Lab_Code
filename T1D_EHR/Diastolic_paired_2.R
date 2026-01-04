## EXAMPLE OF CONFOUNDING ELIMINATION


library(dplyr)
library(lmerTest)
library(data.table)

# desired number of patient datapoints, used line 114
num_measurement <- 1
# setwd("/u/project/xyang123/rainyliu/EHR_OneFlorida_V1/")
saving_dir = "/u/project/xyang123/obriscoe/T1D_EHR/OneFlorida/V1/mixed_paired/result_files"

T1D_medication_with_info <- read.table("/u/project/xyang123/rainyliu/EHR_OneFlorida_V1/intermediate_data/T1D_raw_data/T1D_meds_prescribing_info_processed.txt", header = TRUE) ## EDITED

# Druglist of most widespread BP drugs
BP_drug_list <- c("CHLORTHALIDONE", "CHLOROTHIAZIDE", "HYDROCHLOROTHIAZIDE", "INDAPAMIDE", "METOLAZONE", "AMLODIPINE",
                  "DILTIAZEM", "FELODIPINE", "ISRADIPINE", "NICARDIPINE", "NIFEDIPINE", "NISOLDIPINE", "VERAPAMIL",
                  "BENAZEPRIL", "CAPTOPRIL", "ENALAPRIL", "FOSINOPRIL", "LISINOPRIL", "MOEXIPRIL", "PERINDOPRIL", "QUINAPRIL",
                  "RAMIPRIL", "TRANDOLAPRIL", "CANDESARTAN", "LOSARTAN", "IRBESARTAN", "OLMESARTAN", "TELMISARTAN", "VALSARTAN",
                  "ACEBUTOLOL", "ATENOLOL", "BETAXOLOL", "BISOPROLOL", "METOPROLOL SUCCINATE", "NADOLOL", "PINDOLOL", "PROPRANOLOL",
                  "SOTALOL", "TIMOLOL", "DOXAZOSIN", "PRAZOSIN", "TERAZOSIN", "CARVEDILOL", "LABETALOL", "BUMETANIDE", "FUROSEMIDE",
                  "AMILORIDE", "TRIAMTERENE", "HYDRALAZINE")
BP_drug_patients <- T1D_medication_with_info[T1D_medication_with_info$PROCESSED_MED_NAME %in% BP_drug_list, ]
# DON'T want patients taking BP drugs, to avoid confoundment
T1D_medication_with_info <- T1D_medication_with_info[!(T1D_medication_with_info$ID %in% BP_drug_patients$ID), ]

# length of code run was too long without splitting data
mednames <- unique(T1D_medication_with_info$PROCESSED_MED_NAME)
set.seed(122)
mednames <- sample(mednames)
medgroups <- split(mednames, cut(seq_along(mednames), 2, labels = FALSE))
chunks <- lapply(medgroups, function(names_subset) {
  T1D_medication_with_info[T1D_medication_with_info$PROCESSED_MED_NAME %in% names_subset, ]
})

# change from 1 to 2 after first run
T1D_medication_with_info <- bind_rows(chunks[2])

# read in preprocessed data
T1D_DIASTOLIC <- read.table("/u/home/o/obriscoe/project-xyang123/T1D_EHR/OneFlorida/V1/T1D_BP_V1.txt", header = TRUE)
T1D_DIASTOLIC$ENCOUNTERID <- NULL
T1D_DIASTOLIC$VITALID <- NULL
T1D_DIASTOLIC$ORIGINAL_BMI <- NULL
T1D_DIASTOLIC <- unique(T1D_DIASTOLIC)
# extreme BP values are likely human error
T1D_DIASTOLIC <- subset(T1D_DIASTOLIC, ! is.na(SYSTOLIC) & ! is.na(DIASTOLIC))
T1D_DIASTOLIC <- subset(T1D_DIASTOLIC, DIASTOLIC >= 40 & DIASTOLIC <= 120)
T1D_DIASTOLIC <- subset(T1D_DIASTOLIC, SYSTOLIC >= 80 & SYSTOLIC <= 200)
T1D_DIASTOLIC <- subset(T1D_DIASTOLIC, DIASTOLIC < SYSTOLIC)

# average patient's BP for multiple same-day measurements
result <- aggregate(T1D_DIASTOLIC[, 3:4],
                    by = list(ID = T1D_DIASTOLIC[,1],
                              MEASURE_DATE_OFFSET = T1D_DIASTOLIC[,2],
                              MEASURE_DATE_OFFSET_RELATIVE = T1D_DIASTOLIC[,5]),
                    FUN = mean)

T1D_DIASTOLIC <- result

T1D_medication <- T1D_medication_with_info

# collapse into drug exposure window
T1D_medication_summary <- T1D_medication %>%
  group_by(ID, PROCESSED_MED_NAME) %>%
  summarise(
    Earliest_Start_Date = min(START_DATE_OFFSET_RELATIVE, na.rm = TRUE),
    Latest_End_Date = if (all(is.na(START_DATE_OFFSET_RELATIVE)) && all(is.na(END_DATE_OFFSET_RELATIVE))) NA else max(START_DATE_OFFSET_RELATIVE, END_DATE_OFFSET_RELATIVE, na.rm = TRUE),
    .groups = 'drop'
  ) %>%
  filter(! is.na(Latest_End_Date))
T1D_medication_summary <- T1D_medication_summary[T1D_medication_summary$Latest_End_Date - T1D_medication_summary$Earliest_Start_Date > 30,]

# Form a data frame with hba1c level before and after drug
T1D_drug_time <- data.frame(PROCESSED_MED_NAME = character(0), 
                            ID = character(0), 
                            timepoint = character(0),
                            result = numeric(0))
colnames(T1D_drug_time) <- c('PROCESSED_MED_NAME','ID', 'timepoint', 'result')

system.time({
  # Convert to data.table
  meds <- as.data.table(T1D_medication_summary)
  DIA <- as.data.table(T1D_DIASTOLIC)
  
  # Set keys for fast joining
  setkey(meds, ID)
  setkey(DIA, ID)
  
  # Initialize result list
  all_drug_time <- list()
  
  # Loop over all unique drugs
  for (drug_name in unique(meds$PROCESSED_MED_NAME)) {
    cat("Processing:", drug_name, "\n")
    
    # Filter to the drug
    meds_drug <- meds[PROCESSED_MED_NAME == drug_name]
    
    # Join once
    DIA_joined <- DIA[meds_drug, nomatch = 0, allow.cartesian = TRUE]
    
    # Skip if no lab records
    if (nrow(DIA_joined) == 0) next
    
    # Compute time windows
    DIA_joined[, before := MEASURE_DATE_OFFSET_RELATIVE < Earliest_Start_Date &
                 MEASURE_DATE_OFFSET_RELATIVE > (Earliest_Start_Date - 90)]
    DIA_joined[, after := MEASURE_DATE_OFFSET_RELATIVE > Latest_End_Date &
                 MEASURE_DATE_OFFSET_RELATIVE < (Latest_End_Date + 90)]
    
    # Count measurements
    DIA_joined[, count_before := sum(before), by = ID]
    DIA_joined[, count_after := sum(after), by = ID]
    
    # Filter patients with enough measurements
    valid_patients <- DIA_joined[count_before >= num_measurement & count_after >= num_measurement, unique(ID)]
    
    # Skip if no valid patients
    if (length(valid_patients) == 0) next
    
    # Filter again to just valid patients
    valid_data <- DIA_joined[ID %in% valid_patients]
    
    # Collect results
    drug_time <- valid_data[
      before == TRUE | after == TRUE,
      .(drug = drug_name,
        patient = ID,
        timepoint = ifelse(before, "0", "1"),
        result = DIASTOLIC)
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


write.csv(drug_time, "/u/project/xyang123/obriscoe/T1D_EHR/OneFlorida/V1/mixed_paired/result_files/T1D_DIASTOLIC_drug_time_90_day_90_day_1_measurements_no_confound_2.csv") # change to better naming system



################################################################################
####################### run paired t-test ######################################
################################################################################



paired_t_Result <- data.frame(PROCESSED_MED_NAME = character(0), beta = numeric(0),
                              p_value = numeric(0), p_adj = numeric(0),
                              num_on_drug = numeric(0), lower = numeric(0), upper=numeric(0))

for (drug in unique(drug_time$PROCESSED_MED_NAME)) {
  print(drug)
  T1D_DIA_drug_time <- drug_time[drug_time$PROCESSED_MED_NAME == drug,]
  if (length(unique(T1D_DIA_drug_time$ID)) >= 2){
    model <- lmer(result ~ timepoint + (1 | ID), data = T1D_DIA_drug_time)
    coefficient <- summary(model)$coefficients
    beta <- coefficient["timepoint","Estimate"]
    p.val <- coefficient["timepoint","Pr(>|t|)"]
    se <- coefficient["timepoint", "Std. Error"]
    num_on_drug <- length(unique(T1D_DIA_drug_time$ID))
    
    lower <- beta - 1.96*se
    upper <- beta + 1.96*se
    
    summary <- setNames(c(drug, beta, p.val, 1, num_on_drug, lower, upper),
                        c('PROCESSED_MED_NAME', 'beta', 'p_value', 'p_adj', "num_on_drug", 'lower', 'upper' ))
    paired_t_Result <- rbind(paired_t_Result, summary)
  }
}

colnames(paired_t_Result) <- c('epic_medication_name_general', 'beta', 'p_value', 'p_adj', "num_on_drug", 'lower', 'upper')
paired_t_Result$num_on_drug <- as.numeric(paired_t_Result$num_on_drug)
paired_t_Result$p_value <- as.numeric(paired_t_Result$p_value)
paired_t_Result$beta <- as.numeric(paired_t_Result$beta)
paired_t_Result$p_adj <- p.adjust(paired_t_Result$p_value, method = 'bonferroni')
paired_t_Result$lower <- as.numeric(paired_t_Result$lower)
paired_t_Result$upper <- as.numeric(paired_t_Result$upper)

write.table(paired_t_Result, paste0("/u/project/xyang123/obriscoe/T1D_EHR/OneFlorida/V1/mixed_paired/result_files/T1D_linear_mixed_DIASTOLIC_paired_t_V1_no_confound", num_measurement, "_measurements_2.txt"), row.names = FALSE, 
            quote = TRUE, sep = "\t")
print("done")
                      sep = "\t")
paired_t_Result <- subset(paired_t_Result, beta < 0)
paired_t_Result <- subset(paired_t_Result, p_value < 0.05)
paired_t_Result <- subset(paired_t_Result, num_on_drug > 10)

write.table(paired_t_Result, paste0("/u/project/xyang123/obriscoe/T1D_EHR/OneFlorida/V1/mixed_paired/result_files/DIASTOLIC_sig_paired_V1_no_confound_measurements_2.txt"), row.names = FALSE, 
            quote = TRUE, sep = "\t")
