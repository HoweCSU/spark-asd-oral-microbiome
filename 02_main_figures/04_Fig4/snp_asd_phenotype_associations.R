# ============================
# SNP-phenotype association analysis
# Input handling:
# 1) Detect and encode sex_male from sex, Sex, or gender.
# 2) Log the reason for skipping each SNP file.
# 3) Convert continuous and binary phenotypes to numeric values.
# ============================

suppressPackageStartupMessages({
  library(dplyr)
})

# --- Paths ---
snp_folder <- "inputs/validation_snp_66"
phenotype_file <- "inputs/spark_scales_milestones_comorbidity.csv"
output_folder <- "outputs/phenotype_validation"

if (!dir.exists(output_folder)) {
  dir.create(output_folder, recursive = TRUE)
}

# ---------------------------
# Phenotype definitions
# ---------------------------
continuous_phenotypes <- c(
  "SCQ_total", "SCQ_communication", "SCQ_interaction", "SCQ_stereotyped",
  "RBSR_total", "RBSR_stereotyped", "RBSR_injurious", "RBSR_compulsive",
  "RBSR_ritualistic", "RBSR_sameness", "RBSR_restricted",
  "DCDQ_total", "DCDQ_movement", "DCDQ_handwriting", "DCDQ_coordination",
  "Adaptive_behavior",
  "Smiling", "Sitting_upright", "Crawling", "Walking",
  "Spoon_feeding_self", "Speaking_first_word", "Speaking_with_combined_word",
  "Speaking_first_phrase", "Attaining_bladder_control", "Attaining_bowel_control"
)

binary_phenotypes <- c(
  "ADHD", "Conduct_disorder", "Intermittent_explosive_disorder",
  "Oppositional_defiant_disorder", "Anxiety_disorder", "Bipolar_disorder",
  "Major_depressive_disorder", "DMDD", "Hoarding_disorder",
  "Obsessive_compulsive_disorder", "Separation_anxiety_disorder",
  "Social_anxiety_disorder", "Schizophrenia", "Sleep_disorder", "Mutism",
  "Social_communication_disorder", "Eating_disorder", "Encopresis", "Enuresis",
  "Tourette_Syndrome", "Epilepsy", "Intellectual_disability", "Language_disorder",
  "Learning_disability", "DCD", "Speech_sound_disorder", "Hearing_loss.Deafness",
  "Strabismus", "Feeding_problems"
)

# ---------------------------
# Helpers
# ---------------------------
safe_numeric <- function(x) suppressWarnings(as.numeric(as.character(x)))

build_sex_male <- function(df) {
  # Use an existing sex_male column first
  if ("sex_male" %in% names(df)) {
    x <- tolower(trimws(as.character(df$sex_male)))
    out <- ifelse(x %in% c("1", "male", "m", "true", "yes"), "Male",
                  ifelse(x %in% c("0", "female", "f", "false", "no"), "Female", NA))
    return(factor(out))
  }
  
  # Otherwise look for a sex or gender column
  cand <- intersect(c("sex", "Sex", "SEX", "gender", "Gender"), names(df))
  if (length(cand) > 0) {
    x <- tolower(trimws(as.character(df[[cand[1]]])))
    out <- ifelse(x %in% c("male", "m", "1", "true", "yes"), "Male",
                  ifelse(x %in% c("female", "f", "0", "false", "no"), "Female", NA))
    return(factor(out))
  }
  
  # Return missing values if no sex column is available
  return(factor(rep(NA, nrow(df))))
}

read_snp_file <- function(snp_file) {
  snp_data <- tryCatch({
    read.table(
      snp_file, header = TRUE, sep = "\t",
      stringsAsFactors = FALSE, check.names = FALSE,
      quote = "", fill = TRUE
    )
  }, error = function(e) NULL)
  
  if (is.null(snp_data) || nrow(snp_data) == 0) return(NULL)
  
  names(snp_data) <- trimws(names(snp_data))
  
  # Standardize the ID column
  possible_id_names <- c("spid", "SampleID", "Sample")
  found_id <- intersect(possible_id_names, names(snp_data))
  if (length(found_id) > 0) {
    names(snp_data)[names(snp_data) == found_id[1]] <- "spid"
  } else {
    names(snp_data)[1] <- "spid"
  }
  snp_data$spid <- trimws(as.character(snp_data$spid))
  
  # Detect the MAF column, preferring exact matches
  if ("MAF" %in% names(snp_data)) {
    names(snp_data)[names(snp_data) == "MAF"] <- "MAF_current"
  } else {
    maf_idx <- grep("^MAF", names(snp_data))
    if (length(maf_idx) > 0) {
      names(snp_data)[maf_idx[1]] <- "MAF_current"
    } else {
      # Fall back to AF or FREQ if MAF is unavailable
      alt <- grep("AF|FREQ", names(snp_data), ignore.case = TRUE, value = TRUE)
      if (length(alt) > 0) {
        names(snp_data)[names(snp_data) == alt[1]] <- "MAF_current"
      } else {
        return(NULL)
      }
    }
  }
  
  snp_data$MAF_current <- safe_numeric(snp_data$MAF_current)
  return(snp_data)
}

# ---------------------------
# Read and preprocess phenotypes
# ---------------------------
phenotype_data <- read.csv(phenotype_file, stringsAsFactors = FALSE, check.names = FALSE)
if ("spid" %in% names(phenotype_data)) {
  phenotype_data$spid <- trimws(as.character(phenotype_data$spid))
}

# Convert continuous phenotypes to numeric values
for (ph in continuous_phenotypes) {
  if (ph %in% names(phenotype_data)) phenotype_data[[ph]] <- safe_numeric(phenotype_data[[ph]])
}

# Convert binary phenotypes to numeric values
for (ph in binary_phenotypes) {
  if (ph %in% names(phenotype_data)) phenotype_data[[ph]] <- safe_numeric(phenotype_data[[ph]])
}

# ---------------------------
# Association model
# ---------------------------
perform_detailed_association_analysis <- function(snp_file, phenotype_data) {
  snp_id <- gsub("\\.txt$", "", basename(snp_file))
  
  snp_data <- read_snp_file(snp_file)
  if (is.null(snp_data)) {
    return(list(
      results = NULL,
      log = data.frame(SNP = snp_id, status = "skip", reason = "read_snp_failed_or_no_MAF")
    ))
  }
  
  merged_data <- merge(snp_data, phenotype_data, by = "spid", all = FALSE)
  if (nrow(merged_data) < 10) {
    return(list(
      results = NULL,
      log = data.frame(SNP = snp_id, status = "skip", reason = "merged_n_lt_10")
    ))
  }
  
  merged_data$MAF_current <- safe_numeric(merged_data$MAF_current)
  merged_data$sex_male <- build_sex_male(merged_data)
  
  # Require two sex levels and variation in MAF
  if (sum(!is.na(merged_data$sex_male)) < 10 || length(unique(na.omit(merged_data$sex_male))) < 2) {
    return(list(
      results = NULL,
      log = data.frame(SNP = snp_id, status = "skip", reason = "sex_unavailable_or_single_level")
    ))
  }
  if (length(unique(na.omit(merged_data$MAF_current))) < 2) {
    return(list(
      results = NULL,
      log = data.frame(SNP = snp_id, status = "skip", reason = "MAF_no_variation")
    ))
  }
  
  formula_base <- "MAF_current + sex_male"
  results <- data.frame()
  
  # Continuous phenotypes: linear regression
  for (pheno in continuous_phenotypes) {
    if (!(pheno %in% names(merged_data))) next
    sub_data <- na.omit(merged_data[, c(pheno, "MAF_current", "sex_male")])
    sub_data[[pheno]] <- safe_numeric(sub_data[[pheno]])
    sub_data <- sub_data[!is.na(sub_data[[pheno]]), ]
    
    if (nrow(sub_data) < 10) next
    if (length(unique(sub_data[[pheno]])) < 2) next
    
    sub_data[[pheno]] <- as.numeric(scale(sub_data[[pheno]]))
    model <- tryCatch(
      lm(as.formula(paste(pheno, "~", formula_base)), data = sub_data),
      error = function(e) NULL
    )
    if (is.null(model)) next
    
    coef_s <- summary(model)$coefficients
    if (!("MAF_current" %in% rownames(coef_s))) next
    
    results <- rbind(results, data.frame(
      Phenotype = pheno,
      Coef = coef_s["MAF_current", 1],
      Beta_OR = coef_s["MAF_current", 1],
      P_value = coef_s["MAF_current", 4],
      Model_type = "Linear",
      N_samples = nrow(sub_data),
      SNP = snp_id,
      MAF = mean(sub_data$MAF_current, na.rm = TRUE)
    ))
  }
  
  # Binary phenotypes: logistic regression
  for (pheno in binary_phenotypes) {
    if (!(pheno %in% names(merged_data))) next
    sub_data <- na.omit(merged_data[, c(pheno, "MAF_current", "sex_male")])
    sub_data[[pheno]] <- safe_numeric(sub_data[[pheno]])
    sub_data <- sub_data[sub_data[[pheno]] %in% c(0, 1), ]
    
    if (nrow(sub_data) < 10) next
    if (length(unique(sub_data[[pheno]])) != 2) next
    if (min(table(sub_data[[pheno]])) < 3) next
    
    model <- tryCatch(
      glm(as.formula(paste(pheno, "~", formula_base)),
          family = binomial, data = sub_data),
      error = function(e) NULL
    )
    if (is.null(model)) next
    
    coef_s <- summary(model)$coefficients
    if (!("MAF_current" %in% rownames(coef_s))) next
    
    results <- rbind(results, data.frame(
      Phenotype = pheno,
      Coef = coef_s["MAF_current", 1],
      Beta_OR = exp(coef_s["MAF_current", 1]),
      P_value = coef_s["MAF_current", 4],
      Model_type = "Logistic",
      N_samples = nrow(sub_data),
      SNP = snp_id,
      MAF = mean(sub_data$MAF_current, na.rm = TRUE)
    ))
  }
  
  if (nrow(results) == 0) {
    return(list(
      results = NULL,
      log = data.frame(SNP = snp_id, status = "skip", reason = "no_valid_model_after_filters")
    ))
  }
  
  return(list(
    results = results,
    log = data.frame(SNP = snp_id, status = "ok", reason = "has_results")
  ))
}

# ---------------------------
# Fit models across SNP files
# ---------------------------
snp_files <- list.files(snp_folder, pattern = "\\.txt$", full.names = TRUE)
if (length(snp_files) == 0) stop("No SNP files found in snp_folder.")

all_results <- data.frame()
all_logs <- data.frame()

for (i in seq_along(snp_files)) {
  cat("Processing:", i, "/", length(snp_files), "\n")
  out <- perform_detailed_association_analysis(snp_files[i], phenotype_data)
  
  if (!is.null(out$results) && nrow(out$results) > 0) {
    all_results <- rbind(all_results, out$results)
  }
  if (!is.null(out$log) && nrow(out$log) > 0) {
    all_logs <- rbind(all_logs, out$log)
  }
}

# Write the log even if no results are available
write.csv(all_logs,
          file.path(output_folder, "run_qc_log.csv"),
          row.names = FALSE)

# ---------------------------
# Apply multiple-testing correction and export results
# ---------------------------
if (nrow(all_results) > 0) {
  all_results <- all_results[order(all_results$P_value), ]
  all_results$P_fdr_per_phenotype <- NA
  
  for (pheno in unique(all_results$Phenotype)) {
    idx <- which(all_results$Phenotype == pheno)
    all_results$P_fdr_per_phenotype[idx] <- p.adjust(all_results$P_value[idx], method = "BH")
  }
  
  all_results$P_fdr_overall <- p.adjust(all_results$P_value, method = "BH")
  
  write.csv(all_results,
            file.path(output_folder, "all_results.csv"),
            row.names = FALSE)
  
  cat("Wrote all_results.csv and run_qc_log.csv.\n")
} else {
  cat("No results were available. See run_qc_log.csv for the reasons.\n")
}

