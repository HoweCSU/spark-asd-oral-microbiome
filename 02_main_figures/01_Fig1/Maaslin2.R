# Load required packages
library(Maaslin2)
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggrepel)
library(pheatmap)

# ================= 1. Load and preprocess inputs =================

sample_info_path <- Sys.getenv("MAASLIN2_METADATA_FILE", "inputs/spark_validation_metadata.tsv")
abundance_path <- Sys.getenv("MAASLIN2_ABUNDANCE_FILE", "inputs/validation_abundance_116.tsv")

sample_info <- read.table(
  sample_info_path,
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

abundance_data <- read.table(
  abundance_path,
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

cat("Sample metadata dimensions:", dim(sample_info), "\n")
cat("Abundance data dimensions:", dim(abundance_data), "\n")

status <- toupper(trimws(as.character(sample_info$asd)))
stopifnot(!anyDuplicated(sample_info$spid),
          all(is.na(status) | status %in% c("TRUE", "FALSE", "1", "0", "ASD", "NON-ASD")))
sample_info$asd <- ifelse(is.na(status), NA, status %in% c("TRUE", "1", "ASD"))
sample_info <- sample_info %>%
  select(spid, asd, sex, age_at_registration_years) %>%
  rename(
    Sample = spid,
    ASD_status = asd,
    Sex = sex,
    Age = age_at_registration_years
  ) %>%
  mutate(
    ASD_status = factor(ASD_status, levels = c(FALSE, TRUE), labels = c("non-ASD", "ASD")),
    Sex = factor(Sex, levels = c("Male", "Female")),
    Age = as.numeric(Age)
  ) %>%
  filter(!is.na(Sample), !is.na(ASD_status), !is.na(Sex), !is.na(Age))

cat("\nASD status distribution:\n")
print(table(sample_info$ASD_status))

cat("\nSex distribution:\n")
print(table(sample_info$Sex))

# ================= 2. Prepare MaAsLin2 inputs =================

species_col <- names(abundance_data)[tolower(names(abundance_data)) == "species"][1]

if (is.na(species_col)) {
  stop("The abundance file has no species column.")
}

rownames(abundance_data) <- abundance_data[[species_col]]
abundance_data[[species_col]] <- NULL

abundance_data[] <- lapply(abundance_data, function(x) as.numeric(as.character(x)))

cat("\nAll abundance columns are numeric:", all(sapply(abundance_data, is.numeric)), "\n")
cat("Missing abundance values:", sum(is.na(abundance_data)), "\n")
cat("Negative abundance values present:", any(as.matrix(abundance_data) < 0, na.rm = TRUE), "\n")

if (any(is.na(abundance_data))) {
  stop("The abundance matrix has missing values; check for nonnumeric entries.")
}

if (any(as.matrix(abundance_data) < 0, na.rm = TRUE)) {
  stop("The matrix contains negative values, which are incompatible with TSS normalization.")
}

abundance_matrix <- as.data.frame(t(abundance_data))

common_samples <- intersect(rownames(abundance_matrix), sample_info$Sample)
cat("\nSamples shared by both inputs:", length(common_samples), "\n")

sample_info <- sample_info %>%
  filter(Sample %in% common_samples)

rownames(sample_info) <- sample_info$Sample
sample_info$Sample <- NULL

abundance_matrix <- abundance_matrix[rownames(sample_info), , drop = FALSE]

cat("Aligned abundance matrix dimensions:", dim(abundance_matrix), "\n")
cat("Aligned sample metadata dimensions:", dim(sample_info), "\n")

# ================= 3. Fit the MaAsLin2 models =================

output_dir <- Sys.getenv("MAASLIN2_OUTPUT_DIR", "outputs/maaslin2_validation")
fig_dir <- file.path(output_dir, "Figures")

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

fit_data <- Maaslin2(
  input_data = abundance_matrix,
  input_metadata = sample_info,
  output = output_dir,
  fixed_effects = c("ASD_status", "Age", "Sex"),
  reference = c("ASD_status,non-ASD", "Sex,Male"),
  normalization = "TSS",
  transform = "LOG",
  analysis_method = "LM",
  max_significance = 0.05,
  correction = "BH",
  min_prevalence = 0,
  min_abundance = 0,
  plot_heatmap = TRUE,
  plot_scatter = FALSE,
  cores = 1
)

# ================= 4. Extract and organize results =================

write_results_tsv <- function(data, file) {
  numeric_columns <- vapply(data, is.double, logical(1))
  data[numeric_columns] <- lapply(data[numeric_columns], function(x) {
    text <- sprintf("%.17g", x)
    text[is.na(x)] <- NA_character_
    text
  })
  write.table(data, file = file, sep = "\t", quote = FALSE, row.names = FALSE)
}

# Serialize the fitted values directly, without a low-precision intermediate table.
results <- fit_data$results
if (!is.data.frame(results)) {
  stop("MaAsLin2 did not return an in-memory results table.")
}
write_results_tsv(results, file.path(output_dir, "all_results_full_precision.tsv"))

asd_results <- results %>%
  filter(metadata == "ASD_status") %>%
  arrange(qval)

if ("value" %in% names(asd_results)) {
  asd_results <- asd_results %>%
    filter(value == "ASD" | is.na(value) | value == "")
}

significant_species <- asd_results %>%
  filter(qval < 0.05) %>%
  arrange(qval)

cat("\nNumber of ASD status results:", nrow(asd_results), "\n")
cat("Species with significant associations (q < 0.05):", nrow(significant_species), "\n")

if (nrow(significant_species) > 0) {
  cat("\nTop 10 significant species:\n")
  print(significant_species[1:min(10, nrow(significant_species)), c("feature", "coef", "pval", "qval")])
}

# ================= 5. Plot the volcano plot =================

volcano_data <- asd_results %>%
  mutate(
    Maaslin2_coefficient = coef,
    log10qval = -log10(pmax(qval, .Machine$double.xmin)),
    Significance = case_when(
      qval < 0.05 & coef > 0 ~ "Positive",
      qval < 0.05 & coef < 0 ~ "Negative",
      TRUE ~ "Not significant"
    ),
    species = gsub("_", " ", feature)
  )

top_n <- 20

volcano_data <- volcano_data %>%
  mutate(
    Label = ifelse(
      rank(qval, ties.method = "first") <= top_n | abs(coef) > 1,
      species,
      ""
    )
  )

write_results_tsv(
  volcano_data,
  file = paste0(output_dir, "/ASD_volcano_data.tsv")
)

xmax <- max(abs(volcano_data$Maaslin2_coefficient), na.rm = TRUE) * 1.05

volcano_plot <- ggplot(volcano_data, aes(x = Maaslin2_coefficient, y = log10qval, color = Significance)) +
  geom_point(alpha = 0.85, size = 4.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black", linewidth = 0.6) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black", linewidth = 0.6) +
  geom_text_repel(
    aes(label = Label),
    size = 3.2,
    max.overlaps = 60,
    box.padding = 0.6,
    point.padding = 0.3,
    segment.color = "gray50",
    segment.size = 0.4,
    fontface = "bold",
    force = 2
  ) +
  scale_color_manual(
    values = c(
      "Positive" = "#E44D33",
      "Negative" = "#1F77B4",
      "Not significant" = "gray70"
    ),
    breaks = c("Positive", "Negative", "Not significant")
  ) +
  labs(
    x = expression(Log[2]~FC),
    y = expression(-Log[10]~q_val)
  ) +
  scale_x_continuous(limits = c(-xmax, xmax)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  theme_minimal(base_size = 13) +
  theme(
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.7),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text = element_text(size = 18, color = "black"),
    axis.title = element_text(size = 18, face = "bold"),
    axis.line = element_line(color = "black", linewidth = 0.5),
    legend.position = c(1, 1),
    legend.justification = c(1, 1),
    legend.title = element_blank(),
    legend.text = element_text(size = 14),
    legend.background = element_blank(),
    legend.key = element_blank()
  )

print(volcano_plot)

ggsave(
  paste0(fig_dir, "/Volcano_Plot_ASD_vs_non-ASD.pdf"),
  volcano_plot,
  width = 10,
  height = 10,
  dpi = 600
)

ggsave(
  paste0(fig_dir, "/Volcano_Plot_ASD_vs_non-ASD.png"),
  volcano_plot,
  width = 10,
  height = 10,
  dpi = 600
)

# ================= 6. Plot the Manhattan plot =================

manhattan_data <- asd_results %>%
  arrange(feature) %>%
  mutate(
    position = 1:n(),
    log10p = -log10(pmax(pval, .Machine$double.xmin)),
    Significance = ifelse(qval < 0.05, "Significant", "Not significant")
  )

manhattan_plot <- ggplot(manhattan_data, aes(x = position, y = log10p, color = Significance)) +
  geom_point(alpha = 0.7, size = 1.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red") +
  geom_hline(
    yintercept = -log10(0.05 / nrow(manhattan_data)),
    linetype = "dotted",
    color = "blue"
  ) +
  scale_color_manual(values = c("Significant" = "#E41A1C", "Not significant" = "gray70")) +
  labs(
    title = "Manhattan Plot: ASD vs non-ASD Microbial Differences",
    x = "Species (sorted alphabetically)",
    y = expression(-Log[10]~P-value)
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5)
  )

print(manhattan_plot)

ggsave(
  paste0(output_dir, "/Manhattan_Plot_ASD_vs_non-ASD.pdf"),
  manhattan_plot,
  width = 12,
  height = 6
)

# ================= 7. Plot effect sizes =================

if (nrow(significant_species) > 0) {
  top_species <- significant_species %>%
    arrange(desc(abs(coef))) %>%
    head(20)
  
  effect_plot <- ggplot(
    top_species,
    aes(
      x = reorder(gsub("_", " ", feature), coef),
      y = coef,
      fill = ifelse(coef > 0, "Up in ASD", "Down in ASD")
    )
  ) +
    geom_bar(stat = "identity") +
    coord_flip() +
    scale_fill_manual(values = c("Up in ASD" = "#E41A1C", "Down in ASD" = "#377EB8")) +
    labs(
      title = "Top 20 Differentially Abundant Species",
      x = "Species",
      y = "MaAsLin2 coefficient",
      fill = "Direction"
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
      axis.text.y = element_text(size = 10),
      legend.position = "right"
    )
  
  print(effect_plot)
  
  ggsave(
    paste0(output_dir, "/Effect_Size_Barplot.pdf"),
    effect_plot,
    width = 12,
    height = 8
  )
}

# ================= 8. Plot the heatmap =================

if (nrow(significant_species) > 0) {
  sig_features <- intersect(significant_species$feature, colnames(abundance_matrix))
  
  max_species_display <- 50
  
  if (length(sig_features) > max_species_display) {
    sig_features <- significant_species %>%
      filter(feature %in% sig_features) %>%
      arrange(desc(abs(coef))) %>%
      head(max_species_display) %>%
      pull(feature)
  }
  
  sig_abundance <- abundance_matrix[, sig_features, drop = FALSE]
  
  annotation_df <- data.frame(
    ASD = sample_info$ASD_status,
    Sex = sample_info$Sex,
    Age = sample_info$Age
  )
  rownames(annotation_df) <- rownames(sample_info)
  
  sig_abundance_scaled <- scale(sig_abundance)
  sig_abundance_scaled[is.na(sig_abundance_scaled)] <- 0
  
  heatmap_plot <- pheatmap(
    t(sig_abundance_scaled),
    annotation_col = annotation_df,
    show_colnames = FALSE,
    show_rownames = TRUE,
    fontsize_row = 8,
    main = "Heatmap of Significantly Different Species",
    color = colorRampPalette(c("blue", "white", "red"))(50),
    clustering_method = "complete",
    cutree_cols = 2,
    cutree_rows = 2
  )
  
  pdf(paste0(output_dir, "/Heatmap_Significant_Species.pdf"), width = 12, height = 10)
  print(heatmap_plot)
  dev.off()
}

# ================= 9. Save results =================

write_results_tsv(
  asd_results,
  paste0(output_dir, "/ASD_Differential_Analysis_Results.tsv")
)

if (nrow(significant_species) > 0) {
  write_results_tsv(
    significant_species,
    paste0(output_dir, "/Significant_ASD_Species.tsv")
  )
}

# ================= 10. Write the analysis report =================

filtered_species_count <- ncol(abundance_matrix) - length(unique(asd_results$feature))

report_text <- c(
  "ASD vs non-ASD Microbial Differential Analysis Report",
  "==============================================",
  paste("Analysis date:", Sys.Date()),
  paste("Total samples analyzed:", nrow(sample_info)),
  paste("ASD samples:", sum(sample_info$ASD_status == "ASD")),
  paste("non-ASD samples:", sum(sample_info$ASD_status == "non-ASD")),
  paste("Total species in input:", ncol(abundance_matrix)),
  paste("Species analyzed by MaAsLin2:", length(unique(asd_results$feature))),
  paste("Species filtered out by MaAsLin2:", filtered_species_count),
  paste("Significant species (q < 0.05):", nrow(significant_species)),
  "",
  "Covariates adjusted for: Age, Sex",
  "Multiple testing correction: Benjamini-Hochberg (BH)",
  "Reference group: non-ASD for ASD_status, Male for Sex",
  "",
  paste("Output directory:", output_dir)
)

writeLines(report_text, paste0(output_dir, "/Analysis_Report.txt"))

if (nrow(significant_species) > 0) {
  sig_summary <- significant_species %>%
    mutate(
      Direction = ifelse(coef > 0, "Increased in ASD", "Decreased in ASD"),
      Species = gsub("_", " ", feature)
    ) %>%
    select(Species, Direction, coef, pval, qval)
  
  write_results_tsv(
    sig_summary,
    paste0(output_dir, "/Significant_Species_Summary.tsv")
  )
  
  cat("\nAnalysis complete. Results saved to:", output_dir, "\n")
  cat("Species with significant associations:", nrow(significant_species), "\n")
  
  cat("\nTop 5 significant species:\n")
  print(significant_species[1:min(5, nrow(significant_species)), c("feature", "coef", "pval", "qval")])
} else {
  cat("\nAnalysis complete. No significant associations were found (q < 0.05).\n")
  cat("Results saved to:", output_dir, "\n")
}

# ================= 11. Format species names =================

format_species_name <- function(species_name) {
  species_name <- gsub("_", " ", species_name)
  species_name <- gsub("\\b([a-z])", "\\U\\1", species_name, perl = TRUE)
  species_name <- gsub("sp ", "sp. ", species_name)
  species_name <- gsub("Sp ", "Sp. ", species_name)
  return(species_name)
}

asd_results$formatted_feature <- sapply(asd_results$feature, format_species_name)

write_results_tsv(
  asd_results,
  paste0(output_dir, "/ASD_Differential_Analysis_Results_Formatted.tsv")
)

# ================= 12. Plot LDA-style effect sizes =================

if (nrow(significant_species) > 0) {
  lda_data <- significant_species %>%
    mutate(
      abs_coef = abs(coef),
      Direction = ifelse(coef > 0, "ASD", "non-ASD"),
      Species = gsub("_", " ", feature)
    ) %>%
    arrange(desc(abs_coef))
  
  top_lda <- lda_data %>% head(30)
  
  lda_plot <- ggplot(top_lda, aes(x = reorder(Species, abs_coef), y = abs_coef, fill = Direction)) +
    geom_bar(stat = "identity") +
    coord_flip() +
    scale_fill_manual(values = c("ASD" = "#E41A1C", "non-ASD" = "#377EB8")) +
    labs(
      title = "Top 30 Species with Largest Effect Sizes",
      x = "Species",
      y = "Absolute MaAsLin2 coefficient",
      fill = "Higher in"
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
      axis.text.y = element_text(size = 10),
      legend.position = "right"
    )
  
  print(lda_plot)
  
  ggsave(
    paste0(output_dir, "/LDA_Style_Barplot.pdf"),
    lda_plot,
    width = 12,
    height = 10
  )
}

# ================= 13. Diagnostics =================

cat("\n========== Diagnostics ==========\n")
cat("Abundance matrix dimensions:", dim(abundance_matrix), "\n")
cat("Sample metadata dimensions:", dim(sample_info), "\n")
cat("Species analyzed by MaAsLin2:", length(unique(asd_results$feature)), "\n")
cat("ASD status distribution:\n")
print(table(sample_info$ASD_status))

cat("\nMissing value checks:\n")
cat("Abundance matrix NA count:", sum(is.na(abundance_matrix)), "\n")
cat("Sample metadata NA count in ASD_status:", sum(is.na(sample_info$ASD_status)), "\n")
cat("Sample metadata NA count in Age:", sum(is.na(sample_info$Age)), "\n")
cat("Sample metadata NA count in Sex:", sum(is.na(sample_info$Sex)), "\n")

cat("\nAge distribution:\n")
cat("Mean age:", mean(sample_info$Age, na.rm = TRUE), "\n")
cat("SD age:", sd(sample_info$Age, na.rm = TRUE), "\n")
cat("Min age:", min(sample_info$Age, na.rm = TRUE), "\n")
cat("Max age:", max(sample_info$Age, na.rm = TRUE), "\n")

cat("\nAnalysis complete.\n")
