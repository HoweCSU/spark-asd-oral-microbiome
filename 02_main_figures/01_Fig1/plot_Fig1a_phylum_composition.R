if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
}

library(data.table)
library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)
fig1_mode <- "--fig1" %in% args
args <- args[args != "--fig1"]
if (length(args) != 6L) {
  stop(paste(
    "Usage: Rscript plot_oral_phylum_composition.R",
    "<merged_MetaPhlAn.tsv> <taxonomy_460.tsv> <discovery_metadata.tsv>",
    "<validation_metadata.tsv> <validation_460_matrix.tsv> <output_dir> [--fig1]"
  ))
}
output_dir <- args[6L]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

read_metadata <- function(path, expected_n) {
  d <- fread(path, sep = "\t", select = c("spid", "asd"))
  code <- toupper(trimws(as.character(d$asd)))
  stopifnot(nrow(d) == expected_n, anyDuplicated(d$spid) == 0L,
            all(grepl("^SP[0-9]+$", d$spid)), all(code %in% c("TRUE", "FALSE")))
  setNames(ifelse(code == "TRUE", "ASD", "Non-ASD"), d$spid)
}

taxonomy <- fread(args[2L], sep = "\t", select = c("Species", "Phylum"))
stopifnot(nrow(taxonomy) == 460L, anyDuplicated(taxonomy$Species) == 0L,
          length(unique(taxonomy$Phylum)) == 12L, !anyNA(taxonomy$Phylum))

diagnosis <- list(Discovery = read_metadata(args[3L], 3036L),
                  Validation = read_metadata(args[4L], 2514L))
enrolled <- lapply(diagnosis, names)
stopifnot(anyDuplicated(unlist(enrolled, use.names = FALSE)) == 0L)
merged_header <- names(fread(args[1L], sep = "\t", skip = "clade_name\t",
                             nrows = 0L, check.names = FALSE))
ids <- lapply(enrolled, intersect, y = merged_header)
missing <- lengths(enrolled) - lengths(ids)
stopifnot(missing[["Discovery"]] == 0L, missing[["Validation"]] <= 1L)
sample_ids <- unlist(ids, use.names = FALSE)

merged <- fread(args[1L], sep = "\t", skip = "clade_name\t",
                select = c("clade_name", sample_ids), check.names = FALSE)
stopifnot(identical(names(merged), c("clade_name", sample_ids)))

# Use only species rows, not parent ranks or strain-level subclades.
species_key <- sub("^.*\\|s__", "", merged$clade_name)
species_rows <- which(grepl("\\|s__[^|]+$", merged$clade_name) &
                        species_key %in% taxonomy$Species)
stopifnot(setequal(species_key[species_rows], taxonomy$Species))
species_values <- as.matrix(merged[species_rows, ..sample_ids])
# Some profiles use alternative parent-rank names for the same species.
stopifnot(max(rowsum(1L * (species_values > 0), species_key[species_rows])) == 1L)
species_ra <- rowsum(species_values, species_key[species_rows])[taxonomy$Species, ]
stopifnot(is.numeric(species_ra), all(is.finite(species_ra)),
          all(species_ra >= 0 & species_ra <= 100))

validation <- fread(args[5L], sep = "\t", check.names = FALSE)
validation_species <- validation[[1L]]
validation_ids <- ids$Validation
stopifnot(anyDuplicated(validation_species) == 0L,
          setequal(validation_species, taxonomy$Species),
          identical(sort(names(validation)[-1L]), sort(validation_ids)))
reference <- as.matrix(validation[match(taxonomy$Species, validation_species),
                                  ..validation_ids])
validation_delta <- max(abs(reference - species_ra[, validation_ids]))
message("Maximum validation matrix difference: ", validation_delta)
stopifnot(is.finite(validation_delta), validation_delta <= 1e-8)

colors <- c(Firmicutes = "#546D93", Bacteroidetes = "#E38A54",
            Proteobacteria = "#4AA8A2", Actinobacteria = "#DCB74A",
            Fusobacteria = "#AB6489", Spirochaetes = "#72B6D1",
            Candidatus_Saccharibacteria = "#84A96D", Ascomycota = "#C5A5CE",
            Deinococcus_Thermus = "#A07055", Chlamydiae = "#D76567",
            Synergistetes = "#9A9B4E", Verrucomicrobia = "#A6ABBC")
phyla <- names(colors)
if (fig1_mode) {
  colors[phyla] <- c("#6682A1", "#77C36A", "#BDC76C", "#C25157",
                    "#C0507D", "#6FBCC3", "#79C8A6", "#B5ACCB",
                    "#AF81B9", "#D4663F", "#6A8D51", "#B7858B")
}
stopifnot(setequal(phyla, taxonomy$Phylum))

retained_total <- colSums(species_ra)
stopifnot(all(retained_total > 0), all(retained_total <= 100.01))
phylum_ra <- rowsum(species_ra, group = taxonomy$Phylum, reorder = FALSE)[phyla, ]
composition <- sweep(phylum_ra, 2L, retained_total, "/")
stopifnot(max(abs(colSums(composition) - 1)) < 1e-10)

groups <- data.table(dataset = rep(names(ids), each = 2L),
                     asd_status = rep(c("ASD", "Non-ASD"), times = length(ids)))
members_by_group <- Map(function(cohort, status) {
  cohort_ids <- ids[[cohort]]
  cohort_ids[diagnosis[[cohort]][cohort_ids] == status]
}, groups$dataset, groups$asd_status)
stopifnot(setequal(unlist(members_by_group, use.names = FALSE), sample_ids),
          all(lengths(members_by_group) > 0L))
groups[, n := lengths(members_by_group)]
groups[, start := cumsum(shift(n, fill = 0L) + c(0L, 24L, 85L, 24L))]
groups[, `:=`(end = start + n, center = start + n / 2)]
bounds <- groups[, .(left = min(start), right = max(end)), by = dataset]

summaries <- lapply(seq_len(nrow(groups)), function(group_index) {
  members <- members_by_group[[group_index]]
  members <- members[order(-composition["Firmicutes", members], members)]
  proportions <- t(composition[, members, drop = FALSE])
  stopifnot(all(diff(proportions[, "Firmicutes"]) <= 0))
  abundances <- setNames(as.data.table(proportions * 100), phyla)
  data.table(dataset = groups$dataset[group_index],
             asd_status = groups$asd_status[group_index], sample_rank = seq_along(members),
             retained_species_pct = retained_total[members], abundances)
})
source_data <- rbindlist(summaries)
fwrite(source_data, file.path(output_dir, "phylum_composition_source_data.csv"))

plot_data <- rbindlist(lapply(seq_len(nrow(groups)), function(group_index) {
  values <- as.matrix(summaries[[group_index]][, ..phyla]) / 100
  upper <- pmin(t(apply(values, 1L, cumsum)), 1)
  upper[, ncol(upper)] <- 1
  n <- nrow(values)
  edges <- groups$start[group_index] + 0:n
  steps <- rep(edges, each = 2L)[-c(1L, 2L * length(edges))]

  # Draw cumulative silhouettes from largest to smallest to avoid hairline gaps.
  rbindlist(lapply(rev(seq_along(phyla)), function(i) {
    data.table(x = c(steps, tail(edges, 1L), edges[1L]),
               y = c(rep(upper[, i], each = 2L), 0, 0),
               phylum = phyla[i], polygon = paste(phyla[i], group_index))
  }))
}))
plot_data[, polygon := factor(polygon,
                              levels = as.vector(outer(rev(phyla), seq_len(nrow(groups)), paste)))]

labels <- setNames(gsub("_", " ", phyla), phyla)
labels["Deinococcus_Thermus"] <- "Deinococcus-Thermus"
if (fig1_mode) labels["Candidatus_Saccharibacteria"] <- "Saccharibacteria"
last_x <- max(groups$end)

plot <- ggplot(plot_data, aes(x, y, group = polygon, fill = phylum)) +
  geom_polygon(colour = NA) +
  geom_text(data = groups, aes(center, 1.054, label = asd_status), inherit.aes = FALSE,
            size = 2.55, family = "Arial", colour = "#212121") +
  geom_segment(data = bounds, aes(x = left, xend = right, y = 1.103, yend = 1.103),
               inherit.aes = FALSE, linewidth = 0.23, colour = "#8A8A8A") +
  geom_text(data = bounds, aes((left + right) / 2, 1.162, label = dataset),
            inherit.aes = FALSE, size = 2.95, family = "Arial", fontface = "bold",
            colour = "#212121") +
  scale_x_continuous(name = NULL,
                     limits = c(0, last_x), breaks = NULL, expand = expansion(0)) +
  scale_y_continuous(name = "Phylum composition (%)",
                     breaks = seq(0, 1, by = 0.25), labels = seq(0, 100, by = 25),
                     expand = expansion(0)) +
  coord_cartesian(ylim = c(0, 1), clip = "off") +
  scale_fill_manual(name = NULL, limits = phyla, values = colors, labels = labels,
                    guide = guide_legend(ncol = 4, byrow = TRUE)) +
  theme_classic(base_size = 8, base_family = "Arial") +
  theme(axis.line = element_line(linewidth = 0.3, colour = "#212121"),
        axis.ticks.y = element_line(linewidth = 0.3, colour = "#212121"),
        axis.ticks.length = grid::unit(1.1, "mm"),
        axis.text = element_text(colour = "#212121", size = 7),
        axis.title.y = element_text(margin = margin(r = 5), size = 8),
        legend.position = "bottom",
        legend.text = element_text(face = "italic", size = 6.8),
        legend.key.size = grid::unit(3, "mm"),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = grid::unit(2, "mm"),
        legend.spacing.x = grid::unit(1.5, "mm"),
        plot.margin = margin(if (fig1_mode) 35 else 43, 8, 7, 7))

width_mm <- 183
height_mm <- 100
if (fig1_mode) height_mm <- 75
pdf_file <- file.path(output_dir, "oral_phylum_composition.pdf")
if (.Platform$OS.type == "windows") {
  # Use the standard PDF Helvetica mapping to preserve discrete text runs.
  grDevices::pdfFonts(Arial = grDevices::pdfFonts("Helvetica")[[1L]])
  grDevices::pdf(pdf_file, width = width_mm / 25.4, height = height_mm / 25.4,
                 family = "Arial", bg = "white", useDingbats = FALSE)
} else {
  grDevices::cairo_pdf(pdf_file, width = width_mm / 25.4,
                       height = height_mm / 25.4, family = "Arial", bg = "white")
}
print(plot)
invisible(dev.off())
svglite::svglite(file.path(output_dir, "oral_phylum_composition.svg"),
                 width = width_mm / 25.4, height = height_mm / 25.4, bg = "white")
print(plot)
invisible(dev.off())
ragg::agg_tiff(file.path(output_dir, "oral_phylum_composition_600dpi.tiff"),
                width = width_mm, height = height_mm, units = "mm", res = 600,
                compression = "lzw", background = "white")
print(plot)
invisible(dev.off())
ggsave(file.path(output_dir, "oral_phylum_composition_600dpi.png"), plot,
       width = width_mm, height = height_mm, units = "mm", dpi = 600,
       device = ragg::agg_png, bg = "white")

coverage <- source_data[, .(n = .N, min_pct = min(retained_species_pct),
                            median_pct = median(retained_species_pct),
                            max_pct = max(retained_species_pct)), by = dataset]
audit <- c(sprintf("Discovery: %d of %d profiles plotted; validation: %d of %d profiles plotted.",
                   length(ids$Discovery), length(enrolled$Discovery),
                   length(ids$Validation), length(enrolled$Validation)),
           sprintf("Enrolled validation participants without a MetaPhlAn profile: %d.",
                   missing[["Validation"]]),
           sprintf("Validation cross-check: %s entries; maximum absolute difference = %.10g",
                   format(length(reference), big.mark = ","), validation_delta),
           "Reference matrix coverage by the 460 species (before normalization):",
           capture.output(print(coverage)),
           "Figure denominator: summed relative abundance of the 460 retained species in each sample.",
           "ASD status from the cohort metadata; samples ranked within each dataset and ASD-status group.",
           capture.output(print(groups[, .(dataset, asd_status, n)])),
           "All available profiles plotted; no interpolation.")
writeLines(audit, file.path(output_dir, "data_checks.txt"))
cat(paste(audit, collapse = "\n"), "\n")
