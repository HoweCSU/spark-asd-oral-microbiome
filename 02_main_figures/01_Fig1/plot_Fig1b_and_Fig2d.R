#!/usr/bin/env Rscript

# Usage: Rscript plot_Fig1b_and_Fig2d.R [workbook [tree [taxonomy [output_directory]]]]
# The defaults assume this script lives in the project code directory.
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  Sys.setlocale("LC_CTYPE", ".UTF-8")
}
suppressPackageStartupMessages({
  library(ggplot2)
  library(ggtree)
  library(ggtreeExtra)
  library(ggnewscale)
  library(grid)
})

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
code_dir <- dirname(normalizePath(script, mustWork = TRUE))
project <- dirname(dirname(code_dir))
workbooks <- file.path(project, "inputs", c("Additional file 2.xlsx", "Supplementary_Tables_S1-S8.xlsx"))
defaults <- c(
  if (file.exists(workbooks[1])) workbooks[1] else workbooks[2],
  file.path(code_dir, "phylogeny_460.nwk"),
  file.path(code_dir, "taxonomy_460.tsv"),
  file.path(code_dir, "generated")
)
args <- commandArgs(TRUE)
stopifnot(length(args) <= length(defaults))
if (length(args)) defaults[seq_along(args)] <- args
workbook <- defaults[1]
if (!file.exists(workbook)) stop("Pass the S1-S8 workbook as the first argument or put Additional file 2.xlsx in inputs/.")
tree <- ape::read.tree(defaults[2])
tax <- read.delim(defaults[3], fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE)
out <- defaults[4]
dir.create(out, recursive = TRUE, showWarnings = FALSE)

s3 <- readxl::read_excel(workbook, sheet = "S3_Species_Associations", skip = 4)
s4 <- readxl::read_excel(workbook, sheet = "S4_SNP_MWAS", skip = 4)
s3$Species <- trimws(s3$Species)
tax$Species <- trimws(tax$Species)
stopifnot(length(tree$tip.label) == 460L, nrow(tax) == 460L, nrow(s3) == 460L,
          !anyDuplicated(tree$tip.label), !anyDuplicated(tax$Species),
          !anyDuplicated(s3$Species), !anyNA(s3$Validation),
          setequal(tree$tip.label, s3$Species), setequal(tax$Species, s3$Species))
tips <- s3[match(tree$tip.label, s3$Species), ]
tips$Phylum <- tax$Phylum[match(tips$Species, tax$Species)]
validated <- tips$Validation %in% TRUE
stopifnot(sum(validated) == 85,
          all(is.finite(tips$Discovery_Coefficient[validated])),
          all(is.finite(tips$Validation_Coefficient[validated])),
          all(sign(tips$Discovery_Coefficient[validated]) == sign(tips$Validation_Coefficient[validated])))
tips$Discovery <- ifelse(validated, tips$Discovery_Coefficient, NA_real_)
tips$Validation_effect <- ifelse(validated, tips$Validation_Coefficient, NA_real_)

snp <- s4[s4$Validation %in% TRUE, c("SNP", "Species")]
stopifnot(nrow(snp) == 66L, !anyDuplicated(snp$SNP), all(snp$Species %in% tips$Species))
carrier <- unique(snp$Species)
validated_species <- tips$Species[validated]
counts <- function(x) c(sum(x %in% validated_species), sum(!x %in% validated_species))
snp_counts <- counts(snp$Species)
species_counts <- counts(carrier)
stopifnot(identical(snp_counts, c(17L, 49L)), identical(species_counts, c(11L, 23L)))

font <- "Arial"
phyla <- c(
  Actinobacteria = "#C25157", Ascomycota = "#B5ACCB", Bacteroidetes = "#77C36A",
  Candidatus_Saccharibacteria = "#79C8A6", Chlamydiae = "#D4663F",
  Deinococcus_Thermus = "#AF81B9", Firmicutes = "#6682A1",
  Fusobacteria = "#C0507D", Proteobacteria = "#BDC76C", Spirochaetes = "#6FBCC3",
  Synergistetes = "#6A8D51", Verrucomicrobia = "#B7858B"
)
phylum_labels <- gsub("_", " ", names(phyla), fixed = TRUE)
phylum_labels[names(phyla) == "Candidatus_Saccharibacteria"] <- "Saccharibacteria"
phylum_labels[names(phyla) == "Deinococcus_Thermus"] <- "Deinococcus\u2013Thermus"
stopifnot(setequal(tips$Phylum, names(phyla)))
coefficient_colors <- c("#377EB8", "#FFFFFF", "#E41A1C")
missing_color <- "#EEEEEE"
limit <- ceiling(max(abs(c(tips$Discovery, tips$Validation_effect)), na.rm = TRUE) * 2) / 2
effect_color <- scales::gradient_n_pal(coefficient_colors)
scale_effect <- function() {
  scale_fill_gradient2(low = coefficient_colors[1], mid = coefficient_colors[2],
                       high = coefficient_colors[3], midpoint = 0, limits = c(-limit, limit),
                       na.value = missing_color, guide = "none")
}

grouped_tree <- groupOTU(tree, split(tips$Species, tips$Phylum))
tree_base <- ggtree(grouped_tree, layout = "circular", aes(color = group), linewidth = 0.36)
radial_scale <- max(tree_base$data$x)
tree_plot <- tree_base +
  scale_color_manual(values = phyla, na.value = "#A6A6A6", guide = "none") +
  geom_fruit(data = tips, geom = geom_tile, mapping = aes(y = Species, fill = Phylum),
             width = 0.030*radial_scale, offset = 0.048) +
  scale_fill_manual(values = phyla, guide = "none") +
  new_scale_fill() +
  geom_fruit(data = tips, geom = geom_tile, mapping = aes(y = Species, fill = Discovery),
             width = 0.044*radial_scale, offset = 0.058) +
  scale_effect() +
  new_scale_fill() +
  geom_fruit(data = tips, geom = geom_tile, mapping = aes(y = Species, fill = Validation_effect),
             width = 0.044*radial_scale, offset = 0.066) +
  scale_effect() +
  theme_void() + theme(plot.margin = margin(0, 0, 0, 0))

built <- ggplot_build(tree_plot)
rings <- tail(built$data, 3)
stopifnot(all(vapply(rings, nrow, integer(1)) == 460L),
          identical(sort(rings[[1]]$y), sort(rings[[2]]$y)),
          identical(sort(rings[[2]]$y), sort(rings[[3]]$y)),
          max(rings[[1]]$xmax) < min(rings[[2]]$xmin), max(rings[[2]]$xmax) < min(rings[[3]]$xmin),
          sum(toupper(rings[[2]]$fill) == missing_color) == 375L,
          sum(toupper(rings[[3]]$fill) == missing_color) == 375L)

text_pt <- function(text, x, y, size, bold = FALSE, just = "left", color = "#161616") {
  grid.text(text, x = unit(x, "bigpts"), y = unit(y, "bigpts"), just = just,
            gp = gpar(fontfamily = font, fontsize = size, fontface = if (bold) "bold" else "plain", col = color))
}
key <- function(x, y, fill, size = 9, outline = NA) {
  grid.rect(x = unit(x, "bigpts"), y = unit(y, "bigpts"),
            width = unit(size, "bigpts"), height = unit(size, "bigpts"),
            just = "left", gp = gpar(fill = fill, col = outline, lwd = 0.4))
}
line <- function(x0, x1, y0, y1 = y0, col = "#333333", width = 0.5) {
  grid.segments(unit(x0, "bigpts"), unit(y0, "bigpts"), unit(x1, "bigpts"), unit(y1, "bigpts"),
                gp = gpar(col = col, lwd = width, lineend = "butt"))
}

draw_tree <- function() {
  grid.newpage()
  text_pt("b", 7, 399, 14, TRUE)
  pushViewport(viewport(x = unit(154, "bigpts"), y = unit(209, "bigpts"),
                        width = unit(306, "bigpts"), height = unit(306, "bigpts"), clip = TRUE))
  grid.draw(ggplotGrob(tree_plot))
  popViewport()
  text_pt("Phylum", 315, 359, 12, TRUE)
  for (i in seq_along(phyla)) {
    y <- 341 - (i-1)*12.6
    line(315, 327, y, col = phyla[i], width = 2.6)
    text_pt(phylum_labels[i], 332, y, 9)
  }
  text_pt("MaAsLin2 coefficient", 315, 180, 11.2, TRUE)
  text_pt("Inner ring: Discovery", 315, 157, 9.5)
  text_pt("Outer ring: Validation", 315, 135, 9.5, color = "#242424")
  bar_left <- 315
  bar_width <- 112
  grid.raster(matrix(effect_color(seq(0, 1, length.out = 256)), nrow = 1),
              x = unit(bar_left, "bigpts"), y = unit(110, "bigpts"),
              width = unit(bar_width, "bigpts"), height = unit(10, "bigpts"),
              just = "left", interpolate = TRUE)
  for (v in pretty(c(-limit, limit), n = 5)) {
    if (abs(v) > limit) next
    at <- bar_left + (v + limit) / (2*limit) * bar_width
    line(at, at, 104, 101)
    text_pt(if (v < 0) paste0("\u2212", abs(v)) else as.character(v), at, 92, 9,
            just = "centre")
  }
  key(315, 69, missing_color, outline = "#BFBFBF")
  text_pt("Not validated", 330, 69, 9)
}

pie_colors <- c("#D1D1D1", "#5E526F")
draw_pie <- function(cx, cy, value, title, legend_lines) {
  radius <- 83
  angles <- 2*pi*c(0, cumsum(value)/sum(value))
  text_pt(title, cx, cy + radius + 24, 13, TRUE, just = "centre")
  for (i in seq_along(value)) {
    t <- seq(angles[i], angles[i+1], length.out = 240)
    grid.polygon(unit(c(cx, cx + radius*sin(t)), "bigpts"),
                 unit(c(cy, cy + radius*cos(t)), "bigpts"),
                 gp = gpar(fill = pie_colors[i], col = "white", lwd = 0.8))
    m <- mean(angles[i:(i+1)])
    text_pt(value[i], cx + 0.59*radius*sin(m), cy + 0.59*radius*cos(m),
            14, TRUE, just = "centre", color = c("#181818", "#FFFFFF")[i])
    yy <- cy - radius - (i-1)*23 - 24
    text_width <- convertWidth(grobWidth(textGrob(legend_lines[i],
      gp = gpar(fontfamily = font, fontsize = 9.5))), "bigpts", valueOnly = TRUE)
    stopifnot(text_width < 240)
    key(cx-123, yy, pie_colors[i], 10)
    text_pt(legend_lines[i], cx-106, yy, 9.5)
  }
}
draw_pies <- function() {
  grid.newpage()
  text_pt("d", 8, 392, 14, TRUE)
  draw_pie(137, 221, snp_counts, "Validated SNPs (n = 66)",
           c("In species with validated abundance associations",
             "In species without validated abundance associations"))
  draw_pie(407, 221, species_counts, "SNP-carrying species (n = 34)",
           c("With validated abundance associations",
             "Without validated abundance associations"))
}
export <- function(stem, width, height, draw) {
  grDevices::cairo_pdf(file.path(out, paste0(stem, ".pdf")), width=width/72, height=height/72,
                        family=font)
  draw()
  dev.off()
  ragg::agg_png(file.path(out, paste0(stem, "_600dpi.png")), width=width/72,
                height=height/72, units="in", res=600, background="white")
  draw()
  dev.off()
  ragg::agg_png(file.path(out, paste0(stem, "_preview.png")), width=width/72,
                height=height/72, units="in", res=170, background="white")
  draw()
  dev.off()
}
export("Fig1b_phylogenetic_tree", 440, 415, draw_tree)
export("Fig2d_overlap_pies", 544, 418, draw_pies)

write.table(
  data.frame(Species = tips$Species, Phylum = tips$Phylum, Validated = validated,
             Discovery_Coefficient = tips$Discovery, Validation_Coefficient = tips$Validation_effect),
  file.path(out, "Fig1b_ring_data.tsv"), sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(
  data.frame(Panel = rep(c("SNPs", "Species"), each = 2),
             Validated_abundance_association = rep(c(TRUE, FALSE), 2), Count = c(snp_counts, species_counts)),
  file.path(out, "Fig2d_pie_data.tsv"), sep = "\t", quote = FALSE, row.names = FALSE
)
jsonlite::write_json(list(
  schema_version = 1, figure = list(width_pt = 544, height_pt = 418),
  panels = list(list(id = "SNPs", bbox_pt = c(54, 138, 220, 304)),
                list(id = "species", bbox_pt = c(324, 138, 490, 304))),
  row_groups = list(c("SNPs", "species"))
), file.path(out, "Fig2d_alignment.json"), auto_unbox = TRUE, pretty = TRUE)
cat("Matched 460 tree tips; 85 species colored in each coefficient ring.\n")
cat("Pie counts: SNPs", snp_counts, "; species", species_counts, ".\n")
