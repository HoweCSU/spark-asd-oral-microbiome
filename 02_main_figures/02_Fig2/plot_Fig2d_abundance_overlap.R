
out_dir <- file.path("outputs", "Fig_2d")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

png_file <- file.path(out_dir, "snp_species_abundance_overlap_600dpi.png")
pdf_file <- file.path(out_dir, "snp_species_abundance_overlap.pdf")

species_counts <- c(
  "Abundance-associated species" = 11,
  "Species not abundance-associated" = 23
)

snp_counts <- c(
  "SNPs in abundance-associated species" = 17,
  "SNPs in species not abundance-associated" = 49
)

cols <- c(
  "abundance_associated" = "#D1D1D1",
  "not_abundance_associated" = "#5E526F"
)

draw_sector <- function(start, end, radius = 0.90, col = "grey80", border = "white") {
  theta <- seq(start, end, length.out = 300)
  polygon(
    c(0, radius * cos(theta), 0),
    c(0, radius * sin(theta), 0),
    col = col,
    border = border,
    lwd = 1.2
  )
}

draw_two_slice_pie <- function(values, panel_label, left_label, right_label) {
  total <- sum(values)
  frac_left <- values[1] / total
  width_left <- 2 * pi * frac_left
  
  # Center the abundance-associated slice on the left side, matching the
  # visual logic of the reference Nature Medicine figure.
  start <- pi + width_left / 2
  mid_left <- start - width_left / 2
  end_left <- start - width_left
  mid_right <- end_left - (2 * pi - width_left) / 2
  
  plot.new()
  plot.window(
    xlim = c(-1.72, 1.72),
    ylim = c(-1.08, 1.08),
    asp = 1,
    xaxs = "i",
    yaxs = "i"
  )
  
  draw_sector(start, end_left, col = cols["abundance_associated"])
  draw_sector(end_left, start - 2 * pi, col = cols["not_abundance_associated"])
  
  text(
    0.55 * cos(mid_left), 0.55 * sin(mid_left),
    labels = values[1], cex = 0.98, font = 1, col = "black"
  )
  text(
    0.55 * cos(mid_right), 0.55 * sin(mid_right),
    labels = values[2], cex = 0.98, font = 2, col = "white"
  )
  
  text(-1.65, 0.98, panel_label, cex = 1.18, font = 2, adj = c(0, 0.5))
  text(-1.30, -0.02, left_label, cex = 0.76, adj = c(0.5, 0.5))
  text(1.30, -0.02, right_label, cex = 0.76, adj = c(0.5, 0.5))
}

make_figure <- function(device = c("png", "pdf")) {
  device <- match.arg(device)
  if (device == "png") {
    png(png_file, width = 8.9, height = 3.35, units = "in", res = 600, type = "cairo")
  } else {
    pdf(pdf_file, width = 8.9, height = 3.35, useDingbats = FALSE)
  }
  
  old_par <- par(no.readonly = TRUE)
  on.exit({
    par(old_par)
    dev.off()
  }, add = TRUE)
  
  par(
    mfrow = c(1, 2),
    mar = c(0.05, 0.05, 0.05, 0.05),
    oma = c(0, 0, 0, 0),
    family = "sans",
    xpd = NA
  )
  
  draw_two_slice_pie(
    species_counts,
    panel_label = "a",
    left_label = "Abundance-\nassociated\nspecies",
    right_label = "Species not\nassociated by\nabundance"
  )
  
  draw_two_slice_pie(
    snp_counts,
    panel_label = "b",
    left_label = "SNPs in species\nassociated by\nabundance",
    right_label = "SNPs in species\nnot associated\nby abundance"
  )
}

make_figure("png")
make_figure("pdf")

cat("Saved PNG:", png_file, "\n")
cat("Saved PDF:", pdf_file, "\n")
