# Rscript plot_Fig4_forest_scatter.R [data_directory] [--prepare-only]
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
  library(jsonlite)
})
args <- commandArgs(trailingOnly = TRUE)
prepare_only <- '--prepare-only' %in% args
args <- args[args != '--prepare-only']
script_arg <- commandArgs()[grepl('^--file=', commandArgs())]
script_dir <- if (length(script_arg)) dirname(sub('^--file=', '', script_arg[1])) else getwd()
out_dir <- if (length(args)) args[1] else script_dir
panel_file <- function(suffix) {
  paths <- file.path(out_dir, paste0(c("Fig4", "Fig3"), "_four_panel_", suffix, ".csv"))
  if (!any(file.exists(paths))) stop("Missing Fig. 4 input: ", suffix)
  paths[which(file.exists(paths))[1]]
}
data <- read_csv(panel_file("source_data"), show_col_types = FALSE)
associations <- read_csv(panel_file("model_results"), show_col_types = FALSE) %>%
  mutate(Phenotype = factor(Phenotype, levels = c('SCQ_communication', 'Adaptive_behavior'))) %>%
  arrange(Phenotype, Discovery_P_value) %>% mutate(Phenotype = as.character(Phenotype))
snp_order <- unique(associations$SNP)
colours <- setNames(c('#375A7F', '#D84A4A', '#1F907D', '#3FA7C2',
                     '#D57A55', '#827AAE', '#729B8D', '#9B7B4A'), snp_order)
stopifnot(nrow(data) == 2883, nrow(associations) == 9, length(snp_order) == 8,
          !anyDuplicated(data[c('Dataset', 'Phenotype', 'SNP', 'spid')]))

# Recover exact coefficient intervals from the original sex-adjusted model.
# Standardization uses the sample SD, matching the saved analysis.
fit_results <- data %>% group_by(Dataset, Phenotype, SNP) %>%
  group_modify(function(d, key) {
    stopifnot(all(is.finite(d$score)), all(is.finite(d$MAF)),
              all(d$sex %in% c('Male', 'Female')))
    d$score_z <- (d$score - mean(d$score)) / sd(d$score)
    d$sex_male <- as.integer(d$sex == 'Male')
    fit <- lm(score_z ~ MAF + sex_male, data = d)
    ci <- confint(fit, parm = 'MAF', level = .95)
    corr <- cor.test(d$MAF, d$score)
    tibble(N = nrow(d), Coefficient = unname(coef(fit)['MAF']),
           SE = coef(summary(fit))['MAF', 'Std. Error'],
           CI_low = ci[1], CI_high = ci[2],
           P_value = coef(summary(fit))['MAF', 'Pr(>|t|)'],
           Pearson_r = unname(corr$estimate), Pearson_P = corr$p.value)
  }) %>% ungroup()
saved <- bind_rows(lapply(c('Discovery', 'Validation'), function(dataset) {
  associations %>% transmute(Dataset = dataset, Phenotype, SNP,
    Saved_N = .data[[paste0(dataset, '_N_samples')]],
    Saved_coefficient = .data[[paste0(dataset, '_Coefficient')]],
    Saved_P = .data[[paste0(dataset, '_P_value')]],
    Saved_FDR = .data[[paste0(dataset, '_FDR_per_phenotype')]])
}))
fit_results <- fit_results %>% left_join(saved, by = c('Dataset', 'Phenotype', 'SNP')) %>%
  mutate(Coefficient_difference = Coefficient - Saved_coefficient,
         P_relative_difference = abs(P_value / Saved_P - 1))
write_csv(fit_results, file.path(out_dir, 'Fig4_adjusted_coefficients_and_CI.csv'))
print(fit_results %>% select(Dataset, Phenotype, SNP, N, Coefficient_difference, P_relative_difference), width = Inf)
stopifnot(all(fit_results$N == fit_results$Saved_N),
          max(abs(fit_results$Coefficient_difference)) < 5e-7,
          max(fit_results$P_relative_difference) < .005)
if (prepare_only) quit(save = 'no', status = 0)

font_family <- 'Arial'
grDevices::pdfFonts(Arial = grDevices::pdfFonts()$Helvetica)
common_theme <- theme_classic(base_size = 8, base_family = font_family) + theme(
  text = element_text(colour = 'black'),
  axis.title = element_text(size = 8, colour = 'black'),
  axis.title.x = element_text(margin = margin(t = 5)),
  axis.title.y = element_text(margin = margin(r = 5)),
  axis.text = element_text(size = 7, colour = 'black'),
  axis.line = element_line(linewidth = .30, colour = 'black'),
  axis.ticks = element_line(linewidth = .26, colour = 'black'),
  axis.ticks.length = unit(2, 'pt'),
  plot.title = element_text(size = 8.2, face = 'plain', hjust = 0, margin = margin(b = 5)),
  plot.tag = element_text(size = 10, face = 'bold', colour = 'black'),
  plot.margin = margin(5, 6, 6, 5),
  plot.background = element_rect(fill = 'white', colour = NA),
  legend.position = 'none')

make_forest <- function(dataset, tag) {
  d <- fit_results %>% filter(Dataset == dataset, Phenotype == 'SCQ_communication') %>%
    mutate(row = match(SNP, rev(snp_order)))
  ggplot(d, aes(x = Coefficient, y = row, colour = SNP, fill = SNP)) +
    geom_vline(xintercept = 0, colour = '#AEB4BA', linewidth = .38) +
    geom_segment(aes(x = CI_low, xend = CI_high, yend = row), linewidth = .75) +
    geom_point(shape = 21, size = 2, colour = 'white', stroke = .30) +
    scale_colour_manual(values = colours) + scale_fill_manual(values = colours) +
    scale_y_continuous(breaks = 1:8, labels = rev(snp_order),
                       expand = expansion(add = .55)) +
    scale_x_continuous(breaks = seq(-2, 2, 1), expand = expansion(add = .08)) +
    coord_cartesian(xlim = c(-2, 2.1)) +
    labs(tag = tag, title = 'SCQ communication subscale',
         x = 'Adjusted coefficient (95% CI)', y = NULL) +
    common_theme + theme(axis.text.y = element_text(size = 6.4),
                         axis.ticks.y = element_blank(), axis.line.y = element_blank())
}
stat_math <- function(n, r, p) {
  stopifnot(is.finite(p), p > 0)
  power <- floor(log10(p))
  paste0("paste(italic(n)==", n, ", ';  ', italic(r)==", formatC(r, format = 'f', digits = 2),
         ", ';  ', italic(P)==", formatC(p / 10^power, format = 'f', digits = 2),
         '%*%10^{', power, '})')
}
make_scatter <- function(dataset, tag) {
  d <- data %>% filter(Dataset == dataset, Phenotype == 'Adaptive_behavior')
  st <- fit_results %>% filter(Dataset == dataset, Phenotype == 'Adaptive_behavior')
  stopifnot(nrow(st) == 1, n_distinct(d$SNP) == 1)
  ggplot(d, aes(MAF, score)) +
    geom_smooth(method = 'lm', formula = y ~ x, se = TRUE, level = .95,
                colour = colours[[d$SNP[1]]], fill = colours[[d$SNP[1]]],
                alpha = .11, linewidth = .78) +
    geom_point(position = position_jitter(width = .009, height = 0, seed = 20260915),
               shape = 21, size = 1.15, stroke = .15, colour = 'white',
               fill = colours[[d$SNP[1]]], alpha = .72) +
    annotate('text', x = .025, y = 105, hjust = 0,
             label = stat_math(st$N, st$Pearson_r, st$Pearson_P), parse = TRUE,
             family = font_family, size = 2.30, colour = 'black') +
    annotate('text', x = .025, y = 13.5, hjust = 0, label = as.character(d$SNP[1]),
             family = font_family, size = 2.25, colour = 'black') +
    scale_x_continuous(breaks = seq(0, 1, .2), labels = scales::label_number(accuracy = .1),
                       expand = expansion(add = .015)) +
    scale_y_continuous(breaks = seq(20, 100, 20), expand = expansion(mult = c(.025, .035))) +
    coord_cartesian(xlim = c(0, 1), ylim = c(10, 110), clip = 'off') +
    labs(tag = tag, title = 'Adaptive behavior', x = 'Major Allele Frequency',
         y = 'Adaptive behavior score') + common_theme
}
make_header <- function(label) {
  wrap_elements(full = grid::textGrob(label, x = grid::unit(6, 'pt'), hjust = 0,
    gp = grid::gpar(fontfamily = font_family, fontsize = 9.5, fontface = 'bold', col = 'black')),
    clip = FALSE)
}
figure_width <- 183
figure_height <- 144
figure <- wrap_plots(
  make_header('Discovery dataset'), make_forest('Discovery', 'a'), make_scatter('Discovery', 'b'),
  make_header('Validation dataset'), make_forest('Validation', 'c'), make_scatter('Validation', 'd'),
  design = 'AA\nBC\nDD\nEF', heights = c(.05, .45, .05, .45)
) & theme(plot.background = element_rect(fill = 'white', colour = NA))

require_patchwork_panel_alignment <- function(plot, prefix) {
  probe <- tempfile(fileext = '.pdf', tmpdir = out_dir)
  grDevices::pdf(probe, width = figure_width / 25.4, height = figure_height / 25.4,
                 family = font_family, useDingbats = FALSE)
  device_open <- TRUE
  on.exit({if (device_open) grDevices::dev.off(); unlink(probe)}, add = TRUE)
  grob <- patchwork::patchworkGrob(plot)
  grid::grid.newpage(); grid::grid.draw(grob); grid::grid.force()
  wanted <- c('panel-2', 'panel-3', 'panel-5', 'panel-6')
  panel_layout <- grob$layout[match(wanted, grob$layout$name), , drop = FALSE]
  stopifnot(!anyNA(panel_layout$name))
  measured <- lapply(seq_len(4), function(i) {
    p <- panel_layout[i, ]
    grid::seekViewport(sprintf('%s.%s-%s-%s-%s', p$name, p$t, p$l, p$b, p$r))
    lo <- grid::deviceLoc(grid::unit(0, 'npc'), grid::unit(0, 'npc'), valueOnly = TRUE)
    hi <- grid::deviceLoc(grid::unit(1, 'npc'), grid::unit(1, 'npc'), valueOnly = TRUE)
    grid::upViewport(0)
    list(id = letters[i], bbox_pt = c(lo$x, lo$y, hi$x, hi$y) * 72,
         grid_id = 'four-data-panels', row_start = as.integer(p$t - 1), row_stop = as.integer(p$b),
         col_start = as.integer(p$l - 1), col_stop = as.integer(p$r))
  })
  grDevices::dev.off(); device_open <- FALSE
  manifest <- list(schema_version = 1L, backend = 'r-patchwork',
    figure = list(width_pt = figure_width / 25.4 * 72, height_pt = figure_height / 25.4 * 72),
    panels = measured, row_groups = list(c('a', 'b'), c('c', 'd')),
    column_groups = list(c('a', 'c'), c('b', 'd')), exemptions = list())
  jsonlite::write_json(manifest, paste0(prefix, '.alignment-layout.json'),
                       auto_unbox = TRUE, pretty = TRUE, digits = NA)
  if (nzchar(Sys.getenv('FIGURE_ALIGNMENT_AUDITOR'))) {
    status <- system2(Sys.getenv('FIGURE_QA_PYTHON'), c(shQuote(Sys.getenv('FIGURE_ALIGNMENT_AUDITOR')),
      shQuote(paste0(prefix, '.alignment-layout.json')), '--json-out',
      shQuote(paste0(prefix, '.alignment.json')), '--strict'))
    if (status != 0) stop('Panel alignment failed')
  }
}
stem <- file.path(out_dir, 'Fig4_forest_scatter')
require_patchwork_panel_alignment(figure, stem)
grDevices::pdf(paste0(stem, '.pdf'), width = figure_width / 25.4, height = figure_height / 25.4,
               family = font_family, useDingbats = FALSE)
print(figure); grDevices::dev.off()
svglite::svglite(paste0(stem, '.svg'), width = figure_width / 25.4, height = figure_height / 25.4)
print(figure); grDevices::dev.off()
ggsave(paste0(stem, '_600dpi.png'), figure, device = ragg::agg_png,
        width = figure_width, height = figure_height, units = 'mm', dpi = 600, bg = 'white')
ggsave(paste0(stem, '_600dpi.tiff'), figure, device = ragg::agg_tiff, compression = 'lzw',
        width = figure_width, height = figure_height, units = 'mm', dpi = 600, bg = 'white')
ggsave(file.path(out_dir, 'preview.png'), figure, device = ragg::agg_png,
        width = figure_width, height = figure_height, units = 'mm', dpi = 190, bg = 'white')
writeLines(capture.output(sessionInfo()), file.path(out_dir, 'R_sessionInfo.txt'))
