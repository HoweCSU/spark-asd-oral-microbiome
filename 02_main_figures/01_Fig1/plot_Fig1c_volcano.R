library(ggplot2)

args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
}
d <- readxl::read_excel(args[1], sheet = "S3_Species_Associations", skip = 4)
stopifnot(nrow(d) == 460L, anyDuplicated(d$Species) == 0L,
          sum(d$Discovery_Q_value < 0.05) == 116L,
          sum(d$Validation) == 85L)
d$group <- ifelse(d$Discovery_Q_value >= 0.05, "Not significant",
                  ifelse(!d$Validation, "Not validated",
                         ifelse(d$Discovery_Coefficient > 0, "Positive", "Negative")))
stopifnot(sum(d$group == "Positive") == 28L, sum(d$group == "Negative") == 57L)
d$score <- -log10(pmax(d$Discovery_Q_value, .Machine$double.xmin))
d <- d[order(d$Validation, d$score), ]
key <- c(Positive = "#EB5D48", Negative = "#3287BA", `Not validated` = "#BBBBBB",
         `Not significant` = "#252525")
p <- ggplot(d, aes(Discovery_Coefficient, score, color = group)) +
  geom_hline(yintercept = -log10(0.05), linewidth = .3, linetype = "dashed") +
  geom_vline(xintercept = 0, linewidth = .3, linetype = "dashed") +
  geom_point(size = 1.4, alpha = .9) +
  scale_color_manual(values = key, breaks = names(key), name = NULL) +
  labs(x = "MaAsLin2 coefficient", y = expression(-log[10](italic(q)~value))) +
  theme_classic(base_size = 8, base_family = "Arial") +
  theme(legend.position = "right")
out <- args[2]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(out, "Fig1c_volcano.pdf"), p, width = 100, height = 85,
       units = "mm", device = cairo_pdf, bg = "white")
ggsave(file.path(out, "Fig1c_volcano_600dpi.png"), p, width = 100, height = 85,
       units = "mm", dpi = 600, device = ragg::agg_png, bg = "white")
