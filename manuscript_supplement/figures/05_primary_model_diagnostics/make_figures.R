#!/usr/bin/env Rscript
# Generate Supplementary Figures 5A-D directly from dataset_corrected.csv.

suppressPackageStartupMessages({
  library(lme4)
  library(lmerTest)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(ragg)
})

args <- commandArgs(FALSE)
script_arg <- args[grep("^--file=", args)]
here <- if (length(script_arg)) {
  normalizePath(dirname(sub("^--file=", "", script_arg)))
} else {
  normalizePath(getwd())
}

project_root <- normalizePath(file.path(here, "../../.."))
options(oai.primary.definitions_only = TRUE)
source(file.path(project_root, "updated_analyses/02_analysis.R"))
initialize_primary_data(
  file.path(project_root, "updated_analyses/dataset_corrected.csv"),
  globalenv()
)
models <- lapply(names(dv_list), fit_primary)
names(models) <- names(dv_list)
blue <- "#173F73"
red <- "#E41A1C"
fontdir <- "/Applications/Microsoft Word.app/Contents/Resources/DFonts"
if (file.exists(file.path(fontdir, "Calibri.ttf"))) {
  systemfonts::register_font("Calibri",
    plain = file.path(fontdir, "Calibri.ttf"),
    bold = file.path(fontdir, "Calibrib.ttf")
  )
}

base_theme <- theme_bw(base_size = 16, base_family = "Calibri") +
  theme(
    text = element_text(colour = "black"),
    plot.title = element_text(face = "bold", size = 16, margin = margin(b = 8)),
    axis.title = element_text(size = 15),
    axis.text = element_text(size = 12.5, colour = "black"),
    panel.grid.minor = element_blank(),
    plot.margin = margin(8, 10, 8, 10)
  )

qq_plot <- function(values, title) {
  ggplot(data.frame(value = values), aes(sample = value)) +
    stat_qq(alpha = 0.60, size = 0.75, color = blue) +
    stat_qq_line(color = red, linewidth = 0.85) +
    base_theme +
    labs(title = title, x = "Theoretical quantiles", y = "Sample quantiles")
}

make_diagnostics <- function(model, output_file) {
  diagnostics <- data.frame(
    fitted = predict(model, re.form = NA),
    residual = residuals(model, type = "pearson")
  )
  limb_effects <- ranef(model)$subject_limb
  participant_effects <- ranef(model)$subject

  p1 <- ggplot(diagnostics, aes(fitted, residual)) +
    geom_point(alpha = 0.07, size = 0.55, color = "#BFD7F0") +
    geom_hline(yintercept = 0, color = "grey45", linetype = "dashed", linewidth = 0.45) +
    geom_smooth(method = "loess", se = FALSE, color = red, linewidth = 0.9) +
    base_theme +
    labs(
      title = "A. Residuals vs fixed-effects fitted",
      x = "Fixed-effects fitted value (mm)", y = "Conditional Pearson residual"
    )

  p2 <- qq_plot(diagnostics$residual, "B. Q-Q of residuals")

  p3 <- ggplot(diagnostics, aes(residual)) +
    geom_histogram(aes(y = after_stat(density)),
      bins = 90,
      fill = "#C9E1F5", color = "white", linewidth = 0.15
    ) +
    geom_density(color = red, linewidth = 0.9) +
    base_theme +
    labs(title = "C. Histogram of residuals", x = "Pearson residual", y = "Density")

  p4 <- qq_plot(participant_effects[, 1], "D. Q-Q of participant intercept")
  p5 <- qq_plot(limb_effects[, 1], "E. Q-Q of limb intercept")
  p6 <- qq_plot(limb_effects[, 2], "F. Q-Q of limb time slope")

  figure <- (p1 | p2 | p3) / (p4 | p5 | p6)
  ggsave(output_file, figure,
    width = 14, height = 8.4, dpi = 600,
    device = agg_png, bg = "white"
  )
}

outputs <- c(
  "Medial Femur" = "supplementary_figure_5a_medial_femur.png",
  "Medial Tibia" = "supplementary_figure_5b_medial_tibia.png",
  "Lateral Femur" = "supplementary_figure_5c_lateral_femur.png",
  "Lateral Tibia" = "supplementary_figure_5d_lateral_tibia.png"
)

for (compartment in names(outputs)) {
  make_diagnostics(models[[compartment]], file.path(here, outputs[[compartment]]))
}
