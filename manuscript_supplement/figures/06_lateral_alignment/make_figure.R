#!/usr/bin/env Rscript
# Generate Supplementary Figure 6 directly from dataset_corrected.csv.
suppressPackageStartupMessages({
  library(lme4)
  library(lmerTest)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

arguments <- commandArgs(FALSE)
script_argument <- arguments[grepl("^--file=", arguments)]
script_dir <- dirname(normalizePath(sub("^--file=", "", script_argument[1])))
project_root <- normalizePath(file.path(script_dir, "../../.."))
options(oai.primary.definitions_only = TRUE)
source(file.path(project_root, "updated_analyses/02_analysis.R"))
initialize_primary_data(
  file.path(project_root, "updated_analyses/dataset_corrected.csv"),
  globalenv()
)
models <- lapply(names(dv_list), fit_primary)
names(models) <- names(dv_list)
constants <- list(mean_HKA = mean_HKA, sd_HKA = sd_HKA)

font_dir <- "/Applications/Microsoft Word.app/Contents/Resources/DFonts"
regular_font <- file.path(font_dir, "Calibri.ttf")
bold_font <- file.path(font_dir, "Calibrib.ttf")
if (file.exists(regular_font)) {
  systemfonts::register_font("Calibri", plain = regular_font, bold = bold_font)
}
stopifnot(
  "Calibri" %in% systemfonts::system_fonts()$family || file.exists(regular_font)
)

calculate_curve <- function(model, model_form, region) {
  coefficients <- fixef(model)
  covariance <- as.matrix(vcov(model))
  hka <- seq(-9.6, 7.3, length.out = 401)
  standardized_hka <- (
    hka - constants$mean_HKA
  ) / constants$sd_HKA

  design <- matrix(
    0,
    nrow = length(hka),
    ncol = length(coefficients),
    dimnames = list(NULL, names(coefficients))
  )
  design[, "TIME_yc"] <- 1
  design[, "TIME_yc:HKA_z"] <- standardized_hka
  if ("TIME_yc:I(HKA_z^2)" %in% names(coefficients)) {
    design[, "TIME_yc:I(HKA_z^2)"] <- standardized_hka^2
  }

  rate <- drop(design %*% coefficients)
  standard_error <- sqrt(rowSums((design %*% covariance) * design))
  curve <- data.frame(
    HKA = hka,
    rate = rate,
    lo = rate - 1.96 * standard_error,
    hi = rate + 1.96 * standard_error,
    Form = model_form,
    Region = region
  )
  stopifnot(
    all(is.finite(as.matrix(curve[c("HKA", "rate", "lo", "hi")]))),
    all(curve$lo <= curve$rate),
    all(curve$rate <= curve$hi)
  )
  curve
}

fit_comparison_models <- function(primary_model, region) {
  model_data <- model.frame(primary_model)
  model_control <- lmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 200000)
  )

  if (grepl("Medial", region)) {
    list(
      Linear = primary_model,
      Quadratic = update(
        primary_model,
        . ~ . + I(HKA_z^2) + TIME_yc:I(HKA_z^2),
        data = model_data,
        control = model_control
      )
    )
  } else {
    list(
      Linear = update(
        primary_model,
        . ~ . - I(HKA_z^2) - TIME_yc:I(HKA_z^2),
        data = model_data,
        control = model_control
      ),
      Quadratic = primary_model
    )
  }
}

build_region_curves <- function(region) {
  comparison_models <- fit_comparison_models(
    models[[region]],
    region
  )
  do.call(rbind, lapply(names(comparison_models), function(model_form) {
    calculate_curve(comparison_models[[model_form]], model_form, region)
  }))
}

curves <- lapply(names(models), build_region_curves)

observed_rates <- bind_rows(lapply(names(dv_list), function(region) {
  outcome <- dv_list[[region]]
  df %>%
    group_by(subject_limb) %>%
    filter(sum(!is.na(.data[[outcome]])) >= 2) %>%
    summarise(
      Subject = first(subject),
      HKA = first(AVG_HKA),
      Rate = coef(lm(.data[[outcome]] ~ TIME_y))[2],
      .groups = "drop"
    ) %>%
    transmute(
      Compartment = region,
      Limb = as.character(subject_limb),
      Subject,
      HKA,
      Rate
    )
}))
reference_rates <- observed_rates[
  observed_rates$Compartment == "Medial Tibia",
]
stopifnot(nrow(reference_rates) == 5930, !anyDuplicated(reference_rates$Limb))

hka_breaks <- quantile(
  reference_rates$HKA,
  c(0.01, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 0.99)
)
observed_rates$Bin <- cut(
  observed_rates$HKA,
  breaks = hka_breaks,
  include.lowest = TRUE
)
observed_rates <- observed_rates[!is.na(observed_rates$Bin), ]

summarize_bin <- function(bin_data) {
  average_rate <- mean(bin_data$Rate)
  subject_scores <- tapply(
    bin_data$Rate - average_rate,
    bin_data$Subject,
    sum
  )
  subject_count <- length(subject_scores)
  standard_error <- sqrt(
    subject_count / (subject_count - 1) * sum(subject_scores^2)
  ) / nrow(bin_data)

  data.frame(
    Region = bin_data$Compartment[1],
    HKA = mean(bin_data$HKA),
    rate = average_rate,
    lo = average_rate - 1.96 * standard_error,
    hi = average_rate + 1.96 * standard_error,
    N = nrow(bin_data)
  )
}

observed_groups <- split(
  observed_rates,
  list(observed_rates$Compartment, observed_rates$Bin),
  drop = TRUE
)
binned_rates <- do.call(rbind, lapply(observed_groups, summarize_bin))
stopifnot(
  nrow(binned_rates) == 32,
  all(is.finite(binned_rates$lo)),
  all(binned_rates$N > 1)
)

region_order <- c(
  "Medial Femur",
  "Medial Tibia",
  "Lateral Femur",
  "Lateral Tibia"
)
curve_regions <- vapply(
  curves,
  function(curve) as.character(curve$Region[1]),
  character(1)
)
curves <- curves[match(region_order, curve_regions)]
stopifnot(!any(vapply(curves, is.null, logical(1))))

make_region_plot <- function(curve) {
  region <- curve$Region[1]
  observed <- binned_rates[binned_rates$Region == region, ]

  ggplot(curve, aes(HKA, rate, colour = Form, fill = Form)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.16, colour = NA) +
    geom_line(linewidth = 1.1) +
    geom_errorbar(
      data = observed,
      aes(x = HKA, ymin = lo, ymax = hi),
      inherit.aes = FALSE,
      width = 0.16,
      colour = "black",
      linewidth = 0.5
    ) +
    geom_point(
      data = observed,
      aes(x = HKA, y = rate, shape = "Observed"),
      inherit.aes = FALSE,
      colour = "black",
      size = 2.5
    ) +
    scale_shape_manual(values = c(Observed = 16)) +
    scale_colour_manual(values = c(Linear = "#525D6D", Quadratic = "#216448")) +
    scale_fill_manual(values = c(Linear = "#525D6D", Quadratic = "#216448")) +
    geom_vline(
      xintercept = constants$mean_HKA,
      linetype = "dashed",
      linewidth = 0.5
    ) +
    geom_vline(
      xintercept = 0,
      linetype = "dotted",
      linewidth = 0.4,
      colour = "grey45"
    ) +
    annotate(
      "text",
      x = -1.65, y = Inf, label = "Mean HKA = −1.3°",
      hjust = 1, vjust = 1.5, size = 5.3, family = "Calibri"
    ) +
    annotate(
      "text",
      x = -9, y = -Inf, label = "Varus",
      hjust = 0, vjust = -0.7, size = 5.8, family = "Calibri"
    ) +
    annotate(
      "text",
      x = 6.7, y = -Inf, label = "Valgus",
      hjust = 1, vjust = -0.7, size = 5.8, family = "Calibri"
    ) +
    scale_x_continuous(breaks = c(-9, -6, -3, 0, 3, 6)) +
    scale_y_continuous(
      labels = function(value) sprintf("%.2f", value),
      expand = expansion(mult = c(0.15, 0.22))
    ) +
    labs(
      title = region,
      x = "Hip–Knee–Ankle Angle (°)",
      y = "Rate of Change (mm/year)"
    ) +
    theme_minimal(base_family = "Calibri", base_size = 20) +
    theme(
      legend.title = element_blank(),
      legend.position = "bottom",
      legend.text = element_text(size = 19),
      text = element_text(colour = "black"),
      plot.title = element_text(
        face = "bold", hjust = 0.5, size = 25, margin = margin(b = 10)
      ),
      axis.title = element_text(size = 21),
      axis.text = element_text(colour = "black", size = 18),
      panel.grid.minor = element_blank(),
      plot.margin = margin(12, 12, 10, 10)
    )
}

plots <- lapply(curves, make_region_plot)
combined_plot <- wrap_plots(plots, ncol = 2, guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(
    legend.position = "bottom",
    plot.tag = element_text(family = "Calibri", face = "bold", size = 25)
  )

ggsave(
  file.path(script_dir, "supplementary_figure_6_lateral_alignment.png"),
  combined_plot,
  width = 11,
  height = 9,
  dpi = 600,
  bg = "white",
  device = ragg::agg_png
)
