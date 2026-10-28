#!/usr/bin/env Rscript
# Generate Supplementary Figures 4A-C directly from dataset_corrected.csv.
suppressPackageStartupMessages({
  library(lme4)
  library(lmerTest)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(splines)
})

args <- commandArgs(FALSE)
script_path <- sub("^--file=", "", args[grepl("^--file=", args)][1])
here <- dirname(normalizePath(script_path))
root <- normalizePath(file.path(here, "../../.."))
script_options <- commandArgs(TRUE)
regions <- c("Medial Femur", "Medial Tibia", "Lateral Femur", "Lateral Tibia")
options(oai.primary.definitions_only = TRUE)
source(file.path(root, "updated_analyses/02_analysis.R"))
initialize_primary_data(
  file.path(root, "updated_analyses/dataset_corrected.csv"),
  globalenv()
)
df$TIME_f <- factor(df$TIME_y)
primary_models <- lapply(regions, fit_primary)
names(primary_models) <- regions

fit_model <- function(region, right_hand_side, reml = FALSE) {
  message("Reproducing Figure 4 coordinates: ", region)
  formula <- as.formula(paste(
    dv_list[[region]], "~", right_hand_side,
    "+ AGE_z + SEX_1_MALE + KL +", re
  ))
  lmer(formula, data = df, REML = reml, control = ctrl)
}

estimate_contrast <- function(model, contrast_matrix) {
  coefficients <- fixef(model)
  covariance <- as.matrix(vcov(model))
  contrast_matrix <- contrast_matrix[, names(coefficients), drop = FALSE]
  estimate <- drop(contrast_matrix %*% coefficients)
  standard_error <- sqrt(pmax(
    0,
    rowSums((contrast_matrix %*% covariance) * contrast_matrix)
  ))
  data.frame(
    estimate,
    lower = estimate - 1.96 * standard_error,
    upper = estimate + 1.96 * standard_error
  )
}

reference_data <- function() {
  data.frame(
    TIME_y = 0:5,
    TIME_yc = 0:5 - mean_TIME_y,
    TIME_f = factor(0:5, levels = levels(df$TIME_f)),
    HKA_z = 0,
    BMI_z = 0,
    AGE_z = 0,
    SEX_1_MALE = factor("Male", levels = levels(df$SEX_1_MALE)),
    KL = factor("0", levels = levels(df$KL))
  )
}

fixed_matrix <- function(model, new_data) {
  fixed_terms <- delete.response(terms(reformulas::nobars(formula(model))))
  model.matrix(fixed_terms, new_data)
}

trajectory_rows <- list()
coefficient_rows <- list()
linear_time_models <- list()
for (region in regions) {
  if (grepl("Medial", region)) {
    linear_terms <- "TIME_yc*HKA_z*BMI_z"
    flexible_terms <- paste0(
      "TIME_f+HKA_z*BMI_z+TIME_yc:HKA_z+TIME_yc:BMI_z+",
      "TIME_yc:HKA_z:BMI_z"
    )
  } else {
    linear_terms <- paste0(
      "TIME_yc*HKA_z+I(HKA_z^2)+TIME_yc:I(HKA_z^2)+",
      "TIME_yc*BMI_z+HKA_z*BMI_z"
    )
    flexible_terms <- paste0(
      "TIME_f+HKA_z+I(HKA_z^2)+BMI_z+HKA_z:BMI_z+",
      "TIME_yc:HKA_z+TIME_yc:I(HKA_z^2)+TIME_yc:BMI_z"
    )
  }

  fitted_models <- list(
    Linear = fit_model(region, linear_terms),
    Flexible = fit_model(region, flexible_terms)
  )
  linear_time_models[[region]] <- fitted_models$Linear
  for (model_form in names(fitted_models)) {
    model <- fitted_models[[model_form]]
    design_matrix <- fixed_matrix(model, reference_data())
    change_matrix <- sweep(design_matrix, 2, design_matrix[1, ], "-")
    trajectory_rows[[paste(region, model_form)]] <- cbind(
      Region = region,
      Series = model_form,
      Time = 0:5,
      estimate_contrast(model, change_matrix)
    )

    target_term <- if (grepl("Medial", region)) {
      "TIME_yc:HKA_z:BMI_z"
    } else {
      "TIME_yc:I(HKA_z^2)"
    }
    target_parts <- strsplit(target_term, ":", fixed = TRUE)[[1]]
    matching_term <- names(fixef(model))[vapply(
      strsplit(names(fixef(model)), ":", fixed = TRUE),
      function(parts) setequal(parts, target_parts),
      logical(1)
    )]
    stopifnot(length(matching_term) == 1)
    contrast_matrix <- matrix(
      0,
      1,
      length(fixef(model)),
      dimnames = list(NULL, names(fixef(model)))
    )
    contrast_matrix[, matching_term] <- 1
    coefficient_rows[[paste(region, model_form)]] <- cbind(
      Region = region,
      Series = model_form,
      estimate_contrast(model, contrast_matrix)
    )
  }
}
trajectories <- bind_rows(trajectory_rows)
coefficients <- bind_rows(coefficient_rows)

# Figure 4B: original ML candidate forms, original full observed HKA support.
baseline <- df[df$TIME_y == 0, ]
hka_quantiles <- quantile(baseline$HKA_z, c(.01, .10, .25, .50, .75, .90, .99))
spline_term <- sprintf(
  "splines::ns(HKA_z, knots=%.12f, Boundary.knots=c(%.12f, %.12f))",
  hka_quantiles[4], hka_quantiles[1], hka_quantiles[7]
)
hka_forms <- c(
  linear = "HKA_z",
  quadratic = "HKA_z+I(HKA_z^2)",
  natural_spline = spline_term
)
hka_grid <- seq(
  min(baseline$AVG_HKA),
  max(baseline$AVG_HKA),
  length.out = 181
)
hka_bins <- unique(quantile(
  baseline$AVG_HKA,
  c(0, .01, .05, .10, .25, .50, .75, .90, .95, .99, 1)
))
hka_curve_rows <- list()
hka_observed_rows <- list()
for (region in regions) {
  for (model_form in names(hka_forms)) {
    hka_term <- hka_forms[[model_form]]
    right_hand_side <- if (grepl("Medial", region)) {
      paste0("TIME_yc+TIME_yc*BMI_z*(", hka_term, ")")
    } else {
      paste0(
        "TIME_yc+TIME_yc*(", hka_term, ")+TIME_yc*BMI_z+(",
        hka_term, ")*BMI_z"
      )
    }
    model <- if (model_form == "linear" && grepl("Medial", region)) {
      linear_time_models[[region]]
    } else {
      fit_model(region, right_hand_side)
    }
    baseline_reference <- reference_data()[rep(1, length(hka_grid)), ]
    baseline_reference$HKA_z <- (hka_grid - mean_HKA) / sd_HKA
    one_year_reference <- baseline_reference
    one_year_reference$TIME_yc <- baseline_reference$TIME_yc + 1
    hka_curve_rows[[paste(region, model_form)]] <- cbind(
      Region = region,
      Form = model_form,
      HKA = hka_grid,
      estimate_contrast(
        model,
        fixed_matrix(model, one_year_reference) -
          fixed_matrix(model, baseline_reference)
      )
    )
  }

  outcome <- dv_list[[region]]
  slopes <- df %>%
    filter(is.finite(.data[[outcome]])) %>%
    group_by(subject_limb) %>%
    filter(n() >= 2, var(TIME_y) > 0) %>%
    summarise(
      subject = first(subject),
      HKA = first(AVG_HKA),
      slope = cov(TIME_y, .data[[outcome]]) / var(TIME_y),
      .groups = "drop"
    )
  slopes$bin <- cut(slopes$HKA, hka_bins, include.lowest = TRUE)
  hka_observed_rows[[region]] <- slopes %>%
    group_by(bin) %>%
    group_modify(~ {
      mean_slope <- mean(.x$slope)
      participant_scores <- tapply(.x$slope - mean_slope, .x$subject, sum)
      standard_error <- sqrt(sum(participant_scores^2)) / nrow(.x)
      data.frame(
        HKA = median(.x$HKA),
        knees = nrow(.x),
        estimate = mean_slope,
        lower = mean_slope - 1.96 * standard_error,
        upper = mean_slope + 1.96 * standard_error
      )
    }) %>%
    mutate(Region = region)
}
hka_curves <- bind_rows(hka_curve_rows)
hka_observed <- bind_rows(hka_observed_rows)

# Figure 4C: primary and quadratic BMI forms.
bmi_observed <- bind_rows(lapply(regions, function(region) {
  outcome <- dv_list[[region]]
  limb_rates <- df %>%
    group_by(subject_limb) %>%
    filter(sum(!is.na(.data[[outcome]])) >= 2) %>%
    summarise(
      BMI = first(BMI),
      Slope = coef(lm(.data[[outcome]] ~ TIME_y))[2],
      .groups = "drop"
    )
  bmi_bins <- unique(quantile(
    limb_rates$BMI,
    c(0, .01, .05, .1, .25, .5, .75, .9, .95, .99, 1),
    na.rm = TRUE
  ))
  limb_rates %>%
    mutate(bin = cut(BMI, bmi_bins, include.lowest = TRUE)) %>%
    group_by(bin) %>%
    summarise(
      X = median(BMI, na.rm = TRUE),
      Observed = mean(Slope),
      SE = sd(Slope) / sqrt(n()),
      N = n(),
      .groups = "drop"
    ) %>%
    mutate(Compartment = region)
}))
bmi_grid <- seq(
  quantile(baseline$BMI, .01),
  quantile(baseline$BMI, .99),
  length.out = 140
)
bmi_curve_rows <- list()
for (region in regions) {
  quadratic_model <- update(
    primary_models[[region]],
    . ~ . + I(BMI_z^2) + TIME_yc:I(BMI_z^2),
    data = df
  )
  for (model_form in c("Linear", "Quadratic")) {
    model <- if (model_form == "Linear") {
      primary_models[[region]]
    } else {
      quadratic_model
    }
    fixed_coefficients <- fixef(model)
    contrast_matrix <- matrix(
      0,
      length(bmi_grid),
      length(fixed_coefficients),
      dimnames = list(NULL, names(fixed_coefficients))
    )
    contrast_matrix[, "TIME_yc"] <- 1
    contrast_matrix[, "TIME_yc:BMI_z"] <- (bmi_grid - mean_BMI) / sd_BMI
    quadratic_term <- "TIME_yc:I(BMI_z^2)"
    if (quadratic_term %in% names(fixed_coefficients)) {
      contrast_matrix[, quadratic_term] <- ((bmi_grid - mean_BMI) / sd_BMI)^2
    }
    bmi_curve_rows[[paste(region, model_form)]] <- cbind(
      Region = region,
      Form = model_form,
      BMI = bmi_grid,
      estimate_contrast(model, contrast_matrix)
    )
  }
}

plot_data <- list(
  trajectories = trajectories,
  coefficients = coefficients,
  hka_curves = hka_curves,
  hka_observed = hka_observed,
  bmi_curves = bind_rows(bmi_curve_rows),
  bmi_observed = bmi_observed
)
font_dir <- "/Applications/Microsoft Word.app/Contents/Resources/DFonts"
if (file.exists(file.path(font_dir, "Calibri.ttf"))) {
  systemfonts::register_font("Calibri",
    plain = file.path(font_dir, "Calibri.ttf"),
    bold = file.path(font_dir, "Calibrib.ttf")
  )
}
theme_figure <- theme_bw(base_family = "Calibri", base_size = 15) + theme(
  text = element_text(colour = "black"),
  axis.text = element_text(size = 13, colour = "black"),
  axis.title = element_text(size = 15),
  strip.text = element_text(size = 16, face = "bold"),
  strip.background = element_blank(),
  plot.title = element_text(size = 18, face = "bold", margin = margin(b = 10)),
  legend.position = "bottom",
  legend.text = element_text(size = 14),
  legend.title = element_text(size = 14),
  panel.grid.minor = element_blank(),
  panel.grid.major = element_line(colour = "grey92", linewidth = .35),
  panel.border = element_rect(colour = "grey55", linewidth = .5),
  panel.spacing = grid::unit(12, "pt"),
  plot.margin = margin(8, 12, 8, 10)
)
order_regions <- function(data) {
  data$Region <- factor(data$Region, levels = regions)
  data
}
selected <- intersect(script_options, c("4a", "4b", "4c"))
if (!length(selected)) selected <- c("4a", "4b", "4c")
save_figure <- function(figure, panel, design_width) {
  output_width <- 1600 / 300
  output_height <- c(`4a` = 1779, `4b` = 1113, `4c` = 1191)[[panel]] / 300
  typography_scale <- output_width / design_width
  device <- function(filename, width, height, bg, ...) {
    ragg::agg_png(
      filename,
      width = width,
      height = height,
      units = "in",
      res = 600,
      background = bg,
      scaling = typography_scale
    )
  }
  filename <- paste0(
    "supplementary_figure_", panel, "_",
    switch(panel,
      `4a` = "time_linearity",
      `4b` = "hka_linearity",
      `4c` = "bmi_linearity"
    ),
    ".png"
  )
  ggsave(
    file.path(here, filename),
    figure,
    width = output_width,
    height = output_height,
    dpi = 600,
    bg = "white",
    device = device
  )
}

if ("4a" %in% selected) {
  trajectory_data <- order_regions(plot_data$trajectories)
  coefficient_data <- order_regions(plot_data$coefficients)
  colours <- c(Linear = "#D55E00", Flexible = "#0072B2")
  trajectory_plot <- ggplot(
    trajectory_data,
    aes(Time, estimate, colour = Series, fill = Series)
  ) +
    geom_hline(yintercept = 0, colour = "grey70", linewidth = .4) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = .12, colour = NA) +
    geom_line(linewidth = .9) +
    geom_point(size = 2.2) +
    facet_wrap(~Region, ncol = 2, scales = "free_y") +
    scale_colour_manual(values = colours) +
    scale_fill_manual(values = colours) +
    scale_x_continuous(breaks = 0:5) +
    labs(
      title = "A. Common cartilage trajectory", x = "Years from baseline",
      y = "Adjusted change from baseline (mm)", colour = NULL, fill = NULL
    ) +
    theme_figure
  coefficient_data$Series <- factor(
    coefficient_data$Series,
    levels = c("Flexible", "Linear")
  )
  interaction_labels <- setNames(paste0(
    regions, "\n",
    ifelse(grepl("Medial", regions), "Time × BMI × HKA", "Time × HKA²")
  ), regions)
  coefficient_plot <- ggplot(
    coefficient_data,
    aes(estimate, Series, colour = Series)
  ) +
    geom_vline(xintercept = 0, colour = "grey70", linewidth = .4) +
    geom_errorbar(aes(xmin = lower, xmax = upper),
      width = .13,
      orientation = "y", linewidth = .9
    ) +
    geom_point(size = 3) +
    facet_wrap(
      ~Region,
      ncol = 2,
      scales = "free_x",
      labeller = labeller(Region = interaction_labels)
    ) +
    scale_colour_manual(values = colours) +
    scale_y_discrete(labels = c(Flexible = "Flexible\ncommon time", Linear = "Linear")) +
    scale_x_continuous(n.breaks = 3, labels = function(x) sprintf("%.3f", x)) +
    labs(
      title = "B. Stability of the primary interactions",
      x = "Primary interaction coefficient (95% CI)",
      y = NULL
    ) +
    theme_figure +
    theme(legend.position = "none", panel.spacing.x = grid::unit(24, "pt"))
  combined_plot <- trajectory_plot / coefficient_plot +
    plot_layout(heights = c(1.2, 1))
  save_figure(combined_plot, "4a", 9)
}
if ("4b" %in% selected) {
  hka_curve_data <- order_regions(plot_data$hka_curves)
  hka_observed_data <- order_regions(plot_data$hka_observed)
  confidence_band <- hka_curve_data %>%
    filter(
      (grepl("Medial", Region) & Form == "linear") |
        (grepl("Lateral", Region) & Form == "quadratic")
    )
  form_labels <- c(
    linear = "Linear",
    quadratic = "Quadratic",
    natural_spline = "Natural spline"
  )
  hka_plot <- ggplot() +
    geom_ribbon(
      data = confidence_band,
      aes(HKA, ymin = lower, ymax = upper),
      fill = "#3478a8",
      alpha = .16
    ) +
    geom_line(
      data = hka_curve_data,
      aes(HKA, estimate, colour = Form, linetype = Form),
      linewidth = 1.0
    ) +
    geom_errorbar(
      data = hka_observed_data,
      aes(HKA, ymin = lower, ymax = upper),
      width = 0,
      colour = "grey25",
      linewidth = .6
    ) +
    geom_point(
      data = hka_observed_data,
      aes(HKA, estimate, size = knees),
      shape = 21,
      fill = "white",
      colour = "black"
    ) +
    geom_hline(yintercept = 0, colour = "grey50", linewidth = .4) +
    facet_wrap(~Region, ncol = 2, scales = "free_y") +
    scale_colour_manual(
      values = c(
        linear = "#666666",
        quadratic = "#005a9c",
        natural_spline = "#c7522a"
      ),
      labels = form_labels
    ) +
    scale_linetype_manual(
      values = c(
        linear = "solid",
        quadratic = "longdash",
        natural_spline = "dotdash"
      ),
      labels = form_labels
    ) +
    scale_size_continuous(range = c(2, 5), name = "Limbs in observed-rate bin") +
    labs(
      x = "Baseline HKA (degrees; negative = varus)",
      y = "Cartilage-change rate (mm/year)",
      colour = "HKA form",
      linetype = "HKA form"
    ) +
    theme_figure +
    theme(legend.box = "vertical", legend.margin = margin(0, 0, 0, 0))
  save_figure(hka_plot, "4b", 9)
}
if ("4c" %in% selected) {
  bmi_curve_data <- order_regions(plot_data$bmi_curves)
  bmi_observed_data <- plot_data$bmi_observed
  bmi_observed_data$Region <- factor(
    bmi_observed_data$Compartment,
    levels = regions
  )
  bmi_observed_data$label_y <- pmin(
    bmi_observed_data$Observed + 1.96 * bmi_observed_data$SE + .004,
    .03
  )
  near_zero <- abs(bmi_observed_data$label_y) < .009
  bmi_observed_data$label_y[near_zero] <- .006

  for (region in regions) {
    region_rows <- which(bmi_observed_data$Region == region)
    region_rows <- region_rows[order(bmi_observed_data$X[region_rows])]
    for (position in seq_along(region_rows)[-1]) {
      previous <- region_rows[position - 1]
      current <- region_rows[position]
      if (bmi_observed_data$X[current] - bmi_observed_data$X[previous] < 2 &&
        abs(
          bmi_observed_data$label_y[current] -
            bmi_observed_data$label_y[previous]
        ) < .01) {
        bmi_observed_data$label_y[current] <-
          bmi_observed_data$label_y[previous] + .012
      }
    }
  }
  bmi_plot <- ggplot() +
    geom_hline(yintercept = 0, colour = "grey40", linewidth = .5) +
    geom_ribbon(
      data = bmi_curve_data,
      aes(BMI, ymin = lower, ymax = upper, group = Form),
      fill = "#103f73",
      alpha = .08
    ) +
    geom_line(
      data = bmi_curve_data,
      aes(BMI, estimate, linetype = Form),
      colour = "#103f73",
      linewidth = 1
    ) +
    geom_errorbar(
      data = bmi_observed_data,
      aes(X, ymin = Observed - 1.96 * SE, ymax = Observed + 1.96 * SE),
      width = 0,
      colour = "#103f73",
      linewidth = .6
    ) +
    geom_point(
      data = bmi_observed_data,
      aes(X, Observed, colour = "Corrected"),
      shape = 21,
      fill = "white",
      size = 2.4
    ) +
    geom_text(
      data = bmi_observed_data,
      aes(X, label_y, label = N),
      vjust = 0,
      size = 3.6,
      family = "Calibri",
      colour = "#103f73"
    ) +
    facet_wrap(~Region, ncol = 2) +
    scale_linetype_manual(values = c(Linear = "solid", Quadratic = "dashed")) +
    scale_colour_manual(values = c(Corrected = "#103f73"), name = NULL) +
    coord_cartesian(ylim = c(-.14, .04)) +
    labs(
      x = "Baseline BMI (kg/m²)",
      y = "Cartilage change (mm/year)",
      linetype = "Model form"
    ) +
    theme_figure
  save_figure(bmi_plot, "4c", 9)
}
