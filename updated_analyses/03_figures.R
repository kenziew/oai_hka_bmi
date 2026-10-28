# Generate the three main manuscript figures from the corrected analytic cohort.
# Figures 2 and 3 use the medial cartilage models. Figure 4 uses the shared
# five- and ten-year TKR models. The reference group has KL 0 at every matched
# analytic visit.
library(lme4)
library(lmerTest)
library(dplyr)
library(broom.mixed)
library(ggplot2)
library(viridis)
library(scales)
library(patchwork)
library(sandwich)

fontdir <- "/Applications/Microsoft Word.app/Contents/Resources/DFonts"
systemfonts::register_font("Calibri",
  plain = file.path(fontdir, "Calibri.ttf"),
  bold = file.path(fontdir, "Calibrib.ttf"),
  italic = file.path(fontdir, "Calibrii.ttf"),
  bolditalic = file.path(fontdir, "Calibriz.ttf")
)
update_geom_defaults("text", list(family = "Calibri"))

# Load the cohort and model definitions without running the analysis report.
.self <- tryCatch(
  dirname(rstudioapi::getSourceEditorContext()$path),
  error = function(e) {
    command_arguments <- commandArgs(trailingOnly = FALSE)
    script_file <- sub(
      "^--file=", "",
      command_arguments[grep("^--file=", command_arguments)]
    )
    if (length(script_file)) {
      normalizePath(dirname(script_file))
    } else {
      normalizePath(getwd())
    }
  }
)
ARM <- "corrected"
.old_primary_option <- getOption("oai.primary.definitions_only")
options(oai.primary.definitions_only = TRUE)
source(file.path(.self, "02_analysis.R"))
options(oai.primary.definitions_only = .old_primary_option)
tkr_only <- "--tkr-only" %in% commandArgs(trailingOnly = TRUE)
if (!tkr_only) {
  initialize_primary_data(file.path(.self, "dataset_corrected.csv"))
  script_dir <- .self
  out_dir <- OUT_DIR
  fig_dvs <- dv_list[medial_regions]
  kl_long <- visit_kl_data(df)
  kl0_stable <- select_kl0_reference(kl_long, df, final_visit = 8L)

  # Count each participant or limb once when constructing percentile grids.
  get_percentiles <- function(df, var, probs = c(1, 5, 10, 25, 50, 75, 90, 95, 99),
                              digits = 2, by = "subject_limb") {
    if (max(probs) > 1) probs <- probs / 100
    # Count each unit once (not weighted by number of visits): HKA varies by limb
    # (by = "subject_limb"), BMI is a person-level variable (by = "subject").
    values <- if (by %in% names(df)) {
      df[[var]][!duplicated(df[[by]])]
    } else {
      df[[var]]
    }
    round(unname(quantile(values, probs = probs, na.rm = TRUE)), digits)
  }
  medial_models <- lapply(fig_dvs, function(dv) fit_3way(df, dv, "BMI_z"))
  names(medial_models) <- names(fig_dvs)

  kl0_limbs <- df %>%
    semi_join(kl0_stable, by = c("subject", "limb")) %>%
    filter(!is.na(KL), !is.na(AVG_HKA), !is.na(BMI), !is.na(AGE_Y))

  healthy_reference <- function(dv) {
    model_formula <- as.formula(paste0(
      dv,
      " ~ TIME_yc * HKA_z * BMI_z + AGE_z + SEX_1_MALE + ",
      re
    ))
    model <- lmer(
      model_formula,
      data = kl0_limbs,
      na.action = na.omit,
      control = ctrl
    )
    fixed_effects <- broom.mixed::tidy(model, effects = "fixed")
    rate <- fixed_effects$estimate[fixed_effects$term == "TIME_yc"]

    limb_rates <- kl0_limbs %>%
      group_by(subject, limb) %>%
      summarise(change_rate = (last(.data[[dv]]) - first(.data[[dv]])) /
        (max(TIME_y) - min(TIME_y)), .groups = "drop") %>%
      filter(is.finite(change_rate))

    list(rate = rate, sd = sd(limb_rates$change_rate, na.rm = TRUE))
  }

  ref_thinning <- lapply(fig_dvs, healthy_reference)
  names(ref_thinning) <- names(fig_dvs)
  # 4b. SHARED FIGURE STYLING (congruent sizing across all three figures)
  FIG_TITLE_SIZE <- 22 # panel / plot titles (bold)
  FIG_AXIS_TITLE <- 19 # x & y axis titles
  FIG_AXIS_TEXT <- 17 # x & y tick labels
  FIG_STRIP_TEXT <- 18 # facet strip labels (Fig 2)
  FIG_LEGEND_TITLE <- 19
  FIG_LEGEND_TEXT <- 17
  FIG_TAG_SIZE <- 28 # A / B panel tags

  # Apply consistent text styling on top of any base theme (all text black/bold).
  theme_fig <- function(base = theme_minimal(base_size = 14, base_family = "Calibri")) {
    base +
      theme(
        text = element_text(family = "Calibri", colour = "black"),
        plot.title = element_text(
          hjust = 0.5, face = "bold",
          size = FIG_TITLE_SIZE, colour = "black"
        ),
        axis.title = element_text(size = FIG_AXIS_TITLE, colour = "black"),
        axis.title.x = element_text(margin = margin(t = 14)),
        axis.title.y = element_text(margin = margin(r = 14)),
        axis.text = element_text(size = FIG_AXIS_TEXT, colour = "black"),
        legend.title = element_text(size = FIG_LEGEND_TITLE, colour = "black"),
        legend.text = element_text(size = FIG_LEGEND_TEXT, colour = "black"),
        panel.grid.minor = element_blank()
      )
  }
  # 5. FIGURE 1 — RATE OF THINNING vs. HKA, BY BMI PERCENTILE
  # Annual thinning rate (slope of thickness on time) as a function of HKA, for a
  # set of BMI percentiles. A grey dashed line marks the model's mean thinning
  # rate; a green band marks the baseline-through-follow-up KL 0 reference rate ± 1 SD.
  make_slope_panel <- function(model, df, dv_label,
                               ref_rate, ref_sd,
                               xlim = c(-11, 11),
                               ylim = c(-0.09, 0.06),
                               y_breaks = seq(-0.08, 0.06, by = 0.02)) {
    HKA_vals <- get_percentiles(df, "AVG_HKA", digits = 1)
    BMI_vals <- get_percentiles(df, "BMI", digits = 0, by = "subject")

    fe <- fixef(model)
    bT <- unname(fe["TIME_yc"])
    bTH <- unname(fe["TIME_yc:HKA_z"])
    bTE <- unname(fe["TIME_yc:BMI_z"])
    bTHE <- unname(fe["TIME_yc:HKA_z:BMI_z"])
    if (is.na(bTHE)) bTHE <- 0

    grid <- expand.grid(HKA = HKA_vals, BMI = BMI_vals)
    grid$slope <- mapply(function(HKA, BMI) {
      Hz <- (HKA - mean_HKA) / sd_HKA
      Ez <- (BMI - mean_BMI) / sd_BMI
      bT + bTH * Hz + bTE * Ez + bTHE * Hz * Ez
    }, grid$HKA, grid$BMI)

    slope_ref <- bT # mean rate of thinning (grey line)
    mean_label <- sprintf("mean HKA = %.1f°", mean_HKA)

    ggplot(grid, aes(
      x = HKA, y = slope,
      color = factor(BMI), group = BMI
    )) +
      # Healthy reference band (±1 SD) behind everything
      annotate("rect",
        xmin = -Inf, xmax = Inf,
        ymin = ref_rate - ref_sd, ymax = ref_rate + ref_sd,
        fill = "darkgreen", alpha = 0.12
      ) +
      geom_hline(
        yintercept = ref_rate, color = "darkgreen",
        linetype = "longdash", linewidth = 0.7
      ) +
      annotate("text",
        x = xlim[2] - 0.2, y = ref_rate,
        label = "Healthy\nRange\n(±1 SD)", color = "darkgreen",
        hjust = 1, vjust = -0.2, lineheight = 0.85, size = 4.5,
        fontface = "italic"
      ) +
      # Slope lines per BMI percentile
      geom_line(linewidth = 1.15) +
      geom_point(size = 2.3) +
      geom_vline(xintercept = 0, linetype = "dotted", color = "black") +
      geom_vline(
        xintercept = mean_HKA, linetype = "dashed", color = "black",
        linewidth = 0.8
      ) +
      geom_hline(
        yintercept = slope_ref, linetype = "dashed", color = "grey30",
        linewidth = 0.8
      ) +
      scale_color_viridis_d(name = "BMI (kg/m²)") +
      coord_cartesian(xlim = xlim, ylim = ylim) +
      scale_y_continuous(breaks = y_breaks) +
      annotate("text",
        x = mean_HKA, y = ylim[2], label = mean_label,
        vjust = 1.4, hjust = 1.1, size = 6
      ) +
      annotate("text",
        x = xlim[2] - 0.2, y = slope_ref,
        label = "mean rate of\nchange", vjust = 1.1, hjust = 1,
        lineheight = 0.85, size = 4.5
      ) +
      annotate("text",
        x = xlim[1] + 2.2, y = ylim[1], label = "Varus",
        hjust = 0, vjust = 0.8, size = 6
      ) +
      annotate("text",
        x = xlim[2] - 2.2, y = ylim[1], label = "Valgus",
        hjust = 1, vjust = 0.8, size = 6
      ) +
      labs(
        title = dv_label, x = "Hip–Knee–Ankle Angle (°)",
        y = "Rate of Change (mm/year)"
      ) +
      theme_fig()
  }

  fig1_panels <- lapply(names(fig_dvs), function(label) {
    make_slope_panel(medial_models[[label]], df, label,
      ref_rate = ref_thinning[[label]]$rate,
      ref_sd   = ref_thinning[[label]]$sd
    )
  })

  fig1 <- fig1_panels[[1]] + fig1_panels[[2]] +
    plot_layout(ncol = 2, guides = "collect") +
    plot_annotation(tag_levels = "A") &
    theme(
      legend.position = "bottom",
      legend.title = element_text(size = FIG_LEGEND_TITLE, colour = "black"),
      legend.text = element_text(size = FIG_LEGEND_TEXT, colour = "black"),
      legend.key.width = unit(1.2, "cm"),
      plot.tag = element_text(family = "Calibri", size = FIG_TAG_SIZE, face = "bold", colour = "black")
    ) &
    guides(color = guide_legend(nrow = 1, override.aes = list(size = 4, linewidth = 1.5)))

  ggsave(file.path(out_dir, "figure2.png"), fig1,
    width = 15, height = 6.5, dpi = 600, bg = "white", device = ragg::agg_png
  )
  # 6. FIGURE 2 — PREDICTED THICKNESS TRAJECTORIES
  # Predicted cartilage thickness over time, faceted by BMI percentile and
  # coloured by HKA. Dashed black line = trajectory at the mean HKA.
  make_traj_panel <- function(model, df, dv_label,
                              bmi_probs = c(1, 25, 50, 75, 99),
                              y_lims = c(1.0, 3.0)) {
    hka_values <- get_percentiles(df, "AVG_HKA", digits = 1)
    bmi_values <- get_percentiles(
      df,
      "BMI",
      probs = bmi_probs,
      digits = 0,
      by = "subject"
    )
    time_values <- sort(unique(df$time_since_baseline))

    reference_sex <- "Male"
    reference_kl <- levels(df$KL)[1]

    build_predictions <- function(hka_sequence, fixed_hka_z = NULL) {
      prediction_data <- expand.grid(
        time_months = time_values,
        HKA = hka_sequence,
        BMI = bmi_values
      )
      prediction_data$TIME_y <- prediction_data$time_months / 12
      prediction_data$TIME_yc <- prediction_data$TIME_y - mean_TIME_y
      prediction_data$HKA_z <- if (is.null(fixed_hka_z)) {
        (prediction_data$HKA - mean_HKA) / sd_HKA
      } else {
        fixed_hka_z
      }
      prediction_data$BMI_z <- (prediction_data$BMI - mean_BMI) / sd_BMI
      prediction_data$AGE_z <- 0
      prediction_data$SEX_1_MALE <- factor(
        reference_sex,
        levels = levels(df$SEX_1_MALE)
      )
      prediction_data$KL <- factor(reference_kl, levels = levels(df$KL))
      prediction_data$pred_dv <- predict(
        model,
        newdata = prediction_data,
        re.form = NA
      )
      prediction_data
    }

    prediction_data <- build_predictions(hka_values)
    neutral <- build_predictions(mean_HKA, fixed_hka_z = 0)

    facet_lab <- function(x) paste0("BMI = ", x)

    ggplot(prediction_data, aes(
      x = time_months, y = pred_dv,
      group = interaction(HKA, BMI), color = HKA
    )) +
      geom_line(linewidth = 1.1) +
      geom_line(
        data = neutral, aes(x = time_months, y = pred_dv, group = BMI),
        inherit.aes = FALSE, linetype = "22", color = "black",
        linewidth = 1.1
      ) +
      facet_wrap(~BMI, nrow = 1, labeller = labeller(BMI = facet_lab)) +
      scale_color_gradient2(
        low = "#B2182B", mid = "white", high = "#2166AC",
        midpoint = clinical_neutral, limits = range(hka_values),
        breaks = hka_values, name = "HKA (°)"
      ) +
      coord_cartesian(ylim = y_lims) +
      scale_x_continuous(breaks = time_values, labels = time_values / 12) +
      labs(
        title = dv_label,
        x = "Years since baseline", y = "Cartilage Thickness (mm)"
      ) +
      theme_fig() +
      theme(
        strip.text = element_text(size = FIG_STRIP_TEXT, colour = "black"),
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA)
      ) +
      guides(color = guide_colorbar(
        title.position = "top",
        # gap under the title so "HKA (°)" clears the
        # topmost break label (7.3) on the colourbar
        title.theme = element_text(
          size = FIG_LEGEND_TITLE, colour = "black",
          margin = margin(b = 10)
        ),
        barheight = unit(3.4, "inches"),
        barwidth = unit(0.3, "inches"),
        ticks.colour = "black"
      ))
  }

  fig2_panels <- lapply(names(fig_dvs), function(label) {
    make_traj_panel(medial_models[[label]], df, label)
  })

  fig2 <- fig2_panels[[1]] / fig2_panels[[2]] +
    plot_layout(ncol = 1, guides = "collect") +
    plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(family = "Calibri", size = FIG_TAG_SIZE, face = "bold", colour = "black"))

  ggsave(file.path(out_dir, "figure3.png"), fig2,
    width = 12, height = 8.5, dpi = 600, bg = "white", device = ragg::agg_png
  )
  # 7. FIGURE 4 — TKR ODDS RATIO BY DEGREE OF MALALIGNMENT
} # End cartilage figure generation; --tkr-only skips these models and outputs.
out_dir <- file.path(.self, "output")

# Shared main-effects TKR models, using full-precision coefficients and reference.
# Symmetry is imposed by absolute HKA deviation from the persistent KL 0 mean.
make_tkr_figure <- function(result, out_dir) {
  stopifnot(all(result$results$interaction_p >= 0.05))
  reference_hka <- result$reference
  hka_values <- round(unname(quantile(
    result$data$AVG_HKA,
    c(.01, .05, .10, .25, .50, .75, .90, .95, .99)
  )), 1)
  font_dir <- "/Applications/Microsoft Word.app/Contents/Resources/DFonts"
  systemfonts::register_font("Calibri",
    plain = file.path(font_dir, "Calibri.ttf"),
    bold = file.path(font_dir, "Calibrib.ttf")
  )
  plot_data <- lapply(c("5", "10"), function(horizon) {
    model <- result$fits[[horizon]]$reduced
    covariance <- result$vcovs[[horizon]]$reduced
    beta <- unname(coef(model)["HKA_z"]) / result$scale_sd["HKA_dev"]
    standard_error <- sqrt(covariance["HKA_z", "HKA_z"]) /
      result$scale_sd["HKA_dev"]
    predict_curve <- function(hka) {
      deviation <- abs(hka - reference_hka)
      data.frame(
        HKA = hka,
        OR = exp(beta * deviation),
        lower = exp((beta - 1.96 * standard_error) * deviation),
        upper = exp((beta + 1.96 * standard_error) * deviation)
      )
    }
    points <- predict_curve(hka_values)
    curve_hka <- sort(unique(c(
      seq(min(hka_values), max(hka_values), length.out = 400),
      reference_hka
    )))
    curve <- predict_curve(curve_hka)
    # Confirm plot predictions and confidence limits against direct model contrasts.
    prediction_data <- result$analysis_sets[[horizon]][rep(1, length(hka_values)), ]
    prediction_data$HKA_z <- (
      abs(hka_values - reference_hka) - result$scale_mean["HKA_dev"]
    ) / result$scale_sd["HKA_dev"]
    reference_data <- prediction_data
    reference_data$HKA_z <- (0 - result$scale_mean["HKA_dev"]) /
      result$scale_sd["HKA_dev"]
    contrast_matrix <-
      model.matrix(delete.response(terms(model)), prediction_data) -
      model.matrix(delete.response(terms(model)), reference_data)
    log_or <- drop(contrast_matrix %*% coef(model))
    direct_standard_error <- sqrt(rowSums(
      (contrast_matrix %*% covariance) * contrast_matrix
    ))
    stopifnot(
      max(abs(exp(log_or) - points$OR)) < 1e-12,
      max(abs(exp(log_or - 1.96 * direct_standard_error) - points$lower)) < 1e-12,
      max(abs(exp(log_or + 1.96 * direct_standard_error) - points$upper)) < 1e-12,
      predict_curve(reference_hka)$OR == 1
    )
    list(horizon = horizon, points = points, curve = curve)
  })
  y_max <- max(vapply(
    plot_data,
    function(data) max(data$curve$upper),
    numeric(1)
  )) * 1.08
  panels <- lapply(plot_data, function(data) {
    ggplot2::ggplot(data$curve, ggplot2::aes(HKA, OR)) +
      ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), fill = "blue", alpha = .13) +
      ggplot2::geom_line(colour = "grey55", linewidth = 1) +
      ggplot2::geom_point(data = data$points, colour = "blue", size = 3.3) +
      ggplot2::geom_text(
        data = data$points, ggplot2::aes(label = sprintf("%.2fx", OR)),
        vjust = -1, size = 6.2, fontface = "bold", family = "Calibri"
      ) +
      ggplot2::geom_vline(xintercept = reference_hka, linetype = "dashed", linewidth = .5) +
      ggplot2::annotate("text",
        x = reference_hka - .25, y = y_max * .94,
        label = sprintf("Reference HKA = %.1f°", reference_hka), hjust = 1, vjust = 1,
        size = 6.4, family = "Calibri"
      ) +
      ggplot2::scale_x_continuous(breaks = seq(-10, 8, 2)) +
      ggplot2::coord_cartesian(xlim = c(-10, 8), ylim = c(.8, y_max)) +
      ggplot2::labs(
        title = sprintf("%s-Year TKR Odds by Malalignment", data$horizon),
        x = "Hip–Knee–Ankle Angle (°)",
        y = sprintf("TKR Odds Ratio (Ref = %.1f°)", reference_hka)
      ) +
      ggplot2::theme_classic(base_size = 20, base_family = "Calibri") +
      ggplot2::theme(
        text = ggplot2::element_text(colour = "black"),
        plot.title = ggplot2::element_text(hjust = .5, face = "bold", size = 27),
        panel.grid.major = ggplot2::element_line(colour = "grey92", linewidth = .5),
        axis.text = ggplot2::element_text(colour = "black", size = 22),
        axis.title = ggplot2::element_text(size = 23),
        axis.title.x = ggplot2::element_text(margin = ggplot2::margin(t = 10)),
        axis.title.y = ggplot2::element_text(margin = ggplot2::margin(r = 10)),
        plot.margin = ggplot2::margin(10, 14, 10, 10)
      )
  })
  figure <- (panels[[1]] | panels[[2]]) +
    patchwork::plot_annotation(tag_levels = "A") &
    ggplot2::theme(plot.tag = ggplot2::element_text(family = "Calibri", face = "bold", size = 29))
  ggplot2::ggsave(file.path(out_dir, "figure4.png"), figure,
    width = 14, height = 6.3, dpi = 600,
    bg = "white", device = ragg::agg_png
  )
  invisible(list(plot = figure, data = plot_data))
}

tkr_results <- fit_tkr_windows(.self)
make_tkr_figure(tkr_results, out_dir)
or_per_degree <- tkr_results$results$hka_or_per_degree[1]
# 8. DONE
if (!tkr_only) {
  cat("Figures written to:\n", file.path(out_dir, "figure2.png"), "\n", file.path(out_dir, "figure3.png"), "\n")
  cat("Healthy reference (observed KL 0, baseline-through-follow-up):\n")
  for (label in names(fig_dvs)) cat(sprintf("  %-13s rate = %.6f mm/yr, SD = %.6f mm/yr\n", label, ref_thinning[[label]]$rate, ref_thinning[[label]]$sd))
}
cat("Figure 4 written to:", file.path(out_dir, "figure4.png"), "\n")
cat(sprintf("TKR reference HKA: %.15f degrees\n", tkr_results$reference))
for (i in seq_len(nrow(tkr_results$results))) {
  result <- tkr_results$results[i, ]
  cat(sprintf(
    "%d-year OR per degree of deviation: %.2f\n",
    result$horizon_years,
    result$hka_or_per_degree
  ))
}
