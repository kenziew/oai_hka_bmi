#!/usr/bin/env Rscript
# Generate Supplementary Table 7 directly from dataset_corrected.csv.

suppressPackageStartupMessages({
  library(lme4)
  library(lmerTest)
  library(dplyr)
  library(splines)
})

arguments <- commandArgs(FALSE)
script <- sub("^--file=", "", arguments[grepl("^--file=", arguments)][1])
here <- dirname(normalizePath(script))
tables_dir <- normalizePath(file.path(here, ".."))
root <- normalizePath(file.path(tables_dir, "../.."))
dataset_path <- file.path(root, "updated_analyses/dataset_corrected.csv")
output_path <- file.path(here, "supplementary_table_7_combined.txt")

source(file.path(tables_dir, "table_helpers.R"))
options(oai.primary.definitions_only = TRUE)
source(file.path(root, "updated_analyses/02_analysis.R"))

# 1. Read the corrected released dataset.
initialize_primary_data(dataset_path, globalenv())
df$TIME_f <- factor(df$TIME_y)
regions <- c("Medial Femur", "Medial Tibia", "Lateral Femur", "Lateral Tibia")

fit_model <- function(region, right_hand_side, reml = FALSE) {
  message("Reproducing Table 7 estimates: ", region)
  lmer(
    as.formula(paste(
      dv_list[[region]], "~", right_hand_side,
      "+ AGE_z + SEX_1_MALE + KL +", re
    )),
    data = df,
    REML = reml,
    control = ctrl
  )
}

model_contrast <- function(model, contrast_matrix) {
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
  model.matrix(
    delete.response(terms(reformulas::nobars(formula(model)))),
    new_data
  )
}

# 2A. Compare linear time with a flexible common time trajectory.
interaction_coefficients <- list()
linear_time_models <- list()
for (region in regions) {
  if (region %in% medial_regions) {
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
    target_term <- if (region %in% medial_regions) {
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
    interaction_coefficients[[paste(region, model_form)]] <- cbind(
      Region = region,
      Series = model_form,
      model_contrast(model, contrast_matrix)
    )
  }
}
interaction_coefficients <- bind_rows(interaction_coefficients)
table7a <- do.call(rbind, lapply(regions, function(region) {
  region_rows <- interaction_coefficients[
    interaction_coefficients$Region == region,
  ]
  linear <- region_rows[region_rows$Series == "Linear", ]
  flexible <- region_rows[region_rows$Series == "Flexible", ]
  data.frame(
    Region = region,
    Interaction = if (region %in% medial_regions) {
      "Time x BMI x HKA"
    } else {
      "Time x HKA²"
    },
    Linear = linear$estimate,
    Linear_lower = linear$lower,
    Linear_upper = linear$upper,
    Flexible = flexible$estimate,
    Flexible_lower = flexible$lower,
    Flexible_upper = flexible$upper,
    Change_magnitude_pct = 100 * (
      abs(flexible$estimate) / abs(linear$estimate) - 1
    )
  )
}))

# 2B. Compare linear, quadratic, and natural-spline HKA forms.
baseline <- df[df$TIME_y == 0, ]
hka_quantiles <- quantile(baseline$HKA_z, c(.01, .10, .25, .50, .75, .90, .99))
spline_term <- sprintf(
  "splines::ns(HKA_z, knots=%.12f, Boundary.knots=c(%.12f, %.12f))",
  hka_quantiles[4],
  hka_quantiles[1],
  hka_quantiles[7]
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
hka_curves <- list()
hka_observed <- list()
for (region in regions) {
  for (model_form in names(hka_forms)) {
    hka_term <- hka_forms[[model_form]]
    right_hand_side <- if (region %in% medial_regions) {
      paste0("TIME_yc+TIME_yc*BMI_z*(", hka_term, ")")
    } else {
      paste0(
        "TIME_yc+TIME_yc*(", hka_term, ")+TIME_yc*BMI_z+(",
        hka_term, ")*BMI_z"
      )
    }
    model <- if (model_form == "linear" && region %in% medial_regions) {
      linear_time_models[[region]]
    } else {
      fit_model(region, right_hand_side)
    }
    baseline_reference <- reference_data()[rep(1, length(hka_grid)), ]
    baseline_reference$HKA_z <- (hka_grid - mean_HKA) / sd_HKA
    one_year_reference <- baseline_reference
    one_year_reference$TIME_yc <- baseline_reference$TIME_yc + 1
    hka_curves[[paste(region, model_form)]] <- cbind(
      Region = region,
      Form = model_form,
      HKA = hka_grid,
      model_contrast(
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
  hka_observed[[region]] <- slopes %>%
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
hka_curves <- bind_rows(hka_curves)
hka_observed <- bind_rows(hka_observed)
hka_gap_rows <- list()
for (region in regions) {
  observed <- hka_observed %>%
    filter(
      Region == region,
      HKA >= quantile(baseline$AVG_HKA, .01),
      HKA <= quantile(baseline$AVG_HKA, .99)
    )
  for (model_form in names(hka_forms)) {
    curve <- hka_curves %>% filter(Region == region, Form == model_form)
    difference <- mean(abs(
      approx(
        curve$HKA,
        curve$estimate,
        xout = observed$HKA,
        rule = 2
      )$y - observed$estimate
    ))
    hka_gap_rows[[length(hka_gap_rows) + 1]] <- data.frame(
      Region = region,
      Form = model_form,
      Mean_absolute_difference = difference
    )
  }
}
table7b <- tidyr::pivot_wider(
  bind_rows(hka_gap_rows),
  id_cols = Region,
  names_from = Form,
  values_from = Mean_absolute_difference
)
table7b$Selected_form <- c(
  "linear", "linear", "quadratic", "quadratic"
)[match(table7b$Region, regions)]

# 2C. Compare linear and quadratic BMI forms.
primary_models <- lapply(regions, fit_primary)
names(primary_models) <- regions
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

bmi_checks <- list()
for (region in regions) {
  quadratic_model <- update(
    primary_models[[region]],
    . ~ . + I(BMI_z^2) + TIME_yc:I(BMI_z^2),
    data = df
  )
  observed <- bmi_observed %>% filter(Compartment == region)
  mean_absolute_difference <- function(model) {
    coefficients <- fixef(model)
    bmi_z <- (observed$X - mean_BMI) / sd_BMI
    prediction <- coefficients["TIME_yc"] +
      coefficients["TIME_yc:BMI_z"] * bmi_z
    if ("TIME_yc:I(BMI_z^2)" %in% names(coefficients)) {
      prediction <- prediction +
        coefficients["TIME_yc:I(BMI_z^2)"] * bmi_z^2
    }
    mean(abs(observed$Observed - prediction))
  }
  linear_difference <- mean_absolute_difference(primary_models[[region]])
  quadratic_difference <- mean_absolute_difference(quadratic_model)
  quadratic_term <- coef(summary(quadratic_model))["TIME_yc:I(BMI_z^2)", ]
  bmi_checks[[region]] <- c(
    linear_difference,
    quadratic_difference,
    linear_difference - quadratic_difference,
    quadratic_term["Estimate"],
    quadratic_term["Pr(>|t|)"]
  )
}
table7c <- do.call(rbind, lapply(regions, function(region) {
  values <- bmi_checks[[region]]
  data.frame(
    Region = region,
    Linear_mean_absolute_difference = values[1],
    Quadratic_mean_absolute_difference = values[2],
    Absolute_improvement = values[3],
    Time_x_BMI_squared_coefficient = values[4],
    p_value = values[5]
  )
}))

format_number <- function(value, digits = 4) {
  sprintf(paste0("%.", digits, "f"), value)
}
format_interaction <- function(row, prefix) {
  sprintf(
    "%+.4f (%+.4f, %+.4f)",
    row[[prefix]],
    row[[paste0(prefix, "_lower")]],
    row[[paste0(prefix, "_upper")]]
  )
}

rows <- list(
  "A. Time linearity",
  c(
    "Region", "Primary interaction", "Linear estimate (95% CI)",
    "Flexible estimate (95% CI)", "Change in magnitude (%)"
  )
)
for (index in seq_len(nrow(table7a))) {
  row <- table7a[index, ]
  rows[[length(rows) + 1]] <- c(
    row$Region,
    row$Interaction,
    format_interaction(row, "Linear"),
    format_interaction(row, "Flexible"),
    format_number(row$Change_magnitude_pct, 2)
  )
}

rows[[length(rows) + 1]] <- "B. HKA linearity"
rows[[length(rows) + 1]] <- c(
  "Region", "Linear mean absolute difference (mm/year)",
  "Quadratic mean absolute difference (mm/year)",
  "Natural-spline mean absolute difference (mm/year)", "Selected form"
)
for (index in seq_len(nrow(table7b))) {
  row <- table7b[index, ]
  rows[[length(rows) + 1]] <- c(
    row$Region,
    format_number(row$linear),
    format_number(row$quadratic),
    format_number(row$natural_spline),
    row$Selected_form
  )
}

rows[[length(rows) + 1]] <- "C. BMI linearity"
rows[[length(rows) + 1]] <- c(
  "Region", "Linear mean absolute difference (mm/year)",
  "Quadratic mean absolute difference (mm/year)",
  "Absolute improvement (mm/year)", "Time × BMI² coefficient",
  "Time × BMI² p value"
)
for (index in seq_len(nrow(table7c))) {
  row <- table7c[index, ]
  rows[[length(rows) + 1]] <- c(
    row$Region,
    format_number(row$Linear_mean_absolute_difference),
    format_number(row$Quadratic_mean_absolute_difference),
    format_number(row$Absolute_improvement),
    format_number(row$Time_x_BMI_squared_coefficient),
    format_p_value_text(row$p_value)
  )
}
write_tsv(rows, output_path)
