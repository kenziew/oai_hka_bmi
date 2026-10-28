#!/usr/bin/env Rscript
# Generate Supplementary Tables 5A-D directly from dataset_corrected.csv.
suppressPackageStartupMessages({
  library(lme4)
  library(lmerTest)
  library(dplyr)
})

arguments <- commandArgs(FALSE)
script_argument <- arguments[grepl("^--file=", arguments)]
script_dir <- dirname(normalizePath(sub("^--file=", "", script_argument[1])))
source(file.path(script_dir, "../table_helpers.R"))
project_root <- normalizePath(file.path(script_dir, "../../.."))
options(oai.primary.definitions_only = TRUE)
source(file.path(project_root, "updated_analyses/02_analysis.R"))
initialize_primary_data(
  file.path(project_root, "updated_analyses/dataset_corrected.csv"),
  globalenv()
)

ordinal <- function(value) {
  paste0(value, ifelse(value == 1, "st", "th"))
}

predict_thickness <- function(model, prediction_grid) {
  fixed_formula <- delete.response(terms(reformulas::nobars(formula(model))))
  design <- model.matrix(
    fixed_formula,
    prediction_grid,
    contrasts.arg = attr(getME(model, "X"), "contrasts")
  )
  design <- design[, names(fixef(model)), drop = FALSE]
  covariance <- as.matrix(vcov(model))

  prediction_grid$Estimate <- drop(design %*% fixef(model))
  prediction_grid$SE <- sqrt(rowSums((design %*% covariance) * design))
  prediction_grid$Lower <- prediction_grid$Estimate - 1.96 * prediction_grid$SE
  prediction_grid$Upper <- prediction_grid$Estimate + 1.96 * prediction_grid$SE

  stopifnot(
    nrow(prediction_grid) == 50,
    all(is.finite(prediction_grid$SE)),
    max(abs(
      prediction_grid$Estimate - predict(model, prediction_grid, re.form = NA)
    )) < 1e-10
  )
  prediction_grid
}

make_prediction_grid <- function(model, hka_values, bmi_values, constants) {
  model_data <- model.frame(model)
  grid <- expand.grid(
    HKA_index = seq_along(hka_values),
    BMI_index = seq_along(bmi_values),
    Year = c(0, 5)
  )
  grid$HKA <- hka_values[grid$HKA_index]
  grid$BMI <- bmi_values[grid$BMI_index]
  grid$TIME_yc <- grid$Year - constants$mean_TIME_y
  grid$HKA_z <- (grid$HKA - constants$mean_HKA) / constants$sd_HKA
  grid$BMI_z <- (grid$BMI - constants$mean_BMI) / constants$sd_BMI
  grid$AGE_z <- 0
  grid$SEX_1_MALE <- factor("Male", levels = levels(model_data$SEX_1_MALE))
  grid$KL <- factor("0", levels = levels(model_data$KL))
  predict_thickness(model, grid)
}

make_prediction_table <- function(
  predictions,
  hka_percentiles,
  hka_values,
  bmi_percentiles,
  bmi_values
) {
  header <- c(
    "HKA Percentile | Angle (°)",
    paste0(
      "BMI ", ordinal(bmi_percentiles), " | ", bmi_values, " kg/m²"
    )
  )
  rows <- list(header)

  for (hka_index in seq_along(hka_values)) {
    cells <- vapply(seq_along(bmi_values), function(bmi_index) {
      values <- predictions[
        predictions$HKA_index == hka_index &
          predictions$BMI_index == bmi_index,
      ]
      values <- values[order(values$Year), ]
      stopifnot(identical(values$Year, c(0, 5)))

      displayed_values <- sprintf(
        "%dy | %.2f [%.2f, %.2f]",
        values$Year,
        values$Estimate,
        values$Lower,
        values$Upper
      )
      paste(displayed_values, collapse = " | ")
    }, character(1))

    rows[[length(rows) + 1]] <- c(
      paste0(
        ordinal(hka_percentiles[hka_index]),
        " | ",
        sprintf("%.1f", hka_values[hka_index])
      ),
      cells
    )
  }
  rows
}

percentiles <- c(1, 25, 50, 75, 99)
# Match the publication table: the displayed HKA and BMI percentile values are
# also the values supplied to predict(), so readers can reproduce every cell
# directly from the column and row headings.
hka_values <- round(
  as.numeric(quantile(df_base$AVG_HKA, percentiles / 100, na.rm = TRUE)),
  1
)
bmi_values <- round(
  as.numeric(quantile(df_base$BMI, percentiles / 100, na.rm = TRUE)),
  0
)
regions <- c("Medial Femur", "Medial Tibia", "Lateral Femur", "Lateral Tibia")
models <- lapply(regions, fit_primary)
names(models) <- regions
constants <- list(
  mean_HKA = mean_HKA,
  sd_HKA = sd_HKA,
  mean_BMI = mean_BMI,
  sd_BMI = sd_BMI,
  mean_TIME_y = mean_TIME_y
)

for (region_index in seq_along(regions)) {
  model <- models[[regions[region_index]]]
  predictions <- make_prediction_grid(
    model,
    hka_values,
    bmi_values,
    constants
  )
  rows <- make_prediction_table(
    predictions,
    percentiles,
    hka_values,
    percentiles,
    bmi_values
  )
  output_name <- paste0(
    "supplementary_table_5",
    tolower(LETTERS[region_index]),
    ".txt"
  )
  write_tsv(rows, file.path(script_dir, output_name))
}

cat(
  "Verified 200 displayed means against predict(); ",
  "CIs use the full fixed-effect covariance matrix.\n",
  sep = ""
)
