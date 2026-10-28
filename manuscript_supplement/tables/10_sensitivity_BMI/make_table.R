#!/usr/bin/env Rscript
# Generate Supplementary Table 10 directly from dataset_corrected.csv.

suppressPackageStartupMessages({
  library(lmerTest)
  library(dplyr)
})

arguments <- commandArgs(FALSE)
script <- sub("^--file=", "", arguments[grepl("^--file=", arguments)][1])
here <- dirname(normalizePath(script))
tables_dir <- normalizePath(file.path(here, ".."))
root <- normalizePath(file.path(tables_dir, "../.."))
dataset_path <- file.path(root, "updated_analyses/dataset_corrected.csv")
output_path <- file.path(here, "supplementary_table_10_bmi.txt")

source(file.path(tables_dir, "table_helpers.R"))
options(oai.primary.definitions_only = TRUE)
source(file.path(root, "updated_analyses/02_analysis.R"))

# 1. Read the corrected released dataset and create the alternative BMI measures.
initialize_primary_data(dataset_path, globalenv())
df$BMI_tv_z <- as.numeric(scale(df$BMI_VISIT))
baseline <- df[df$time_since_baseline == 0, , drop = FALSE]
bmi_mean_center <- mean(baseline$BMI_MEAN, na.rm = TRUE)
bmi_mean_spread <- sd(baseline$BMI_MEAN, na.rm = TRUE)
baseline_bmi_mean_z <- (baseline$BMI_MEAN - bmi_mean_center) / bmi_mean_spread
df$BMI_mean_z <- baseline_bmi_mean_z[match(
  as.character(df$subject_limb),
  as.character(baseline$subject_limb)
)]

regions <- c("Medial Femur", "Medial Tibia", "Lateral Femur", "Lateral Tibia")

model_formula <- function(region, exposure) {
  outcome <- dv_list[[region]]
  if (region %in% medial_regions) {
    as.formula(paste(
      outcome, "~ TIME_yc * HKA_z *", exposure,
      "+ AGE_z + SEX_1_MALE + KL +", re
    ))
  } else {
    as.formula(paste(
      outcome, "~ TIME_yc * HKA_z + I(HKA_z^2) + TIME_yc:I(HKA_z^2)",
      "+ TIME_yc *", exposure, "+ HKA_z *", exposure,
      "+ AGE_z + SEX_1_MALE + KL +", re
    ))
  }
}

exposures <- c(
  primary = "BMI_z",
  bmi_visit = "BMI_tv_z",
  bmi_mean = "BMI_mean_z"
)

# 2. Fit the baseline-, visit-, and mean-BMI models for every compartment.
models <- list()
for (region in regions) {
  message(region)
  region_models <- list()
  for (model_name in names(exposures)) {
    region_models[[model_name]] <- lmer(
      model_formula(region, exposures[[model_name]]),
      data = df,
      REML = TRUE,
      control = ctrl,
      na.action = na.omit
    )
    convergence_messages <- region_models[[model_name]]@optinfo$conv$lme4$messages
    if (length(convergence_messages)) {
      stop(
        region, " / ", model_name, ": ",
        paste(convergence_messages, collapse = "; ")
      )
    }
  }
  models[[region]] <- region_models
}

display_terms <- list(
  Medial = c(
    "TIME_yc:HKA_z:BMI_z" = "BMI × HKA × time",
    "TIME_yc:HKA_z" = "HKA × time",
    "TIME_yc:BMI_z" = "BMI × time"
  ),
  Lateral = c(
    "TIME_yc:HKA_z" = "HKA × time",
    "TIME_yc:I(HKA_z^2)" = "HKA² × time",
    "TIME_yc:BMI_z" = "BMI × time"
  )
)

term_for_model <- function(term, model_name) {
  if (model_name == "bmi_visit") {
    gsub("BMI_z", "BMI_tv_z", term, fixed = TRUE)
  } else if (model_name == "bmi_mean") {
    gsub("BMI_z", "BMI_mean_z", term, fixed = TRUE)
  } else {
    term
  }
}

# 3. Extract the displayed coefficients and their Wald confidence intervals.
coefficient_result <- function(model, term) {
  coefficient_table <- coef(summary(model))
  target_parts <- strsplit(term, ":", fixed = TRUE)[[1]]
  matching_row <- vapply(
    strsplit(rownames(coefficient_table), ":", fixed = TRUE),
    function(parts) setequal(parts, target_parts),
    logical(1)
  )
  stopifnot(sum(matching_row) == 1)
  row <- coefficient_table[matching_row, , drop = FALSE]
  list(
    estimate = row[1, "Estimate"],
    lower = row[1, "Estimate"] - 1.96 * row[1, "Std. Error"],
    upper = row[1, "Estimate"] + 1.96 * row[1, "Std. Error"],
    p = row[1, "Pr(>|t|)"]
  )
}

headers <- c(
  "Region", "Effect (interaction term)",
  "A. Baseline BMI", "B. Visit-specific BMI", "C. Mean BMI over study"
)
rows <- list(c("Supplementary Table 10"), headers)
for (region in regions) {
  term_group <- if (startsWith(region, "Medial")) "Medial" else "Lateral"
  terms <- display_terms[[term_group]]
  for (term_index in seq_along(terms)) {
    region_cell <- if (term_index == 1) region else character()
    row <- c(region_cell, unname(terms[term_index]))
    for (model_name in names(exposures)) {
      result <- coefficient_result(
        models[[region]][[model_name]],
        term_for_model(names(terms)[term_index], model_name)
      )
      row <- c(row, format_result_cell(result))
    }
    rows[[length(rows) + 1]] <- row
  }
}
write_tsv(rows, output_path)
