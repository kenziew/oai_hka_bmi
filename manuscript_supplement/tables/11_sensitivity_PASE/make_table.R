#!/usr/bin/env Rscript
# Generate Supplementary Table 11 directly from dataset_corrected.csv.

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
output_path <- file.path(here, "supplementary_table_11_pase.txt")

source(file.path(tables_dir, "table_helpers.R"))
options(oai.primary.definitions_only = TRUE)
source(file.path(root, "updated_analyses/02_analysis.R"))

# 1. Read and prepare the corrected released dataset.
initialize_primary_data(dataset_path, globalenv())
baseline <- df[df$time_since_baseline == 0, , drop = FALSE]
pase_center <- mean(baseline$PASE, na.rm = TRUE)
pase_spread <- sd(baseline$PASE, na.rm = TRUE)
baseline_pase_z <- (baseline$PASE - pase_center) / pase_spread
df$PASE_z <- baseline_pase_z[match(
  as.character(df$subject_limb),
  as.character(baseline$subject_limb)
)]

regions <- c("Medial Femur", "Medial Tibia", "Lateral Femur", "Lateral Tibia")

primary_formula <- function(region) {
  outcome <- dv_list[[region]]
  if (region %in% medial_regions) {
    as.formula(paste(
      outcome, "~ TIME_yc * HKA_z * BMI_z",
      "+ AGE_z + SEX_1_MALE + KL +", re
    ))
  } else {
    as.formula(paste(
      outcome, "~ TIME_yc * HKA_z + I(HKA_z^2) + TIME_yc:I(HKA_z^2)",
      "+ TIME_yc * BMI_z + HKA_z * BMI_z",
      "+ AGE_z + SEX_1_MALE + KL +", re
    ))
  }
}

# 2. Fit the primary and PASE-adjusted models for every compartment.
models <- list()
for (region in regions) {
  message(region)
  primary <- primary_formula(region)
  pase_adjusted <- update(primary, . ~ . + PASE_z + TIME_yc:PASE_z)
  models[[region]] <- list(
    primary = lmer(
      primary,
      data = df,
      REML = TRUE,
      control = ctrl,
      na.action = na.omit
    ),
    pase = lmer(
      pase_adjusted,
      data = df,
      REML = TRUE,
      control = ctrl,
      na.action = na.omit
    )
  )
  for (model_name in names(models[[region]])) {
    convergence_messages <- models[[region]][[model_name]]@optinfo$conv$lme4$messages
    if (length(convergence_messages)) {
      stop(
        region, " / ", model_name, ": ",
        paste(convergence_messages, collapse = "; ")
      )
    }
  }
}

display_terms <- list(
  Medial = c(
    "TIME_yc:HKA_z:BMI_z" = "BMI × HKA × time",
    "TIME_yc:HKA_z" = "HKA × time",
    "TIME_yc:BMI_z" = "BMI × time",
    "TIME_yc:PASE_z" = "PASE × time"
  ),
  Lateral = c(
    "TIME_yc:HKA_z" = "HKA × time",
    "TIME_yc:I(HKA_z^2)" = "HKA² × time",
    "TIME_yc:BMI_z" = "BMI × time",
    "TIME_yc:PASE_z" = "PASE × time"
  )
)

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
  "A. Primary", "B. Baseline PASE added"
)
rows <- list(c("Supplementary Table 11"), headers)
for (region in regions) {
  term_group <- if (startsWith(region, "Medial")) "Medial" else "Lateral"
  terms <- display_terms[[term_group]]
  for (term_index in seq_along(terms)) {
    region_cell <- if (term_index == 1) region else character()
    row <- c(region_cell, unname(terms[term_index]))
    for (model_name in c("primary", "pase")) {
      term <- names(terms)[term_index]
      model <- models[[region]][[model_name]]
      value <- if (term %in% names(fixef(model))) {
        format_result_cell(coefficient_result(model, term))
      } else {
        "—"
      }
      row <- c(row, value)
    }
    rows[[length(rows) + 1]] <- row
  }
}
write_tsv(rows, output_path)
