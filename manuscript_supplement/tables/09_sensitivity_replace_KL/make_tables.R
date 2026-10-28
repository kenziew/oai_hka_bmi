#!/usr/bin/env Rscript
# Generate Supplementary Tables 9A-E directly from dataset_corrected.csv.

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

source(file.path(tables_dir, "table_helpers.R"))
options(oai.primary.definitions_only = TRUE)
source(file.path(root, "updated_analyses/02_analysis.R"))

# 1. Read the corrected released dataset and prepare Table 9 covariates.
initialize_primary_data(dataset_path, globalenv())
regions <- c("Medial Femur", "Medial Tibia", "Lateral Femur", "Lateral Tibia")
specifications <- c(
  "primary", "followup", "thickness", "jsn", "jsw_subset", "jsw",
  "jsn0", "kl0"
)

baseline <- df[df$time_since_baseline == 0, , drop = FALSE]
scale_baseline <- function(value) {
  (value - mean(value, na.rm = TRUE)) / sd(value, na.rm = TRUE)
}
baseline_jsw_med_z <- scale_baseline(baseline$JSW_MED)
baseline_jsw_lat_z <- scale_baseline(baseline$JSW_LAT)
df$JSW_med_z <- baseline_jsw_med_z[match(
  as.character(df$subject_limb),
  as.character(baseline$subject_limb)
)]
df$JSW_lat_z <- baseline_jsw_lat_z[match(
  as.character(df$subject_limb),
  as.character(baseline$subject_limb)
)]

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

model_formula <- function(region, specification) {
  formula <- primary_formula(region)
  switch(specification,
    primary = formula,
    followup = formula,
    thickness = update(formula, . ~ . - KL + BL_z),
    jsn = update(formula, . ~ . - KL + JSN),
    jsw = update(formula, . ~ . - KL + JSW_z),
    jsw_subset = formula,
    jsn0 = formula,
    kl0 = update(formula, . ~ . - KL),
    stop("Unknown Table 9 specification: ", specification)
  )
}

model_data <- function(region, specification) {
  outcome <- dv_list[[region]]
  model_df <- df[is.finite(df[[outcome]]), , drop = FALSE]

  if (specification %in% c("followup", "thickness")) {
    baseline_df <- model_df[model_df$time_since_baseline == 0, , drop = FALSE]
    baseline_df <- baseline_df[is.finite(baseline_df[[outcome]]), , drop = FALSE]
    eligible_limbs <- as.character(baseline_df$subject_limb)
    model_df <- model_df[
      model_df$time_since_baseline > 0 &
        as.character(model_df$subject_limb) %in% eligible_limbs,
      ,
      drop = FALSE
    ]
    if (specification == "thickness") {
      baseline_df$BL_z <- as.numeric(scale(baseline_df[[outcome]]))
      model_df$BL_z <- baseline_df$BL_z[match(
        as.character(model_df$subject_limb),
        as.character(baseline_df$subject_limb)
      )]
    }
  }

  if (specification %in% c("jsn", "jsn0")) {
    joint_space_narrowing <- if (region %in% medial_regions) {
      model_df$JSN_MED
    } else {
      model_df$JSN_LAT
    }
    if (specification == "jsn") {
      model_df$JSN <- factor(joint_space_narrowing)
    } else {
      model_df <- model_df[
        !is.na(joint_space_narrowing) & joint_space_narrowing == 0,
        ,
        drop = FALSE
      ]
    }
  }

  if (specification %in% c("jsw", "jsw_subset")) {
    model_df$JSW_z <- if (region %in% medial_regions) {
      model_df$JSW_med_z
    } else {
      model_df$JSW_lat_z
    }
    if (specification == "jsw_subset") {
      model_df <- model_df[is.finite(model_df$JSW_z), , drop = FALSE]
    }
  }

  if (specification == "kl0") {
    baseline_df <- df[df$time_since_baseline == 0, , drop = FALSE]
    eligible_limbs <- as.character(
      baseline_df$subject_limb[as.character(baseline_df$KL) == "0"]
    )
    model_df <- model_df[
      as.character(model_df$subject_limb) %in% eligible_limbs,
      ,
      drop = FALSE
    ]
  }
  model_df
}

# 2. Fit every Table 9 model directly from dataset_corrected.csv.
models <- list()
for (region in regions) {
  message(region)
  region_models <- setNames(vector("list", length(specifications)), specifications)
  for (specification in specifications) {
    region_models[[specification]] <- lmer(
      model_formula(region, specification),
      data = model_data(region, specification),
      REML = TRUE,
      control = ctrl,
      na.action = na.omit
    )
    convergence_messages <- region_models[[specification]]@optinfo$conv$lme4$messages
    if (length(convergence_messages)) {
      stop(
        region, " / ", specification, ": ",
        paste(convergence_messages, collapse = "; ")
      )
    }
  }
  models[[region]] <- region_models
}

# Confirm the paired follow-up specifications use the same observations.
model_key <- function(model_df) {
  paste(as.character(model_df$subject_limb), sprintf("%.9f", model_df$TIME_yc))
}
for (region in regions) {
  followup_frame <- model.frame(models[[region]]$followup)
  thickness_frame <- model.frame(models[[region]]$thickness)
  stopifnot(
    setequal(model_key(followup_frame), model_key(thickness_frame)),
    max(abs(
      model.response(followup_frame) -
        model.response(thickness_frame)[match(
          model_key(followup_frame),
          model_key(thickness_frame)
        )]
    )) < 1e-12
  )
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

make_comparison_table <- function(
  output_path,
  title,
  column_labels,
  table_specifications
) {
  headers <- c("Region", "Effect (interaction term)", column_labels)
  rows <- list(c(title), headers)
  for (region in regions) {
    term_group <- if (startsWith(region, "Medial")) "Medial" else "Lateral"
    terms <- display_terms[[term_group]]
    for (term_index in seq_along(terms)) {
      region_cell <- if (term_index == 1) region else character()
      row <- c(region_cell, unname(terms[term_index]))
      for (specification in table_specifications) {
        result <- coefficient_result(
          models[[region]][[specification]],
          names(terms)[term_index]
        )
        row <- c(row, format_result_cell(result))
      }
      rows[[length(rows) + 1]] <- row
    }
  }
  write_tsv(rows, output_path)
}

make_kl0_table <- function(output_path) {
  headers <- c(
    "Region", "Cohort", "Limbs", "Participants", "MRI observations",
    "Estimate (95% CI)", "p value"
  )
  rows <- list(headers)
  for (region in regions) {
    term <- if (startsWith(region, "Medial")) {
      "TIME_yc:HKA_z:BMI_z"
    } else {
      "TIME_yc:I(HKA_z^2)"
    }
    for (index in seq_along(c("primary", "kl0"))) {
      specification <- c("primary", "kl0")[index]
      model <- models[[region]][[specification]]
      stopifnot(!isSingular(model), is.null(model@optinfo$conv$lme4$messages))
      frame <- model.frame(model)
      result <- coefficient_result(model, term)
      region_cell <- if (index == 1) region else character()
      values <- c(
        region_cell,
        if (specification == "primary") "Full cohort" else "Baseline KL = 0",
        format(length(unique(frame$subject_limb)), big.mark = ","),
        format(length(unique(frame$subject)), big.mark = ","),
        format(nobs(model), big.mark = ","),
        sprintf(
          "%+.4f [%+.4f, %+.4f]",
          result$estimate,
          result$lower,
          result$upper
        ),
        format_p_value_text(result$p)
      )
      rows[[length(rows) + 1]] <- values
    }
  }
  write_tsv(rows, output_path)
}

# 4. Write the five final plain-text tables beside this script.
make_comparison_table(
  file.path(here, "supplementary_table_9a.txt"),
  "Supplementary Table 9A",
  c(
    "A. Primary: KL, all visits", "B. KL, follow-up sample",
    "C. Baseline thickness replaces KL"
  ),
  c("primary", "followup", "thickness")
)
make_comparison_table(
  file.path(here, "supplementary_table_9b.txt"),
  "Supplementary Table 9B",
  c("A. Primary: KL grade", "B. Baseline JSN replaces KL"),
  c("primary", "jsn")
)
make_comparison_table(
  file.path(here, "supplementary_table_9c.txt"),
  "Supplementary Table 9C",
  c(
    "A. Primary: KL, full cohort", "B. KL, JSW subset",
    "C. Quantitative JSW replaces KL"
  ),
  c("primary", "jsw_subset", "jsw")
)
make_comparison_table(
  file.path(here, "supplementary_table_9d.txt"),
  "Supplementary Table 9D",
  c("A. Primary: full cohort", "B. Restricted to baseline JSN = 0"),
  c("primary", "jsn0")
)
make_kl0_table(file.path(here, "supplementary_table_9e.txt"))
