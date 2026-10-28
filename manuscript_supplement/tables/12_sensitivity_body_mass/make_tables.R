#!/usr/bin/env Rscript
# Generate Supplementary Tables 12A-B directly from dataset_corrected.csv.

arguments <- commandArgs(FALSE)
script_argument <- arguments[grepl("^--file=", arguments)]
script_dir <- if (length(script_argument)) {
  dirname(normalizePath(sub("^--file=", "", script_argument)))
} else {
  normalizePath(getwd())
}

source(file.path(script_dir, "../table_helpers.R"))

suppressPackageStartupMessages({
  library(lme4)
  library(lmerTest)
  library(dplyr)
})

project_root <- normalizePath(file.path(script_dir, "../../.."))
options(oai.primary.definitions_only = TRUE)
source(file.path(project_root, "updated_analyses/02_analysis.R"))

initialize_primary_data(
  file.path(project_root, "updated_analyses/dataset_corrected.csv"),
  globalenv()
)
stopifnot(nrow(df) == 20843, length(unique(df$subject_limb)) == 5930)

fit_body_mass_model <- function(region) {
  outcome <- dv_list[[region]]
  fixed_effects <- if (grepl("Medial", region)) {
    "TIME_yc * HKA_z * WEIGHT_z"
  } else {
    paste(
      "TIME_yc * HKA_z + I(HKA_z^2) + TIME_yc:I(HKA_z^2)",
      "+ TIME_yc * WEIGHT_z + HKA_z * WEIGHT_z"
    )
  }
  formula <- as.formula(
    paste(outcome, "~", fixed_effects, "+ AGE_z + SEX_1_MALE + KL +", re)
  )
  lmer(
    formula,
    data = df,
    REML = TRUE,
    na.action = na.omit,
    control = ctrl
  )
}

models <- lapply(names(dv_list), fit_body_mass_model)
names(models) <- names(dv_list)
stopifnot(!any(vapply(models, isSingular, logical(1))))

body_mass_labels <- c(
  "(Intercept)" = "Intercept",
  "TIME_yc" = "Time (years)",
  "WEIGHT_z" = "Body Mass (per SD)",
  "HKA_z" = "HKA angle (per SD)",
  "I(HKA_z^2)" = "HKA² (per SD²)",
  "AGE_z" = "Age (per SD)",
  "SEX_1_MALEFemale" = "Sex (female vs male)",
  "KL1" = "KL 1 (vs KL 0)",
  "KL2" = "KL 2 (vs KL 0)",
  "KL3" = "KL 3 (vs KL 0)",
  "KL4" = "KL 4 (vs KL 0)",
  "TIME_yc:WEIGHT_z" = "Time x Body Mass",
  "TIME_yc:HKA_z" = "Time x HKA angle",
  "TIME_yc:I(HKA_z^2)" = "Time x HKA²",
  "HKA_z:WEIGHT_z" = "Body Mass x HKA angle",
  "TIME_yc:HKA_z:WEIGHT_z" = "Time x Body Mass x HKA angle"
)

medial_terms <- c(
  "(Intercept)", "TIME_yc", "WEIGHT_z", "HKA_z", "AGE_z",
  "SEX_1_MALEFemale", "KL1", "KL2", "KL3", "KL4",
  "TIME_yc:WEIGHT_z", "TIME_yc:HKA_z", "HKA_z:WEIGHT_z",
  "TIME_yc:HKA_z:WEIGHT_z"
)
lateral_terms <- c(
  "(Intercept)", "TIME_yc", "WEIGHT_z", "HKA_z", "I(HKA_z^2)",
  "AGE_z", "SEX_1_MALEFemale", "KL1", "KL2", "KL3", "KL4",
  "TIME_yc:WEIGHT_z", "TIME_yc:HKA_z", "TIME_yc:I(HKA_z^2)",
  "HKA_z:WEIGHT_z"
)

medial_table <- make_coefficient_table(
  models = models,
  compartment_names = c("Medial Femur", "Medial Tibia"),
  terms = medial_terms,
  term_labels = body_mass_labels
)
lateral_table <- make_coefficient_table(
  models = models,
  compartment_names = c("Lateral Femur", "Lateral Tibia"),
  terms = lateral_terms,
  term_labels = body_mass_labels
)

write_tsv(
  medial_table,
  file.path(script_dir, "supplementary_table_12a_medial_compartments.txt")
)
write_tsv(
  lateral_table,
  file.path(script_dir, "supplementary_table_12b_lateral_compartments.txt")
)
