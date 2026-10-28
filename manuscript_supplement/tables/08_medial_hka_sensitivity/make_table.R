#!/usr/bin/env Rscript
# Generate Supplementary Table 8 directly from dataset_corrected.csv.
suppressPackageStartupMessages({
  library(lmerTest)
  library(dplyr)
})
args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", args[grep("^--file=", args)])
here <- if (length(script)) dirname(normalizePath(script)) else normalizePath(getwd())
source(file.path(here, "../table_helpers.R"))
root <- normalizePath(file.path(here, "../../.."))
options(oai.primary.definitions_only = TRUE)
source(file.path(root, "updated_analyses/02_analysis.R"))
initialize_primary_data(
  file.path(root, "updated_analyses/dataset_corrected.csv"),
  globalenv()
)

linear_model <- fit_primary("Medial Tibia")
stopifnot(!any(grepl("I(HKA_z^2)", names(fixef(linear_model)), fixed = TRUE)))
quadratic_formula <- update(
  formula(linear_model),
  . ~ . + I(HKA_z^2) + TIME_yc:I(HKA_z^2)
)
quadratic_model <- lmer(
  quadratic_formula,
  data = model.frame(linear_model),
  REML = isREML(linear_model),
  control = ctrl
)
stopifnot(
  setequal(
    setdiff(names(fixef(quadratic_model)), names(fixef(linear_model))),
    c("I(HKA_z^2)", "TIME_yc:I(HKA_z^2)")
  ),
  !length(setdiff(names(fixef(linear_model)), names(fixef(quadratic_model)))),
  identical(rownames(model.frame(linear_model)), rownames(model.frame(quadratic_model))),
  identical(model.response(model.frame(linear_model)), model.response(model.frame(quadratic_model))),
  is.null(quadratic_model@optinfo$conv$lme4$messages),
  !isSingular(quadratic_model)
)
models <- list(Linear = linear_model, Quadratic = quadratic_model)
coefficients <- do.call(rbind, lapply(names(models), function(model_name) {
  coefficient_table <- coef(summary(models[[model_name]]))
  data.frame(
    Model = model_name,
    Term = rownames(coefficient_table),
    Estimate = coefficient_table[, 1],
    Lower = coefficient_table[, 1] - 1.96 * coefficient_table[, 2],
    Upper = coefficient_table[, 1] + 1.96 * coefficient_table[, 2],
    p = coefficient_table[, "Pr(>|t|)"],
    row.names = NULL
  )
}))
number <- function(x) {
  value <- sprintf("%.4f", ifelse(abs(x) < 0.00005, 0, x))
  gsub("-", "−", value, fixed = TRUE)
}
coefficient_cell <- function(model, parts) {
  coefficient <- coefficients[coefficients$Model == model & vapply(
    strsplit(coefficients$Term, ":", fixed = TRUE),
    function(x) setequal(x, parts), logical(1)
  ), ]
  stopifnot(nrow(coefficient) == 1)
  c(
    paste0(
      number(coefficient$Estimate), " [", number(coefficient$Lower),
      ", ", number(coefficient$Upper), "]"
    ),
    format_p_value_text(coefficient$p)
  )
}
interaction <- c("TIME_yc", "BMI_z", "HKA_z")
bend <- c("TIME_yc", "I(HKA_z^2)")
rows <- list(
  "Medial tibial HKA sensitivity",
  c("Term", "Linear β [95% CI]", "p value", "Quadratic β [95% CI]", "p value"),
  c(
    "BMI x HKA x time",
    coefficient_cell("Linear", interaction),
    coefficient_cell("Quadratic", interaction)
  ),
  c(
    "HKA² x time",
    "Not included",
    "—",
    coefficient_cell("Quadratic", bend)
  )
)
write_tsv(rows, file.path(here, "supplementary_table_8_medial_hka_sensitivity.txt"))
