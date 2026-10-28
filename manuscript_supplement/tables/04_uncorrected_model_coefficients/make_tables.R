#!/usr/bin/env Rscript
# Generate Supplementary Tables 4A-B directly from dataset.csv.
suppressPackageStartupMessages({
  library(lme4)
  library(lmerTest)
  library(dplyr)
})

arguments <- commandArgs(FALSE)
script_argument <- arguments[grepl("^--file=", arguments)]
script_dir <- if (length(script_argument)) {
  dirname(normalizePath(sub("^--file=", "", script_argument)))
} else {
  normalizePath(getwd())
}

source(file.path(script_dir, "../table_helpers.R"))
project_root <- normalizePath(file.path(script_dir, "../../.."))
options(oai.primary.definitions_only = TRUE)
source(file.path(project_root, "updated_analyses/02_analysis.R"))
initialize_primary_data(
  file.path(project_root, "updated_analyses/dataset.csv"),
  globalenv()
)
models <- lapply(names(dv_list), fit_primary)
names(models) <- names(dv_list)
stopifnot(all(vapply(models, function(model) {
  is.null(model@optinfo$conv$lme4$messages) && !isSingular(model)
}, logical(1))))

medial_table <- make_coefficient_table(
  models = models,
  compartment_names = c("Medial Femur", "Medial Tibia"),
  terms = medial_bmi_terms,
  term_labels = bmi_term_labels
)

lateral_table <- make_coefficient_table(
  models = models,
  compartment_names = c("Lateral Femur", "Lateral Tibia"),
  terms = lateral_bmi_terms,
  term_labels = bmi_term_labels
)

write_tsv(
  medial_table,
  file.path(script_dir, "supplementary_table_4a_medial_compartments.txt")
)
write_tsv(
  lateral_table,
  file.path(script_dir, "supplementary_table_4b_lateral_compartments.txt")
)
