#!/usr/bin/env Rscript
# Generate Supplementary Table 6 directly from dataset_corrected.csv.

find_term_p_value <- function(model, term) {
  coefficient_table <- coef(summary(model))
  target_parts <- strsplit(term, ":", fixed = TRUE)[[1]]
  matches_target <- vapply(
    strsplit(rownames(coefficient_table), ":", fixed = TRUE),
    function(parts) setequal(parts, target_parts),
    logical(1)
  )
  stopifnot(sum(matches_target) == 1)
  unname(coefficient_table[matches_target, "Pr(>|t|)"])
}

refresh_primary_fdr <- function(tables_dir) {
  suppressPackageStartupMessages(library(lmerTest))
  suppressPackageStartupMessages(library(dplyr))
  tables_dir <- normalizePath(tables_dir)
  source(file.path(tables_dir, "table_helpers.R"))
  project_root <- normalizePath(file.path(tables_dir, "../.."))
  options(oai.primary.definitions_only = TRUE)
  source(file.path(project_root, "updated_analyses/02_analysis.R"))
  initialize_primary_data(
    file.path(project_root, "updated_analyses/dataset_corrected.csv"),
    globalenv()
  )

  compartments <- c(
    "Medial Femur",
    "Medial Tibia",
    "Lateral Femur",
    "Lateral Tibia"
  )
  model_terms <- c(
    "TIME_yc:HKA_z:BMI_z",
    "TIME_yc:HKA_z:BMI_z",
    "TIME_yc:I(HKA_z^2)",
    "TIME_yc:I(HKA_z^2)"
  )
  models <- lapply(compartments, fit_primary)
  names(models) <- compartments
  raw_p_values <- vapply(
    seq_along(compartments),
    function(index) {
      find_term_p_value(models[[compartments[index]]], model_terms[index])
    },
    numeric(1)
  )
  stopifnot(
    length(raw_p_values) == 4,
    all(is.finite(raw_p_values)),
    all(raw_p_values >= 0 & raw_p_values <= 1)
  )

  adjusted_p_values <- p.adjust(raw_p_values, method = "BH")
  results <- data.frame(
    Compartment = c(
      "Medial femur",
      "Medial tibia",
      "Lateral femur",
      "Lateral tibia"
    ),
    Effect = c(
      "time x BMI x HKA",
      "time x BMI x HKA",
      "time x HKA²",
      "time x HKA²"
    ),
    "Raw P" = format(
      raw_p_values,
      digits = 17,
      scientific = TRUE,
      trim = TRUE
    ),
    "BH-FDR P" = format(
      adjusted_p_values,
      digits = 17,
      scientific = TRUE,
      trim = TRUE
    ),
    "FDR < 0.05" = ifelse(adjusted_p_values < 0.05, "Yes", "No"),
    check.names = FALSE
  )

  displayed_results <- results
  displayed_results[[3]] <- ifelse(
    raw_p_values < 0.001,
    "<0.001",
    sprintf("%.3f", raw_p_values)
  )
  displayed_results[[4]] <- ifelse(
    adjusted_p_values < 0.001,
    "<0.001",
    sprintf("%.3f", adjusted_p_values)
  )
  names(displayed_results)[1] <- "Region"
  rows <- c(
    list(names(displayed_results)),
    lapply(seq_len(nrow(displayed_results)), function(index) {
      as.character(unlist(displayed_results[index, ], use.names = FALSE))
    })
  )
  write_tsv(
    rows,
    file.path(
      tables_dir,
      "06_fdr_correction/supplementary_table_6_fdr_correction.txt"
    )
  )
  invisible(results)
}

if (sys.nframe() == 0L) {
  arguments <- commandArgs(FALSE)
  script_path <- sub(
    "^--file=",
    "",
    arguments[grepl("^--file=", arguments)][1]
  )
  script_dir <- dirname(normalizePath(script_path))
  result <- refresh_primary_fdr(dirname(script_dir))
  print(result, row.names = FALSE)
}
