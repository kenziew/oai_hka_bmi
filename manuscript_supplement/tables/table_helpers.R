# Shared coefficient extraction and plain-text table rendering utilities.

extract_model_coefficients <- function(model) {
  summary_table <- coef(summary(model))

  data.frame(
    term = rownames(summary_table),
    estimate = summary_table[, "Estimate"],
    lower = summary_table[, "Estimate"] - 1.96 * summary_table[, "Std. Error"],
    upper = summary_table[, "Estimate"] + 1.96 * summary_table[, "Std. Error"],
    p_value = summary_table[, "Pr(>|t|)"],
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}

coefficient_section <- function(term) {
  if (term == "(Intercept)") {
    return("Intercept")
  }
  if (startsWith(term, "KL")) {
    return("KL grade")
  }
  if (grepl(":", term, fixed = TRUE)) {
    return("Interactions")
  }
  "Main effects"
}

format_estimate <- function(value) sprintf("%+.4f", value)

format_interval <- function(lower, upper) {
  sprintf("[%+.4f, %+.4f]", lower, upper)
}

format_p_value_text <- function(value, prefix = FALSE) {
  formatted <- ifelse(value < 0.001, "<0.001", sprintf("%.3f", value))
  if (prefix) paste0("p", ifelse(value < 0.001, "", "="), formatted) else formatted
}

format_result_cell <- function(result) {
  paste(
    sprintf("%+.4f", result$estimate),
    sprintf("[%+.4f, %+.4f]", result$lower, result$upper),
    format_p_value_text(result$p, prefix = TRUE),
    sep = " | "
  )
}

write_tsv <- function(rows, text_path) {
  lines <- vapply(rows, paste, collapse = "\t", FUN.VALUE = character(1))
  writeLines(lines, text_path)
}

make_coefficient_table <- function(
  models,
  compartment_names,
  terms,
  term_labels,
  p_value_heading = "p"
) {
  coefficient_tables <- lapply(
    models[compartment_names],
    extract_model_coefficients
  )
  rows <- list()

  for (compartment in compartment_names) {
    rows[[length(rows) + 1]] <- compartment
    rows[[length(rows) + 1]] <- c("Term", "β", "95% CI", p_value_heading)

    previous_section <- ""
    for (term in terms) {
      section <- coefficient_section(term)
      if (section != previous_section && section != "Intercept") {
        rows[[length(rows) + 1]] <- section
      }
      previous_section <- section

      coefficient <- coefficient_tables[[compartment]]
      coefficient <- coefficient[coefficient$term == term, , drop = FALSE]
      rows[[length(rows) + 1]] <- c(
        term_labels[[term]],
        format_estimate(coefficient$estimate),
        format_interval(coefficient$lower, coefficient$upper),
        format_p_value_text(coefficient$p_value)
      )
    }
  }

  rows
}

bmi_term_labels <- c(
  "(Intercept)" = "Intercept",
  "TIME_yc" = "Time (years)",
  "BMI_z" = "BMI (per SD)",
  "HKA_z" = "HKA angle (per SD)",
  "I(HKA_z^2)" = "HKA² (per SD²)",
  "AGE_z" = "Age (per SD)",
  "SEX_1_MALEFemale" = "Sex (female vs male)",
  "KL1" = "KL 1 (vs KL 0)",
  "KL2" = "KL 2 (vs KL 0)",
  "KL3" = "KL 3 (vs KL 0)",
  "KL4" = "KL 4 (vs KL 0)",
  "TIME_yc:BMI_z" = "Time x BMI",
  "TIME_yc:HKA_z" = "Time x HKA angle",
  "TIME_yc:I(HKA_z^2)" = "Time x HKA²",
  "HKA_z:BMI_z" = "BMI x HKA angle",
  "TIME_yc:HKA_z:BMI_z" = "Time x BMI x HKA angle"
)

medial_bmi_terms <- c(
  "(Intercept)", "TIME_yc", "BMI_z", "HKA_z", "AGE_z",
  "SEX_1_MALEFemale", "KL1", "KL2", "KL3", "KL4", "TIME_yc:BMI_z",
  "TIME_yc:HKA_z", "HKA_z:BMI_z", "TIME_yc:HKA_z:BMI_z"
)

lateral_bmi_terms <- c(
  "(Intercept)", "TIME_yc", "BMI_z", "HKA_z", "I(HKA_z^2)", "AGE_z",
  "SEX_1_MALEFemale", "KL1", "KL2", "KL3", "KL4", "TIME_yc:BMI_z",
  "TIME_yc:HKA_z", "TIME_yc:I(HKA_z^2)", "HKA_z:BMI_z"
)
