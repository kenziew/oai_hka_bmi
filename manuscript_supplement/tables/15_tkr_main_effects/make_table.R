#!/usr/bin/env Rscript
# Generate Supplementary Table 15 from dataset.csv and tkr_followup.csv.
suppressPackageStartupMessages({
  library(lme4)
  library(dplyr)
})

arguments <- commandArgs(FALSE)
script_argument <- arguments[grepl("^--file=", arguments)]
script_dir <- dirname(normalizePath(sub("^--file=", "", script_argument[1])))
source(file.path(script_dir, "../table_helpers.R"))
project_root <- normalizePath(file.path(script_dir, "../../.."))
options(oai.primary.definitions_only = TRUE)
source(file.path(project_root, "updated_analyses/02_analysis.R"))

term_labels <- c(
  "(Intercept)" = "Intercept",
  "HKA_z" = "HKA Deviation (OR per degree)",
  "BMI_z" = "BMI (OR per kg/m²)",
  "AGE_z" = "Age (OR per year)",
  "SEXFemale" = "Female vs Male",
  "KL1" = "KL 1 vs 0",
  "KL2" = "KL 2 vs 0",
  "KL3" = "KL 3 vs 0",
  "KL4" = "KL 4 vs 0"
)

saved_analysis <- fit_tkr_windows(file.path(project_root, "updated_analyses"))
stopifnot(
  !is.null(saved_analysis$provenance$unconfirmed_exclusion),
  all(saved_analysis$support$excluded_unconfirmed == 20L),
  identical(saved_analysis$support$eligible_limbs, c(5507L, 4155L)),
  all(vapply(saved_analysis$analysis_sets, function(data) {
    !any(data$replacement_confirmation %in% c("1", "2"))
  }, logical(1)))
)

rows <- list(c("Term", "β [95% CI]", "Adjusted OR [95% CI]", "p Value"))

for (horizon in c("5", "10")) {
  coefficients <- saved_analysis$coefficients[[horizon]]$reduced
  beta <- coefficients$beta_standardized
  standard_error <- coefficients$robust_se_standardized
  stopifnot(
    max(abs(beta - coef(saved_analysis$fits[[horizon]]$reduced))) < 1e-12
  )

  support <- saved_analysis$support[
    saved_analysis$support$horizon_years == as.numeric(horizon),
  ]
  rows[[length(rows) + 1]] <- sprintf(
    "%s Years: %s Limbs; %s TKRs",
    horizon,
    format(support$eligible_limbs, big.mark = ","),
    support$events
  )

  for (row_index in seq_len(nrow(coefficients))) {
    odds_ratio <- if (coefficients$term[row_index] == "(Intercept)") {
      "—"
    } else {
      sprintf(
        "%.2f [%.2f, %.2f]",
        coefficients$odds_ratio[row_index],
        coefficients$lower_95[row_index],
        coefficients$upper_95[row_index]
      )
    }
    beta_interval <- sprintf(
      "%.4f [%.4f, %.4f]",
      beta[row_index],
      beta[row_index] - 1.96 * standard_error[row_index],
      beta[row_index] + 1.96 * standard_error[row_index]
    )

    rows[[length(rows) + 1]] <- c(
      term_labels[coefficients$term[row_index]],
      beta_interval,
      odds_ratio,
      format_p_value_text(coefficients$p[row_index])
    )
  }
}

write_tsv(
  rows,
  file.path(script_dir, "supplementary_table_15_tkr_main_effects.txt")
)
cat("Verified both main-effects coefficient tables against fitted models.\n")
