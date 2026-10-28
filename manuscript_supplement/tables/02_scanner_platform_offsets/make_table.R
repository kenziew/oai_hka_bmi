#!/usr/bin/env Rscript
# Generate Supplementary Table 2 when the non-public scanner-offset input is available.

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[1]) else "make_table.R"
here <- dirname(normalizePath(script_path))
root <- normalizePath(file.path(here, "../../.."))
input_path <- file.path(root, "updated_analyses/platform_effects/platform_offsets.tsv")
if (!file.exists(input_path)) {
  stop(
    "Supplementary Table 2 requires non-public scanner-offset estimation data. ",
    "The final publication table is included."
  )
}
data <- read.delim(input_path,
                   stringsAsFactors = FALSE)

compartment_order <- c(
  "Medial femur", "Medial tibia", "Lateral femur", "Lateral tibia"
)

data$compartment <- factor(data$compartment, levels = compartment_order)
data <- data[order(data$compartment, data$mri_site), ]

rows <- lapply(seq_len(nrow(data)), function(row_number) {
  region_cell <- if (!duplicated(data$compartment)[row_number]) {
    as.character(data$compartment[row_number])
  } else {
    character()
  }

  c(
    region_cell,
    paste("Scanner", data$mri_site[row_number]),
    format(data$n_knees[row_number], big.mark = ",", scientific = FALSE),
    sprintf("%+.4f", data$offset[row_number]),
    sprintf("[%+.4f, %+.4f]", data$lo[row_number], data$hi[row_number])
  )
})
rows <- c(
  list(c(
    "Region", "Scanner", "Estimation limbs",
    "Estimated offset (mm)", "95% CI (mm)"
  )),
  rows
)
writeLines(
  vapply(rows, paste, collapse = "\t", FUN.VALUE = character(1)),
  file.path(here, "supplementary_table_2_scanner_platform_offsets.txt")
)
