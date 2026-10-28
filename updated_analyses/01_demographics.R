# Describe the corrected analytic cohort and the longitudinal KL 0 reference
# group. Results are written to output/demographics_results.txt.
library(dplyr)
library(tidyr)
library(lme4)
library(lmerTest)
library(broom.mixed)
# Load the cohort and model definitions without running the analysis report.
.self <- tryCatch(
  dirname(rstudioapi::getSourceEditorContext()$path),
  error = function(e) {
    command_arguments <- commandArgs(trailingOnly = FALSE)
    script_file <- sub(
      "^--file=", "",
      command_arguments[grep("^--file=", command_arguments)]
    )
    if (length(script_file)) {
      normalizePath(dirname(script_file))
    } else {
      normalizePath(getwd())
    }
  }
)
ARM <- "corrected"
.old_primary_option <- getOption("oai.primary.definitions_only")
options(oai.primary.definitions_only = TRUE)
source(file.path(.self, "02_analysis.R"))
options(oai.primary.definitions_only = .old_primary_option)
initialize_primary_data(file.path(.self, "dataset_corrected.csv"))
script_dir <- .self
out_dir <- OUT_DIR
out_file <- file.path(OUT_DIR, "demographics_results.txt")
# 2. REFERENCE SUBGROUP — Radiographically healthy (observed KL 0, baseline through follow-up)
# Include limbs with recorded KL 0 at every matched analytic visit.
df_kl_long <- visit_kl_data(df)

kl0_stable <- select_kl0_reference(df_kl_long, df, final_visit = 8L)

# Keep only observations in the main dataset that match stable KL0 limbs
kl0_limbs <- df %>%
  semi_join(kl0_stable, by = c("subject", "limb")) %>%
  filter(!is.na(KL), !is.na(AVG_HKA), !is.na(BMI), !is.na(AGE_Y))

kl0_limb_ids <- unique(kl0_limbs$subject_limb)

# One row per KL0 limb (baseline visit)
kl0_baseline <- kl0_limbs %>%
  group_by(subject, limb) %>%
  slice_min(time_since_baseline, n = 1) %>%
  ungroup()

# Round to 1 decimal for alignment categories (matches reporting precision)
ref_mean_HKA <- round(mean(kl0_baseline$AVG_HKA, na.rm = TRUE), 1)
ref_sd_HKA <- round(sd(kl0_baseline$AVG_HKA, na.rm = TRUE), 1)
# 3. ALIGNMENT & BMI CATEGORIES
# 7-level alignment based on SD bands from the KL0 reference subgroup
make_alignment <- function(x, mu = ref_mean_HKA, s = ref_sd_HKA) {
  labels <- c(
    sprintf("Severe Varus (< %.1f)", mu - 3 * s),
    sprintf("Moderate Varus (%.1f to %.1f)", mu - 3 * s, mu - 2 * s),
    sprintf("Mild Varus (%.1f to %.1f)", mu - 2 * s, mu - s),
    sprintf("Neutral (%.1f to %.1f)", mu - s, mu + s),
    sprintf("Mild Valgus (%.1f to %.1f)", mu + s, mu + 2 * s),
    sprintf("Moderate Valgus (%.1f to %.1f)", mu + 2 * s, mu + 3 * s),
    sprintf("Severe Valgus (>= %.1f)", mu + 3 * s)
  )
  # Neutral is inclusive on upper bound (>= -3.6 to <= 1.6);
  # valgus groups use > lower / <= upper boundaries
  cut_val <- case_when(
    x < (mu - 3 * s) ~ labels[1],
    x < (mu - 2 * s) ~ labels[2],
    x < (mu - 1 * s) ~ labels[3],
    x <= (mu + 1 * s) ~ labels[4],
    x <= (mu + 2 * s) ~ labels[5],
    x <= (mu + 3 * s) ~ labels[6],
    TRUE ~ labels[7]
  )
  factor(cut_val, levels = labels)
}

bmi_levels <- c(
  "Underweight (<18.5)", "Healthy (18.5-24.9)",
  "Overweight (25.0-29.9)", "Obese (>=30)"
)

make_bmi <- function(x) {
  factor(case_when(
    x < 18.5 ~ bmi_levels[1],
    x < 25 ~ bmi_levels[2],
    x < 30 ~ bmi_levels[3],
    TRUE ~ bmi_levels[4]
  ), levels = bmi_levels)
}
# 4. DERIVED DATA FRAMES
# Limb-level (one row per subject-limb, baseline visit)
df_limb <- df %>%
  group_by(subject, limb) %>%
  slice(1) %>%
  ungroup() %>%
  mutate(
    alignment_group = make_alignment(AVG_HKA),
    bmi_group       = make_bmi(BMI)
  )

# Subject-level (one row per subject)
df_subj <- df %>%
  group_by(subject) %>%
  slice(1) %>%
  ungroup() %>%
  mutate(bmi_group = make_bmi(BMI))
# 5. CAPTURE ALL OUTPUT
txt <- capture.output({
  cat("########################################################################\n")
  cat("#  OAI HKA x BMI — DEMOGRAPHICS & DESCRIPTIVE STATISTICS              #\n")
  cat("#  Generated:", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n")
  cat("########################################################################\n\n")
  # COHORT SIZE
  cat("====================================================================\n")
  cat("SECTION 1: COHORT SIZE\n")
  cat("====================================================================\n\n")

  n_subjects <- n_distinct(df$subject)
  n_limbs <- n_distinct(df$subject_limb)
  n_obs <- nrow(df)

  cat(sprintf("Total participants:      %d\n", n_subjects))
  cat(sprintf("Total limbs:             %d\n", n_limbs))
  cat(sprintf("Total MRI examinations:  %d\n\n", n_obs))

  limb_counts <- df %>%
    distinct(subject, limb) %>%
    count(subject) %>%
    count(n, name = "n_subjects")

  for (i in seq_len(nrow(limb_counts))) {
    cat(sprintf(
      "Subjects with %d limb(s): %d (%.1f%%)\n",
      limb_counts$n[i], limb_counts$n_subjects[i],
      100 * limb_counts$n_subjects[i] / n_subjects
    ))
  }
  cat("\n")
  # SEX DISTRIBUTION (subject-level)
  cat("====================================================================\n")
  cat("SECTION 2: SEX DISTRIBUTION (subject-level)\n")
  cat("====================================================================\n\n")

  n_male <- sum(df_subj$SEX_1_MALE == "Male", na.rm = TRUE)
  n_female <- sum(df_subj$SEX_1_MALE == "Female", na.rm = TRUE)
  cat(sprintf("Males:   %d (%.1f%%)\n", n_male, 100 * n_male / n_subjects))
  cat(sprintf("Females: %d (%.1f%%)\n\n", n_female, 100 * n_female / n_subjects))

  # Age and BMI by sex (subject-level)
  age_m <- df_subj$AGE_Y[df_subj$SEX_1_MALE == "Male"]
  age_f <- df_subj$AGE_Y[df_subj$SEX_1_MALE == "Female"]
  bmi_m <- df_subj$BMI[df_subj$SEX_1_MALE == "Male"]
  bmi_f <- df_subj$BMI[df_subj$SEX_1_MALE == "Female"]
  cat(sprintf("Mean age, males:     %.1f +/- %.1f years\n", mean(age_m, na.rm = TRUE), sd(age_m, na.rm = TRUE)))
  cat(sprintf("Mean age, females:   %.1f +/- %.1f years\n", mean(age_f, na.rm = TRUE), sd(age_f, na.rm = TRUE)))
  cat(sprintf("Mean BMI, males:     %.1f +/- %.1f kg/m2\n", mean(bmi_m, na.rm = TRUE), sd(bmi_m, na.rm = TRUE)))
  cat(sprintf("Mean BMI, females:   %.1f +/- %.1f kg/m2\n\n", mean(bmi_f, na.rm = TRUE), sd(bmi_f, na.rm = TRUE)))
  # CONTINUOUS VARIABLES — each unit counted exactly once (predictors are
  # baseline-carried):
  # Subject-level (BMI, age, weight): one value per subject (n = subjects)
  # Limb-level (HKA): one value per limb (n = limbs)
  cat("====================================================================\n")
  cat("SECTION 3: CONTINUOUS VARIABLES (BMI/age/weight subject-level; HKA limb-level)\n")
  cat("====================================================================\n\n")

  # df_subj = one row per subject; df_limb = one row per limb (both defined above)
  print_var <- function(x, label, unit) {
    cat(sprintf(
      "%-8s %.1f +/- %.1f %s (range: %.1f - %.1f)\n",
      paste0(label, ":"), mean(x, na.rm = TRUE), sd(x, na.rm = TRUE),
      unit, min(x, na.rm = TRUE), max(x, na.rm = TRUE)
    ))
  }
  print_var(df_subj$AGE_Y, "Age", "years") # subject-level (n subjects)
  print_var(df_subj$BMI, "BMI", "kg/m2") # subject-level
  print_var(df_subj$WEIGHT_KG, "Weight", "kg") # subject-level
  print_var(df_limb$AVG_HKA, "HKA", "deg") # limb-level (n limbs)
  cat("\n")
  # MRI EXAMINATIONS PER VISIT
  cat("====================================================================\n")
  cat("SECTION 4: MRI EXAMINATIONS PER VISIT\n")
  cat("====================================================================\n\n")

  visit_counts <- df %>%
    group_by(time_since_baseline) %>%
    summarise(n_exams = n(), n_subjects = n_distinct(subject), .groups = "drop")
  print(as.data.frame(visit_counts))
  cat("\n")
  # FOLLOW-UP VISIT DISTRIBUTION
  cat("====================================================================\n")
  cat("SECTION 5: FOLLOW-UP VISIT DISTRIBUTION\n")
  cat("====================================================================\n\n")

  cat("--- By limb ---\n")
  limb_visits <- df %>%
    distinct(subject_limb, time_since_baseline) %>%
    count(subject_limb, name = "n_visits") %>%
    count(n_visits, name = "n_limbs") %>%
    mutate(percent = round(100 * n_limbs / sum(n_limbs), 1))
  print(as.data.frame(limb_visits))

  cat("\n--- By subject ---\n")
  subj_visits <- df %>%
    distinct(subject, time_since_baseline) %>%
    count(subject, name = "n_visits") %>%
    count(n_visits, name = "n_subjects") %>%
    mutate(percent = round(100 * n_subjects / sum(n_subjects), 1))
  print(as.data.frame(subj_visits))
  cat("\n")
  # KL GRADE DISTRIBUTION
  cat("====================================================================\n")
  cat("SECTION 6: KL GRADE DISTRIBUTION (limb-level, baseline)\n")
  cat("====================================================================\n\n")

  print(as.data.frame(
    df_limb %>%
      count(KL) %>%
      mutate(percent = round(100 * n / sum(n), 1))
  ))
  cat("\n")
  # BMI GROUPS
  cat("====================================================================\n")
  cat("SECTION 7: BMI GROUPS\n")
  cat("====================================================================\n\n")

  cat("--- Subject-level ---\n")
  print(as.data.frame(
    df_subj %>% count(bmi_group) %>% mutate(pct = round(100 * n / sum(n), 1))
  ))
  cat("\n--- Limb-level ---\n")
  print(as.data.frame(
    df_limb %>% count(bmi_group) %>% mutate(pct = round(100 * n / sum(n), 1))
  ))
  cat("\n")
  # REFERENCE SUBGROUP (KL0)
  cat("====================================================================\n")
  cat("SECTION 8: RADIOGRAPHICALLY HEALTHY REFERENCE SUBGROUP (OBSERVED KL 0, baseline through follow-up)\n")
  cat("====================================================================\n\n")

  # Age/BMI/female are subject-level -> one row per subject; HKA stays limb-level.
  kl0_subj <- kl0_baseline[!duplicated(kl0_baseline$subject), ]
  cat(sprintf("N limbs:    %d\n", length(kl0_limb_ids)))
  cat(sprintf("N subjects: %d\n", n_distinct(kl0_baseline$subject)))
  cat(sprintf(
    "Mean age:   %.1f +/- %.1f years\n",
    mean(kl0_subj$AGE_Y), sd(kl0_subj$AGE_Y)
  ))
  cat(sprintf(
    "Mean BMI:   %.1f +/- %.1f kg/m2\n",
    mean(kl0_subj$BMI), sd(kl0_subj$BMI)
  ))
  cat(sprintf("Mean HKA:   %.1f +/- %.1f deg\n", ref_mean_HKA, ref_sd_HKA))
  cat(sprintf(
    "Female:     %.1f%%\n\n",
    100 * sum(kl0_subj$SEX_1_MALE == "Female") / nrow(kl0_subj)
  ))
  # ALIGNMENT GROUPS (derived from reference subgroup)
  cat("====================================================================\n")
  cat("SECTION 9: ALIGNMENT GROUPS (limb-level, SD bands from KL0 reference)\n")
  cat(sprintf("  Reference: mean = %.1f deg, SD = %.1f deg\n", ref_mean_HKA, ref_sd_HKA))
  cat("====================================================================\n\n")

  print(as.data.frame(
    df_limb %>%
      count(alignment_group) %>%
      mutate(pct = round(100 * n / sum(n), 1))
  ))
  cat("\n")
  # ALIGNMENT x BMI CROSS-TAB (Table 1 in paper)
  cat("====================================================================\n")
  cat("SECTION 10: ALIGNMENT x BMI CROSS-TAB (limb-level) — Table 1\n")
  cat("====================================================================\n\n")

  xtab <- df_limb %>%
    group_by(alignment_group, bmi_group, .drop = FALSE) %>%
    summarise(n = n(), .groups = "drop") %>%
    complete(alignment_group, bmi_group, fill = list(n = 0)) %>%
    pivot_wider(names_from = bmi_group, values_from = n, values_fill = 0)
  print(as.data.frame(xtab))
  cat("\n")
  # TKR INCIDENCE
  cat("====================================================================\n")
  cat("SECTION 11: TKR INCIDENCE\n")
  cat("====================================================================\n\n")

  tkr_limbs <- df_limb %>% filter(knee_replacement == 1)
  cat(sprintf(
    "Limbs with TKR:    %d (%.1f%%)\n",
    nrow(tkr_limbs), 100 * nrow(tkr_limbs) / n_limbs
  ))
  cat(sprintf(
    "Subjects with TKR: %d\n\n",
    n_distinct(tkr_limbs$subject)
  ))

  cat("--- TKR by alignment group ---\n")
  print(as.data.frame(
    tkr_limbs %>%
      count(alignment_group) %>%
      mutate(pct = round(100 * n / sum(n), 1))
  ))
  cat("\n")

  cat("--- TKR by alignment x BMI ---\n")
  tkr_xtab <- tkr_limbs %>%
    group_by(alignment_group, bmi_group, .drop = FALSE) %>%
    summarise(n = n(), .groups = "drop") %>%
    complete(alignment_group, bmi_group, fill = list(n = 0)) %>%
    pivot_wider(names_from = bmi_group, values_from = n, values_fill = 0)
  print(as.data.frame(tkr_xtab))
  cat("\n")
  # REFERENCE SUBGROUP THINNING RATES
  cat("====================================================================\n")
  cat("SECTION 12: REFERENCE SUBGROUP THINNING RATES (OBSERVED KL 0, baseline through follow-up)\n")
  cat("  Method: LME models on KL0 subgroup (no KL covariate)\n")
  cat("    Medial: 3-way (TIME_yc * HKA_z * BMI_z)\n")
  cat("    Lateral: 2-way (TIME_yc * HKA_z + TIME_yc * BMI_z + HKA_z * BMI_z)\n")
  cat("  Thinning rate = TIME_yc coefficient\n")
  cat("====================================================================\n\n")

  dv_cols <- c(
    "Medial Femur"  = "medWBFC_mean_thickness_mm_NSM95",
    "Lateral Femur" = "latWBFC_mean_thickness_mm_NSM95",
    "Medial Tibia"  = "medTC_mean_thickness_mm_NSM95",
    "Lateral Tibia" = "latTC_mean_thickness_mm_NSM95"
  )
  medial_dvs <- c("Medial Femur", "Medial Tibia")

  lmer_ctrl <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
  re_str <- "(1 | subject) + (1 + TIME_yc | subject_limb)"

  cat(sprintf(
    "N limbs: %d, N observations: %d\n\n",
    length(kl0_limb_ids), nrow(kl0_limbs)
  ))

  for (label in names(dv_cols)) {
    dv <- dv_cols[[label]]

    # 3-way for medial, 2-way for lateral (no KL covariate — all are KL 0)
    if (label %in% medial_dvs) {
      model_formula <- as.formula(paste0(
        dv,
        " ~ TIME_yc * HKA_z * BMI_z + AGE_z + SEX_1_MALE + ",
        re_str
      ))
    } else {
      model_formula <- as.formula(paste0(
        dv,
        " ~ TIME_yc * HKA_z + TIME_yc * BMI_z + HKA_z * BMI_z + ",
        "AGE_z + SEX_1_MALE + ",
        re_str
      ))
    }

    model <- lmer(
      model_formula,
      data = kl0_limbs,
      na.action = na.omit,
      control = lmer_ctrl
    )
    model_coefficients <- broom.mixed::tidy(model, effects = "fixed")

    thinning_rate <- model_coefficients %>%
      filter(term == "TIME_yc") %>%
      pull(estimate)
    thinning_se <- model_coefficients %>%
      filter(term == "TIME_yc") %>%
      pull(std.error)

    # Per-limb spread (descriptive)
    limb_rates <- kl0_limbs %>%
      group_by(subject, limb) %>%
      summarise(
        change_rate = (last(.data[[dv]]) - first(.data[[dv]])) /
          (max(TIME_y) - min(TIME_y)),
        .groups = "drop"
      ) %>%
      filter(is.finite(change_rate))

    cat(sprintf("--- %s ---\n", label))
    cat(sprintf(
      "  Thinning rate (TIME_yc coef): %.6f mm/year (SE: %.6f)\n",
      thinning_rate, thinning_se
    ))
    cat(sprintf(
      "  Per-limb spread SD:           %.6f mm/year\n\n",
      sd(limb_rates$change_rate, na.rm = TRUE)
    ))
  }

  cat("########################################################################\n")
  cat("#  END OF DEMOGRAPHICS OUTPUT                                          #\n")
  cat("########################################################################\n")
})
# 6. WRITE RESULTS
txt <- sub("[[:space:]]+$", "", txt)
writeLines(txt, out_file)
cat("Results written to:", out_file, "\n")
cat(paste(txt, collapse = "\n"), "\n")
