# ==============================================================================
# 02_analysis.R
#
# Purpose: All statistical models for the OAI HKA x BMI cartilage study.
#
#   Part A — Cartilage thickness (linear mixed-effects models)
#     Medial compartments: 3-way interaction (TIME x HKA x BMI/Weight)
#     Lateral compartments: 2-way interactions (TIME x HKA + TIME x BMI/Weight)
#     Regions: Medial Femur, Lateral Femur, Medial Tibia, Lateral Tibia
#
#   Part B — Total knee replacement (TKR) logistic regression
#     Interaction model tested, then main-effects (backward deletion)
#     Odds ratios converted to per-1-unit scale.
#
# Input:   dataset.csv
# Output:  output/analysis_results.txt
# ==============================================================================

library(lme4)
library(lmerTest)
library(dplyr)
library(broom.mixed)

# ==============================================================================
# 1. PATHS & DATA
# ==============================================================================
# Resolve the directory where this script lives (works with source() and RStudio)
script_dir <- tryCatch(
  dirname(rstudioapi::getSourceEditorContext()$path),
  error = function(e) normalizePath(dirname(sys.frame(1)$ofile))
)

csv_path <- file.path(script_dir, "dataset.csv")
out_dir  <- file.path(script_dir, "output")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out_file <- file.path(out_dir, "analysis_results.txt")

df <- read.csv(csv_path)

# ==============================================================================
# 2. DATA PREPARATION
# ==============================================================================
mean_HKA    <- mean(df$AVG_HKA,   na.rm = TRUE)
sd_HKA      <- sd(df$AVG_HKA,     na.rm = TRUE)
mean_AGE    <- mean(df$AGE_Y,     na.rm = TRUE)
sd_AGE      <- sd(df$AGE_Y,       na.rm = TRUE)
mean_BMI    <- mean(df$BMI,       na.rm = TRUE)
sd_BMI      <- sd(df$BMI,         na.rm = TRUE)
mean_weight <- mean(df$WEIGHT_KG, na.rm = TRUE)
sd_weight   <- sd(df$WEIGHT_KG,   na.rm = TRUE)

df <- df %>%
  mutate(
    TIME_y       = time_since_baseline / 12,
    subject_limb = interaction(subject, limb, drop = TRUE),
    SEX_1_MALE   = factor(SEX_1_MALE, levels = c(1, 2), labels = c("Male", "Female")),
    KL           = factor(KL, levels = 0:4)
  )

mean_TIME_y <- mean(df$TIME_y, na.rm = TRUE)

df <- df %>%
  mutate(
    TIME_yc  = TIME_y - mean_TIME_y,
    HKA_z    = (AVG_HKA   - mean_HKA)    / sd_HKA,
    AGE_z    = (AGE_Y     - mean_AGE)    / sd_AGE,
    BMI_z    = (BMI       - mean_BMI)    / sd_BMI,
    WEIGHT_z = (WEIGHT_KG - mean_weight) / sd_weight
  )

# Dependent variables
dv_list <- c(
  "Medial Femur"  = "medWBFC_mean_thickness_mm_NSM95",
  "Lateral Femur" = "latWBFC_mean_thickness_mm_NSM95",
  "Medial Tibia"  = "medTC_mean_thickness_mm_NSM95",
  "Lateral Tibia" = "latTC_mean_thickness_mm_NSM95"
)

# Which regions use which model specification (matching paper)
medial_regions  <- c("Medial Femur", "Medial Tibia")
lateral_regions <- c("Lateral Femur", "Lateral Tibia")

# ==============================================================================
# 3. MODEL-FITTING FUNCTIONS
# ==============================================================================
ctrl <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
re   <- "(1 | subject) + (1 + TIME_yc | subject_limb)"

fit_3way <- function(df, dv, exposure_z = "BMI_z") {
  f <- as.formula(paste0(dv, " ~ TIME_yc * HKA_z * ", exposure_z,
                         " + AGE_z + SEX_1_MALE + KL + ", re))
  lmer(f, data = df, na.action = na.omit, control = ctrl)
}

fit_2way <- function(df, dv, exposure_z = "BMI_z") {
  f <- as.formula(paste0(dv, " ~ TIME_yc * HKA_z + TIME_yc * ", exposure_z,
                         " + HKA_z * ", exposure_z,
                         " + AGE_z + SEX_1_MALE + KL + ", re))
  lmer(f, data = df, na.action = na.omit, control = ctrl)
}

# ==============================================================================
# 4. HELPER: PRINT MODEL RESULTS
# ==============================================================================
print_model <- function(mod, label) {
  cat(sprintf("\n--- %s ---\n\n", label))

  fe <- broom.mixed::tidy(mod, effects = "fixed",
                          conf.int = TRUE, conf.method = "Wald") %>%
    mutate(across(where(is.numeric), ~ round(.x, 6))) %>%
    as.data.frame()
  cat("Fixed Effects:\n")
  print(fe, row.names = FALSE)

  cat("\nRandom Effects:\n")
  print(as.data.frame(VarCorr(mod))[, c("grp","var1","var2","vcov","sdcor")],
        row.names = FALSE)

  cat(sprintf("\nN observations: %d | Singular: %s\n", nobs(mod), isSingular(mod)))
  conv <- mod@optinfo$conv$lme4$messages
  if (!is.null(conv)) cat("Convergence:", paste(conv, collapse = " | "), "\n")
  cat("\n")
}

# ==============================================================================
# 5. HELPER: CLINICAL INTERPRETATION
# ==============================================================================
print_interpretation <- function(mod, region, model_type,
                                  exposure_z, exposure_label, sd_exp) {
  fe  <- fixef(mod)
  bT  <- fe["TIME_yc"]
  bTH <- fe["TIME_yc:HKA_z"]
  bTE <- fe[paste0("TIME_yc:", exposure_z)]

  # Baseline thickness for % calculation
  dv_col  <- dv_list[[region]]
  mean_bl <- mean(df[[dv_col]][df$time_since_baseline == 0], na.rm = TRUE)

  cat(sprintf("  Baseline thickness:          %.4f mm\n", mean_bl))
  cat(sprintf("  Annual change at mean:       %.6f mm/year (%.2f%% of baseline)\n",
              bT, 100 * abs(bT) / mean_bl))
  cat(sprintf("  Per 1 deg HKA on slope:      %.6f mm/year\n", bTH / sd_HKA))
  cat(sprintf("  Per 1 %s on slope:     %.6f mm/year\n", exposure_label, bTE / sd_exp))

  if (model_type == "3way") {
    bTHE <- fe[paste0("TIME_yc:HKA_z:", exposure_z)]
    if (!is.na(bTHE)) {
      cat(sprintf("  3-way (per 1 deg x 1 unit):  %.6f mm/year\n",
                  bTHE / (sd_HKA * sd_exp)))
    }
  }
  cat("\n")
}

# ==============================================================================
# 6. HELPER: SCENARIO TABLE
# ==============================================================================
scenario_table <- function(mod, model_type, mean_HKA, sd_HKA,
                           mean_BMI, sd_BMI, dHKA = -1, dBMI = 1) {
  rate_at <- function(HKA, BMI_val) {
    fe  <- fixef(mod)
    Hz  <- (HKA     - mean_HKA) / sd_HKA
    Bz  <- (BMI_val - mean_BMI) / sd_BMI
    s   <- fe["TIME_yc"] + fe["TIME_yc:HKA_z"] * Hz + fe["TIME_yc:BMI_z"] * Bz
    if (model_type == "3way") {
      b3 <- fe["TIME_yc:HKA_z:BMI_z"]
      if (!is.na(b3)) s <- s + b3 * Hz * Bz
    }
    as.numeric(s)
  }

  S_ref <- rate_at(mean_HKA,        mean_BMI)
  S_H   <- rate_at(mean_HKA + dHKA, mean_BMI)
  S_B   <- rate_at(mean_HKA,        mean_BMI + dBMI)
  S_HB  <- rate_at(mean_HKA + dHKA, mean_BMI + dBMI)
  pct   <- function(S) round(100 * (S - S_ref) / abs(S_ref), 2)

  data.frame(
    Scenario          = c("Reference (mean HKA, mean BMI)",
                          "1 deg more varus",
                          "+1 BMI",
                          "1 deg more varus + 1 BMI"),
    Slope_mm_yr       = round(c(S_ref, S_H, S_B, S_HB), 6),
    Delta_vs_ref      = round(c(0, S_H-S_ref, S_B-S_ref, S_HB-S_ref), 6),
    Pct_change_vs_ref = c(0, pct(S_H), pct(S_B), pct(S_HB))
  )
}

# ==============================================================================
# 7. HELPER: COMPOUNDING EFFECTS TABLE (Table 2 — medial 3-way models only)
# ==============================================================================
compounding_table <- function(mod, region_label, sd_HKA, sd_BMI) {
  fe   <- fixef(mod)
  bT   <- fe["TIME_yc"]
  bTH  <- fe["TIME_yc:HKA_z"]
  bTE  <- fe["TIME_yc:BMI_z"]
  bTHE <- fe["TIME_yc:HKA_z:BMI_z"]

  levels <- c(1, 2, 5, 10)
  rows <- data.frame(
    Region           = character(),
    Increase         = character(),
    BMI_Effect_pct   = character(),
    Varus_Effect_pct = character(),
    Inter_Effect_pct = character(),
    Total_pct        = character(),
    Thinning_mm_yr   = numeric(),
    stringsAsFactors = FALSE
  )

  # Reference row
  rows <- rbind(rows, data.frame(
    Region = region_label, Increase = "Reference",
    BMI_Effect_pct = "-", Varus_Effect_pct = "-",
    Inter_Effect_pct = "-", Total_pct = "-",
    Thinning_mm_yr = round(bT, 3),
    stringsAsFactors = FALSE
  ))

  for (N in levels) {
    # +N BMI (z-change = N / sd_BMI), +N degrees varus (z-change = -N / sd_HKA)
    bmi_contrib   <- bTE  * (N / sd_BMI)
    varus_contrib <- bTH  * (-N / sd_HKA)
    inter_contrib <- bTHE * (-N / sd_HKA) * (N / sd_BMI)

    bmi_pct   <- 100 * bmi_contrib   / abs(bT)
    varus_pct <- 100 * varus_contrib / abs(bT)
    inter_pct <- 100 * inter_contrib / abs(bT)
    total_pct <- bmi_pct + varus_pct + inter_pct

    rate <- bT + bmi_contrib + varus_contrib + inter_contrib

    rows <- rbind(rows, data.frame(
      Region = "", Increase = paste0("+", N, " Unit"),
      BMI_Effect_pct   = sprintf("%.1f %%", bmi_pct),
      Varus_Effect_pct = sprintf("%.1f %%", varus_pct),
      Inter_Effect_pct = sprintf("%.1f %%", inter_pct),
      Total_pct        = sprintf("%.1f %%", total_pct),
      Thinning_mm_yr   = round(as.numeric(rate), 3),
      stringsAsFactors = FALSE
    ))
  }

  # Full-precision interaction effect (per 1 deg varus x 1 BMI unit)
  inter_pct_1unit <- as.numeric(100 * bTHE * (-1 / sd_HKA) * (1 / sd_BMI) / abs(bT))
  inter_mm_1unit  <- as.numeric(bTHE / (sd_HKA * sd_BMI))
  attr(rows, "interaction_detail") <- sprintf(
    "  %s — 3-way interaction at +1 unit: %.6f %% of reference rate (%.6f mm/year per 1 deg x 1 kg/m2)",
    region_label, inter_pct_1unit, inter_mm_1unit
  )

  rows
}

# ==============================================================================
# 8. CAPTURE ALL OUTPUT
# ==============================================================================
txt <- capture.output({

  cat("########################################################################\n")
  cat("#  OAI HKA x BMI — STATISTICAL ANALYSIS RESULTS                       #\n")
  cat("#  Generated:", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n")
  cat("########################################################################\n\n")

  cat("Centering / scaling parameters:\n")
  cat(sprintf("  HKA:    mean = %.4f, SD = %.4f deg\n",    mean_HKA, sd_HKA))
  cat(sprintf("  Age:    mean = %.4f, SD = %.4f y\n",      mean_AGE, sd_AGE))
  cat(sprintf("  BMI:    mean = %.4f, SD = %.4f kg/m2\n",  mean_BMI, sd_BMI))
  cat(sprintf("  Weight: mean = %.4f, SD = %.4f kg\n",     mean_weight, sd_weight))
  cat(sprintf("  TIME_y: mean = %.4f y (centering)\n\n",   mean_TIME_y))

  # ============================================================================
  # PART A: CARTILAGE THICKNESS MODELS
  # ============================================================================
  cat("########################################################################\n")
  cat("#  PART A: CARTILAGE THICKNESS — LINEAR MIXED-EFFECTS MODELS           #\n")
  cat("########################################################################\n\n")

  medial_bmi_models <- list()

  for (region in names(dv_list)) {
    dv <- dv_list[[region]]
    is_medial  <- region %in% medial_regions
    model_type <- if (is_medial) "3way" else "2way"
    fit_fn     <- if (is_medial) fit_3way else fit_2way

    cat("======================================================================\n")
    cat(sprintf("REGION: %s [%s interaction]\n", region, model_type))
    cat("======================================================================\n")

    # --- BMI model ---
    mod_bmi <- fit_fn(df, dv, "BMI_z")
    print_model(mod_bmi, paste(region, "— BMI model"))

    cat("Clinical interpretation (BMI):\n")
    print_interpretation(mod_bmi, region, model_type, "BMI_z", "BMI (kg/m2)", sd_BMI)

    cat("Scenario table (BMI, dHKA=-1 deg varus, dBMI=+1):\n")
    print(scenario_table(mod_bmi, model_type, mean_HKA, sd_HKA, mean_BMI, sd_BMI),
          row.names = FALSE)
    cat("\n")

    if (is_medial) medial_bmi_models[[region]] <- mod_bmi

    # --- Weight model ---
    mod_wt <- fit_fn(df, dv, "WEIGHT_z")
    print_model(mod_wt, paste(region, "— Weight model"))

    cat("Clinical interpretation (Weight):\n")
    print_interpretation(mod_wt, region, model_type, "WEIGHT_z", "Weight (kg)", sd_weight)
    cat("\n")
  }

  # --------------------------------------------------------------------------
  # TABLE 2: Compounding Effects (medial 3-way BMI models)
  # --------------------------------------------------------------------------
  cat("======================================================================\n")
  cat("TABLE 2: COMPOUNDING EFFECTS OF BMI AND ALIGNMENT\n")
  cat("         (Medial compartments, 3-way interaction BMI models)\n")
  cat("======================================================================\n\n")

  compound_tables <- lapply(names(medial_bmi_models), function(region) {
    compounding_table(medial_bmi_models[[region]], region, sd_HKA, sd_BMI)
  })

  compound_rows <- do.call(rbind, compound_tables)
  print(compound_rows, row.names = FALSE)
  cat("\n")

  for (tbl in compound_tables) {
    cat(attr(tbl, "interaction_detail"), "\n")
  }
  cat("\n")

  # ============================================================================
  # PART B: TKR LOGISTIC REGRESSION
  # ============================================================================
  cat("########################################################################\n")
  cat("#  PART B: TOTAL KNEE REPLACEMENT — LOGISTIC REGRESSION                #\n")
  cat("########################################################################\n\n")

  clinical_neutral <- round(mean_HKA, 1)  # sample mean HKA, rounded to reporting precision

  # Fresh data load to match original TKR script exactly
  df_tkr_raw <- read.csv(csv_path)

  df_tkr_raw <- df_tkr_raw %>%
    mutate(
      subject_limb   = interaction(subject, limb, drop = TRUE),
      SEX_1_MALE     = factor(SEX_1_MALE, levels = c(1, 2), labels = c("Male", "Female")),
      KL             = factor(KL, levels = c(0, 1, 2, 3, 4)),
      knee_replacement = factor(knee_replacement, levels = c(0, 1))
    )

  df_tkr <- df_tkr_raw %>%
    group_by(subject, limb) %>%
    slice(1) %>%
    ungroup() %>%
    mutate(
      BMI_group = case_when(
        BMI < 18.5 ~ "<18.5",
        BMI < 25   ~ "18.5-24.9",
        BMI < 30   ~ "25-29.9",
        BMI >= 30  ~ ">=30"
      )
    ) %>%
    filter(!is.na(BMI_group), BMI_group != "<18.5") %>%
    droplevels() %>%
    mutate(
      HKA_abs_dev          = abs(AVG_HKA - clinical_neutral),
      HKA_z                = as.numeric(scale(HKA_abs_dev)),
      BMI_z                = as.numeric(scale(BMI)),
      AGE_z                = as.numeric(scale(AGE_Y)),
      knee_replacement_num = as.numeric(as.character(knee_replacement))
    )

  sd_HKA_tkr <- sd(df_tkr$HKA_abs_dev, na.rm = TRUE)
  sd_BMI_tkr <- sd(df_tkr$BMI, na.rm = TRUE)

  cat(sprintf("N limbs:            %d\n", nrow(df_tkr)))
  cat(sprintf("N TKR events:       %d (%.1f%%)\n",
              sum(df_tkr$knee_replacement_num, na.rm = TRUE),
              100 * mean(df_tkr$knee_replacement_num, na.rm = TRUE)))
  cat(sprintf("Reference HKA:      %.1f deg (sample mean)\n", clinical_neutral))
  cat(sprintf("SD(|HKA - ref|):    %.4f deg\n", sd_HKA_tkr))
  cat(sprintf("SD(BMI):            %.4f kg/m2\n\n", sd_BMI_tkr))

  glmer_ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))

  # --- B1: Interaction model ---
  cat("----------------------------------------------------------------------\n")
  cat("B1: Interaction model (HKA_z * BMI_z + AGE_z + SEX + KL)\n")
  cat("----------------------------------------------------------------------\n\n")

  mod_int <- glmer(
    knee_replacement_num ~ HKA_z * BMI_z + AGE_z + SEX_1_MALE + KL +
      (1 | subject),
    data = df_tkr, family = binomial, control = glmer_ctrl
  )
  print(summary(mod_int))
  cat("\n")

  # --- B2: Main-effects model ---
  cat("----------------------------------------------------------------------\n")
  cat("B2: Main-effects model (interaction removed, backward deletion)\n")
  cat("----------------------------------------------------------------------\n\n")

  mod_main <- glmer(
    knee_replacement_num ~ HKA_z + BMI_z + AGE_z + SEX_1_MALE + KL +
      (1 | subject),
    data = df_tkr, family = binomial, control = glmer_ctrl
  )
  print(summary(mod_main))
  cat("\n")

  # --- Table 7: All coefficients with CI ---
  cat("----------------------------------------------------------------------\n")
  cat("TABLE 7: MAIN-EFFECTS MODEL COEFFICIENTS (log-odds scale)\n")
  cat("----------------------------------------------------------------------\n\n")

  tbl7 <- as.data.frame(summary(mod_main)$coefficients)
  tbl7$CI_lower <- tbl7$Estimate - 1.96 * tbl7$`Std. Error`
  tbl7$CI_upper <- tbl7$Estimate + 1.96 * tbl7$`Std. Error`
  tbl7 <- tbl7[, c("Estimate", "CI_lower", "CI_upper", "Std. Error", "z value", "Pr(>|z|)")]
  tbl7[, 1:5] <- round(tbl7[, 1:5], 3)
  print(tbl7)
  cat("\n")

  # --- Odds ratios per 1 unit ---
  cat("----------------------------------------------------------------------\n")
  cat("ODDS RATIOS (per 1 original unit, main-effects model)\n")
  cat("----------------------------------------------------------------------\n\n")

  coeffs <- fixef(mod_main)
  se_z   <- sqrt(diag(vcov(mod_main)))
  p_vals <- summary(mod_main)$coefficients

  # HKA: per 1 degree
  lo_hka <- coeffs["HKA_z"] / sd_HKA_tkr
  se_hka <- se_z["HKA_z"]   / sd_HKA_tkr
  or_hka <- exp(lo_hka)
  ci_hka <- exp(lo_hka + c(-1.96, 1.96) * se_hka)

  cat(sprintf("HKA (per 1 deg deviation from %.1f deg):\n", clinical_neutral))
  cat(sprintf("  OR = %.2f (95%% CI: %.2f - %.2f), p = %.4g\n\n",
              or_hka, ci_hka[1], ci_hka[2], p_vals["HKA_z", "Pr(>|z|)"]))

  # BMI: per 1 kg/m2
  lo_bmi <- coeffs["BMI_z"] / sd_BMI_tkr
  se_bmi <- se_z["BMI_z"]   / sd_BMI_tkr
  or_bmi <- exp(lo_bmi)
  ci_bmi <- exp(lo_bmi + c(-1.96, 1.96) * se_bmi)

  cat(sprintf("BMI (per 1 kg/m2):\n"))
  cat(sprintf("  OR = %.2f (95%% CI: %.2f - %.2f), p = %.4g\n\n",
              or_bmi, ci_bmi[1], ci_bmi[2], p_vals["BMI_z", "Pr(>|z|)"]))

  # --- Risk multiplier table ---
  cat("----------------------------------------------------------------------\n")
  cat("RISK MULTIPLIER (compounding OR per degree of malalignment)\n")
  cat("----------------------------------------------------------------------\n\n")

  # Round OR to 2 decimal places for compounding calculations (matches paper)
  or_hka_rounded <- round(or_hka, 2)
  cat(sprintf("OR per degree (rounded): %.2f\n\n", or_hka_rounded))

  deg <- 0:8
  print(data.frame(
    Degrees    = deg,
    Multiplier = round(or_hka_rounded ^ deg, 2)
  ), row.names = FALSE)
  cat("\n")

  # --- Percentile risk table ---
  cat("----------------------------------------------------------------------\n")
  cat("PREDICTED OR AT HKA PERCENTILES\n")
  cat("----------------------------------------------------------------------\n\n")

  probs <- c(0.01, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 0.99)
  hka_p <- round(quantile(df$AVG_HKA, probs = probs, na.rm = TRUE), 1)
  print(data.frame(
    Percentile   = paste0(probs * 100, "th"),
    HKA          = hka_p,
    Abs_dev      = round(abs(hka_p - clinical_neutral), 1),
    Predicted_OR = round(or_hka_rounded ^ abs(hka_p - clinical_neutral), 1)
  ), row.names = FALSE)
  cat("\n")

  cat("########################################################################\n")
  cat("#  END OF ANALYSIS OUTPUT                                              #\n")
  cat("########################################################################\n")
})

# ==============================================================================
# 8. WRITE RESULTS
# ==============================================================================
writeLines(txt, out_file)
cat("Results written to:", out_file, "\n")
cat(paste(txt, collapse = "\n"), "\n")
