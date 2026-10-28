# Fit the primary cartilage models from dataset_corrected.csv and the TKR
# models from dataset.csv plus tkr_followup.csv. Write output/analysis_results.txt.

# TKR endpoint data use limb-specific events and observed follow-up. Fixed-horizon
# models exclude limbs censored before each horizon.

# Reference limbs must have KL 0 at every baseline/follow-up visit in the
# analytic dataset. A missing KL grade or absent matching KL record excludes
# the limb. Assessments outside the analytic visit set do not define membership.
select_kl0_reference <- function(kl_long, cohort_df, final_visit = 8L) {
  visit_keys <- c("subject", "limb", "timepoint")
  stopifnot(!anyDuplicated(kl_long[visit_keys]))
  visits <- cohort_df %>%
    select(all_of(visit_keys)) %>%
    distinct() %>%
    left_join(kl_long %>% select(all_of(visit_keys), kl), by = visit_keys)
  stopifnot(all(as.integer(sub("^V", "", visits$timepoint)) <= final_visit))
  baseline <- cohort_df %>%
    filter(time_since_baseline == 0, as.character(KL) == "0") %>%
    distinct(subject, limb)
  visits %>%
    group_by(subject, limb) %>%
    summarise(all_kl0 = all(!is.na(kl) & kl == 0), .groups = "drop") %>%
    filter(all_kl0) %>%
    semi_join(baseline, by = c("subject", "limb")) %>%
    select(subject, limb)
}

visit_kl_data <- function(cohort_df) {
  required_columns <- c("subject", "limb", "timepoint", "KL_VISIT")
  stopifnot(all(required_columns %in% names(cohort_df)))
  data.frame(
    subject = cohort_df$subject,
    limb = cohort_df$limb,
    timepoint = cohort_df$timepoint,
    kl = as.integer(as.character(cohort_df$KL_VISIT))
  )
}

initialize_primary_data <- function(csv_path, envir = parent.frame()) {
  csv_path <- normalizePath(csv_path)
  stopifnot(basename(csv_path) %in% c("dataset.csv", "dataset_corrected.csv"))
  assign("DATA_FILE", csv_path, envir = envir)
  assign("DATA_DIR", dirname(csv_path), envir = envir)
  assign(
    "ARM",
    if (basename(csv_path) == "dataset_corrected.csv") "corrected" else "uncorrected",
    envir = envir
  )
  eval(quote({
    stopifnot(
      file.exists(DATA_FILE)
    )
    OUT_DIR <- file.path(DATA_DIR, "output")
    dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

    dv_list <- c(
      "Medial Femur"  = "medWBFC_mean_thickness_mm_NSM95",
      "Lateral Femur" = "latWBFC_mean_thickness_mm_NSM95",
      "Medial Tibia"  = "medTC_mean_thickness_mm_NSM95",
      "Lateral Tibia" = "latTC_mean_thickness_mm_NSM95"
    )
    medial_regions <- c("Medial Femur", "Medial Tibia")
    lateral_regions <- c("Lateral Femur", "Lateral Tibia")
    df <- read.csv(DATA_FILE)
    N_RAW <- nrow(df)
    stopifnot(all(c("mri_site", "scanner_platform") %in% names(df)))

    # Validate scanner membership and the expected upgrade timing before correction.
    stopifnot(
      setequal(unique(df$mri_site), 1:4),
      all(df$timepoint[df$scanner_platform == "TrioTim" &
        df$mri_site != 2] == "V08")
    )

    # Predictors are baseline-carried across visits.
    # Use one baseline row per limb when calculating standardization parameters.
    df_base <- df[df$time_since_baseline == 0, ]
    mean_HKA <- mean(df_base$AVG_HKA, na.rm = TRUE)
    sd_HKA <- sd(df_base$AVG_HKA, na.rm = TRUE)
    mean_AGE <- mean(df_base$AGE_Y, na.rm = TRUE)
    sd_AGE <- sd(df_base$AGE_Y, na.rm = TRUE)
    mean_BMI <- mean(df_base$BMI, na.rm = TRUE)
    sd_BMI <- sd(df_base$BMI, na.rm = TRUE)
    mean_weight <- mean(df_base$WEIGHT_KG, na.rm = TRUE)
    sd_weight <- sd(df_base$WEIGHT_KG, na.rm = TRUE)

    df <- df %>% mutate(
      TIME_y = time_since_baseline / 12,
      subject_limb = interaction(subject, limb, drop = TRUE),
      SEX_1_MALE = factor(SEX_1_MALE, levels = c(1, 2), labels = c("Male", "Female")),
      KL = factor(KL, levels = 0:4),
      KL_VISIT = factor(KL_VISIT, levels = 0:4),
      mri_site = factor(mri_site, levels = 1:4),
      scanner_platform = factor(scanner_platform, levels = c("Trio", "TrioTim"))
    )
    mean_TIME_y <- mean(df$TIME_y, na.rm = TRUE)
    df <- df %>% mutate(
      TIME_yc  = TIME_y - mean_TIME_y,
      HKA_z    = (AVG_HKA - mean_HKA) / sd_HKA,
      AGE_z    = (AGE_Y - mean_AGE) / sd_AGE,
      BMI_z    = (BMI - mean_BMI) / sd_BMI,
      WEIGHT_z = (WEIGHT_KG - mean_weight) / sd_weight
    )

    # Neutral alignment is centered at the analytic cohort mean.
    clinical_neutral <- round(mean_HKA, 1)

    COHORT_LABEL <- sprintf(
      "%s knee-visits / %s knees / %s participants",
      format(nrow(df), big.mark = ","),
      format(nrow(unique(df[c("subject", "limb")])), big.mark = ","),
      format(length(unique(df$subject)), big.mark = ",")
    )

    # Platform correction is already represented in dataset_corrected.csv.
    ctrl <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
    re <- "(1 | subject) + (1 + TIME_yc | subject_limb)"

    fit_3way <- function(df, dv, exposure_z = "BMI_z") {
      lmer(
        as.formula(paste0(
          dv, " ~ TIME_yc * HKA_z * ", exposure_z,
          " + AGE_z + SEX_1_MALE + KL + ", re
        )),
        data = df, na.action = na.omit, control = ctrl
      )
    }
    # Lateral: the same, plus HKA^2 and Time x HKA^2 for the nonlinear alignment association.
    fit_lateral <- function(df, dv, exposure_z = "BMI_z") {
      lmer(
        as.formula(paste0(
          dv, " ~ TIME_yc * HKA_z + I(HKA_z^2) + TIME_yc:I(HKA_z^2)",
          " + TIME_yc * ", exposure_z,
          " + HKA_z * ", exposure_z,
          " + AGE_z + SEX_1_MALE + KL + ", re
        )),
        data = df, na.action = na.omit, control = ctrl
      )
    }
    # Dispatch on compartment so no caller has to remember which form is which.
    fit_primary <- function(region, data = df, exposure_z = "BMI_z") {
      fit_model <- if (region %in% medial_regions) fit_3way else fit_lateral
      fit_model(data, dv_list[[region]], exposure_z)
    }
    # The term each compartment's claim rests on.
    key_term <- function(region) {
      if (region %in% medial_regions) "TIME_yc:HKA_z:BMI_z" else "TIME_yc:I(HKA_z^2)"
    }

    cat(sprintf(
      "02_analysis.R  ARM = %s
  %s
  visits %s | follow-up 0-%.0f years
  mean HKA %.4f (neutral %.1f) | mean BMI %.4f | mean age %.4f
%s\n\n",
      ARM, COHORT_LABEL, paste(sort(unique(df$timepoint)), collapse = " "),
      max(df$TIME_y, na.rm = TRUE), mean_HKA, clinical_neutral, mean_BMI, mean_AGE,
      if (ARM == "corrected") {
        "  scanner-corrected analytic dataset\n"
      } else {
        "  uncorrected analytic dataset (sensitivity arm)"
      }
    ))

    stopifnot(
      nrow(df) == N_RAW, # the correction must not drop rows
      !"V10" %in% df$timepoint,
      !any(is.na(df$mri_site)), !any(is.na(df$scanner_platform)),
      nrow(df) == 20843
    )
  }), envir = envir)
}

# Shared baseline-relative binary TKR endpoint and model helper.
# The endpoint source contains reconstructed dates, censoring, and event status.

fit_tkr_windows <- function(analysis_dir) {
  analysis_dir <- normalizePath(analysis_dir)
  cohort_path <- file.path(analysis_dir, "dataset.csv")
  endpoint_path <- file.path(analysis_dir, "tkr_followup.csv")
  stopifnot(file.exists(cohort_path), file.exists(endpoint_path))
  if (!requireNamespace("sandwich", quietly = TRUE)) {
    stop("Package 'sandwich' is required for participant-clustered inference.")
  }

  cohort <- read.csv(cohort_path, stringsAsFactors = FALSE)
  baseline <- cohort[cohort$time_since_baseline == 0, , drop = FALSE]
  endpoint <- read.csv(endpoint_path, stringsAsFactors = FALSE)
  baseline$subject <- as.character(baseline$subject)
  endpoint$subject <- as.character(endpoint$subject)
  key <- function(x) paste(x$subject, x$limb, sep = "|")

  stopifnot(
    nrow(baseline) == 5930, nrow(endpoint) == 5930,
    !anyDuplicated(key(baseline)), !anyDuplicated(key(endpoint)),
    setequal(key(baseline), key(endpoint)), sum(endpoint$event) == 554,
    all(endpoint$followup_y > 0)
  )
  baseline <- baseline[match(key(endpoint), key(baseline)), , drop = FALSE]
  stopifnot(identical(key(baseline), key(endpoint)))

  same_numeric <- function(x, y) {
    isTRUE(all.equal(as.numeric(x), as.numeric(y),
      tolerance = 1e-12, check.attributes = FALSE
    ))
  }
  expected_sex <- ifelse(as.numeric(baseline$SEX_1_MALE) == 1, "Male", "Female")
  stopifnot(
    same_numeric(endpoint$BMI, baseline$BMI),
    same_numeric(endpoint$AVG_HKA, baseline$AVG_HKA),
    same_numeric(endpoint$AGE_Y, baseline$AGE_Y),
    identical(endpoint$SEX, expected_sex),
    same_numeric(endpoint$KL, baseline$KL),
    !anyNA(endpoint[c("BMI", "AVG_HKA", "AGE_Y", "SEX", "KL")])
  )

  endpoint$SEX <- factor(endpoint$SEX, levels = c("Male", "Female"))
  endpoint$KL <- factor(endpoint$KL, levels = as.character(0:4))
  stopifnot(
    "replacement_confirmation" %in% names(endpoint),
    !anyNA(endpoint$replacement_confirmation),
    all(endpoint$replacement_confirmation %in% c(".", ".A", "0", "1", "2", "3")),
    all(endpoint$replacement_confirmation[endpoint$event == 1] == "3")
  )
  # Apply this limb-level exclusion only to TKR model eligibility. Preserve the
  # full cartilage cohort, HKA reference, percentile grid and baseline scaling.
  exclude_unconfirmed <- endpoint$replacement_confirmation %in% c("1", "2")
  stopifnot(sum(exclude_unconfirmed) == 20L)
  # The healthy subgroup supplies only the angle; TKR eligibility is unchanged.
  kl_long <- visit_kl_data(cohort)
  reference_keys <- select_kl0_reference(kl_long, cohort)
  reference_limbs <- baseline[key(baseline) %in% key(reference_keys), , drop = FALSE]
  stopifnot(
    nrow(reference_limbs) == 1728L,
    length(unique(reference_limbs$subject)) == 1197L,
    all(reference_limbs$KL == 0)
  )
  reference_hka <- mean(reference_limbs$AVG_HKA)
  stopifnot(abs(reference_hka - (-1.020603877314815)) < 1e-12)
  endpoint$HKA_dev <- abs(endpoint$AVG_HKA - reference_hka)
  scaling_mean <- c(
    HKA_dev = mean(endpoint$HKA_dev), BMI = mean(endpoint$BMI),
    AGE_Y = mean(endpoint$AGE_Y)
  )
  scaling_sd <- c(
    HKA_dev = sd(endpoint$HKA_dev), BMI = sd(endpoint$BMI),
    AGE_Y = sd(endpoint$AGE_Y)
  )
  endpoint$HKA_z <- (endpoint$HKA_dev - scaling_mean["HKA_dev"]) / scaling_sd["HKA_dev"]
  endpoint$BMI_z <- (endpoint$BMI - scaling_mean["BMI"]) / scaling_sd["BMI"]
  endpoint$AGE_z <- (endpoint$AGE_Y - scaling_mean["AGE_Y"]) / scaling_sd["AGE_Y"]

  horizons <- c(5, 10)
  support_list <- list()
  analysis_sets <- list()
  for (horizon in horizons) {
    status <- ifelse(endpoint$event == 1 & endpoint$followup_y <= horizon, 1L,
      ifelse(endpoint$followup_y >= horizon, 0L, NA_integer_)
    )
    early_censoring <- is.na(status) & !exclude_unconfirmed
    status[exclude_unconfirmed] <- NA_integer_
    analysis_data <- endpoint[!is.na(status), , drop = FALSE]
    analysis_data$outcome <- status[!is.na(status)]
    stopifnot(!any(analysis_data$replacement_confirmation %in% c("1", "2")))
    horizon_name <- as.character(horizon)
    analysis_sets[[horizon_name]] <- analysis_data
    support_list[[horizon_name]] <- data.frame(
      horizon_years = horizon,
      eligible_limbs = nrow(analysis_data),
      events = sum(analysis_data$outcome == 1),
      known_negatives = sum(analysis_data$outcome == 0),
      excluded_unconfirmed = sum(exclude_unconfirmed),
      unknown_early_censoring = sum(early_censoring), total_excluded = sum(is.na(status)),
      case_baseline_visits = paste(
        sort(unique(analysis_data$timepoint[analysis_data$outcome == 1])),
        collapse = ", "
      ),
      control_baseline_visits = paste(
        sort(unique(analysis_data$timepoint[analysis_data$outcome == 0])),
        collapse = ", "
      ),
      model_status = if (horizon %in% c(5, 10)) {
        "Fitted"
      } else if (horizon == 15) {
        "Not fitted: poor and asymmetric support"
      } else {
        "Not fitted: zero known negatives"
      },
      stringsAsFactors = FALSE
    )
  }
  support <- do.call(rbind, support_list)
  rownames(support) <- NULL
  stopifnot(
    identical(support$eligible_limbs, c(5507L, 4155L)),
    identical(support$events, c(190L, 405L)),
    identical(support$known_negatives, c(5317L, 3750L)),
    identical(support$unknown_early_censoring, c(403L, 1755L)),
    all(support$eligible_limbs + support$excluded_unconfirmed +
      support$unknown_early_censoring == nrow(endpoint))
  )

  coefficient_table <- function(model, robust_vcov, model_name, horizon) {
    beta <- coef(model)
    se <- sqrt(diag(robust_vcov))
    divisor <- setNames(rep(1, length(beta)), names(beta))
    divisor[names(beta) == "HKA_z"] <- scaling_sd["HKA_dev"]
    divisor[names(beta) == "BMI_z"] <- scaling_sd["BMI"]
    divisor[names(beta) == "AGE_z"] <- scaling_sd["AGE_Y"]
    divisor[names(beta) == "HKA_z:BMI_z"] <- scaling_sd["HKA_dev"] * scaling_sd["BMI"]
    data.frame(
      horizon_years = horizon, model = model_name, term = names(beta),
      beta_standardized = unname(beta), robust_se_standardized = unname(se),
      divisor_to_natural_unit = unname(divisor), odds_ratio = unname(exp(beta / divisor)),
      lower_95 = unname(exp((beta - 1.96 * se) / divisor)),
      upper_95 = unname(exp((beta + 1.96 * se) / divisor)),
      p = unname(2 * pnorm(-abs(beta / se))), stringsAsFactors = FALSE
    )
  }

  fits <- list()
  vcovs <- list()
  coefficients <- list()
  result_rows <- list()
  for (horizon in c(5, 10)) {
    horizon_name <- as.character(horizon)
    analysis_data <- analysis_sets[[horizon_name]]
    fits[[horizon_name]] <- list(
      full = glm(
        outcome ~ HKA_z * BMI_z + AGE_z + SEX + KL,
        data = analysis_data,
        family = binomial
      ),
      reduced = glm(
        outcome ~ HKA_z + BMI_z + AGE_z + SEX + KL,
        data = analysis_data,
        family = binomial
      )
    )
    vcovs[[horizon_name]] <- lapply(
      fits[[horizon_name]],
      function(model) sandwich::vcovCL(model, cluster = analysis_data$subject)
    )
    coefficients[[horizon_name]] <- list(
      full = coefficient_table(
        fits[[horizon_name]]$full,
        vcovs[[horizon_name]]$full,
        "Full interaction",
        horizon
      ),
      reduced = coefficient_table(
        fits[[horizon_name]]$reduced,
        vcovs[[horizon_name]]$reduced,
        "Reduced main effects",
        horizon
      )
    )
    full_coefficients <- coefficients[[horizon_name]]$full
    reduced_coefficients <- coefficients[[horizon_name]]$reduced
    hka_coefficient <- reduced_coefficients[reduced_coefficients$term == "HKA_z", ]
    bmi_coefficient <- reduced_coefficients[reduced_coefficients$term == "BMI_z", ]
    interaction_coefficient <- full_coefficients[
      full_coefficients$term == "HKA_z:BMI_z",
    ]
    result_rows[[horizon_name]] <- data.frame(
      horizon_years = horizon,
      role = if (horizon == 5) "Primary" else "Secondary",
      eligible_limbs = nrow(analysis_data),
      events = sum(analysis_data$outcome),
      known_negatives = sum(analysis_data$outcome == 0),
      hka_or_per_degree = hka_coefficient$odds_ratio,
      hka_lower_95 = hka_coefficient$lower_95,
      hka_upper_95 = hka_coefficient$upper_95,
      hka_p = hka_coefficient$p,
      bmi_or_per_kg_m2 = bmi_coefficient$odds_ratio,
      bmi_lower_95 = bmi_coefficient$lower_95,
      bmi_upper_95 = bmi_coefficient$upper_95,
      bmi_p = bmi_coefficient$p,
      interaction_ratio_or = interaction_coefficient$odds_ratio,
      interaction_p = interaction_coefficient$p,
      stringsAsFactors = FALSE
    )
  }
  results <- do.call(rbind, result_rows)
  rownames(results) <- NULL

  structure(
    list(
      data = endpoint,
      analysis_sets = analysis_sets[c("5", "10")],
      fits = fits,
      vcovs = vcovs,
      coefficients = coefficients,
      support = support,
      results = results,
      reference = reference_hka,
      reference_group = list(
        definition = "KL 0 at every matched analytic visit, with no missing matching KL record",
        limbs = nrow(reference_limbs), participants = length(unique(reference_limbs$subject)),
        mean_hka = reference_hka, sd_hka = sd(reference_limbs$AVG_HKA), keys = reference_keys
      ),
      scale_mean = scaling_mean,
      scale_sd = scaling_sd,
      scaling = list(reference_hka = reference_hka, mean = scaling_mean, sd = scaling_sd),
      provenance = list(
        reference_definition = "Persistent KL 0 mean HKA, computed without rounding",
        reference_input_md5 = tools::md5sum(cohort_path),
        endpoint_path = endpoint_path,
        endpoint_md5 = unname(tools::md5sum(endpoint_path)),
        confirmation_source = "OAI Outcomes99 version 14, V99ERKRPCF/V99ELKRPCF",
        unconfirmed_exclusion = "RPCF 1 or 2 excluded from both TKR horizons before follow-up exclusions",
        administrative_cutoff = "16 years after OAI enrollment",
        ascertainment = "Last clinical contact proxy; dated replacement establishes follow-up through the event"
      )
    ),
    class = "tkr_windows_result"
  )
}

print_tkr_windows <- function(result) {
  stopifnot(inherits(result, "tkr_windows_result"))
  cat("########################################################################\n")
  cat("# PART C: TOTAL KNEE REPLACEMENT — BASELINE-RELATIVE BINARY WINDOWS    #\n")
  cat("########################################################################\n\n")
  cat("Primary endpoint: recorded TKR within 5 years after limb baseline.\n")
  cat("Secondary endpoint: recorded TKR within 10 years after limb baseline.\n")
  cat("TKR events require confirmation of total replacement.\n")
  cat(sprintf(
    "HKA reference: %.15f degrees, the mean in %d limbs from %d participants with KL 0 at every matched analytic visit and no missing KL.\n",
    result$reference, result$reference_group$limbs, result$reference_group$participants
  ))
  cat("The reference subgroup supplies only the angle. All eligible limbs enter the TKR models.\n")
  cat("Figure 4 presents 5 years in panel A and 10 years in panel B.\n")
  cat("Full-cohort baseline means and SDs for standardization (full precision):\n")
  print(rbind(mean = result$scale_mean, SD = result$scale_sd), digits = 15)
  cat("Twenty limbs with self-reported replacement without confirmation or pending adjudication are excluded from both TKR analyses. They remain in the cartilage cohort.\n")
  cat("SUPPORT reports mutually exclusive unconfirmed-report and early-censoring exclusions.\n")
  cat("A negative requires event-free observation through the horizon; early censoring is unknown and excluded.\n")
  cat("A later recorded TKR establishes negative status at an earlier horizon. Last clinical contact is a proxy for ascertainment, not a confirmed limb-specific negative assessment.\n")
  cat("Keeping early events while excluding early-censored non-events creates outcome-dependent inclusion; ordinary complete-outcome logistic odds ratios are not automatically unbiased full-cohort fixed-horizon estimates.\n")
  cat("Administrative cutoff:", result$provenance$administrative_cutoff, "\n\n")
  cat("SUPPORT\n")
  print(result$support, row.names = FALSE)
  fp <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
  for (h in c("5", "10")) {
    cat("\n", if (h == "5") "PRIMARY 5-YEAR MODELS" else "SECONDARY 10-YEAR MODELS", "\n", sep = "")
    for (kind in c("full", "reduced")) {
      coefficient_data <- result$coefficients[[h]][[kind]]
      cat(if (kind == "full") {
        "Full interaction model\n"
      } else {
        "Reduced main-effects model\n"
      })
      tab <- data.frame(
        Term = coefficient_data$term,
        `Standardized beta [95% CI]` = sprintf(
          "%.4f [%.4f, %.4f]",
          coefficient_data$beta_standardized,
          coefficient_data$beta_standardized -
            1.96 * coefficient_data$robust_se_standardized,
          coefficient_data$beta_standardized +
            1.96 * coefficient_data$robust_se_standardized
        ),
        `Natural-unit OR [95% CI]` = ifelse(
          coefficient_data$term == "(Intercept)",
          "—",
          sprintf(
            "%.2f [%.2f, %.2f]",
            coefficient_data$odds_ratio,
            coefficient_data$lower_95,
            coefficient_data$upper_95
          )
        ),
        `p value` = fp(coefficient_data$p),
        check.names = FALSE
      )
      print(tab, row.names = FALSE, right = FALSE)
    }
  }
  cat("\nNATURAL-UNIT SUMMARY\n")
  for (i in seq_len(nrow(result$results))) {
    summary_row <- result$results[i, ]
    horizon <- as.character(summary_row$horizon_years)
    cat(sprintf(
      "\n%d years (%s): %d limbs, %d confirmed TKRs (%.1f%%).\n",
      summary_row$horizon_years,
      summary_row$role,
      summary_row$eligible_limbs,
      summary_row$events,
      100 * summary_row$events / summary_row$eligible_limbs
    ))
    cat(sprintf(
      "HKA deviation per degree: OR %.2f (95%% CI %.2f–%.2f), p %s\n",
      summary_row$hka_or_per_degree,
      summary_row$hka_lower_95,
      summary_row$hka_upper_95,
      fp(summary_row$hka_p)
    ))
    cat(sprintf(
      "BMI per kg/m2: OR %.2f (95%% CI %.2f–%.2f), p %s\n",
      summary_row$bmi_or_per_kg_m2,
      summary_row$bmi_lower_95,
      summary_row$bmi_upper_95,
      fp(summary_row$bmi_p)
    ))
    cat(sprintf(
      "HKA deviation x BMI interaction p %s\n",
      fp(summary_row$interaction_p)
    ))
    reduced_coefficients <- result$coefficients[[horizon]]$reduced
    hka_coefficient <- reduced_coefficients[reduced_coefficients$term == "HKA_z", ]
    beta <- hka_coefficient$beta_standardized /
      hka_coefficient$divisor_to_natural_unit
    standard_error <- hka_coefficient$robust_se_standardized /
      hka_coefficient$divisor_to_natural_unit
    cat(sprintf(
      "Five-degree deviation: OR %.2f (95%% CI %.2f–%.2f).\n",
      exp(5 * beta),
      exp(5 * (beta - 1.96 * standard_error)),
      exp(5 * (beta + 1.96 * standard_error))
    ))
  }
  invisible(result)
}

if (!isTRUE(getOption("oai.primary.definitions_only", FALSE))) {
  script_args <- commandArgs(FALSE)
  .self <- dirname(normalizePath(sub("^--file=", "", script_args[grepl("^--file=", script_args)][1])))
  library(lme4)
  library(lmerTest)
  library(dplyr)
  library(broom.mixed)
  library(sandwich) # cluster-robust SEs for the TKR logistic model (Part B)
  initialize_primary_data(file.path(.self, "dataset_corrected.csv"), .GlobalEnv)
  out_file <- file.path(OUT_DIR, "analysis_results.txt")

  print_model <- function(mod, label) {
    cat(sprintf("\n--- %s ---\n\n", label))

    fe <- broom.mixed::tidy(mod, effects = "fixed", conf.int = FALSE) %>%
      mutate(
        conf.low = estimate - 1.96 * std.error,
        conf.high = estimate + 1.96 * std.error,
        across(
          any_of(c("estimate", "std.error", "conf.low", "conf.high")),
          ~ sprintf("%.4f", .x)
        ),
        p.value = ifelse(p.value < 0.001, "<0.001", sprintf("%.3f", p.value)),
        across(any_of(c("statistic", "df")), ~ sprintf("%.3f", .x))
      ) %>%
      as.data.frame()
    cat("Fixed Effects:\n")
    print(fe, row.names = FALSE)

    cat("\nRandom Effects:\n")
    print(as.data.frame(VarCorr(mod))[, c("grp", "var1", "var2", "vcov", "sdcor")],
      row.names = FALSE
    )

    cat(sprintf("\nN observations: %d | Singular: %s\n", nobs(mod), isSingular(mod)))
    conv <- mod@optinfo$conv$lme4$messages
    if (!is.null(conv)) cat("Convergence:", paste(conv, collapse = " | "), "\n")
    cat("\n")
  }

  # A predicted thinning rate is a linear combination of the fixed effects (c'b),
  # so its exact Wald 95% CI is est ± 1.96*sqrt(c'Vc). `mult` is a named list of
  # contrast multipliers keyed by fixed-effect name; names absent from the model
  # (e.g. the 3-way term in a 2-way model) contribute 0.
  predicted_rate_ci <- function(model, multipliers) {
    coefficients <- fixef(model)
    covariance <- as.matrix(vcov(model))
    contrast <- setNames(numeric(length(coefficients)), names(coefficients))
    for (term in names(multipliers)) {
      if (term %in% names(contrast)) {
        contrast[term] <- multipliers[[term]]
      }
    }
    estimate <- sum(contrast * coefficients)
    standard_error <- sqrt(as.numeric(t(contrast) %*% covariance %*% contrast))
    c(
      est = unname(estimate),
      lo = unname(estimate - 1.96 * standard_error),
      hi = unname(estimate + 1.96 * standard_error)
    )
  }

  # Mean baseline thickness is measured on the corrected analytic cohort.
  .baseline_mm <- function(region) {
    outcome <- dv_list[[region]]
    mean(df[[outcome]][df$time_since_baseline == 0], na.rm = TRUE)
  }
  print_interpretation <- function(mod, region, model_type,
                                   exposure_z, exposure_label, sd_exp) {
    fe <- fixef(mod)
    bT <- fe["TIME_yc"]
    bTH <- fe["TIME_yc:HKA_z"]
    bTE <- fe[paste0("TIME_yc:", exposure_z)]

    # Baseline thickness for % calculation
    mean_bl <- .baseline_mm(region)

    ref_ci <- predicted_rate_ci(mod, list(TIME_yc = 1))

    cat(sprintf("  Baseline thickness:          %.4f mm\n", mean_bl))
    cat(sprintf(
      "  Annual change at mean:       %.4f mm/year [95%% CI %.4f, %.4f] (%.2f%% of baseline)\n",
      ref_ci["est"], ref_ci["lo"], ref_ci["hi"], 100 * abs(ref_ci["est"]) / mean_bl
    ))
    cat(sprintf("  Per 1 deg HKA on slope:      %.4f mm/year\n", bTH / sd_HKA))
    cat(sprintf("  Per 1 %s on slope:     %.4f mm/year\n", exposure_label, bTE / sd_exp))

    if (model_type == "3way") {
      bTHE <- fe[paste0("TIME_yc:HKA_z:", exposure_z)]
      if (!is.na(bTHE)) {
        cat(sprintf(
          "  3-way (per 1 deg x 1 unit):  %.4f mm/year\n",
          bTHE / (sd_HKA * sd_exp)
        ))
      }
    }
    cat("\n")
  }

  scenario_table <- function(mod, model_type, mean_HKA, sd_HKA,
                             mean_BMI, sd_BMI, dHKA = -1, dBMI = 1) {
    rate_ci_at <- function(HKA, BMI_val) {
      Hz <- (HKA - mean_HKA) / sd_HKA
      Bz <- (BMI_val - mean_BMI) / sd_BMI
      mult <- list("TIME_yc" = 1, "TIME_yc:HKA_z" = Hz, "TIME_yc:BMI_z" = Bz)
      if (model_type == "3way") mult[["TIME_yc:HKA_z:BMI_z"]] <- Hz * Bz
      predicted_rate_ci(mod, mult)
    }

    R_ref <- rate_ci_at(mean_HKA, mean_BMI)
    R_H <- rate_ci_at(mean_HKA + dHKA, mean_BMI)
    R_B <- rate_ci_at(mean_HKA, mean_BMI + dBMI)
    R_HB <- rate_ci_at(mean_HKA + dHKA, mean_BMI + dBMI)
    S_ref <- R_ref["est"]
    est <- c(R_ref["est"], R_H["est"], R_B["est"], R_HB["est"])
    lo <- c(R_ref["lo"], R_H["lo"], R_B["lo"], R_HB["lo"])
    hi <- c(R_ref["hi"], R_H["hi"], R_B["hi"], R_HB["hi"])
    pct <- function(S) round(100 * (S - S_ref) / abs(S_ref), 2)

    data.frame(
      Scenario = c(
        "Reference (mean HKA, mean BMI)",
        "1 deg more varus",
        "+1 BMI",
        "1 deg more varus + 1 BMI"
      ),
      Slope_mm_yr = sprintf("%.4f", est),
      Slope_95CI = sprintf("[%.4f, %.4f]", lo, hi),
      Delta_vs_ref = sprintf("%.4f", est - S_ref),
      Pct_change_vs_ref = c(0, pct(est[2]), pct(est[3]), pct(est[4]))
    )
  }

  compounding_table <- function(mod, region_label, sd_HKA, sd_BMI,
                                model_type = "3way",
                                alignment = c("varus", "valgus")) {
    alignment <- match.arg(alignment)
    # Varus = more negative HKA (z-change = -N / sd_HKA)
    # Valgus = more positive HKA (z-change = +N / sd_HKA)
    hka_sign <- if (alignment == "varus") -1 else 1
    align_col <- if (alignment == "varus") "Varus_Effect_pct" else "Valgus_Effect_pct"

    fe <- fixef(mod)
    bT <- fe["TIME_yc"]
    bTH <- fe["TIME_yc:HKA_z"]
    bTE <- fe["TIME_yc:BMI_z"]
    bTHE <- if (model_type == "3way") fe["TIME_yc:HKA_z:BMI_z"] else NA_real_

    # Main manuscript Table 2 reports representative +1, +2 and +5 increments.
    levels <- c(1, 2, 5)
    rows <- data.frame(
      Region           = character(),
      Increase         = character(),
      BMI_Effect_pct   = character(),
      Align_Effect_pct = character(),
      Inter_Effect_pct = character(),
      Total_pct        = character(),
      Thinning_mm_yr   = numeric(),
      Thinning_95CI    = character(),
      Ratio_to_ref     = character(),
      Extra_mm_yr      = character(),
      Extra_95CI       = character(),
      stringsAsFactors = FALSE
    )

    # Reference row (predicted rate = TIME_yc, with its 95% CI)
    ref_ci <- predicted_rate_ci(mod, list(TIME_yc = 1))
    rows <- rbind(rows, data.frame(
      Region = region_label, Increase = "Reference",
      BMI_Effect_pct = "-", Align_Effect_pct = "-",
      Inter_Effect_pct = "-", Total_pct = "-",
      Thinning_mm_yr = round(ref_ci["est"], 4),
      Thinning_95CI = sprintf("[%.4f, %.4f]", ref_ci["lo"], ref_ci["hi"]),
      Ratio_to_ref = "1.00x", Extra_mm_yr = "-", Extra_95CI = "-",
      stringsAsFactors = FALSE
    ))

    for (N in levels) {
      bmi_contrib <- bTE * (N / sd_BMI)
      align_contrib <- bTH * (hka_sign * N / sd_HKA)
      inter_contrib <- if (model_type == "3way") bTHE * (hka_sign * N / sd_HKA) * (N / sd_BMI) else 0

      bmi_pct <- -100 * bmi_contrib / abs(bT)
      align_pct <- -100 * align_contrib / abs(bT)
      inter_pct <- -100 * inter_contrib / abs(bT)
      total_pct <- bmi_pct + align_pct + inter_pct

      # Predicted thinning rate at this scenario + exact Wald 95% CI
      mult <- list(
        "TIME_yc" = 1,
        "TIME_yc:HKA_z" = hka_sign * N / sd_HKA,
        "TIME_yc:BMI_z" = N / sd_BMI,
        "TIME_yc:HKA_z:BMI_z" = (hka_sign * N / sd_HKA) * (N / sd_BMI)
      )
      rate_ci <- predicted_rate_ci(mod, mult)
      # The contrast removes the reference time coefficient, yielding a Wald CI
      # for the rate difference.
      diff_ci <- predicted_rate_ci(mod, mult[names(mult) != "TIME_yc"])

      rows <- rbind(rows, data.frame(
        Region = "", Increase = paste0("+", N, " Unit"),
        BMI_Effect_pct = sprintf("%.1f %%", bmi_pct),
        Align_Effect_pct = sprintf("%.1f %%", align_pct),
        Inter_Effect_pct = if (model_type == "3way") sprintf("%.1f %%", inter_pct) else "-",
        Total_pct = sprintf("%.1f %%", total_pct),
        Thinning_mm_yr = round(rate_ci["est"], 4),
        Thinning_95CI = sprintf("[%.4f, %.4f]", rate_ci["lo"], rate_ci["hi"]),
        # The ratio includes the reference rate; Extra reports the rate difference.
        Ratio_to_ref = sprintf("%.2fx", rate_ci[["est"]] / unname(bT)),
        Extra_mm_yr = sprintf("%+.4f", diff_ci[["est"]]),
        Extra_95CI = sprintf("[%+.4f, %+.4f]", diff_ci[["lo"]], diff_ci[["hi"]]),
        stringsAsFactors = FALSE
      ))
    }

    # Rename alignment column to reflect direction
    names(rows)[names(rows) == "Align_Effect_pct"] <- align_col

    if (model_type == "3way") {
      inter_pct_1unit <- as.numeric(-100 * bTHE * (hka_sign / sd_HKA) * (1 / sd_BMI) / abs(bT))
      inter_mm_1unit <- as.numeric(bTHE / (sd_HKA * sd_BMI))
      attr(rows, "interaction_detail") <- sprintf(
        "  %s — 3-way interaction at +1 unit: %.2f %% of reference rate (%.4f mm/year per 1 deg x 1 kg/m2)",
        region_label, inter_pct_1unit, inter_mm_1unit
      )
    }

    rows
  }
  # Lateral predicted-rate table for the quadratic alignment models.
  # The lateral alignment effect is nonlinear, so a linear compounding table does
  # not apply. Instead, tabulate the predicted lateral thinning rate across the
  # HKA range (at mean BMI), which shows the U-shape (TIME x HKA + TIME x HKA^2).
  lateral_rate_table <- function(mod, region_label, mean_HKA, sd_HKA, hka_vals) {
    rows <- lapply(hka_vals, function(h) {
      Hz <- (h - mean_HKA) / sd_HKA
      mult <- list("TIME_yc" = 1, "TIME_yc:HKA_z" = Hz, "TIME_yc:I(HKA_z^2)" = Hz^2)
      rate <- predicted_rate_ci(mod, mult) # at mean BMI (BMI_z = 0)
      data.frame(
        HKA_deg = h, Rate_mm_yr = round(rate["est"], 4),
        Rate_95CI = sprintf("[%.4f, %.4f]", rate["lo"], rate["hi"]),
        stringsAsFactors = FALSE
      )
    })
    out <- do.call(rbind, rows)
    cbind(Region = c(region_label, rep("", nrow(out) - 1)), out)
  }

  cat("\nfitting the corrected arm...\n")
  fits_corrected <- lapply(names(dv_list), function(r) fit_primary(r))
  names(fits_corrected) <- names(dv_list)
  stopifnot(nrow(df) == 20843)
  txt <- capture.output({
    options(width = 200)

    cat("########################################################################\n")
    cat("#  OAI HKA x BMI — STATISTICAL ANALYSIS RESULTS                       #\n")
    cat("#  Generated:", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n")
    cat("########################################################################\n\n")

    cat("Centering / scaling parameters:\n")
    cat(sprintf("  HKA:    mean = %.4f, SD = %.4f deg\n", mean_HKA, sd_HKA))
    cat(sprintf("  Age:    mean = %.4f, SD = %.4f y\n", mean_AGE, sd_AGE))
    cat(sprintf("  BMI:    mean = %.4f, SD = %.4f kg/m2\n", mean_BMI, sd_BMI))
    cat(sprintf("  TIME_y: mean = %.4f y (centering)\n\n", mean_TIME_y))
    # PART A: CARTILAGE THICKNESS MODELS
    cat("======================================================================\n")
    cat("ALIGNMENT REFERENCE AND CATEGORY DEFINITIONS\n")
    cat("======================================================================\n\n")
    cat("Two different quantities get called 'neutral' and they are not the same.\n")
    cat("The COHORT MEAN is the average alignment of everyone in the study, which\n")
    cat("includes limbs that already have disease. The HEALTHY REFERENCE is the\n")
    cat("mean alignment of limbs with KL grade 0 at baseline and every observed\n")
    cat("follow-up visit in the analytic dataset; missing KL excludes a limb.\n\n")

    # KL in `df` is baseline-carried and therefore cannot establish longitudinal
    # stability. Use the shared baseline-through-follow-up observed-KL definition also used by the
    # demographics and figure scripts.
    .kl_long <- visit_kl_data(df)
    .healthy <- select_kl0_reference(.kl_long, df, final_visit = 8L) %>%
      mutate(.kid = paste(subject, limb))
    .hb <- df_base %>%
      mutate(.kid = paste(subject, limb)) %>%
      filter(.kid %in% .healthy$.kid)
    healthy_mean <- mean(.hb$AVG_HKA, na.rm = TRUE)
    healthy_sd <- sd(.hb$AVG_HKA, na.rm = TRUE)

    cat(sprintf(
      "  Full cohort        n = %s limbs   mean HKA %+.2f deg   SD %.2f\n",
      format(nrow(df_base), big.mark = ","), mean_HKA, sd_HKA
    ))
    cat(sprintf(
      "  Healthy reference  n = %s limbs   mean HKA %+.2f deg   SD %.2f\n",
      format(nrow(.hb), big.mark = ","), healthy_mean, healthy_sd
    ))
    cat(sprintf(
      "                     (%s participants; observed KL grades remained 0\n",
      format(dplyr::n_distinct(.hb$subject), big.mark = ",")
    ))
    cat("                     from baseline through observed follow-up)\n\n")

    cat("Categories use the healthy-reference mean and SD. The neutral row is\n")
    cat(sprintf(
      "%+.2f deg with %.2f deg steps. The cohort-mean grid is shown for comparison.\n\n",
      healthy_mean, healthy_sd
    ))
    .ks <- -3:3
    .lab <- c(
      "Severe varus (3 SD)", "Moderate varus (2 SD)", "Mild varus (1 SD)",
      "Reference", "Mild valgus (1 SD)", "Moderate valgus (2 SD)",
      "Severe valgus (3 SD)"
    )
    print(data.frame(
      Category = .lab,
      `Cohort mean, cohort SD` = sprintf("%+.1f", mean_HKA + .ks * sd_HKA),
      `Healthy mean, healthy SD` = sprintf("%+.1f", healthy_mean + .ks * healthy_sd),
      check.names = FALSE
    ), row.names = FALSE)
    cat("\n")

    cat("########################################################################\n")
    cat("#  PART A: CARTILAGE THICKNESS — LINEAR MIXED-EFFECTS MODELS           #\n")
    cat("########################################################################\n\n")

    medial_bmi_models <- list()
    lateral_bmi_models <- list()

    for (region in names(dv_list)) {
      dv <- dv_list[[region]]
      is_medial <- region %in% medial_regions
      model_type <- if (is_medial) "3way" else "2way"
      model_disp <- if (is_medial) "3-way TIME x HKA x BMI" else "quadratic HKA (2-way + HKA^2)"
      cat("======================================================================\n")
      cat(sprintf("REGION: %s [%s]\n", region, model_disp))
      cat("======================================================================\n")

      # --- Full 3-way interaction model (fit and reported for EVERY region) ---
      # Reports all coefficients (betas + 95% CIs) for the TIME x HKA x BMI model,
      # including the 3-way interaction term that justifies the medial 3-way vs.
      # lateral 2-way reduction.
      mod_3way_bmi <- fit_3way(df, dv, "BMI_z")
      print_model(mod_3way_bmi, paste(region, "— BMI model (3-way interaction)"))

      # --- Reduced 2-way model (lateral regions; primary model there) ---
      # Medial: the 3-way IS the primary model. Lateral: the 3-way interaction is
      # non-significant, so the reduced 2-way model is the primary/reported model.
      if (is_medial) {
        mod_bmi <- mod_3way_bmi
      } else {
        mod_bmi <- fit_lateral(df, dv, "BMI_z")
        print_model(mod_bmi, paste(region, "— BMI model (quadratic HKA)"))
      }

      cat("Clinical interpretation (BMI):\n")
      print_interpretation(mod_bmi, region, model_type, "BMI_z", "BMI (kg/m2)", sd_BMI)

      cat("Scenario table (BMI, dHKA=-1 deg varus, dBMI=+1):\n")
      print(scenario_table(mod_bmi, model_type, mean_HKA, sd_HKA, mean_BMI, sd_BMI),
        row.names = FALSE
      )
      cat("\n")

      if (is_medial) {
        medial_bmi_models[[region]] <- mod_bmi
      } else {
        lateral_bmi_models[[region]] <- mod_bmi
      }
    }
    # TABLE 2: Compounding Effects (medial 3-way BMI models)
    cat("======================================================================\n")
    cat("TABLE 2: COMPOUNDING EFFECTS OF BMI AND ALIGNMENT\n")
    cat("         (Medial compartments, 3-way interaction BMI models)\n")
    cat("======================================================================\n\n")
    cat("Percent columns show each coefficient's contribution relative to the\n")
    cat("reference thinning rate and sum to Total_pct. Extra_mm_yr and Extra_95CI\n")
    cat("report the corresponding rate difference and its Wald confidence interval.\n\n")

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
    cat("======================================================================\n")
    cat("LATERAL: PREDICTED THINNING RATE ACROSS HKA (quadratic model, mean BMI)\n")
    cat("         (U-shape: rate accelerates toward the alignment extremes)\n")
    cat("======================================================================\n\n")

    hka_pctile <- round(quantile(df_base$AVG_HKA,
      c(.01, .05, .10, .25, .50, .75, .90, .95, .99),
      na.rm = TRUE
    ), 1)
    for (region in names(lateral_bmi_models)) {
      print(lateral_rate_table(
        lateral_bmi_models[[region]], region,
        mean_HKA, sd_HKA, hka_pctile
      ), row.names = FALSE)
      cat("\n")
    }
    # Part C: shared five-year primary and ten-year secondary binary TKR models.
    tkr_results <- fit_tkr_windows(.self)
    print_tkr_windows(tkr_results)

    cat("########################################################################\n")
    cat("#  END OF ANALYSIS OUTPUT                                              #\n")
    cat("########################################################################\n")
  })

  txt <- sub("[[:space:]]+$", "", txt)
  writeLines(txt, out_file)
  cat("Results written to:", out_file, "\n")
  cat(paste(txt, collapse = "\n"), "\n")
}
