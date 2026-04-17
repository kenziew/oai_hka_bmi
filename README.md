# OAI Hip-Knee-Angle x BMI — Cartilage Thickness Analysis

Longitudinal analysis of how lower-limb alignment (HKA) and body mass index (BMI) interact to influence articular cartilage thinning and total knee replacement (TKR) risk, using data from the Osteoarthritis Initiative (OAI).

## Repository Structure

```
.
├── dataset.csv          # Final analysis dataset (subject x limb x timepoint)
├── long_KL.csv          # Longitudinal KL grades (used to identify KL0-stable reference subgroup)
├── 01_demographics.R    # Cohort demographics, descriptive statistics, reference thinning rates
├── 02_analysis.R        # All statistical models (LME + logistic regression)
├── output/              # Generated results (text files)
└── xarchive/            # Archived original scripts (safe to delete after verification)
```

## Scripts

### `01_demographics.R`
Cohort descriptives including sample size, sex/age distributions, BMI and alignment group counts, cross-tabulations, KL grade distribution, TKR incidence, and reference subgroup thinning rates. Writes all output to `output/demographics_results.txt`.

### `02_analysis.R`
All statistical models reported in the manuscript:
- **Part A** — Linear mixed-effects models for cartilage thickness change across four regions. Medial compartments use 3-way interaction (TIME x HKA x BMI/Weight); lateral compartments use 2-way interactions (TIME x HKA + TIME x BMI/Weight), as the 3-way term was not significant.
- **Part B** — Logistic regression (GLMM) for TKR risk as a function of HKA malalignment and BMI, with odds ratios converted to per-1-unit scale.

Writes all output to `output/analysis_results.txt`.

## How to Run

1. Open R (>= 4.0).
2. Install dependencies: `install.packages(c("lme4", "lmerTest", "dplyr", "tidyr", "broom.mixed"))`
3. Open and run each script in order (scripts auto-detect their own directory):
   ```r
   source("01_demographics.R")
   source("02_analysis.R")
   ```
4. Results appear in `output/`.

## Data

`dataset.csv` contains one row per subject-limb-timepoint with columns:
- `subject`, `limb`, `timepoint`, `time_since_baseline` — identifiers and timing
- `true_mr_measurement` — actual MR measurement source (may differ from `timepoint` for imputed values)
- `SEX_1_MALE`, `AGE_Y`, `WEIGHT_KG`, `BMI` — demographics
- `KL` — Kellgren-Lawrence OA grade
- `knee_replacement` — TKR indicator (0/1)
- `AVG_HKA` — average hip-knee-ankle angle (degrees; negative = varus)
- `medWBFC_mean_thickness_mm_NSM95`, `latWBFC_mean_thickness_mm_NSM95` — femoral cartilage thickness
- `medTC_mean_thickness_mm_NSM95`, `latTC_mean_thickness_mm_NSM95` — tibial cartilage thickness

`long_KL.csv` contains longitudinal Kellgren-Lawrence grades per limb per visit (columns: `subject`, `limb`, `timepoint`, `kl`). Used to identify the radiographically healthy reference subgroup (limbs maintaining KL 0 throughout all visits).
