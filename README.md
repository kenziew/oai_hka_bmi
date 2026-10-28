# OAI Hip–Knee–Ankle × BMI — Cartilage Thickness Analysis

Longitudinal analysis of how lower-limb alignment (Hip–Knee–Ankle angle) and body mass index (BMI) interact to influence articular cartilage thinning and total knee replacement (TKR) risk using data from the Osteoarthritis Initiative (OAI).

## Repository structure

### `updated_analyses/`

- `dataset_corrected.csv`: primary cartilage analysis dataset
- `dataset.csv`: uncorrected cartilage sensitivity dataset
- `tkr_followup.csv`: linked limb-level TKR outcomes
- `01_demographics.R`: cohort characteristics
- `02_analysis.R`: primary cartilage and TKR analyses
- `03_figures.R`: main publication figures
- `output/`: main text results and figures
- `regenerate_all.py`: released-cohort CSV-to-output workflow

### `manuscript_supplement/`

- `tables/01_...` through `tables/15_...`: supplementary table code and outputs
- `figures/01_...` through `figures/06_...`: supplementary figure code and outputs

Each numbered folder contains the code for its publication output beside the resulting `.txt` or `.png` file.

## Data

- `updated_analyses/dataset_corrected.csv` is the primary analysis dataset. The MRI scanner-platform correction has been applied to its four cartilage thickness outcomes.
- `updated_analyses/dataset.csv` is the uncorrected sensitivity dataset, before applying the scanner-platform correction. It contains the same cohort, visits, identifiers, and covariates; only the four cartilage thickness outcomes differ.

## Main scripts

### `01_demographics.R`

Generates cohort demographics and descriptive statistics.

### `02_analysis.R`

Fits the longitudinal cartilage-thickness and TKR models and writes the main statistical results.

### `03_figures.R`

Generates the main publication figures.

## How to run

From the repository root, run the released-cohort workflow:

```sh
python3 updated_analyses/regenerate_all.py
```

The main analyses can also be run separately:

```sh
Rscript updated_analyses/01_demographics.R
Rscript updated_analyses/02_analysis.R
Rscript updated_analyses/03_figures.R
```

Generated main results are written to `updated_analyses/output/`. Supplementary results are written beside their code in the corresponding numbered table or figure folder.
