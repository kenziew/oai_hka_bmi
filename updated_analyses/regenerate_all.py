#!/usr/bin/env python3
"""Regenerate analyses and reproducible outputs directly from released CSVs.

Each script reads its named CSV, performs its analysis in memory, and writes
only final publication outputs. Run from any directory.
"""
from pathlib import Path
import argparse
import os
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
PYTHON = Path(os.environ.get("OAI_PYTHON", sys.executable))
ENV = dict(
    os.environ,
    PYTHONDONTWRITEBYTECODE="1",
    PATH=str(PYTHON.parent) + os.pathsep + os.environ.get("PATH", ""),
)

REQUIRED_INPUTS = (
    "updated_analyses/dataset.csv",
    "updated_analyses/dataset_corrected.csv",
    "updated_analyses/tkr_followup.csv",
)


def run(label, path, *args):
    script = ROOT / path
    command = ["Rscript" if script.suffix == ".R" else str(PYTHON), str(script), *args]
    print(label, flush=True)
    subprocess.run(command, cwd=ROOT, env=ENV, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--stage",
        default="all",
        choices=[
            "all",
            "primary",
            "sensitivities",
            "model_forms",
            "auxiliary",
            "main_figures",
            "demographics",
            "core_supplement",
        ],
    )
    args = parser.parse_args()
    stage = args.stage

    missing_inputs = [path for path in REQUIRED_INPUTS if not (ROOT / path).is_file()]
    if missing_inputs:
        missing = "\n".join(f"  - {path}" for path in missing_inputs)
        raise SystemExit(f"Missing required released CSV files:\n{missing}")

    def selected(s):
        return stage in ("all", s)

    if selected("primary"):
        run("01_primary_and_tkr", "updated_analyses/02_analysis.R")
    if selected("sensitivities"):
        run(
            "02_uncorrected_models",
            "manuscript_supplement/tables/04_uncorrected_model_coefficients/make_tables.R",
        )
        run(
            "03_table_9_sensitivities",
            "manuscript_supplement/tables/09_sensitivity_replace_KL/make_tables.R",
        )
        run(
            "04_table_10_bmi_sensitivity",
            "manuscript_supplement/tables/10_sensitivity_BMI/make_table.R",
        )
        run(
            "05_table_11_pase_sensitivity",
            "manuscript_supplement/tables/11_sensitivity_PASE/make_table.R",
        )
    if selected("model_forms"):
        run(
            "06_model_form_figures",
            "manuscript_supplement/figures/04_model_form_checks/make_figures.R",
        )
        run(
            "07_model_form_table",
            "manuscript_supplement/tables/07_model_form_checks/make_table.R",
        )
    if selected("auxiliary"):
        run(
            "05_medial_quadratic",
            "manuscript_supplement/tables/08_medial_hka_sensitivity/make_table.R",
        )
        run(
            "06_body_mass",
            "manuscript_supplement/tables/12_sensitivity_body_mass/make_tables.R",
        )
        run(
            "07_alignment",
            "manuscript_supplement/figures/06_lateral_alignment/make_figure.R",
        )
    if selected("main_figures"):
        run("08_main_figures", "updated_analyses/03_figures.R")
    if selected("demographics"):
        run("09_demographics", "updated_analyses/01_demographics.R")
    if selected("core_supplement"):
        run(
            "10_primary_fdr",
            "manuscript_supplement/tables/06_fdr_correction/make_table.R",
        )
        scripts = [
            "tables/03_primary_model_coefficients/make_tables.R",
            "tables/05_predicted_cartilage_thickness/make_tables.R",
            "tables/13_baseline_visit_distribution/make_table.py",
            "tables/14_baseline_cartilage_thickness/make_table.py",
            "tables/15_tkr_main_effects/make_table.R",
            "figures/01_scanner_platform_timing/make_figure.R",
            "figures/05_primary_model_diagnostics/make_figures.R",
        ]
        for i, script in enumerate(scripts):
            run(
                f"supplement_{i:02d}_{Path(script).parent.name}",
                "manuscript_supplement/" + script,
            )
    print("Requested regeneration stage completed.", flush=True)


if __name__ == "__main__":
    main()
