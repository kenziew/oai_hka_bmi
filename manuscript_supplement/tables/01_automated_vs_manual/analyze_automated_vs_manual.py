#!/usr/bin/env python3
"""Reproduce Supplementary Table 1 from the paired FNIH OAI readings."""

from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "stanford_vs_manual_CT_thickness.csv"
TABLE = HERE / "table_s1_automated_vs_manual.txt"

if not DATA.is_file():
    raise SystemExit(
        "Supplementary Table 1 requires the non-public paired FNIH validation "
        f"input: {DATA.name}. The final publication table is included."
    )

import numpy as np
import pandas as pd

REGIONS = [
    ("medWBFC", "Medial femur"),
    ("latWBFC", "Lateral femur"),
    ("medTC", "Medial tibia"),
    ("latTC", "Lateral tibia"),
]

def standardized_response_mean(baseline, followup):
    change = (followup - baseline).dropna()
    return change.mean() / change.std(ddof=1)

data = pd.read_csv(DATA, dtype={"subject_id": str}, low_memory=False)
paired_visits = data[data["visit"].isin(["V00", "V03"])].copy()
wide = paired_visits.pivot_table(
    index=["subject_id", "side"],
    columns="visit",
    values=[
        column
        for key, _ in REGIONS
        for column in (f"stanford_ct_{key}", f"manual_ct_{key}")
    ],
)

rows = []
for key, label in REGIONS:
    automated = paired_visits[f"stanford_ct_{key}"]
    manual = paired_visits[f"manual_ct_{key}"]
    complete = automated.notna() & manual.notna()
    rows.append(
        {
            "Cartilage region": label,
            "Paired readings": int(complete.sum()),
            "Pearson r": np.corrcoef(automated[complete], manual[complete])[0, 1],
            "Automated mean (mm)": automated[complete].mean(),
            "Manual mean (mm)": manual[complete].mean(),
            "Automated-minus-manual difference (mm)": (
                automated[complete] - manual[complete]
            ).mean(),
            "Automated 24-month SRM": standardized_response_mean(
                wide[(f"stanford_ct_{key}", "V00")],
                wide[(f"stanford_ct_{key}", "V03")],
            ),
            "Manual 24-month SRM": standardized_response_mean(
                wide[(f"manual_ct_{key}", "V00")],
                wide[(f"manual_ct_{key}", "V03")],
            ),
        }
    )

summary = pd.DataFrame(rows)

table_rows = [[
    "Region",
    "Paired readings",
    "Pearson r",
    "Average Automated (mm)",
    "Average Manual (mm)",
    "Difference (mm)",
    "Automated SRM",
    "Manual SRM",
]]
for _, row in summary.iterrows():
    table_rows.append([
        row["Cartilage region"],
        f"{int(row['Paired readings']):,}",
        f"{row['Pearson r']:.3f}",
        f"{row['Automated mean (mm)']:.2f}",
        f"{row['Manual mean (mm)']:.2f}",
        f"{row['Automated-minus-manual difference (mm)']:.2f}",
        f"{row['Automated 24-month SRM']:.3f}",
        f"{row['Manual 24-month SRM']:.3f}",
    ])

TABLE.write_text(
    "\n".join("\t".join(row) for row in table_rows) + "\n",
    encoding="utf-8",
)

print(summary.to_string(index=False))
print(f"\nWrote {TABLE.name}")
