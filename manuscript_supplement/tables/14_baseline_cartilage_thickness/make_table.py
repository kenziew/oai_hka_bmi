#!/usr/bin/env python3
"""Generate Supplementary Tables 14A-B from dataset_corrected.csv."""

from pathlib import Path
import csv
import math
import statistics

here = Path(__file__).resolve().parent
root = here.parents[2]

with (root / "updated_analyses/dataset_corrected.csv").open() as csv_file:
    baseline_rows = [
        row
        for row in csv.DictReader(csv_file)
        if row["time_since_baseline"] == "0"
    ]
assert len(baseline_rows) == 5930
assert len({(row["subject"], row["limb"]) for row in baseline_rows}) == 5930
assert len({row["subject"] for row in baseline_rows}) == 3191
assert all(row["JSN_MED"] and row["JSN_LAT"] for row in baseline_rows)
compartments = [
    ("Medial femur", "medWBFC"),
    ("Medial tibia", "medTC"),
    ("Lateral femur", "latWBFC"),
    ("Lateral tibia", "latTC"),
]
alignment_labels = [
    "Severe Varus (< −8.8°)",
    "Moderate Varus (−8.8 to −6.2°)",
    "Mild Varus (−6.2 to −3.6°)",
    "Neutral (−3.6 to 1.6°)",
    "Mild Valgus (1.6 to 4.2°)",
    "Moderate Valgus (4.2 to 6.8°)",
    "Severe Valgus (> 6.8°)",
]
bmi_labels = [
    "Underweight (<18.5)",
    "Healthy (18.5–24.9)",
    "Overweight (25.0–29.9)",
    "Obese (≥30)",
]


def alignment_group(hka):
    if hka < -8.8:
        return 0
    if hka < -6.2:
        return 1
    if hka < -3.6:
        return 2
    if hka <= 1.6:
        return 3
    if hka <= 4.2:
        return 4
    if hka <= 6.8:
        return 5
    return 6


def bmi_group(bmi):
    if bmi < 18.5:
        return 0
    if bmi < 25:
        return 1
    if bmi < 30:
        return 2
    return 3


def analysis_group(row):
    return alignment_group(float(row["AVG_HKA"])), bmi_group(float(row["BMI"]))


counts = [
    [
        sum(analysis_group(row) == (alignment_index, bmi_index) for row in baseline_rows)
        for bmi_index in range(4)
    ]
    for alignment_index in range(7)
]
assert counts == [
    [0, 17, 40, 45],
    [0, 49, 113, 138],
    [1, 236, 391, 325],
    [11, 837, 1383, 1266],
    [3, 200, 315, 295],
    [1, 41, 72, 76],
    [0, 14, 34, 27],
]
thickness_rows = []
missing = 0
for compartment_name, column_prefix in compartments:
    thickness_rows.append([compartment_name.title() + " (mm)", *bmi_labels])
    for alignment_index, label in enumerate(alignment_labels):
        cells = []
        for bmi_index in range(4):
            values = []
            for row in baseline_rows:
                if analysis_group(row) != (alignment_index, bmi_index):
                    continue
                try:
                    value = float(row[column_prefix + "_mean_thickness_mm_NSM95"])
                except ValueError:
                    value = math.nan
                if not math.isfinite(value):
                    missing += 1
                    continue
                values.append(value)
            cells.append(
                "—"
                if not values
                else (
                    f"{values[0]:.2f}"
                    if len(values) == 1
                    else f"{statistics.mean(values):.2f} ± {statistics.stdev(values):.2f}"
                )
            )
        thickness_rows.append([label, *cells])


def write_table(filename, rows):
    (here / filename).write_text(
        "\n".join("\t".join(row) for row in rows) + "\n",
        encoding="utf-8",
    )


write_table(
    "supplementary_table_14a_baseline_cartilage_thickness.txt",
    thickness_rows,
)

jsn_body = []
for jsn_name, jsn_column in [
    ("Medial JSN Grade", "JSN_MED"),
    ("Lateral JSN Grade", "JSN_LAT"),
]:
    jsn_body.append([jsn_name, *bmi_labels])
    for alignment_index, label in enumerate(alignment_labels):
        cells = []
        for bmi_index in range(4):
            values = [
                float(row[jsn_column])
                for row in baseline_rows
                if analysis_group(row) == (alignment_index, bmi_index)
            ]
            assert len(values) == counts[alignment_index][bmi_index]
            cells.append(
                "—"
                if not values
                else (
                    f"{values[0]:.2f}"
                    if len(values) == 1
                    else f"{statistics.mean(values):.2f} ± {statistics.stdev(values):.2f}"
                )
            )
        jsn_body.append([label, *cells])
write_table("supplementary_table_14b_baseline_jsn.txt", jsn_body)
print(
    f"Validated 5,930 limbs, 3,191 participants, 28 Table 1 cell counts; {missing} missing baseline compartment measurements. Wrote 112 thickness and 56 JSN summary cells."
)
