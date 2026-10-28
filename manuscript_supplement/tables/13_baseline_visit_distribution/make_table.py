#!/usr/bin/env python3
"""Generate Supplementary Table 13 directly from dataset.csv."""

from pathlib import Path
import csv

here = Path(__file__).resolve().parent
root = here.parents[2]

with (root / "updated_analyses/dataset.csv").open() as csv_file:
    baseline_rows = [
        row
        for row in csv.DictReader(csv_file)
        if row["time_since_baseline"] == "0"
    ]
assert len({(row["subject"], row["limb"]) for row in baseline_rows}) == len(
    baseline_rows
)

visit_months = {"V01": 12, "V03": 24, "V05": 36, "V06": 48}
table_rows = [
    ["OAI Visit", "Time From Enrollment", "Limbs, n", "%", "Participants, n"]
]
for visit, months in visit_months.items():
    visit_rows = [row for row in baseline_rows if row["timepoint"] == visit]
    cells = [
        visit,
        f"{months} months",
        f"{len(visit_rows):,}",
        f"{100 * len(visit_rows) / len(baseline_rows):.1f}%",
        f"{len({row['subject'] for row in visit_rows}):,}",
    ]
    table_rows.append(cells)
total = [
    "Total",
    "",
    f"{len(baseline_rows):,}",
    "100%",
    f"{len({row['subject'] for row in baseline_rows}):,}",
]
table_rows.append(total)
output_path = here / "supplementary_table_13_baseline_visit_distribution.txt"
output_path.write_text(
    "\n".join("\t".join(row) for row in table_rows) + "\n",
    encoding="utf-8",
)
