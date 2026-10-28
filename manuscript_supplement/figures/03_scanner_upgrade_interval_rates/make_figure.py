#!/usr/bin/env python3
"""Generate Supplementary Figure 3 from the QC measurement CSV."""
from pathlib import Path
import os
import tempfile

HERE = Path(__file__).resolve().parent
INPUT = HERE / "qc_measurements.csv"
if not INPUT.is_file():
    raise SystemExit(
        "Supplementary Figure 3 requires the non-public QC measurement input "
        f"({INPUT.name}). The final publication figure is included."
    )

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "oai_interval_figure_mpl"))
import numpy as np
import pandas as pd
from scipy.stats import t
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter

VISITS = ["V00", "V01", "V03", "V05", "V06", "V08"]
MONTHS = [0, 12, 24, 36, 48, 72]
REGIONS = {
    "Medial femur": "medWBFC_mean_thickness_mm_NSM95",
    "Medial tibia": "medTC_mean_thickness_mm_NSM95",
    "Lateral femur": "latWBFC_mean_thickness_mm_NSM95",
    "Lateral tibia": "latTC_mean_thickness_mm_NSM95",
}
COLORS = {"Stable": "#176A9B", "Upgrade": "#C55A11"}
MARKERS = {"Stable": "o", "Upgrade": "D"}

def summarize(data, column):
    values = data[column].astype(float)
    assert np.isfinite(values).all()
    limb_count = len(data)
    participant_count = data.subject_id.nunique()
    assert participant_count > 1
    mean = values.mean()
    participant_scores = (values - mean).groupby(data.subject_id).sum()
    standard_error = (
        np.sqrt(
            participant_count
            / (participant_count - 1)
            * np.square(participant_scores).sum()
        )
        / limb_count
    )
    margin = t.ppf(0.975, participant_count - 1) * standard_error
    return dict(
        estimate=mean,
        se=standard_error,
        lower=mean - margin,
        upper=mean + margin,
        limbs=limb_count,
        participants=participant_count,
    )

def compute_rates(path):
    measurements = pd.read_csv(path, dtype={"subject_id": str, "kk": str})
    assert not measurements.duplicated(["kk", "visit"]).any()
    assert measurements.groupby("kk").mri_site.nunique().eq(1).all()
    assert set(measurements.scanner_platform) == {"Trio", "TrioTim"}
    assert set(measurements.visit).issubset(VISITS)

    interval_rows = []
    limb_keys = ["subject_id", "side", "kk", "mri_site"]
    intervals = zip(VISITS[:-1], VISITS[1:], MONTHS[:-1], MONTHS[1:])
    for start_visit, end_visit, start_month, end_month in intervals:
        paired = measurements[measurements.visit.eq(start_visit)].merge(
            measurements[measurements.visit.eq(end_visit)],
            on=limb_keys,
            suffixes=("_start", "_end"),
            validate="one_to_one",
        )
        start_platform = paired.scanner_platform_start
        end_platform = paired.scanner_platform_end
        assert not (start_platform.eq("TrioTim") & end_platform.eq("Trio")).any()
        paired["type"] = np.where(
            start_platform.eq(end_platform), "Stable", "Upgrade"
        )
        for region, column in REGIONS.items():
            valid = paired[column + "_start"].notna() & paired[column + "_end"].notna()
            region_rates = paired.loc[valid, limb_keys + ["type"]].copy()
            region_rates["rate"] = (
                paired.loc[valid, column + "_end"]
                - paired.loc[valid, column + "_start"]
            ) / ((end_month - start_month) / 12)
            region_rates["region"] = region
            interval_rows.append(region_rates)

    rates = pd.concat(interval_rows, ignore_index=True)
    group_keys = limb_keys + ["region"]
    means = (
        rates.groupby(group_keys + ["type"], observed=True)
        .rate.mean()
        .unstack("type")
    )
    paired = means.dropna(subset=["Stable", "Upgrade"]).reset_index()
    upgrades = rates[rates.type.eq("Upgrade")].groupby(group_keys).size()
    assert upgrades.loc[pd.MultiIndex.from_frame(paired[group_keys])].eq(1).all()
    paired["Upgrade minus stable"] = paired.Upgrade - paired.Stable

    summary_rows = []
    for region in REGIONS:
        region_data = paired[paired.region.eq(region)]
        for comparison in ["Stable", "Upgrade", "Upgrade minus stable"]:
            summary_rows.append(
                dict(
                    region=region,
                    comparison=comparison,
                    **summarize(region_data, comparison),
                )
            )
    return pd.DataFrame(summary_rows)

def draw(summary):
    fontdir = Path("/Applications/Microsoft Word.app/Contents/Resources/DFonts")
    for name in ["Calibri.ttf", "Calibrib.ttf"]:
        if (fontdir/name).exists():
            font_manager.fontManager.addfont(fontdir/name)
    plt.rcParams.update({"font.family": "Calibri", "font.size": 11,
        "axes.labelsize": 12, "xtick.labelsize": 11, "ytick.labelsize": 10,
        "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .7})
    figure, axis = plt.subplots(figsize=(4.6, 3.5))
    figure.subplots_adjust(left=.145, right=.99, bottom=.19, top=.86)
    region_positions = 1.5 + (np.arange(4) - 1.5) * .75
    for region_index, region in enumerate(REGIONS):
        for type_index, interval_type in enumerate(["Stable", "Upgrade"]):
            result = summary[
                summary.region.eq(region) & summary.comparison.eq(interval_type)
            ].iloc[0]
            axis.errorbar(
                region_positions[region_index] + (type_index - 0.5) * 0.19,
                result.estimate,
                yerr=np.array(
                    [
                        [result.estimate - result.lower],
                        [result.upper - result.estimate],
                    ]
                ),
                fmt=MARKERS[interval_type],
                color=COLORS[interval_type],
                ms=4.5,
                elinewidth=1.25,
                capsize=3,
                capthick=1.05,
                zorder=3,
            )
    axis.axhline(0, color=".4", lw=.8, ls="--")
    axis.grid(axis="y", color=".9", lw=.5)
    axis.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    axis.tick_params(length=3, width=.7)
    axis.set_xticks(region_positions, [name.replace(" ", "\n", 1) for name in REGIONS])
    axis.set_xlim(region_positions[0] - .23, region_positions[-1] + .23)
    axis.set_ylim(-.098, .006)
    axis.set_ylabel("Annual cartilage thickness change\n(mm/year)")
    handles = [Line2D([], [], color=COLORS[k], marker=MARKERS[k], ls="none",
                     markersize=6, label=label)
               for k, label in [("Stable", "Stable intervals"), ("Upgrade", "Upgrade interval")]]
    figure.legend(handles=handles, loc="upper center", bbox_to_anchor=(.55, 1.01),
                  ncol=2, frameon=False, columnspacing=.8, handletextpad=.4)
    figure.savefig(HERE/"supplementary_figure_3_scanner_upgrade_interval_rates.png",
                   dpi=600, facecolor="white", bbox_inches="tight", pad_inches=.04)
    plt.close(figure)

if __name__ == "__main__":
    summary = compute_rates(INPUT)
    print(summary.to_string(index=False, float_format=lambda x: f"{x:.12g}"))
    draw(summary)
