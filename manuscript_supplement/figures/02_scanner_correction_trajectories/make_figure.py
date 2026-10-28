#!/usr/bin/env python3
"""Generate Supplementary Figure 2 from measurements and scanner offsets."""
from pathlib import Path
import os
import tempfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
MEASUREMENTS_PATH = HERE / "trajectory_measurements.csv"
OFFSETS_PATH = ROOT / "updated_analyses/platform_effects/platform_offsets.tsv"
missing_inputs = [
    path for path in (MEASUREMENTS_PATH, OFFSETS_PATH) if not path.is_file()
]
if missing_inputs:
    names = ", ".join(path.name for path in missing_inputs)
    raise SystemExit(
        "Supplementary Figure 2 requires non-public scanner source data "
        f"({names}). The final publication figure is included."
    )

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "oai_mpl_cache"))
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FormatStrFormatter

COMPARTMENTS = {
    "Medial femur": "medWBFC_mean_thickness_mm_NSM95",
    "Medial tibia": "medTC_mean_thickness_mm_NSM95",
    "Lateral femur": "latWBFC_mean_thickness_mm_NSM95",
    "Lateral tibia": "latTC_mean_thickness_mm_NSM95",
}
MONTHS = [0, 12, 24, 36, 48, 72]
VISITS = dict(zip(["V00", "V01", "V03", "V05", "V06", "V08"], MONTHS))
EXPECTED = {1: (1303, 752), 2: (470, 408), 3: (919, 567), 4: (865, 543)}
RAW, CORRECTED = "#BD551B", "#176A9B"

def mean_and_ci(frame, values):
    """Limb-weighted mean and participant-clustered normal 95% interval."""
    values = pd.Series(np.asarray(values), index=frame.index)
    mean = values.mean()
    contributions = (values - mean).groupby(frame.subject_id).sum()
    groups, n = len(contributions), len(values)
    se = np.sqrt(groups / (groups - 1) * np.square(contributions).sum()) / n
    return mean, mean - 1.96 * se, mean + 1.96 * se

def main():
    measurements = pd.read_csv(MEASUREMENTS_PATH, dtype={"subject_id": str})
    offsets = pd.read_csv(OFFSETS_PATH, sep="\t")
    measurements["limb_id"] = measurements.subject_id + "_" + measurements.side
    assert len(measurements) == 21342 and measurements.limb_id.nunique() == 3557
    assert not measurements.duplicated(["limb_id", "visit"]).any()
    assert measurements.groupby("limb_id").size().eq(6).all()
    assert measurements.groupby("limb_id").mri_site.nunique().eq(1).all()
    assert measurements.visit.map(VISITS).eq(
        measurements.months_since_OAI_enrollment
    ).all()
    assert measurements[list(COMPARTMENTS.values())].notna().all().all()
    assert set(measurements.scanner_platform) == {"Trio", "TrioTim"}
    assert len(offsets) == 16
    assert not offsets.duplicated(["mri_site", "compartment"]).any()
    assert offsets.offset.lt(0).all()

    summaries = {}
    upgrade_spans = {}
    for site in range(1, 5):
        site_data = measurements[measurements.mri_site.eq(site)]
        assert (
            site_data.limb_id.nunique(),
            site_data.subject_id.nunique(),
        ) == EXPECTED[site]
        platform = site_data.pivot(
            index="limb_id", columns="visit", values="scanner_platform"
        )
        assert platform.V00.eq("Trio").all()
        if site == 2:
            assert platform[["V05", "V06", "V08"]].eq("TrioTim").all().all()
        else:
            assert platform[["V00", "V01", "V03", "V05", "V06"]].eq("Trio").all().all()
            assert platform.V08.eq("TrioTim").any()
        # Shade the primary nominal upgrade interval, not the union of all
        # observed transitions. Correction still uses each scan's actual platform.
        start_visit, end_visit = ("V01", "V03") if site == 2 else ("V06", "V08")
        assert (
            platform[start_visit].eq("Trio")
            & platform[end_visit].eq("TrioTim")
        ).any()
        upgrade_spans[site] = (VISITS[start_visit], VISITS[end_visit])
        for label, column in COMPARTMENTS.items():
            offset = offsets.loc[offsets.mri_site.eq(site) & offsets.compartment.eq(label), "offset"].item()
            rows = []
            for month in MONTHS:
                visit = site_data[site_data.months_since_OAI_enrollment.eq(month)]
                raw = visit[column].to_numpy()
                post = visit.scanner_platform.eq("TrioTim").to_numpy()
                corrected = raw - np.where(post, offset, 0.0)
                assert np.array_equal(corrected[~post], raw[~post])
                assert np.allclose(corrected[post] - raw[post], -offset)
                rows.append([month, *mean_and_ci(visit, raw), *mean_and_ci(visit, corrected)])
            summaries[site, label] = np.asarray(rows)

    fontdir = Path('/Applications/Microsoft Word.app/Contents/Resources/DFonts')
    for name in ['Calibri.ttf', 'Calibrib.ttf']:
        font_manager.fontManager.addfont(fontdir / name)
    plt.rcParams.update({
        "font.family": "Calibri",
        "font.size": 11.5, "axes.labelsize": 11.5, "axes.titlesize": 13,
        "xtick.labelsize": 10, "ytick.labelsize": 10,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": .65, "savefig.facecolor": "white",
    })
    fig, axes = plt.subplots(4, 4, figsize=(7.8, 8.7), sharex=True, sharey="col")
    fig.subplots_adjust(left=.185, right=.985, bottom=.09, top=.87, hspace=.30, wspace=.50)
    for row, site in enumerate(range(1, 5)):
        for col, label in enumerate(COMPARTMENTS):
            axis = axes[row, col]
            summary = summaries[site, label]
            axis.axvspan(*upgrade_spans[site], color=".93", zorder=0)
            axis.fill_between(
                summary[:, 0], summary[:, 2], summary[:, 3],
                color=RAW, alpha=.12, lw=0,
            )
            axis.fill_between(
                summary[:, 0], summary[:, 5], summary[:, 6],
                color=CORRECTED, alpha=.13, lw=0,
            )
            axis.plot(
                summary[:, 0], summary[:, 1], color=RAW, ls="--", lw=1.45,
                marker="o", ms=3.7, markerfacecolor="white",
                markeredgewidth=1, zorder=3,
            )
            axis.plot(
                summary[:, 0], summary[:, 4], color=CORRECTED, lw=1.55,
                marker="s", ms=3.2, zorder=4,
            )
            axis.set_xticks(MONTHS)
            axis.set_xlim(-2, 74)
            axis.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
            axis.grid(axis="y", color=".88", lw=.5)
            axis.tick_params(length=3, width=.65)
            if row == 0:
                axis.set_title(label, pad=9, fontweight='bold')
            if col == 0:
                limb_count, participants = EXPECTED[site]
                box = axis.get_position()
                fig.text(.077, (box.y0 + box.y1) / 2, f"Scanner {site}\n{limb_count:,} limbs",
                         ha="center", va="center", fontsize=10.5)
        print(f"Scanner {site}: {EXPECTED[site][0]:,} limbs, {EXPECTED[site][1]:,} participants")
    for col, label in enumerate(COMPARTMENTS):
        interval_values = np.concatenate(
            [summaries[site, label][:, [2, 3, 5, 6]].ravel() for site in range(1, 5)]
        )
        lower, upper = interval_values.min(), interval_values.max()
        axes[0, col].set_ylim(
            lower - .08 * (upper - lower),
            upper + .16 * (upper - lower),
        )
    fig.text(.014, .49, "Mean cartilage thickness (mm)", rotation=90, va="center", fontsize=13)
    fig.text(.555, .025, "Months since OAI enrollment", ha="center", fontsize=13)
    handles = [
        Line2D([], [], color=RAW, marker="o", markerfacecolor="white", ls="--", lw=1.5, label="Uncorrected"),
        Line2D([], [], color=CORRECTED, marker="s", lw=1.5, label="Scanner-corrected"),
        Patch(facecolor=".93", label="Primary upgrade interval"),
    ]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.54, .993),
               ncol=2, frameon=False, columnspacing=1.5, handlelength=2.6,
               labelspacing=.65, fontsize=10)
    output = HERE / "supplementary_figure_2_scanner_correction_trajectories.png"
    fig.savefig(output, dpi=600)
    plt.close(fig)
    print(f"Saved {output.name}")
    print("Fixed sample within each scanner across all visits and compartments; no offsets or models refitted.")

if __name__ == "__main__":
    main()
