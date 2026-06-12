"""
analyze_killing_corrected.py
============================
Calculate % killing over time per FoV from CellProfiler whole-cell count output.

This simplified version:
  - does not calculate or filter by FormFactor
  - does not plot graphs
  - does not create time-hours or automatically assign timepoints
  - exports one row per well/FoV/frame using the frame labels already present
    in the image filenames

Baseline = average cell count across frames t0 and t1 for each well/FoV.
% killing = (1 - cell_count / baseline_count) * 100

Usage:
    python3 analyze_killing_corrected.py
"""

import re
import sys
from pathlib import Path

import pandas as pd


# Configuration
CSV_PATH = Path(__file__).parent / "Whole_cell_object.csv"
OUTPUT_DIR = Path(__file__).parent
OUTPUT_BASENAME = "killing_per_fov_over_time"

# Condition labels keyed by normalised well (e.g. "B2", not "B02")
CONDITION_LABELS = {
    "B2": "PANC1 Naive - Row F",
    "B3": "PANC1 + Siv",
    "B4": "PANC1 + DPI",
    "B5": "PANC1 + Evo",
    "B6": "PANC1 + PMN",
    "B7": "PANC1 + PMN + Siv",
    "B8": "PANC1 + PMN + DPI",
    "B9": "PANC1 + PMN + Evo",
    "C2": "PANC1 Naive - Row C",
    "C3": "PANC1 + Siv (C)",
    "C4": "PANC1 + DPI (C)",
    "C5": "PANC1 + Evo (C)",
    "C6": "PANC1 + PMN (C)",
    "C7": "PANC1 + PMN + Siv (C)",
    "C8": "PANC1 + PMN + DPI (C)",
    "C9": "PANC1 + PMN + Evo (C)",
}


def parse_filename(fname):
    """
    Parse e.g. PANC1_B2_Naive_Hoechst_C=0_FoV1_t00.tif.
    Returns normalised well, FoV, and the frame label already in the filename.
    """
    stem = Path(str(fname)).stem
    parts = stem.split("_")
    raw_well = parts[1] if len(parts) > 1 else "unknown"

    if len(raw_well) > 1 and raw_well[0].isalpha() and raw_well[1:].isdigit():
        well = raw_well[0].upper() + str(int(raw_well[1:]))
    else:
        well = raw_well

    fov_match = re.search(r"FoV(\d+)", stem, re.IGNORECASE)
    frame_match = re.search(r"_t(\d+)$", stem, re.IGNORECASE)

    fov = int(fov_match.group(1)) if fov_match else 0
    frame = int(frame_match.group(1)) if frame_match else 0
    return well, fov, frame


def load_counts(csv_path):
    """Load CellProfiler object rows and convert them to cell counts per image."""
    if not csv_path.exists():
        sys.exit(
            f"ERROR: CSV not found at {csv_path}\n"
            "Put Whole_cell_object.csv in the same folder as this script, "
            "or update CSV_PATH."
        )

    print(f"Loading {csv_path.name} ...")
    df = pd.read_csv(csv_path, usecols=["ImageNumber", "ObjectNumber", "FileName_Hoechst"])
    print(f"  {len(df):,} cell rows across {df['ImageNumber'].nunique()} images")

    parsed = df["FileName_Hoechst"].apply(
        lambda x: pd.Series(parse_filename(x), index=["well", "fov", "frame"])
    )
    df = pd.concat([df, parsed], axis=1)

    counts = (
        df.groupby(["well", "fov", "frame"], as_index=False)["ObjectNumber"]
        .count()
        .rename(columns={"ObjectNumber": "cell_count"})
        .sort_values(["well", "fov", "frame"])
    )
    return counts


def calculate_killing_per_fov(counts):
    """Calculate % killing over time for every well/FoV."""
    records = []
    skipped = []

    for (well, fov), grp in counts.groupby(["well", "fov"]):
        grp = grp.sort_values("frame")
        baseline_rows = grp[grp["frame"].isin([0, 1])]["cell_count"]

        if len(baseline_rows) < 2:
            skipped.append(f"{well} FoV{fov} (missing t0 or t1 for baseline)")
            continue

        baseline = float(baseline_rows.mean())
        if baseline == 0:
            skipped.append(f"{well} FoV{fov} (baseline is zero)")
            continue

        for _, row in grp.iterrows():
            cell_count = int(row["cell_count"])
            pct_killing = (1 - cell_count / baseline) * 100
            records.append(
                {
                    "well": well,
                    "condition": CONDITION_LABELS.get(well, well),
                    "fov": int(fov),
                    "frame": int(row["frame"]),
                    "cell_count": cell_count,
                    "baseline_count": round(baseline, 2),
                    "pct_killing": round(float(pct_killing), 4),
                }
            )

    if skipped:
        print(
            f"  Skipped {len(skipped)} well/FoV(s): {', '.join(skipped[:5])}"
            + (" ..." if len(skipped) > 5 else "")
        )

    return pd.DataFrame(records)


def export_results(kill_df, output_dir):
    output_dir.mkdir(parents=True, exist_ok=True)

    csv_out = output_dir / f"{OUTPUT_BASENAME}.csv"
    xlsx_out = output_dir / f"{OUTPUT_BASENAME}.xlsx"

    kill_df.to_csv(csv_out, index=False)
    with pd.ExcelWriter(xlsx_out, engine="openpyxl") as writer:
        kill_df.to_excel(writer, sheet_name="All_long_format", index=False)

        for well in sorted(kill_df["well"].unique()):
            well_df = kill_df[kill_df["well"] == well]
            pivot = well_df.pivot_table(
                index="frame",
                columns="fov",
                values="pct_killing",
                aggfunc="first",
            ).sort_index()
            pivot.columns = [f"FoV{int(col)}" for col in pivot.columns]
            pivot.index.name = "frame"
            pivot.to_excel(writer, sheet_name=well)

    print(f"  Saved: {csv_out.name}")
    print(f"  Saved: {xlsx_out.name}")


def main():
    print("=" * 55)
    print("  analyze_killing_corrected.py -- % killing per FoV over time")
    print("=" * 55)

    counts = load_counts(CSV_PATH)
    frames = sorted(counts["frame"].unique())
    fov_counts = counts.groupby("well")["fov"].nunique()
    print(f"  Wells found: {sorted(counts['well'].unique())}")
    print(f"  Frames found in filenames: {frames[0]}-{frames[-1]} ({len(frames)} total)")
    print(f"  FoVs per well: min={fov_counts.min()}, max={fov_counts.max()}")

    print("\nCalculating % killing over time per FoV ...")
    kill_df = calculate_killing_per_fov(counts)
    print(f"  {len(kill_df):,} rows across {kill_df['well'].nunique()} wells")

    print("\nSaving outputs ...")
    export_results(kill_df, OUTPUT_DIR)
    print("\nDone.")


if __name__ == "__main__":
    main()
