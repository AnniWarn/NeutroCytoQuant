"""
Fiji.py
=============
Automated ND2 → individual TIF converter for co-culture experiments.

Replaces the manual Fiji workflow (SOP steps 1–2):
  - Bio-Formats Importer  (step 1)
  - Stack_Separator macro (step 2)

Extracts Hoechst (C=0) and Mitotracker (C=1) channels.

Output naming matches SOP convention:
  CellLine_Well_Cond1_Cond2_Channel_C=x_FoVy_tZZ.tif

Usage
-----
1. Fill in PLATING_PLAN and OUTPUT_DIR below.
2. Run:  python3.9 Fiji.py

Requirements
------------
    pip install nd2 tifffile numpy
"""

import nd2
import tifffile
import numpy as np
from pathlib import Path
from typing import Optional

# ── USER CONFIGURATION ────────────────────────────────────────────────────────

# Folder containing the ND2 files for this experiment
ND2_DIR = Path("/Volumes/AnniLab3/260602_Coculture_Vasu_Juana/260602_nd2")

# Where to save the individual TIF files (create it if it doesn't exist)
OUTPUT_DIR = Path("/Volumes/AnniLab3/260602_Coculture_Vasu_Juana/260602_tif")

# Cell line name used as prefix in filenames
CELL_LINE = "PANC1"

# Which wells to process
WELLS_TO_PROCESS = [
    
    "F02", "F03", "F04", "F05", "F06", "F07", "F08", "F09", "F10", "F11",
    "G02", "G03", "G04", "G05", "G06", "G07", "G08", "G09", "G10", "G11",
]

# ── PLATING PLAN ─────────────────────────────────────────────────────────────
# Maps well → (Condition1, Condition2)
#
# Columns 2–11 conditions
#
# Convention: Cond1 = PMN status (Naive or PMN), Cond2 = inhibitor
PLATING_PLAN = {
    # Row A-B – 10k A549, 100k PMN
    "F02": ("PMN",    "Naive"),
    "F03": ("PMN",    "ABAH"),
    "F04": ("PMN",    "Apo"),
    "F05": ("PMN",    "Evero"),
    "F06": ("PMN",      "Naive"),
    "F07": ("Naive",      "Naive"),
    "F08": ("Naive",      "ABAH"),
    "F09": ("Naive",      "Apo"),
    "F10": ("Naive",      "Evero"),
    "F11": ("Naive",      "TritonX"),

    "G02": ("PMN",    "Naive"),
    "G03": ("PMN",    "Siv"),
    "G04": ("PMN",    "DPI"),
    "G05": ("PMN",    "Evero"),
    "G06": ("PMN",      "Naive"),
    "G07": ("Naive",      "Naive"),
    "G08": ("Naive",      "ABAH"),
    "G09": ("Naive",      "Apo"),
    "G10": ("Naive",      "Evero"),
    "G11": ("Naive",      "TritonX"),
   
}

# Channel index 
# Hoechst (C=0),  Mitotracker (C=1)
CHANNELS_TO_SAVE = {
    0: ("Hoechst", "C=0"),
    1: ("Mitotracker", "C=1"),
}

# ── END OF USER CONFIGURATION ─────────────────────────────────────────────────


def find_nd2(well: str) -> Optional[Path]:
    """Return the ND2 file for a given well label (e.g. 'F02')."""
    pattern = f"Well{well}_*.nd2"
    matches = list(ND2_DIR.glob(pattern))
    if not matches:
        print(f"  ⚠  No ND2 file found for well {well} (pattern: {pattern})")
        return None
    return matches[0]


def export_well(well: str, nd2_path: Path, output_dir: Path):
    cond1, cond2 = PLATING_PLAN[well]
    print(f"\n── Well {well}  [{cond1}_{cond2}]  {nd2_path.name}")

    with nd2.ND2File(nd2_path) as f:
        n_timepoints = f.sizes.get("T", 1)
        n_fovs      = f.sizes.get("P", 1)
        n_channels  = f.sizes.get("C", 1)

        print(f"   {n_timepoints} timepoints × {n_fovs} FoVs × {n_channels} channels")

        # Use dask for lazy (memory-efficient) frame access
        # Shape: (T, P, C, Y, X)
        dask_arr = f.to_dask()

        for fov_idx in range(n_fovs):
            fov_label = f"FoV{fov_idx + 1}"

            for ch_idx, (ch_name, c_label) in CHANNELS_TO_SAVE.items():
                if ch_idx >= n_channels:
                    print(f"   ⚠  Channel {ch_idx} not present – skipping")
                    continue

                # Save each timepoint as an individual TIF
                for t in range(n_timepoints):
                    t_label = f"t{t:02d}"
                    fname = (
                        f"{CELL_LINE}_{well}_{cond1}_{cond2}_"
                        f"{ch_name}_{c_label}_{fov_label}_{t_label}.tif"
                    )
                    out_path = output_dir / fname
                    # Load only this single frame (10.8 MB) then immediately save
                    frame = dask_arr[t, fov_idx, ch_idx].compute().astype(np.uint16)
                    tifffile.imwrite(str(out_path), frame)

            print(f"   ✓  FoV {fov_idx + 1}/{n_fovs} saved")


def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    print(f"Output folder: {OUTPUT_DIR}\n")

    skipped = []
    for well in WELLS_TO_PROCESS:
        nd2_path = find_nd2(well)
        if nd2_path is None:
            skipped.append(well)
            continue
        try:
            export_well(well, nd2_path, OUTPUT_DIR)
        except Exception as e:
            print(f"  ✗  Error processing {well}: {e}")
            skipped.append(well)

    print("\n" + "═" * 60)
    print(f"Done.  {len(WELLS_TO_PROCESS) - len(skipped)} wells exported.")
    if skipped:
        print(f"Skipped: {skipped}")

    # Estimate file count
    total = (len(WELLS_TO_PROCESS) - len(skipped))
    # Each well: n_fovs × n_timepoints × 2 channels
    # Use values from the last successfully opened well as a proxy
    print(f"\nExpected files per well: 6 FoVs × 18 timepoints × 2 channels = 216")
    print(f"Total estimated: ~{total * 216} TIF files")


if __name__ == "__main__":
    main()
