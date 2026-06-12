# NeutroCytoQuant
Image analysis pipeline for automated quantification of neutrophil-mediated tumour cell killing in live-cell imaging experiments. The workflow integrates CellProfiler segmentation with Python-based quality control and kinetic analysis to measure tumour cell survival in tumour–neutrophil co-cultures.


This repository contains the image processing and analysis workflow used to quantify tumour cell survival and neutrophil-mediated tumour cell killing from live-cell imaging experiments described in:

A broadly accessible high-content imaging assay for kinetic and mechanistic analysis of primary human neutrophil-mediated tumor cell killing.
Jenny Tatiana Rodriguez Venegas, Thomas Williams, Vasu Manchanda, Oxana Polyakova, Erika Wiseman, Lazaros Fotopoulos, Alex Blyth, Heba Sailem, Davide Danovi, Annika Warnatsch


The workflow combines:

- Fiji/ImageJ for extraction of individual TIFF images from Nikon ND2 files
- CellProfiler for automated segmentation and tumour cell counting
- Python scripts for calculation of tumour cell killing kinetics and quality control

Step 1: Extract TIFF files from ND2 images

  Live-cell imaging experiments are acquired on a Nikon microscope and exported as ND2 files.

  Run:

    Fiji.py

  The script extracts individual TIFF images for:

    Each well
    Each field of view
    Each time point
    Each imaging channel

  Channels:

    Hoechst (nuclei)
    MitoTracker (mitochondria/ cytoplasm)

  Example:

    For an experiment containing:

      60 wells
      6 fields of view per well
      16 time points
      2 imaging channels

    the script generates:

      60 × 6 × 16 × 2 =
      11,520 TIFF files

  These TIFF files serve as input for CellProfiler.

Step 2: Quantify tumour cells using CellProfiler

  Open CellProfiler and load:
  
  Coculture_measurement_cancer_cell_count.cppipe

  Import all TIFF files generated in Step 1.

  The pipeline performs:

	•	Identification of tumour cell nuclei using Hoechst staining, size and shape/ form factor.
	•	Identification of tumour cell cytoplasm using MitoTracker staining.
	•	Creation of whole-cell objects.
	•	Removal of objects touching image borders.
	•	Quantification of intact tumour cells.


  Output:

    Whole_cell_object.csv

  This file contains tumour cell counts for every:

	•	Well
	•	Field of view
	•	Time point

Step 3: Calculate tumour cell killing

  Two analysis scripts are available.

    Standard analysis

      Run: analyze_killing.py

    This script:

	•	Imports Whole_cell_object.csv
	•	Uses the first two time points for each FoV as baseline
	•	Calculates percentage killing (% Killing)
	•	Generates an Excel workbook containing separate sheets for results for each well

  Analysis with anomaly detection

    Run: analyze_killing_including_anomalyflag.py

  In addition to calculating % killing, this script performs automated quality control and flags potentially problematic fields of view.

  Flagging criteria include:

	•	Sudden nucleus count changes (>40% between consecutive frames)
	•	Low baseline cell numbers (<20 cells at t=0)
	•	Monotonic upward drift in cell counts
	•	Inter-field outliers identified using the IQR method

  Flagged fields should be manually reviewed before inclusion in downstream analyses.

Output

  Percentage killing is calculated relative to the average tumour cell count observed in the first two imaging time points:

    % Killing = ((Baseline Count - Current Count) / Baseline Count) × 100

  Positive values indicate tumour cell loss.

  Negative values indicate tumour cell growth relative to baseline.

Software Requirements
  Fiji/ImageJ

    Tested with: Fiji (ImageJ) 1.54p

  CellProfiler

    Tested with: CellProfiler 4.2.8

Python

    Tested with: Python 3.9+

Required packages:

  pandas
  numpy
  openpyxl
  scipy
  matplotlib

  Install using:

    pip install pandas numpy openpyxl scipy matplotlib

Citation

If you use this workflow, please cite:  A broadly accessible high-content imaging assay for kinetic and mechanistic analysis of primary human neutrophil-mediated tumor cell killing. (2026) Jenny Tatiana Rodriguez Venegas, Thomas Williams, Vasu Manchanda, Oxana Polyakova, Erika Wiseman, Lazaros Fotopoulos, Alex Blyth, Heba Sailem, Davide Danovi, Annika Warnatsch

