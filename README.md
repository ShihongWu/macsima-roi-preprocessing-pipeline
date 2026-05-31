# MACSima CellSAM Segmentation and Quantification Workflow

This repository contains a practical MACSima image workflow for users who do not want to write code for each ROI. It prepares aligned single-channel MACSima TIFFs, builds pyramidal OME-TIFF files, creates a 3-channel CellSAM input image, and provides Colab notebooks for CellSAM segmentation and lightweight per-cell marker quantification.

The workflow was validated on `ROI3`, but the interactive preparation script is designed for any ROI folder with the same MACSima filename pattern.

## What This Workflow Does

1. Discover MACSima cycle/channel TIFFs under one ROI folder.
2. Automatically keep useful channels:
   - first and last DAPI staining-round channels by default
   - real staining marker channels
   - no background-round files
   - no blank/control staining channels unless requested
3. Write an editable channel manifest.
4. Build a pyramidal multichannel OME-TIFF for viewing and quantification.
5. Build a 3-channel CellSAM input OME-TIFF:
   - channel 0: blank
   - channel 1: DAPI/nucleus composite
   - channel 2: boundary/membrane composite
6. Generate QC previews before segmentation.
7. Run whole-cell and nuclear CellSAM segmentation in Google Colab.
8. Quantify marker intensity per segmented cell in Google Colab.

```mermaid
flowchart LR
    A["MACSima ROI folder"] --> B["00_prepare_interactive.command"]
    B --> C["combined pyramidal OME-TIFF"]
    B --> D["CellSAM input OME-TIFF"]
    B --> E["CellSAM input manifest"]
    D --> F["CellSAM Colab notebook"]
    E --> F
    F --> G["whole-cell and nuclear masks"]
    C --> H["lightweight quantification Colab notebook"]
    G --> H
    H --> I["per-cell marker tables"]
```

## Repository Contents

```text
00_prepare_interactive.command                  macOS double-click workflow for preparing an ROI
01_prepare_roi3.command                         ROI3 example preparation wrapper
02_quantify_roi3.command                        optional local ROI3 quantification wrapper
cellsam_MACSima_colab_batchready.ipynb          Colab GPU notebook for CellSAM segmentation
lightweight_quant_MACSima_colab_batchready.ipynb Colab quantification notebook
requirements.txt                                local Python package requirements
README_ROI3_WORKFLOW.md                         detailed ROI3 example notes
scripts/prepare_macsima_roi.py                  local preparation script
scripts/quantify_macsima_cells.py               optional local quantification script
```

## Local Setup

Install the local preparation dependencies in your preferred Python or conda environment:

```bash
python -m pip install -r requirements.txt
```

The interactive wrapper is written for macOS. If you are on another system, run `scripts/prepare_macsima_roi.py` directly from Terminal.

## Quick Start

### 1. Prepare The ROI Locally

Double-click:

```text
00_prepare_interactive.command
```

The script will ask you to:

1. Choose the MACSima ROI folder.
2. Confirm the sample name.
3. Confirm the output folder.
4. Choose which DAPI rounds to include.
5. Optionally change the marker words used for the CellSAM boundary composite.
6. Review the generated channel manifest before building the images.

For the validated ROI3 example, the prepared files are written under:

```text
/Volumes/Shihong_5/ROI3/processed
```

Expected key outputs:

```text
<FOV>_combined.ome.tif
<FOV>_cellsam_input.ome.tif
<FOV>_cellsam_input_manifest.json
<FOV>_channel_manifest.csv
<FOV>_registration_qc.csv
qc_previews/<FOV>_cellsam_input_center_preview.png
```

### 2. Upload To Google Drive

Create a sample folder in Google Drive:

```text
MyDrive/MACSima/<FOV_NAME>/
```

For ROI3, this is:

```text
MyDrive/MACSima/ROI3/
```

Upload these files:

```text
<FOV_NAME>_combined.ome.tif
<FOV_NAME>_cellsam_input.ome.tif
<FOV_NAME>_cellsam_input_manifest.json
```

The combined OME-TIFF is used for quantification. The CellSAM input OME-TIFF and manifest are used for segmentation.

### 3. Run CellSAM Segmentation In Colab

Open:

```text
cellsam_MACSima_colab_batchready.ipynb
```

Use a GPU runtime. In the config cell, check:

```python
COHORT_ROOT = Path('/content/drive/MyDrive/MACSima')
FOV_NAME = 'ROI3'
RUN_WHOLE_CELL_WSI = True
RUN_NUCLEAR_WSI = True
```

The notebook writes results back to:

```text
MyDrive/MACSima/<FOV_NAME>/cellsam_results/
```

Expected segmentation outputs:

```text
<FOV_NAME>_whole_cell.tiff
<FOV_NAME>_nuclear.tiff
cellsam_run_summary.json
```

### 4. Run Quantification In Colab

Open:

```text
lightweight_quant_MACSima_colab_batchready.ipynb
```

Use the Colab runtime you prefer. The validated ROI3 run used a TPU runtime, but the notebook uses standard Python/numpy/scikit-image operations and can also run on CPU.

In the config cell, check:

```python
COHORT_ROOT = Path('/content/drive/MyDrive/MACSima')
FOVS_TO_RUN = ['ROI3']
RUN_ALL_AVAILABLE = False
```

The notebook expects:

```text
MyDrive/MACSima/<FOV_NAME>/<FOV_NAME>_combined.ome.tif
MyDrive/MACSima/<FOV_NAME>/cellsam_results/<FOV_NAME>_whole_cell.tiff
MyDrive/MACSima/<FOV_NAME>/cellsam_results/<FOV_NAME>_nuclear.tiff
```

Quantification outputs are written under:

```text
MyDrive/MACSima/<FOV_NAME>/lightweight_quantification/
MyDrive/MACSima/_cohort_quantification/
```

## Command-Line Preparation Example

The interactive command is easiest for most users. The equivalent Terminal command is:

```bash
python scripts/prepare_macsima_roi.py \
  --input-dir /Volumes/Shihong_5/ROI3 \
  --output-dir /Volumes/Shihong_5/ROI3/processed \
  --sample-name ROI3 \
  --overwrite-manifest \
  --overwrite
```

If you edit the manifest manually, rerun without `--overwrite-manifest` so your channel choices are preserved.

## Channel Selection Notes

The preparation script lists all discovered files in `<FOV>_channel_manifest.csv`, but the default combined OME-TIFF includes only selected DAPI and real staining marker channels.

Important manifest columns:

```text
include_in_ome
use_for_quantification
use_for_nucleus
use_for_cellsam_boundary
is_control
```

The default CellSAM boundary marker words are:

```text
Actin, CD324, CD326, CD45, CD14
```

For a sharper epithelial-only boundary image, use the interactive script to enter:

```text
Actin,CD324,CD326
```

or edit `use_for_cellsam_boundary` in the manifest before building the final images.

## Important GitHub Note

Do not commit processed images, masks, or quantification outputs to GitHub. OME-TIFF and TIFF files are large and are intentionally ignored by `.gitignore`.

Keep the repository for scripts, notebooks, and documentation. Keep the imaging data in local storage or Google Drive.
