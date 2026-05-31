# ROI3 MACSima To CellSAM Workflow

This is the detailed ROI3 example for the MACSima workflow.

Validated order:

1. Prepare ROI3 locally with `00_prepare_interactive.command`.
2. Upload the prepared files to Google Drive under `MACSima/ROI3/`.
3. Run `cellsam_MACSima_colab_batchready.ipynb` on a Colab GPU for whole-cell and nuclear segmentation.
4. Run `lightweight_quant_MACSima_colab_batchready.ipynb` in Colab for quantification.

The default ROI3 input folder is:

```text
/Volumes/Shihong_5/ROI3
```

The default output folder is:

```text
/Volumes/Shihong_5/ROI3/processed
```

## One-Time Local Setup

Open Terminal in this folder and install the local requirements:

```bash
python -m pip install -r requirements.txt
```

If your lab uses a specific conda environment, activate it first.

## Step 1: Prepare ROI3

For the guided workflow, double-click:

```text
00_prepare_interactive.command
```

For ROI3 with fixed default paths, double-click:

```text
01_prepare_roi3.command
```

The interactive version will:

1. Ask you to choose the MACSima ROI folder.
2. Ask for a sample name and output folder.
3. Ask which DAPI rounds to keep.
4. Ask for optional CellSAM boundary marker words.
5. Create and open the channel manifest.
6. Wait while you review or edit the manifest.
7. Build the combined OME-TIFF and CellSAM input after you press Enter.

Terminal equivalent:

```bash
python scripts/prepare_macsima_roi.py \
  --input-dir /Volumes/Shihong_5/ROI3 \
  --output-dir /Volumes/Shihong_5/ROI3/processed \
  --sample-name ROI3 \
  --overwrite-manifest \
  --overwrite
```

Expected local outputs:

```text
/Volumes/Shihong_5/ROI3/processed/ROI3_channel_manifest.csv
/Volumes/Shihong_5/ROI3/processed/ROI3_registration_qc.csv
/Volumes/Shihong_5/ROI3/processed/ROI3_combined.ome.tif
/Volumes/Shihong_5/ROI3/processed/ROI3_cellsam_input.ome.tif
/Volumes/Shihong_5/ROI3/processed/ROI3_cellsam_input_manifest.json
/Volumes/Shihong_5/ROI3/processed/qc_previews/ROI3_cellsam_input_center_preview.png
```

The script writes the large combined OME-TIFF to a hidden temporary file first. It validates that the temporary file is recognized as an OME pyramidal TIFF, then moves it into the final path.

## Channel Manifest

The manifest is editable. Important columns:

```text
include_in_ome
use_for_quantification
use_for_nucleus
use_for_cellsam_boundary
is_control
```

By default, `include_in_ome=TRUE` only for the first and last staining-round DAPI channels plus real marker staining channels from the staining round (`_S_`). Background-round files (`_B_`), intermediate DAPI channels, and blank/control staining channels are listed in the manifest but are not stacked into the combined OME-TIFF.

For ROI3 this should give 20 OME channels: 2 DAPI channels plus 18 marker staining channels.

The default CellSAM boundary composite uses:

```text
Actin, CD324, CD326, CD45, CD14
```

For a sharper epithelial-only CellSAM boundary image, run the interactive command and enter:

```text
Actin,CD324,CD326
```

or edit `ROI3_channel_manifest.csv` and set `use_for_cellsam_boundary=TRUE` only for the channels you want.

## QC Before Upload

Open this image before running CellSAM:

```text
/Volumes/Shihong_5/ROI3/processed/qc_previews/ROI3_cellsam_input_center_preview.png
```

Blue should show nuclei. Green/orange should show the boundary composite. The preview is generated from the exact exported `ROI3_cellsam_input.ome.tif`, so it should match the file uploaded to Colab.

Open this table if you want to check registration:

```text
/Volumes/Shihong_5/ROI3/processed/ROI3_registration_qc.csv
```

For aligned ROI3 data, the expected DAPI shifts should be close to 0 pixels.

## Step 2: Upload To Google Drive

Create this folder in Google Drive:

```text
MyDrive/MACSima/ROI3/
```

Upload:

```text
ROI3_combined.ome.tif
ROI3_cellsam_input.ome.tif
ROI3_cellsam_input_manifest.json
```

Optional but useful for record keeping:

```text
ROI3_channel_manifest.csv
ROI3_registration_qc.csv
qc_previews/ROI3_cellsam_input_center_preview.png
```

## Step 3: Run CellSAM In Colab

Open:

```text
cellsam_MACSima_colab_batchready.ipynb
```

Use a GPU runtime.

In the config cell, check:

```python
COHORT_ROOT = Path('/content/drive/MyDrive/MACSima')
FOV_NAME = 'ROI3'
RUN_WHOLE_CELL_WSI = True
RUN_NUCLEAR_WSI = True
```

The notebook expects:

```text
MyDrive/MACSima/ROI3/ROI3_cellsam_input.ome.tif
MyDrive/MACSima/ROI3/ROI3_cellsam_input_manifest.json
```

The CellSAM input channels are:

```text
channel 0 = blank
channel 1 = DAPI nucleus composite
channel 2 = boundary composite
```

Expected mask outputs:

```text
MyDrive/MACSima/ROI3/cellsam_results/ROI3_whole_cell.tiff
MyDrive/MACSima/ROI3/cellsam_results/ROI3_nuclear.tiff
MyDrive/MACSima/ROI3/cellsam_results/cellsam_run_summary.json
```

## Step 4: Quantify In Colab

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
MyDrive/MACSima/ROI3/ROI3_combined.ome.tif
MyDrive/MACSima/ROI3/cellsam_results/ROI3_whole_cell.tiff
MyDrive/MACSima/ROI3/cellsam_results/ROI3_nuclear.tiff
```

Expected quantification outputs:

```text
MyDrive/MACSima/ROI3/lightweight_quantification/image_data/
MyDrive/MACSima/ROI3/lightweight_quantification/segmentation/cell_table/cell_table_raw.csv
MyDrive/MACSima/ROI3/lightweight_quantification/segmentation/cell_table/cell_table_size_normalized.csv
MyDrive/MACSima/ROI3/lightweight_quantification/segmentation/cell_table/cell_table_arcsinh_transformed.csv
MyDrive/MACSima/ROI3/lightweight_quantification/metadata/
MyDrive/MACSima/_cohort_quantification/cohort_quantification_summary.csv
```

## Optional Local Quantification

The repository also keeps a local quantification script and ROI3 wrapper:

```text
02_quantify_roi3.command
```

This is useful if CellSAM masks have been copied back to:

```text
/Volumes/Shihong_5/ROI3/processed/cellsam_results/
```

The current recommended path is the Colab quantification notebook, because it keeps the segmentation and quantification outputs together in Google Drive.

## Reusing For Another ROI

Use:

```text
00_prepare_interactive.command
```

Choose the new MACSima ROI folder, then set a new sample name. In Google Drive, create:

```text
MyDrive/MACSima/<NEW_ROI_NAME>/
```

Upload:

```text
<NEW_ROI_NAME>_combined.ome.tif
<NEW_ROI_NAME>_cellsam_input.ome.tif
<NEW_ROI_NAME>_cellsam_input_manifest.json
```

Then update `FOV_NAME` or `FOVS_TO_RUN` in the Colab notebooks.
