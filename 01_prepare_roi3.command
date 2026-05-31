#!/bin/zsh
set -euo pipefail

SCRIPT_DIR="${0:A:h}"
cd "$SCRIPT_DIR"

PYTHON_BIN="${PYTHON_BIN:-python}"
INPUT_DIR="/Volumes/Shihong_5/ROI3"
OUTPUT_DIR="/Volumes/Shihong_5/ROI3/processed"

echo ""
echo "Preparing ROI3 MACSima data"
echo "Input:  $INPUT_DIR"
echo "Output: $OUTPUT_DIR"
echo ""

"$PYTHON_BIN" scripts/prepare_macsima_roi.py \
  --input-dir "$INPUT_DIR" \
  --output-dir "$OUTPUT_DIR" \
  --sample-name ROI3 \
  --overwrite-manifest \
  --overwrite

echo ""
echo "Preparation finished."
echo "Next: upload ROI3_combined.ome.tif, ROI3_cellsam_input.ome.tif, and ROI3_cellsam_input_manifest.json to Google Drive."
echo ""
echo "Press any key to close this window."
read -k 1 _
