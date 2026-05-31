#!/bin/zsh
set -euo pipefail

SCRIPT_DIR="${0:A:h}"
cd "$SCRIPT_DIR"

PYTHON_BIN="${PYTHON_BIN:-python}"
PROCESSED_DIR="/Volumes/Shihong_5/ROI3/processed"
MASK_DIR="$PROCESSED_DIR/cellsam_results"
NUCLEAR_ARGS=()

if [[ -f "$MASK_DIR/ROI3_nuclear.tiff" ]]; then
  NUCLEAR_ARGS=(--nuclear-mask "$MASK_DIR/ROI3_nuclear.tiff")
fi

echo ""
echo "Quantifying ROI3 MACSima data"
echo "Processed folder: $PROCESSED_DIR"
echo "Whole-cell mask:  $MASK_DIR/ROI3_whole_cell.tiff"
if [[ ${#NUCLEAR_ARGS[@]} -gt 0 ]]; then
  echo "Nuclear mask:     $MASK_DIR/ROI3_nuclear.tiff"
else
  echo "Nuclear mask:     not found; whole-cell quantification only"
fi
echo ""

"$PYTHON_BIN" scripts/quantify_macsima_cells.py \
  --combined-ome "$PROCESSED_DIR/ROI3_combined.ome.tif" \
  --manifest "$PROCESSED_DIR/ROI3_channel_manifest.csv" \
  --whole-cell-mask "$MASK_DIR/ROI3_whole_cell.tiff" \
  "${NUCLEAR_ARGS[@]}" \
  --output-dir "$PROCESSED_DIR/quantification" \
  --sample-name ROI3 \
  --overwrite

echo ""
echo "Quantification finished."
echo "Results are in: $PROCESSED_DIR/quantification"
echo ""
echo "Press any key to close this window."
read -k 1 _
