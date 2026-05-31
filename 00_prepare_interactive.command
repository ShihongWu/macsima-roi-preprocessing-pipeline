#!/bin/zsh
set -euo pipefail

SCRIPT_DIR="${0:A:h}"
cd "$SCRIPT_DIR"

PYTHON_BIN="${PYTHON_BIN:-python}"

choose_folder() {
  osascript <<'APPLESCRIPT' || true
try
  POSIX path of (choose folder with prompt "Choose the MACSima ROI folder that contains cycle subfolders")
on error number -128
  return ""
end try
APPLESCRIPT
}

echo ""
echo "Interactive MACSima ROI preparation"
echo ""

INPUT_DIR="$(choose_folder)"
INPUT_DIR="${INPUT_DIR//$'\r'/}"
INPUT_DIR="${INPUT_DIR//$'\n'/}"

if [[ -z "$INPUT_DIR" ]]; then
  read "INPUT_DIR?Type or paste the MACSima ROI folder path: "
fi
INPUT_DIR="${INPUT_DIR%/}"

if [[ ! -d "$INPUT_DIR" ]]; then
  echo "Input folder does not exist: $INPUT_DIR"
  echo "Press any key to close this window."
  read -k 1 _
  exit 1
fi

DEFAULT_SAMPLE="$(basename "$INPUT_DIR")"
read "SAMPLE_NAME?Sample name [$DEFAULT_SAMPLE]: "
SAMPLE_NAME="${SAMPLE_NAME:-$DEFAULT_SAMPLE}"

DEFAULT_OUTPUT="$INPUT_DIR/processed"
read "OUTPUT_DIR?Output folder [$DEFAULT_OUTPUT]: "
OUTPUT_DIR="${OUTPUT_DIR:-$DEFAULT_OUTPUT}"

echo ""
echo "DAPI channels to include in the combined OME and CellSAM nucleus composite:"
echo "  1. first and last DAPI rounds (recommended)"
echo "  2. first DAPI round only"
echo "  3. last DAPI round only"
echo "  4. all DAPI rounds"
read "DAPI_CHOICE?Choose 1-4 [1]: "
DAPI_CHOICE="${DAPI_CHOICE:-1}"
case "$DAPI_CHOICE" in
  1) DAPI_SELECTION="first-last" ;;
  2) DAPI_SELECTION="first" ;;
  3) DAPI_SELECTION="last" ;;
  4) DAPI_SELECTION="all" ;;
  *) DAPI_SELECTION="first-last" ;;
esac

echo ""
echo "CellSAM boundary markers:"
echo "  Press Enter to use the sharper default marker set:"
echo "  Actin,CD324,CD326,CD45,CD14"
echo "  Or type comma-separated marker words, for example:"
echo "  Actin,CD324,CD326"
read "BOUNDARY_TEXT?Boundary marker words: "

BOUNDARY_ARGS=()
if [[ -n "${BOUNDARY_TEXT// /}" ]]; then
  IFS=',' read -A BOUNDARY_TERMS <<< "$BOUNDARY_TEXT"
  for term in "${BOUNDARY_TERMS[@]}"; do
    term="${term#"${term%%[![:space:]]*}"}"
    term="${term%"${term##*[![:space:]]}"}"
    if [[ -n "$term" ]]; then
      BOUNDARY_ARGS+=(--boundary-marker "$term")
    fi
  done
fi

MANIFEST="$OUTPUT_DIR/${SAMPLE_NAME}_channel_manifest.csv"

echo ""
echo "Step 1: creating the channel manifest only."
"$PYTHON_BIN" scripts/prepare_macsima_roi.py \
  --input-dir "$INPUT_DIR" \
  --output-dir "$OUTPUT_DIR" \
  --sample-name "$SAMPLE_NAME" \
  --dapi-selection "$DAPI_SELECTION" \
  "${BOUNDARY_ARGS[@]}" \
  --manifest-only \
  --overwrite-manifest \
  --overwrite

echo ""
echo "Manifest created:"
echo "$MANIFEST"
echo ""
echo "The manifest will open now. Check or edit these columns if needed:"
echo "  include_in_ome"
echo "  use_for_nucleus"
echo "  use_for_cellsam_boundary"
echo ""
echo "Save the manifest before continuing."
open "$MANIFEST" || true
echo ""
read "CONTINUE?Press Enter after saving the manifest, or type q to stop here: "
if [[ "$CONTINUE" == "q" || "$CONTINUE" == "Q" ]]; then
  echo "Stopped after manifest creation."
  echo "Press any key to close this window."
  read -k 1 _
  exit 0
fi

echo ""
echo "Step 2: building combined OME-TIFF and CellSAM input."
"$PYTHON_BIN" scripts/prepare_macsima_roi.py \
  --input-dir "$INPUT_DIR" \
  --output-dir "$OUTPUT_DIR" \
  --sample-name "$SAMPLE_NAME" \
  --manifest "$MANIFEST" \
  --overwrite

echo ""
echo "Preparation finished."
echo "Output folder: $OUTPUT_DIR"
echo ""
echo "Press any key to close this window."
read -k 1 _
