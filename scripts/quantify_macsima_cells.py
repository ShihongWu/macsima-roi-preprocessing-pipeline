#!/usr/bin/env python3

"""Quantify MACSima marker intensities using CellSAM segmentation masks."""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "matplotlib"))

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import tifffile
from skimage.measure import regionprops_table
from skimage.segmentation import find_boundaries


OME_NS = {"ome": "http://www.openmicroscopy.org/Schemas/OME/2016-06"}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Quantify marker intensity per CellSAM whole-cell mask.",
    )
    parser.add_argument(
        "--combined-ome",
        type=Path,
        default=Path("/Volumes/Shihong_5/ROI3/processed/ROI3_combined.ome.tif"),
        help="Combined multichannel OME-TIFF created by prepare_macsima_roi.py.",
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path("/Volumes/Shihong_5/ROI3/processed/ROI3_channel_manifest.csv"),
        help="Channel manifest created by prepare_macsima_roi.py.",
    )
    parser.add_argument(
        "--whole-cell-mask",
        type=Path,
        default=Path("/Volumes/Shihong_5/ROI3/processed/cellsam_results/ROI3_whole_cell.tiff"),
        help="Whole-cell CellSAM mask TIFF.",
    )
    parser.add_argument(
        "--nuclear-mask",
        type=Path,
        default=None,
        help="Optional nuclear CellSAM mask TIFF. If provided, nuclear marker tables are also written.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("/Volumes/Shihong_5/ROI3/processed/quantification"),
        help="Output folder for quantification CSVs and QC files.",
    )
    parser.add_argument(
        "--sample-name",
        default="ROI3",
        help="Sample name used in output summaries. Default: ROI3.",
    )
    parser.add_argument(
        "--include-controls",
        action="store_true",
        help=(
            "Include blank/control channels in quantification if they were included "
            "in the combined OME-TIFF."
        ),
    )
    parser.add_argument(
        "--include-unselected",
        action="store_true",
        help="Include channels with use_for_quantification=FALSE.",
    )
    parser.add_argument(
        "--arcsinh-cofactor",
        type=float,
        default=5.0,
        help="Cofactor used for arcsinh(mean / cofactor). Default: 5.0.",
    )
    parser.add_argument(
        "--preview-channel",
        default=None,
        help="Optional channel name substring for segmentation preview background.",
    )
    parser.add_argument(
        "--preview-size",
        type=int,
        default=1024,
        help="Center crop size for segmentation preview. Default: 1024.",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Overwrite existing quantification output directory contents.",
    )
    return parser.parse_args()


def parse_bool(value: str | bool | int) -> bool:
    if isinstance(value, bool):
        return value
    if isinstance(value, int):
        return bool(value)
    return str(value).strip().lower() in {"1", "true", "yes", "y"}


def safe_column_name(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "_", name).strip("_")


def read_manifest(path: Path) -> pd.DataFrame:
    if not path.exists():
        raise FileNotFoundError(f"Manifest not found: {path}")
    df = pd.read_csv(path)
    for column in [
        "include_in_ome",
        "use_for_quantification",
        "use_for_nucleus",
        "use_for_cellsam_boundary",
        "is_control",
    ]:
        df[column] = df[column].map(parse_bool)
    df = df[df["include_in_ome"]].copy()
    df["channel_index"] = df["channel_index"].astype(int)
    return df.sort_values("channel_index")


def read_ome_channel_names(path: Path) -> list[str]:
    with tifffile.TiffFile(path) as tif:
        if tif.ome_metadata:
            root = ET.fromstring(tif.ome_metadata)
            channels = root.findall(".//ome:Channel", OME_NS)
            names = [channel.attrib.get("Name", f"Channel_{i}") for i, channel in enumerate(channels)]
            if names:
                return names
        series = tif.series[0]
        count = series.shape[0] if series.axes.startswith("C") else 1
        return [f"Channel_{i}" for i in range(count)]


def ensure_output_dir(path: Path, overwrite: bool) -> None:
    if path.exists() and any(path.iterdir()) and not overwrite:
        raise FileExistsError(f"Output directory is not empty. Use --overwrite to replace files: {path}")
    path.mkdir(parents=True, exist_ok=True)


def load_mask(path: Path, label: str) -> np.ndarray:
    if not path.exists():
        raise FileNotFoundError(f"{label} mask not found: {path}")
    mask = tifffile.imread(path)
    if mask.ndim != 2:
        raise ValueError(f"Expected 2D {label} mask, got shape {mask.shape}: {path}")
    if not np.issubdtype(mask.dtype, np.integer):
        raise ValueError(f"Expected integer {label} mask, got dtype {mask.dtype}: {path}")
    return mask


def selected_channels(manifest: pd.DataFrame, include_controls: bool, include_unselected: bool) -> pd.DataFrame:
    df = manifest.copy()
    if not include_unselected:
        df = df[df["use_for_quantification"]]
    if not include_controls:
        df = df[~df["is_control"]]
    if df.empty:
        raise ValueError("No channels selected for quantification after applying filters.")
    return df.sort_values("channel_index")


def quantify_mask(mask: np.ndarray, ome_path: Path, channel_df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    max_label = int(mask.max())
    if max_label == 0:
        raise ValueError("Mask contains no labeled objects.")

    labels = mask.ravel()
    areas = np.bincount(labels, minlength=max_label + 1).astype(np.float64)
    cell_ids = np.arange(1, max_label + 1, dtype=np.int64)

    mean_df = pd.DataFrame({"label": cell_ids, "area_pixels": areas[1:]})
    sum_df = pd.DataFrame({"label": cell_ids, "area_pixels": areas[1:]})

    with tifffile.TiffFile(ome_path) as tif:
        series = tif.series[0]
        if series.axes != "CYX":
            raise ValueError(f"Expected combined OME axes CYX, got {series.axes!r}: {ome_path}")
        if tuple(series.shape[1:]) != tuple(mask.shape):
            raise ValueError(
                f"Mask shape {mask.shape} does not match OME image shape {tuple(series.shape[1:])}."
            )
        level0 = series.levels[0]
        for _, row in channel_df.iterrows():
            idx = int(row["channel_index"])
            channel_name = str(row["channel_name"])
            col = safe_column_name(channel_name)
            print(f"Quantifying channel {idx}: {channel_name}")
            image = level0[idx].asarray()
            if image.shape != mask.shape:
                raise ValueError(f"Channel {channel_name} shape {image.shape} does not match mask {mask.shape}.")
            sums = np.bincount(labels, weights=image.ravel(), minlength=max_label + 1)
            means = np.divide(sums, areas, out=np.zeros_like(sums, dtype=np.float64), where=areas > 0)
            mean_df[f"{col}_mean"] = means[1:]
            sum_df[f"{col}_sum"] = sums[1:]
            del image

    return mean_df, sum_df


def morphology_table(mask: np.ndarray) -> pd.DataFrame:
    props = regionprops_table(
        mask,
        properties=("label", "area", "centroid", "bbox"),
    )
    df = pd.DataFrame(props)
    df = df.rename(
        columns={
            "area": "area_pixels_regionprops",
            "centroid-0": "centroid_y",
            "centroid-1": "centroid_x",
            "bbox-0": "bbox_y0",
            "bbox-1": "bbox_x0",
            "bbox-2": "bbox_y1",
            "bbox-3": "bbox_x1",
        }
    )
    return df


def arcsinh_transform(mean_df: pd.DataFrame, cofactor: float) -> pd.DataFrame:
    out = mean_df[["label", "area_pixels"]].copy()
    value_cols = [column for column in mean_df.columns if column.endswith("_mean")]
    for column in value_cols:
        out[column.replace("_mean", "_arcsinh")] = np.arcsinh(mean_df[column] / cofactor)
    return out


def normalize_for_preview(tile: np.ndarray) -> np.ndarray:
    lo, hi = np.percentile(tile, [1, 99.8])
    if hi <= lo:
        hi = lo + 1.0
    arr = (tile.astype(np.float32) - lo) / (hi - lo)
    return np.clip(arr, 0, 1)


def choose_preview_channel(channel_df: pd.DataFrame, requested: str | None) -> int:
    if requested:
        requested_lower = requested.lower()
        matches = channel_df[channel_df["channel_name"].str.lower().str.contains(requested_lower, regex=False)]
        if not matches.empty:
            return int(matches.iloc[0]["channel_index"])
    preferred = ["DAPI", "Actin", "CD324", "CD326", "CD45"]
    for term in preferred:
        matches = channel_df[channel_df["channel_name"].str.contains(term, case=False, regex=False)]
        if not matches.empty:
            return int(matches.iloc[0]["channel_index"])
    return int(channel_df.iloc[0]["channel_index"])


def write_segmentation_preview(
    ome_path: Path,
    mask: np.ndarray,
    channel_df: pd.DataFrame,
    output_path: Path,
    requested_channel: str | None,
    crop_size: int,
) -> None:
    idx = choose_preview_channel(channel_df, requested_channel)
    height, width = mask.shape
    half = crop_size // 2
    yc, xc = height // 2, width // 2
    y0, y1 = max(0, yc - half), min(height, yc + half)
    x0, x1 = max(0, xc - half), min(width, xc + half)
    with tifffile.TiffFile(ome_path) as tif:
        image = tif.series[0].levels[0][idx].asarray()[y0:y1, x0:x1]
    view = normalize_for_preview(image)
    edges = find_boundaries(mask[y0:y1, x0:x1], mode="outer")
    rgb = np.dstack([view, view, view])
    rgb[edges] = [1.0, 0.0, 0.0]

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(8, 8), dpi=150)
    ax.imshow(rgb)
    ax.set_title(f"Segmentation preview, channel index {idx}")
    ax.axis("off")
    fig.tight_layout()
    fig.savefig(output_path)
    plt.close(fig)


def write_summary(path: Path, payload: dict[str, object]) -> None:
    with path.open("w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2)


def main() -> None:
    args = parse_args()
    ensure_output_dir(args.output_dir, args.overwrite)

    manifest = read_manifest(args.manifest)
    selected = selected_channels(manifest, args.include_controls, args.include_unselected)
    ome_channel_names = read_ome_channel_names(args.combined_ome)
    if len(ome_channel_names) < int(manifest["channel_index"].max()) + 1:
        raise ValueError("OME channel count is smaller than the manifest channel indices.")

    whole_mask = load_mask(args.whole_cell_mask, "whole-cell")
    mean_df, sum_df = quantify_mask(whole_mask, args.combined_ome, selected)
    morph_df = morphology_table(whole_mask)
    arcsinh_df = arcsinh_transform(mean_df, args.arcsinh_cofactor)

    mean_path = args.output_dir / f"{args.sample_name}_whole_cell_mean_intensity.csv"
    sum_path = args.output_dir / f"{args.sample_name}_whole_cell_sum_intensity.csv"
    arcsinh_path = args.output_dir / f"{args.sample_name}_whole_cell_arcsinh_mean_intensity.csv"
    morph_path = args.output_dir / f"{args.sample_name}_whole_cell_morphology.csv"
    selected_path = args.output_dir / f"{args.sample_name}_quantified_channels.csv"
    preview_path = args.output_dir / "qc_previews" / f"{args.sample_name}_whole_cell_segmentation_preview.png"

    mean_df.to_csv(mean_path, index=False)
    sum_df.to_csv(sum_path, index=False)
    arcsinh_df.to_csv(arcsinh_path, index=False)
    morph_df.to_csv(morph_path, index=False)
    selected.to_csv(selected_path, index=False)
    write_segmentation_preview(
        args.combined_ome,
        whole_mask,
        selected,
        preview_path,
        args.preview_channel,
        args.preview_size,
    )

    nuclear_outputs: dict[str, str] = {}
    if args.nuclear_mask is not None and args.nuclear_mask.exists():
        nuclear_mask = load_mask(args.nuclear_mask, "nuclear")
        nuclear_mean, nuclear_sum = quantify_mask(nuclear_mask, args.combined_ome, selected)
        nuclear_arcsinh = arcsinh_transform(nuclear_mean, args.arcsinh_cofactor)
        nuclear_morph = morphology_table(nuclear_mask)
        nuclear_mean_path = args.output_dir / f"{args.sample_name}_nuclear_mean_intensity.csv"
        nuclear_sum_path = args.output_dir / f"{args.sample_name}_nuclear_sum_intensity.csv"
        nuclear_arcsinh_path = args.output_dir / f"{args.sample_name}_nuclear_arcsinh_mean_intensity.csv"
        nuclear_morph_path = args.output_dir / f"{args.sample_name}_nuclear_morphology.csv"
        nuclear_mean.to_csv(nuclear_mean_path, index=False)
        nuclear_sum.to_csv(nuclear_sum_path, index=False)
        nuclear_arcsinh.to_csv(nuclear_arcsinh_path, index=False)
        nuclear_morph.to_csv(nuclear_morph_path, index=False)
        nuclear_outputs = {
            "nuclear_mean": str(nuclear_mean_path),
            "nuclear_sum": str(nuclear_sum_path),
            "nuclear_arcsinh": str(nuclear_arcsinh_path),
            "nuclear_morphology": str(nuclear_morph_path),
            "nuclei_detected": int(nuclear_mask.max()),
        }
    elif args.nuclear_mask is not None:
        print(f"WARNING: nuclear mask path was provided but does not exist: {args.nuclear_mask}")

    summary_path = args.output_dir / f"{args.sample_name}_quantification_summary.json"
    write_summary(
        summary_path,
        {
            "sample_name": args.sample_name,
            "combined_ome": str(args.combined_ome),
            "manifest": str(args.manifest),
            "whole_cell_mask": str(args.whole_cell_mask),
            "nuclear_mask": str(args.nuclear_mask) if args.nuclear_mask else None,
            "cells_detected": int(whole_mask.max()),
            "image_shape_yx": list(whole_mask.shape),
            "quantified_channels": int(len(selected)),
            "include_controls": bool(args.include_controls),
            "include_unselected": bool(args.include_unselected),
            "arcsinh_cofactor": args.arcsinh_cofactor,
            "outputs": {
                "whole_cell_mean": str(mean_path),
                "whole_cell_sum": str(sum_path),
                "whole_cell_arcsinh": str(arcsinh_path),
                "whole_cell_morphology": str(morph_path),
                "quantified_channels": str(selected_path),
                "preview": str(preview_path),
                **nuclear_outputs,
            },
        },
    )

    print()
    print("Done.")
    print(f"Whole-cell mean table: {mean_path}")
    print(f"Whole-cell arcsinh table: {arcsinh_path}")
    print(f"Morphology table: {morph_path}")
    print(f"Summary: {summary_path}")


if __name__ == "__main__":
    main()
