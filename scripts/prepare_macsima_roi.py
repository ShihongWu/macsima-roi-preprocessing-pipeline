#!/usr/bin/env python3

"""Prepare aligned MACSima ROI TIFFs for CellSAM and downstream quantification.

The script discovers MACSima per-channel TIFFs, writes an editable channel
manifest, optionally checks DAPI registration, stacks staining images into a
pyramidal multichannel OME-TIFF, and builds the 3-channel CellSAM input image.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
import shutil
import tempfile
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "matplotlib"))

import matplotlib.pyplot as plt
import numpy as np
import tifffile
from skimage.registration import phase_cross_correlation
from skimage.transform import resize_local_mean


FILENAME_RE = re.compile(
    r"C-(?P<cycle>\d+)_S-(?P<scan>\d+)_(?P<round>[BS])_"
    r"(?P<detector>.+?)_R-(?P<region>\d+)_W-(?P<well>.+?)_ROI-"
    r"(?P<roi>\d+)_A-(?P<marker>.+)\.tif$"
)
OME_NS = {"ome": "http://www.openmicroscopy.org/Schemas/OME/2016-06"}
DETECTOR_ORDER = {"DAPI": 0, "FITC": 1, "PE": 2, "APC": 3, "Vio R667": 4}
UINT16_MAX = np.iinfo(np.uint16).max
DEFAULT_BOUNDARY_MARKERS = (
    "Actin",
    "CD324",
    "CD326",
    "CD45",
    "CD14",
)
MANIFEST_COLUMNS = [
    "channel_index",
    "include_in_ome",
    "use_for_quantification",
    "use_for_nucleus",
    "use_for_cellsam_boundary",
    "is_control",
    "cycle",
    "scan",
    "folder",
    "round",
    "detector",
    "marker",
    "channel_name",
    "source_path",
]


@dataclass(frozen=True)
class ChannelRecord:
    path: Path
    folder: str
    cycle: int
    scan: int
    round_name: str
    detector: str
    region: str
    well: str
    roi: str
    marker: str
    channel_name: str
    include_in_ome: bool
    use_for_quantification: bool
    use_for_nucleus: bool
    use_for_cellsam_boundary: bool
    is_control: bool
    channel_index: int | None = None

    @classmethod
    def from_manifest_row(cls, row: dict[str, str]) -> "ChannelRecord":
        return cls(
            path=Path(row["source_path"]),
            folder=row["folder"],
            cycle=int(row["cycle"]),
            scan=int(row["scan"]),
            round_name=row["round"],
            detector=row["detector"],
            region="",
            well="",
            roi="",
            marker=row["marker"],
            channel_name=row["channel_name"],
            include_in_ome=parse_bool(row["include_in_ome"]),
            use_for_quantification=parse_bool(row["use_for_quantification"]),
            use_for_nucleus=parse_bool(row["use_for_nucleus"]),
            use_for_cellsam_boundary=parse_bool(row["use_for_cellsam_boundary"]),
            is_control=parse_bool(row["is_control"]),
            channel_index=parse_optional_int(row["channel_index"]),
        )

    def as_manifest_row(self) -> dict[str, str]:
        return {
            "channel_index": "" if self.channel_index is None else str(self.channel_index),
            "include_in_ome": format_bool(self.include_in_ome),
            "use_for_quantification": format_bool(self.use_for_quantification),
            "use_for_nucleus": format_bool(self.use_for_nucleus),
            "use_for_cellsam_boundary": format_bool(self.use_for_cellsam_boundary),
            "is_control": format_bool(self.is_control),
            "cycle": str(self.cycle),
            "scan": str(self.scan),
            "folder": self.folder,
            "round": self.round_name,
            "detector": self.detector,
            "marker": self.marker,
            "channel_name": self.channel_name,
            "source_path": str(self.path),
        }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Prepare aligned MACSima ROI single-channel TIFFs for CellSAM.",
    )
    parser.add_argument(
        "--input-dir",
        type=Path,
        default=Path("/Volumes/Shihong_5/ROI3"),
        help="MACSima ROI folder containing cycle subfolders.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help="Output folder. Defaults to <input-dir>/processed.",
    )
    parser.add_argument(
        "--sample-name",
        default=None,
        help="Sample/ROI name used in output filenames. Defaults to input folder name.",
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        default=None,
        help="Optional manifest path. Defaults to <output-dir>/<sample>_channel_manifest.csv.",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Overwrite existing OME, CellSAM input, tiles, and QC outputs.",
    )
    parser.add_argument(
        "--overwrite-manifest",
        action="store_true",
        help="Regenerate the manifest even if one already exists.",
    )
    parser.add_argument(
        "--include-control-channels",
        action="store_true",
        help=(
            "Include staining-round blank/control channels in the combined OME-TIFF. "
            "Default is to include selected DAPI and real marker staining channels."
        ),
    )
    parser.add_argument(
        "--dapi-selection",
        choices=("first-last", "first", "last", "all"),
        default="first-last",
        help=(
            "Which staining-round DAPI channels to include in the combined OME "
            "and CellSAM nucleus composite. Default: first-last."
        ),
    )
    parser.add_argument(
        "--manifest-only",
        action="store_true",
        help="Only discover files and write the manifest/QC tables.",
    )
    parser.add_argument(
        "--skip-registration-qc",
        action="store_true",
        help="Skip DAPI phase-correlation registration QC.",
    )
    parser.add_argument(
        "--skip-ome",
        action="store_true",
        help="Skip writing the multichannel pyramidal OME-TIFF.",
    )
    parser.add_argument(
        "--skip-cellsam",
        action="store_true",
        help="Skip writing the 3-channel CellSAM input.",
    )
    parser.add_argument(
        "--write-cellsam-tiles",
        action="store_true",
        help="Optional advanced output: write tiled CellSAM input OME-TIFFs.",
    )
    parser.add_argument(
        "--tile-size",
        type=int,
        default=1024,
        help="Pyramid tile size for the combined OME-TIFF. Default: 1024.",
    )
    parser.add_argument(
        "--cellsam-tile-size",
        type=int,
        default=2048,
        help="Tile size for optional CellSAM tiles. Only used with --write-cellsam-tiles. Default: 2048.",
    )
    parser.add_argument(
        "--cellsam-tile-overlap",
        type=int,
        default=0,
        help="Overlap in pixels between optional CellSAM tiles. Only used with --write-cellsam-tiles. Default: 0.",
    )
    parser.add_argument(
        "--boundary-marker",
        action="append",
        default=None,
        help=(
            "Marker substring to use for the CellSAM boundary composite. "
            "Can be repeated. Defaults to a conservative membrane/stroma list."
        ),
    )
    parser.add_argument(
        "--low-percentile",
        type=float,
        default=1.0,
        help="Lower percentile for CellSAM normalization. Default: 1.0.",
    )
    parser.add_argument(
        "--high-percentile",
        type=float,
        default=99.8,
        help="Upper percentile for CellSAM normalization. Default: 99.8.",
    )
    parser.add_argument(
        "--sample-stride",
        type=int,
        default=64,
        help="Pixel stride for percentile estimation and registration QC. Default: 64.",
    )
    parser.add_argument(
        "--block-height",
        type=int,
        default=1024,
        help="Row block height for CellSAM normalization. Default: 1024.",
    )
    parser.add_argument(
        "--preview-size",
        type=int,
        default=1024,
        help="Center crop size for QC previews. Default: 1024.",
    )
    parser.add_argument(
        "--pixel-size-um",
        type=float,
        default=None,
        help="Override pixel size in microns. By default this is read from OME metadata.",
    )
    return parser.parse_args()


def parse_bool(value: str | bool | int) -> bool:
    if isinstance(value, bool):
        return value
    if isinstance(value, int):
        return bool(value)
    return str(value).strip().lower() in {"1", "true", "yes", "y"}


def format_bool(value: bool) -> str:
    return "TRUE" if value else "FALSE"


def parse_optional_int(value: str | None) -> int | None:
    if value is None or str(value).strip() == "":
        return None
    return int(value)


def ensure_new_path(path: Path, overwrite: bool, is_dir: bool = False) -> None:
    if not path.exists():
        return
    if not overwrite:
        raise FileExistsError(f"Output exists already. Use --overwrite to replace it: {path}")
    if is_dir:
        remove_tree_robust(path)
    else:
        unlink_robust(path)


def unlink_robust(path: Path) -> None:
    try:
        path.unlink()
    except FileNotFoundError:
        pass


def remove_tree_robust(path: Path) -> None:
    """Remove a directory, tolerating files that vanish on external volumes."""
    if not path.exists():
        return
    for root, dirs, files in os.walk(path, topdown=False):
        root_path = Path(root)
        for name in files:
            try:
                (root_path / name).unlink()
            except FileNotFoundError:
                pass
        for name in dirs:
            child = root_path / name
            try:
                child.rmdir()
            except FileNotFoundError:
                pass
            except OSError:
                shutil.rmtree(child, ignore_errors=True)
    try:
        path.rmdir()
    except FileNotFoundError:
        pass
    except OSError:
        shutil.rmtree(path, ignore_errors=True)


def ensure_can_write_file(path: Path, overwrite: bool) -> None:
    if path.exists() and not overwrite:
        raise FileExistsError(f"Output exists already. Use --overwrite to replace it: {path}")


def is_control_marker(marker: str, cycle: int) -> bool:
    clean = marker.lower()
    if "blank" in clean or clean == "rabbit":
        return True
    if cycle == 0 and clean in {"apc", "fitc", "pe"}:
        return True
    return False


def default_boundary_flag(marker: str, detector: str, boundary_markers: Iterable[str]) -> bool:
    if is_control_marker(marker, cycle=-1):
        return False
    if marker.lower() == "dapi":
        return False
    text = f"{marker} {detector}".lower()
    return any(term.lower() in text for term in boundary_markers)


def make_channel_name(cycle: int, marker: str, detector: str, used_names: set[str]) -> str:
    safe_marker = sanitize_name(marker)
    safe_detector = sanitize_name(detector)
    base = f"C{cycle:03d}_{safe_marker or safe_detector}"
    name = base
    if name in used_names:
        name = f"{base}_{safe_detector}"
    suffix = 2
    while name in used_names:
        name = f"{base}_{safe_detector}_{suffix}"
        suffix += 1
    used_names.add(name)
    return name


def sanitize_name(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "_", value).strip("_")


def candidate_tiff_paths(input_dir: Path) -> list[Path]:
    paths = []
    for path in sorted(input_dir.glob("*/*.tif")):
        if path.name.startswith("._") or path.name.startswith("."):
            continue
        if path.parent.name == "processed" or path.name.endswith((".ome.tif", ".ome.tiff")):
            continue
        paths.append(path)
    return paths


def sort_key(record: ChannelRecord) -> tuple[int, int, str, str]:
    return (
        record.cycle,
        DETECTOR_ORDER.get(record.detector, 99),
        record.detector,
        record.marker,
    )


def assign_channel_indices(records: list[ChannelRecord]) -> list[ChannelRecord]:
    included = [record for record in records if record.include_in_ome]
    included_paths = {record.path: i for i, record in enumerate(sorted(included, key=sort_key))}
    updated = []
    for record in sorted(records, key=sort_key):
        updated.append(
            ChannelRecord(
                path=record.path,
                folder=record.folder,
                cycle=record.cycle,
                scan=record.scan,
                round_name=record.round_name,
                detector=record.detector,
                region=record.region,
                well=record.well,
                roi=record.roi,
                marker=record.marker,
                channel_name=record.channel_name,
                include_in_ome=record.include_in_ome,
                use_for_quantification=record.use_for_quantification,
                use_for_nucleus=record.use_for_nucleus,
                use_for_cellsam_boundary=record.use_for_cellsam_boundary,
                is_control=record.is_control,
                channel_index=included_paths.get(record.path),
            )
        )
    return updated


def discover_records(
    input_dir: Path,
    boundary_markers: Iterable[str],
    include_control_channels: bool = False,
    dapi_selection: str = "first-last",
) -> list[ChannelRecord]:
    used_names: set[str] = set()
    background_names: set[str] = set()
    records: list[ChannelRecord] = []

    parsed_entries: list[tuple[Path, dict[str, str]]] = []
    for path in candidate_tiff_paths(input_dir):
        match = FILENAME_RE.match(path.name)
        if not match:
            print(f"WARNING: skipping unrecognized TIFF name: {path}")
            continue
        parsed_entries.append((path, match.groupdict()))

    dapi_entries = sorted(
        [
            (path, parts)
            for path, parts in parsed_entries
            if parts["round"] == "S" and parts["marker"].lower() == "dapi"
        ],
        key=lambda item: (int(item[1]["cycle"]), int(item[1]["scan"]), item[0].parent.name, item[0].name),
    )
    selected_dapi_paths = select_dapi_paths(dapi_entries, dapi_selection)

    for path, parts in parsed_entries:
        cycle = int(parts["cycle"])
        scan = int(parts["scan"])
        round_name = parts["round"]
        detector = parts["detector"]
        marker = parts["marker"]
        is_staining_round = round_name == "S"
        control = is_control_marker(marker, cycle)
        is_dapi = marker.lower() == "dapi"
        is_real_marker = is_staining_round and not control and not is_dapi
        include_dapi = is_dapi and path in selected_dapi_paths
        include_in_ome = is_staining_round and (include_dapi or is_real_marker or include_control_channels)
        nucleus = include_in_ome and is_dapi
        boundary = include_in_ome and default_boundary_flag(marker, detector, boundary_markers)
        if is_staining_round:
            channel_name = make_channel_name(cycle, marker, detector, used_names)
        else:
            bg_base = f"B_C{cycle:03d}_{sanitize_name(marker) or sanitize_name(detector)}"
            channel_name = bg_base
            suffix = 2
            while channel_name in background_names:
                channel_name = f"{bg_base}_{suffix}"
                suffix += 1
            background_names.add(channel_name)
        records.append(
            ChannelRecord(
                path=path,
                folder=path.parent.name,
                cycle=cycle,
                scan=scan,
                round_name=round_name,
                detector=detector,
                region=parts["region"],
                well=parts["well"],
                roi=parts["roi"],
                marker=marker,
                channel_name=channel_name,
                include_in_ome=include_in_ome,
                use_for_quantification=include_in_ome and not control,
                use_for_nucleus=nucleus,
                use_for_cellsam_boundary=boundary,
                is_control=control,
            )
        )
    if not records:
        raise FileNotFoundError(f"No MACSima TIFFs were discovered under {input_dir}")
    return assign_channel_indices(records)


def select_dapi_paths(
    dapi_entries: list[tuple[Path, dict[str, str]]],
    dapi_selection: str,
) -> set[Path]:
    if not dapi_entries:
        return set()
    if dapi_selection == "all":
        return {path for path, _ in dapi_entries}
    if dapi_selection == "first":
        return {dapi_entries[0][0]}
    if dapi_selection == "last":
        return {dapi_entries[-1][0]}
    if dapi_selection == "first-last":
        return {dapi_entries[0][0], dapi_entries[-1][0]}
    raise ValueError(f"Unsupported DAPI selection: {dapi_selection}")


def read_manifest(path: Path) -> list[ChannelRecord]:
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        missing = sorted(set(MANIFEST_COLUMNS) - set(reader.fieldnames or []))
        if missing:
            raise ValueError(f"Manifest is missing columns {missing}: {path}")
        records = [ChannelRecord.from_manifest_row(row) for row in reader]
    return assign_channel_indices(records)


def write_manifest(records: list[ChannelRecord], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=MANIFEST_COLUMNS)
        writer.writeheader()
        for record in sorted(records, key=sort_key):
            writer.writerow(record.as_manifest_row())


def get_image_info(path: Path) -> dict[str, object]:
    with tifffile.TiffFile(path) as tif:
        series = tif.series[0]
        if series.axes != "YX":
            raise ValueError(f"Expected YX single-channel TIFF, got {series.axes!r}: {path}")
        pixel_size_um = None
        ome_xml = tif.ome_metadata
        if ome_xml:
            root = ET.fromstring(ome_xml)
            pixels = root.find(".//ome:Pixels", OME_NS)
            if pixels is not None:
                value = pixels.attrib.get("PhysicalSizeX")
                unit = pixels.attrib.get("PhysicalSizeXUnit", "")
                if value is not None:
                    pixel_size_um = convert_pixel_size_to_um(float(value), unit)
        return {"shape": tuple(series.shape), "dtype": np.dtype(series.dtype), "pixel_size_um": pixel_size_um}


def convert_pixel_size_to_um(value: float, unit: str) -> float:
    normalized = unit.replace("\u00b5", "u").lower()
    if normalized in {"um", "micrometer", "micrometre", "micron", "microns"}:
        return value
    if normalized in {"nm", "nanometer", "nanometre"}:
        return value / 1000.0
    if normalized in {"mm", "millimeter", "millimetre"}:
        return value * 1000.0
    return value


def validate_image_set(records: list[ChannelRecord], pixel_size_override: float | None) -> dict[str, object]:
    included = [record for record in records if record.include_in_ome]
    if not included:
        raise ValueError("No channels are marked include_in_ome=TRUE in the manifest.")

    first_info = get_image_info(included[0].path)
    shape = first_info["shape"]
    dtype = first_info["dtype"]
    pixel_size_um = pixel_size_override or first_info["pixel_size_um"]

    for record in included[1:]:
        info = get_image_info(record.path)
        if info["shape"] != shape:
            raise ValueError(f"Shape mismatch: expected {shape}, got {info['shape']} for {record.path}")
        if info["dtype"] != dtype:
            raise ValueError(f"Dtype mismatch: expected {dtype}, got {info['dtype']} for {record.path}")

    if pixel_size_um is None:
        print("WARNING: pixel size was not found in metadata; recording 1.0 um/pixel.")
        pixel_size_um = 1.0

    return {"shape": shape, "dtype": dtype, "pixel_size_um": float(pixel_size_um)}


def open_plane_memmap(path: Path) -> np.ndarray:
    with tifffile.TiffFile(path) as tif:
        return tif.pages[0].asarray(out="memmap")


def compute_num_levels(height: int, width: int, tile_size: int) -> int:
    if tile_size <= 0 or tile_size % 16 != 0:
        raise ValueError("--tile-size must be a positive multiple of 16.")
    longest = max(height, width)
    return max(int(math.ceil(math.log2(longest / tile_size))) + 1, 1)


def iter_stacked_tiles(
    records: list[ChannelRecord],
    height: int,
    width: int,
    factor: int,
    tile_size: int,
    dtype: np.dtype,
):
    out_height = int(math.ceil(height / factor))
    out_width = int(math.ceil(width / factor))
    for record in records:
        print(f"    channel {record.channel_index + 1}: {record.channel_name}")
        plane = open_plane_memmap(record.path)
        for y0 in range(0, out_height, tile_size):
            y1 = min(y0 + tile_size, out_height)
            for x0 in range(0, out_width, tile_size):
                x1 = min(x0 + tile_size, out_width)
                if factor == 1:
                    tile = plane[y0:y1, x0:x1]
                else:
                    src_y0 = y0 * factor
                    src_y1 = min(y1 * factor, height)
                    src_x0 = x0 * factor
                    src_x1 = min(x1 * factor, width)
                    region = np.asarray(plane[src_y0:src_y1, src_x0:src_x1])
                    tile = resize_local_mean(
                        region,
                        output_shape=(y1 - y0, x1 - x0),
                        preserve_range=True,
                    )
                    tile = np.rint(tile).astype(dtype, copy=False)
                yield tile
        del plane


def write_pyramidal_ome(
    records: list[ChannelRecord],
    output_path: Path,
    shape: tuple[int, int],
    dtype: np.dtype,
    pixel_size_um: float,
    tile_size: int,
    overwrite: bool,
) -> None:
    ensure_can_write_file(output_path, overwrite)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    included = sorted([record for record in records if record.include_in_ome], key=lambda r: r.channel_index or 0)
    height, width = shape
    num_levels = compute_num_levels(height, width, tile_size)
    factors = [2**level for level in range(num_levels)]
    channel_names = [record.channel_name for record in included]

    print(f"Writing combined pyramidal OME-TIFF: {output_path}")
    print(f"  channels: {len(included)}")
    print(f"  base shape: {height} x {width}")
    print(f"  pyramid levels: {num_levels}")

    metadata = {
        "axes": "CYX",
        "PhysicalSizeX": pixel_size_um,
        "PhysicalSizeXUnit": "\u00b5m",
        "PhysicalSizeY": pixel_size_um,
        "PhysicalSizeYUnit": "\u00b5m",
        "Channel": {"Name": channel_names},
    }

    temp_fd, temp_name = tempfile.mkstemp(
        dir=output_path.parent,
        prefix=f".{output_path.name}.",
        suffix=".tmp.ome.tif",
    )
    os.close(temp_fd)
    temp_path = Path(temp_name)
    temp_path.unlink()

    try:
        with tifffile.TiffWriter(temp_path, ome=True, bigtiff=True) as writer:
            for level, factor in enumerate(factors):
                out_height = int(math.ceil(height / factor))
                out_width = int(math.ceil(width / factor))
                print(f"  level {level}: {out_height} x {out_width}")
                writer.write(
                    data=iter_stacked_tiles(included, height, width, factor, tile_size, dtype),
                    shape=(len(included), out_height, out_width),
                    dtype=dtype,
                    photometric="minisblack",
                    tile=(tile_size, tile_size),
                    compression="adobe_deflate",
                    predictor=True,
                    subifds=num_levels - 1 if level == 0 else None,
                    subfiletype=1 if level > 0 else 0,
                    metadata=metadata if level == 0 else None,
                )
        validate_pyramidal_ome(temp_path, len(included), shape, num_levels)
        temp_path.replace(output_path)
    except Exception:
        if temp_path.exists():
            temp_path.unlink()
        raise


def validate_pyramidal_ome(
    path: Path,
    expected_channels: int,
    expected_shape_yx: tuple[int, int],
    expected_levels: int,
) -> None:
    with tifffile.TiffFile(path) as tif:
        if not tif.is_ome:
            raise ValueError(f"Validation failed: file is not recognized as OME-TIFF: {path}")
        if not tif.series:
            raise ValueError(f"Validation failed: no image series found: {path}")
        series = tif.series[0]
        if series.axes != "CYX":
            raise ValueError(f"Validation failed: expected axes CYX, got {series.axes!r}: {path}")
        expected_shape = (expected_channels, *expected_shape_yx)
        if tuple(series.shape) != expected_shape:
            raise ValueError(
                f"Validation failed: expected shape {expected_shape}, got {series.shape}: {path}"
            )
        if len(series.levels) != expected_levels:
            raise ValueError(
                f"Validation failed: expected {expected_levels} pyramid levels, "
                f"got {len(series.levels)}: {path}"
            )
        if expected_levels > 1:
            for page_index, page in enumerate(tif.pages[:expected_channels]):
                subifds = tuple(page.subifds or ())
                if len(subifds) != expected_levels - 1 or any(offset == 0 for offset in subifds):
                    raise ValueError(
                        "Validation failed: missing or empty SubIFD pyramid offsets "
                        f"on channel page {page_index}: {path}"
                    )
    print(f"  validated pyramidal OME-TIFF: {path}")


def compute_percentiles(plane: np.ndarray, low: float, high: float, stride: int) -> tuple[float, float]:
    sample = np.asarray(plane[::stride, ::stride], dtype=np.float32)
    lo, hi = np.percentile(sample, [low, high])
    if not np.isfinite(lo) or not np.isfinite(hi):
        raise ValueError("Non-finite percentile value encountered.")
    if hi <= lo:
        hi = lo + 1.0
    return float(lo), float(hi)


def normalize_block_to_uint16(block: np.ndarray, lo: float, hi: float) -> np.ndarray:
    scaled = (block.astype(np.float32, copy=False) - lo) / (hi - lo)
    np.clip(scaled, 0.0, 1.0, out=scaled)
    scaled *= UINT16_MAX
    return scaled.astype(np.uint16)


def max_normalized_composite(
    records: list[ChannelRecord],
    out_plane: np.memmap,
    low: float,
    high: float,
    stride: int,
    block_height: int,
) -> list[dict[str, object]]:
    out_plane[:, :] = 0
    stats: list[dict[str, object]] = []
    height, width = out_plane.shape
    for record in records:
        print(f"    adding {record.channel_name}")
        plane = open_plane_memmap(record.path)
        lo, hi = compute_percentiles(plane, low, high, stride)
        stats.append(
            {
                "channel_name": record.channel_name,
                "marker": record.marker,
                "path": str(record.path),
                "low": lo,
                "high": hi,
            }
        )
        for y0 in range(0, height, block_height):
            y1 = min(y0 + block_height, height)
            normalized = normalize_block_to_uint16(plane[y0:y1, :width], lo, hi)
            np.maximum(out_plane[y0:y1, :], normalized, out=out_plane[y0:y1, :])
        del plane
    return stats


def write_ome_tiff(path: Path, data: np.ndarray, pixel_size_um: float, channel_names: list[str]) -> None:
    tifffile.imwrite(
        path,
        data,
        bigtiff=True,
        metadata={
            "axes": "CYX",
            "PhysicalSizeX": pixel_size_um,
            "PhysicalSizeXUnit": "\u00b5m",
            "PhysicalSizeY": pixel_size_um,
            "PhysicalSizeYUnit": "\u00b5m",
            "Channel": {"Name": channel_names},
        },
        compression=None,
    )


def compute_tile_starts(length: int, tile_size: int, overlap: int) -> list[int]:
    if tile_size <= 0:
        raise ValueError("CellSAM tile size must be positive.")
    if overlap < 0 or overlap >= tile_size:
        raise ValueError("CellSAM tile overlap must be >= 0 and smaller than tile size.")
    step = tile_size - overlap
    starts = list(range(0, length, step))
    if not starts:
        return [0]
    if starts[-1] + tile_size < length:
        starts.append(max(length - tile_size, 0))
    return sorted(set(starts))


def write_cellsam_tiles(
    full_data: np.memmap,
    tiles_dir: Path,
    sample_name: str,
    tile_size: int,
    tile_overlap: int,
    pixel_size_um: float,
) -> list[dict[str, object]]:
    tiles_dir.mkdir(parents=True, exist_ok=True)
    _, height, width = full_data.shape
    y_starts = compute_tile_starts(height, tile_size, tile_overlap)
    x_starts = compute_tile_starts(width, tile_size, tile_overlap)
    channel_names = ["blank", "nucleus_dapi_max_normalized", "boundary_composite_max_normalized"]
    tiles = []
    for y0 in y_starts:
        for x0 in x_starts:
            y1 = min(y0 + tile_size, height)
            x1 = min(x0 + tile_size, width)
            tile_path = tiles_dir / (
                f"{sample_name}_cellsam_y{y0:05d}_x{x0:05d}_h{y1 - y0:04d}_w{x1 - x0:04d}.ome.tif"
            )
            write_ome_tiff(tile_path, full_data[:, y0:y1, x0:x1], pixel_size_um, channel_names)
            tiles.append(
                {
                    "path": str(tile_path),
                    "y_start": y0,
                    "y_end": y1,
                    "x_start": x0,
                    "x_end": x1,
                }
            )
    return tiles


def write_cellsam_input(
    records: list[ChannelRecord],
    output_path: Path,
    tiles_dir: Path,
    manifest_path: Path,
    preview_path: Path,
    sample_name: str,
    shape: tuple[int, int],
    pixel_size_um: float,
    args: argparse.Namespace,
) -> None:
    ensure_new_path(output_path, args.overwrite)
    if args.write_cellsam_tiles:
        ensure_new_path(tiles_dir, args.overwrite, is_dir=True)
    elif args.overwrite and tiles_dir.exists():
        print(f"Removing stale CellSAM tiles directory: {tiles_dir}")
        remove_tree_robust(tiles_dir)
    ensure_new_path(manifest_path, args.overwrite)

    nucleus_records = sorted([record for record in records if record.use_for_nucleus], key=sort_key)
    boundary_records = sorted([record for record in records if record.use_for_cellsam_boundary], key=sort_key)
    if not nucleus_records:
        raise ValueError("No channels are marked use_for_nucleus=TRUE in the manifest.")
    if not boundary_records:
        raise ValueError("No channels are marked use_for_cellsam_boundary=TRUE in the manifest.")

    height, width = shape
    output_path.parent.mkdir(parents=True, exist_ok=True)
    channel_names = ["blank", "nucleus_dapi_max_normalized", "boundary_composite_max_normalized"]

    print(f"Writing CellSAM input: {output_path}")
    print(f"  nucleus channels: {', '.join(record.channel_name for record in nucleus_records)}")
    print(f"  boundary channels: {', '.join(record.channel_name for record in boundary_records)}")

    with tempfile.TemporaryDirectory(dir=output_path.parent, prefix=f"{sample_name}_cellsam_tmp_") as temp_dir:
        memmap_path = Path(temp_dir) / f"{sample_name}_cellsam_input.uint16.memmap"
        output_memmap = np.memmap(memmap_path, mode="w+", dtype=np.uint16, shape=(3, height, width))
        output_memmap[:, :, :] = 0

        print("  building DAPI nucleus composite")
        nucleus_stats = max_normalized_composite(
            nucleus_records,
            output_memmap[1],
            args.low_percentile,
            args.high_percentile,
            args.sample_stride,
            args.block_height,
        )
        print("  building boundary composite")
        boundary_stats = max_normalized_composite(
            boundary_records,
            output_memmap[2],
            args.low_percentile,
            args.high_percentile,
            args.sample_stride,
            args.block_height,
        )

        write_ome_tiff(output_path, output_memmap, pixel_size_um, channel_names)
        write_cellsam_memmap_preview(output_memmap, preview_path, args.preview_size)
        if args.write_cellsam_tiles:
            print(f"  writing CellSAM tiles: {tiles_dir}")
            tiles = write_cellsam_tiles(
                output_memmap,
                tiles_dir,
                sample_name,
                args.cellsam_tile_size,
                args.cellsam_tile_overlap,
                pixel_size_um,
            )
        else:
            tiles = []
        del output_memmap

    payload = {
        "sample_name": sample_name,
        "cellsam_input": str(output_path),
        "cellsam_tiles_dir": str(tiles_dir) if args.write_cellsam_tiles else None,
        "output_channel_names": channel_names,
        "shape_yx": [height, width],
        "pixel_size_um": pixel_size_um,
        "nucleus_channels": [record.as_manifest_row() for record in nucleus_records],
        "boundary_channels": [record.as_manifest_row() for record in boundary_records],
        "normalization": {
            "method": "per-channel percentile clipping to uint16, then pixelwise max composite",
            "low_percentile": args.low_percentile,
            "high_percentile": args.high_percentile,
            "sample_stride": args.sample_stride,
            "block_height": args.block_height,
        },
        "nucleus_stats": nucleus_stats,
        "boundary_stats": boundary_stats,
        "tile_count": len(tiles),
        "tiles": tiles,
    }
    with manifest_path.open("w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2)


def write_registration_qc(records: list[ChannelRecord], output_path: Path, stride: int) -> None:
    dapi_records = sorted(
        [record for record in records if record.round_name == "S" and record.marker.lower() == "dapi"],
        key=sort_key,
    )
    if len(dapi_records) < 2:
        print("Registration QC skipped: fewer than two DAPI staining channels.")
        return

    rows = []
    reference = None
    print(f"Writing registration QC: {output_path}")
    for record in dapi_records:
        plane = open_plane_memmap(record.path)
        arr = np.asarray(plane[::stride, ::stride], dtype=np.float32)
        lo, hi = np.percentile(arr, [1, 99.5])
        arr = np.clip((arr - lo) / max(hi - lo, 1.0), 0, 1)
        arr -= arr.mean()
        if reference is None:
            reference = arr
            shift_y = 0.0
            shift_x = 0.0
            error = 0.0
            is_reference = True
        else:
            shift, error, _ = phase_cross_correlation(reference, arr, upsample_factor=10, normalization=None)
            shift_y = float(shift[0] * stride)
            shift_x = float(shift[1] * stride)
            is_reference = False
        rows.append(
            {
                "cycle": record.cycle,
                "folder": record.folder,
                "channel_name": record.channel_name,
                "source_path": str(record.path),
                "shift_y_pixels_to_reference": f"{shift_y:.3f}",
                "shift_x_pixels_to_reference": f"{shift_x:.3f}",
                "phase_correlation_error": f"{float(error):.6f}",
                "reference": format_bool(is_reference),
            }
        )
        del plane

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def normalize_for_preview(tile: np.ndarray) -> np.ndarray:
    lo, hi = np.percentile(tile, [1, 99.8])
    if hi <= lo:
        hi = lo + 1.0
    arr = (tile.astype(np.float32) - lo) / (hi - lo)
    return np.clip(arr, 0, 1)


def write_selection_preview(records: list[ChannelRecord], output_path: Path, shape: tuple[int, int], crop_size: int) -> None:
    dapi = sorted([record for record in records if record.use_for_nucleus], key=sort_key)
    boundary = sorted([record for record in records if record.use_for_cellsam_boundary], key=sort_key)
    if not dapi or not boundary:
        return

    height, width = shape
    half = crop_size // 2
    yc, xc = height // 2, width // 2
    y0, y1 = max(0, yc - half), min(height, yc + half)
    x0, x1 = max(0, xc - half), min(width, xc + half)

    dapi_img = open_plane_memmap(dapi[0].path)[y0:y1, x0:x1]
    boundary_imgs = []
    for record in boundary:
        boundary_imgs.append(open_plane_memmap(record.path)[y0:y1, x0:x1])
    boundary_max = np.maximum.reduce([normalize_for_preview(img) for img in boundary_imgs])
    dapi_norm = normalize_for_preview(dapi_img)
    rgb = np.zeros((*dapi_norm.shape, 3), dtype=np.float32)
    rgb[..., 2] = dapi_norm
    rgb[..., 1] = boundary_max
    rgb[..., 0] = 0.35 * boundary_max

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(8, 8), dpi=150)
    ax.imshow(rgb)
    ax.set_title("Center crop: DAPI blue, boundary composite green/orange")
    ax.axis("off")
    fig.tight_layout()
    fig.savefig(output_path)
    plt.close(fig)


def write_cellsam_memmap_preview(full_data: np.memmap, output_path: Path, crop_size: int) -> None:
    _, height, width = full_data.shape
    half = crop_size // 2
    yc, xc = height // 2, width // 2
    y0, y1 = max(0, yc - half), min(height, yc + half)
    x0, x1 = max(0, xc - half), min(width, xc + half)

    dapi_norm = normalize_for_preview(np.asarray(full_data[1, y0:y1, x0:x1]))
    boundary_norm = normalize_for_preview(np.asarray(full_data[2, y0:y1, x0:x1]))
    rgb = np.zeros((*dapi_norm.shape, 3), dtype=np.float32)
    rgb[..., 2] = dapi_norm
    rgb[..., 1] = boundary_norm
    rgb[..., 0] = 0.35 * boundary_norm

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(8, 8), dpi=150)
    ax.imshow(rgb)
    ax.set_title("Center crop from exported CellSAM input")
    ax.axis("off")
    fig.tight_layout()
    fig.savefig(output_path)
    plt.close(fig)


def write_run_summary(path: Path, payload: dict[str, object]) -> None:
    with path.open("w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2)


def main() -> None:
    args = parse_args()
    input_dir = args.input_dir.resolve()
    output_dir = (args.output_dir or input_dir / "processed").resolve()
    sample_name = args.sample_name or input_dir.name
    manifest_path = (args.manifest or output_dir / f"{sample_name}_channel_manifest.csv").resolve()
    boundary_markers = args.boundary_marker or list(DEFAULT_BOUNDARY_MARKERS)

    output_dir.mkdir(parents=True, exist_ok=True)

    if manifest_path.exists() and not args.overwrite_manifest:
        print(f"Using existing manifest: {manifest_path}")
        records = read_manifest(manifest_path)
    else:
        print(f"Discovering MACSima TIFFs under: {input_dir}")
        records = discover_records(
            input_dir,
            boundary_markers,
            args.include_control_channels,
            args.dapi_selection,
        )
        write_manifest(records, manifest_path)
        print(f"Wrote editable channel manifest: {manifest_path}")

    image_info = validate_image_set(records, args.pixel_size_um)
    shape = image_info["shape"]
    dtype = image_info["dtype"]
    pixel_size_um = image_info["pixel_size_um"]

    registration_qc_path = output_dir / f"{sample_name}_registration_qc.csv"
    if not args.skip_registration_qc:
        write_registration_qc(records, registration_qc_path, args.sample_stride)

    preview_path = output_dir / "qc_previews" / f"{sample_name}_cellsam_input_center_preview.png"
    if args.manifest_only or args.skip_cellsam:
        write_selection_preview(records, preview_path, shape, args.preview_size)

    combined_ome_path = output_dir / f"{sample_name}_combined.ome.tif"
    cellsam_input_path = output_dir / f"{sample_name}_cellsam_input.ome.tif"
    cellsam_tiles_dir = output_dir / f"{sample_name}_cellsam_tiles_{args.cellsam_tile_size}"
    cellsam_manifest_path = output_dir / f"{sample_name}_cellsam_input_manifest.json"

    if args.manifest_only:
        print("Stopping after manifest/QC because --manifest-only was used.")
    else:
        if not args.skip_ome:
            write_pyramidal_ome(
                records,
                combined_ome_path,
                shape,
                dtype,
                pixel_size_um,
                args.tile_size,
                args.overwrite,
            )
        if not args.skip_cellsam:
            write_cellsam_input(
                records,
                cellsam_input_path,
                cellsam_tiles_dir,
                cellsam_manifest_path,
                preview_path,
                sample_name,
                shape,
                pixel_size_um,
                args,
            )

    summary_path = output_dir / f"{sample_name}_prepare_summary.json"
    included = [record for record in records if record.include_in_ome]
    write_run_summary(
        summary_path,
        {
            "sample_name": sample_name,
            "input_dir": str(input_dir),
            "output_dir": str(output_dir),
            "manifest": str(manifest_path),
            "registration_qc": str(registration_qc_path) if not args.skip_registration_qc else None,
            "preview": str(preview_path),
            "combined_ome": str(combined_ome_path) if not args.skip_ome and not args.manifest_only else None,
            "cellsam_input": str(cellsam_input_path) if not args.skip_cellsam and not args.manifest_only else None,
            "cellsam_manifest": str(cellsam_manifest_path) if not args.skip_cellsam and not args.manifest_only else None,
            "shape_yx": list(shape),
            "dtype": str(dtype),
            "pixel_size_um": pixel_size_um,
            "dapi_selection": args.dapi_selection,
            "discovered_tiffs": len(records),
            "included_ome_channels": len(included),
            "nucleus_channels": [record.channel_name for record in records if record.use_for_nucleus],
            "boundary_channels": [record.channel_name for record in records if record.use_for_cellsam_boundary],
        },
    )
    print()
    print("Done.")
    print(f"Manifest: {manifest_path}")
    print(f"Summary: {summary_path}")
    if not args.manifest_only:
        if not args.skip_ome:
            print(f"Combined OME-TIFF: {combined_ome_path}")
        if not args.skip_cellsam:
            print(f"CellSAM input: {cellsam_input_path}")
            if args.write_cellsam_tiles:
                print(f"CellSAM tiles: {cellsam_tiles_dir}")


if __name__ == "__main__":
    main()
