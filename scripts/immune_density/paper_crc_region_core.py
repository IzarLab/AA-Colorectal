#!/usr/bin/env python3
"""Focused CRC paper region-mask helpers.

This module is intentionally limited to the paper immune-density workflow:
CellViT++ cell parsing, metadata normalization, lymph-node-like immune aggregate
masking, mask.jpg tissue-grid masking, tested-region mask generation, and small
area/type helpers used by the metric script.
"""

from __future__ import annotations

import ast
import json
import math
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, Iterable, Mapping, Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from sklearn.cluster import DBSCAN
from sklearn.neighbors import NearestNeighbors

try:
    from PIL import Image
except Exception:  # pragma: no cover
    Image = None

try:
    import openslide
except Exception:  # pragma: no cover
    openslide = None

try:
    from skimage.draw import disk as draw_disk
    from skimage.measure import label as sk_label
    from skimage.morphology import (
        binary_closing,
        binary_dilation,
        disk as morph_disk,
        remove_small_holes,
        remove_small_objects,
    )
except Exception:  # pragma: no cover
    draw_disk = None
    sk_label = None
    binary_closing = None
    binary_dilation = None
    morph_disk = None
    remove_small_holes = None
    remove_small_objects = None

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except Exception:  # pragma: no cover
    plt = None


TYPE_MAP_BASE = {
    0: "Background",
    1: "Neoplastic",
    2: "Inflammatory",
    3: "Connective",
    4: "Dead",
    5: "Epithelial",
}


@dataclass
class LymphMaskParams:
    """Parameters for lymph-node-like immune aggregate exclusion.

    The exclusion mask is deliberately conservative: DBSCAN first proposes
    dense immune clusters, then KNN context and core-density filters keep only
    aggregates that look lymph-node-like rather than ordinary infiltrating TILs.
    """

    mpp: float = 0.25
    dbscan_eps_um: float = 45.0
    dbscan_min_samples: int = 30
    knn_k: int = 20
    min_immune_cells_for_ln: int = 150
    lymph_node_cluster_metric_col: str = "median_frac_knn_not_immune_not_connective"
    lymph_node_cluster_thres: float = 0.15
    cluster_core_area_grid_res_px: int = 100
    cluster_core_density_metric_col: str = "immune_density_per_mm2"
    cluster_core_density_thres: Optional[float] = 8000.0
    cell_disk_radius_level_px: int = 3
    mask_dilation_radius_px: int = 2
    mask_closing_radius_px: int = 5
    mask_min_object_size_px: int = 200
    mask_hole_area_threshold_px: int = 500


@dataclass
class EpiNeoQCParams:
    """Parameters for the epithelial/neoplastic-rich QC region.

    This region is not a denominator for the final immune-density metric. It is
    saved for visual QC and for the post-aggregate 15% sample-selection rule.
    """

    mpp: float = 0.25
    grow_radius_px: int = 300
    grid_res_px: int = 50
    min_region_cells: int = 50
    target_type_codes: Tuple[int, ...] = (1, 5)
    type_prob_min: Optional[float] = None
    use_adjusted_type_for_region: bool = True


class TooFewCellVitCellsError(RuntimeError):
    """Raised when CellViT++ output is too sparse for stable analysis."""

    def __init__(
        self,
        sample_id: str,
        n_cells_after_type_prob_filter: int,
        min_cellvit_cells: int,
        n_cells_before_type_prob_filter: int,
        n_cells_removed_by_type_prob_filter: int,
        type_prob_min: Optional[float],
        cells_json: Union[str, Path],
    ) -> None:
        self.failure_fields = {
            "sample_id": sample_id,
            "failure_reason": "too_few_cellvit_cells",
            "n_cells_before_type_prob_filter": int(n_cells_before_type_prob_filter),
            "n_cells_after_type_prob_filter": int(n_cells_after_type_prob_filter),
            "n_cells_removed_by_type_prob_filter": int(n_cells_removed_by_type_prob_filter),
            "min_cellvit_cells": int(min_cellvit_cells),
            "type_prob_min": type_prob_min,
            "cells_json": str(cells_json),
        }
        super().__init__(
            f"Too few CellViT++ cells after type_prob filtering: "
            f"{n_cells_after_type_prob_filter} < {min_cellvit_cells}."
        )


def normalize_crc_image_id(value: Any) -> str:
    text = str(value).strip()
    if text.endswith(".0"):
        text = text[:-2]
    return text


def normalize_t_or_n(value: Any) -> Any:
    if pd.isna(value):
        return pd.NA
    text = str(value).strip().upper()
    if text in {"T", "TUMOR", "TUMOUR", "CANCER"}:
        return "Tumor"
    if text in {"N", "NORMAL", "NORM"}:
        return "Normal"
    return pd.NA


def make_crc_msi_tissue_group(msi_status: Any, tissue_status: Any) -> Any:
    if pd.isna(msi_status) or pd.isna(tissue_status):
        return pd.NA
    msi = str(msi_status).strip().upper()
    tissue = str(tissue_status).strip()
    if msi not in {"MSS", "MSI"} or tissue not in {"Tumor", "Normal"}:
        return pd.NA
    return f"{msi} {tissue}"


def read_crc_mss_msi_metadata(
    metadata_xlsx: Union[str, Path],
    mss_sheet: str = "MSS",
    msi_sheet: str = "MSI",
    image_id_col: str = "image_id",
    t_or_n_col: str = "T_or_N",
    patient_col: str = "PatientId",
    keep_extra_cols: bool = True,
) -> pd.DataFrame:
    """Read CRC metadata from MSS/MSI Excel sheets into one clean table."""
    metadata_xlsx = Path(metadata_xlsx)
    frames = []
    for sheet_name, msi_status in [(mss_sheet, "MSS"), (msi_sheet, "MSI")]:
        df = pd.read_excel(metadata_xlsx, sheet_name=sheet_name)
        missing = [c for c in [image_id_col, t_or_n_col, patient_col] if c not in df.columns]
        if missing:
            raise ValueError(f"Sheet {sheet_name!r} is missing required columns: {missing}")
        out = df.copy() if keep_extra_cols else df[[image_id_col, t_or_n_col, patient_col]].copy()
        out["image_id_raw"] = out[image_id_col].astype(str).str.strip()
        out["image_id"] = out[image_id_col].map(normalize_crc_image_id)
        out["T_or_N_raw"] = out[t_or_n_col]
        out["tissue_status"] = out[t_or_n_col].map(normalize_t_or_n)
        out["PatientId"] = out[patient_col]
        out["MSI_status"] = msi_status
        out["msi_tissue_group"] = [
            make_crc_msi_tissue_group(msi, tissue)
            for msi, tissue in zip(out["MSI_status"], out["tissue_status"])
        ]
        frames.append(out)
    return pd.concat(frames, ignore_index=True)


def get_sample_info_from_metadata_xlsx(sample_id: str, metadata_xlsx: Union[str, Path]) -> Dict[str, Any]:
    sample_norm = normalize_crc_image_id(sample_id)
    info: Dict[str, Any] = {
        "sample_id_input": sample_id,
        "sample_id_canonical": sample_norm,
        "metadata_found": False,
        "metadata_source": str(metadata_xlsx),
        "metadata_sheet": None,
        "T_or_N": None,
        "MSI_status": None,
    }
    metadata_xlsx = Path(metadata_xlsx)
    if not metadata_xlsx.exists():
        info["metadata_note"] = f"metadata_xlsx_missing:{metadata_xlsx}"
        return info
    meta = read_crc_mss_msi_metadata(metadata_xlsx)
    hit = meta.loc[meta["image_id"].astype(str).eq(sample_norm)].copy()
    if hit.empty:
        info["metadata_note"] = "sample_not_found_in_metadata"
        return info
    row = hit.iloc[0].to_dict()
    info.update(row)
    info["metadata_found"] = True
    info["metadata_sheet"] = row.get("MSI_status")
    info["T_or_N"] = row.get("T_or_N_raw")
    return info


def _parse_centroid(value: Any) -> Tuple[float, float]:
    if isinstance(value, str):
        value = ast.literal_eval(value)
    if isinstance(value, Mapping):
        return float(value.get("x", value.get(0))), float(value.get("y", value.get(1)))
    return float(value[0]), float(value[1])


def load_cellvit_cells_json(
    cells_json: Union[str, Path],
    type_prob_min: Optional[float] = None,
    filter_low_type_prob: bool = False,
) -> Tuple[pd.DataFrame, Dict[Any, Any]]:
    """Load CellViT++ cells.json and optionally apply the type-probability filter."""
    cells_json = Path(cells_json)
    with cells_json.open("r") as handle:
        raw = json.load(handle)
    type_map = raw.get("type_map", TYPE_MAP_BASE)
    cells_obj = raw.get("cells", raw)
    df = pd.DataFrame(cells_obj).copy()
    before = int(df.shape[0])
    if "cell_id" not in df.columns:
        df["cell_id"] = np.arange(df.shape[0], dtype=int)
    if "centroid" in df.columns:
        xy = df["centroid"].map(_parse_centroid)
        df["x"] = [point[0] for point in xy]
        df["y"] = [point[1] for point in xy]
    elif not {"x", "y"}.issubset(df.columns):
        raise ValueError("cells.json must contain either `centroid` or both `x` and `y` columns")
    if "type" not in df.columns:
        raise ValueError("cells.json must contain a `type` column")
    df["type"] = pd.to_numeric(df["type"], errors="raise").astype(int)
    if "type_prob" not in df.columns:
        df["type_prob"] = np.nan
    df["type_prob"] = pd.to_numeric(df["type_prob"], errors="coerce")
    if type_prob_min is not None and filter_low_type_prob:
        df = df.loc[df["type_prob"] >= float(type_prob_min)].copy()
    after = int(df.shape[0])
    removed = before - after
    df["cellvit_json_n_cells_before_type_prob_filter"] = before
    df["cellvit_json_n_cells_after_type_prob_filter"] = after
    df["cellvit_json_n_cells_removed_by_type_prob_filter"] = removed
    df.attrs["cellvit_json_n_cells_before_type_prob_filter"] = before
    df.attrs["cellvit_json_n_cells_after_type_prob_filter"] = after
    df.attrs["cellvit_json_n_cells_removed_by_type_prob_filter"] = removed
    return df.reset_index(drop=True), type_map


def attach_adjusted_cell_types(
    df: pd.DataFrame,
    sample_info: Optional[Mapping[str, Any]] = None,
    type_map: Optional[Mapping[Any, str]] = None,
) -> pd.DataFrame:
    """Attach raw and adjusted CellViT++ labels used for immune/LN context."""
    out = df.copy()
    mapping = TYPE_MAP_BASE.copy()
    if type_map:
        for key, value in type_map.items():
            try:
                mapping[int(key)] = str(value)
            except Exception:
                pass
    out["type_name_raw"] = out["type"].map(mapping).fillna("Unknown")
    out["type_adjusted"] = out["type"].astype(int)
    out["type_name_adjusted"] = out["type_name_raw"]
    sample_info = dict(sample_info or {})
    tissue_status = sample_info.get("tissue_status")
    t_or_n = sample_info.get("T_or_N")
    normal_sample = str(tissue_status).strip() == "Normal" or str(t_or_n).strip().upper() == "N"
    out["sample_metadata_found"] = bool(sample_info.get("metadata_found", False))
    if normal_sample:
        neo = out["type"].eq(1)
        out.loc[neo, "type_adjusted"] = 5
        out.loc[neo, "type_name_adjusted"] = "Epithelial"
        out["type_label_conversion_status"] = "normal_sample__neoplastic_converted_to_epithelial"
    else:
        out["type_label_conversion_status"] = "labels_not_converted"
    out["is_immune"] = out["type"].eq(2)
    out["is_connective"] = out["type"].eq(3)
    out["is_neoplastic_adjusted"] = out["type_adjusted"].eq(1)
    out["is_epithelial_adjusted"] = out["type_adjusted"].eq(5)
    return out


def add_basic_til_type_flags(df: pd.DataFrame, type_col: str = "type_name_adjusted") -> pd.DataFrame:
    """Add the single CellViT++ immune flag used by the paper metric."""
    if type_col not in df.columns:
        raise ValueError(f"Cannot find type column {type_col!r}")
    out = df.copy()
    type_s = out[type_col].astype(str)
    out["til_is_immune"] = type_s.eq("Inflammatory")
    out["til_is_neoplastic"] = type_s.eq("Neoplastic")
    out["til_is_epithelial"] = type_s.eq("Epithelial")
    out["til_is_neo_epi"] = out["til_is_neoplastic"] | out["til_is_epithelial"]
    return out


def _svs_level_info(svs_path: Union[str, Path], vis_level: int) -> Tuple[float, Tuple[int, int], int]:
    if openslide is None:
        raise ImportError("openslide-python is required to read SVS level metadata")
    slide = openslide.OpenSlide(str(svs_path))
    try:
        if vis_level >= slide.level_count:
            vis_level = slide.level_count - 1
        return float(slide.level_downsamples[vis_level]), tuple(slide.level_dimensions[vis_level]), int(vis_level)
    finally:
        slide.close()


def _get_svs_full_dimensions(svs_path: Union[str, Path]) -> Tuple[int, int]:
    if openslide is None:
        raise ImportError("openslide-python is required to read SVS dimensions")
    slide = openslide.OpenSlide(str(svs_path))
    try:
        return tuple(int(v) for v in slide.dimensions)
    finally:
        slide.close()


def _get_mask_image_dimensions(mask_path: Union[str, Path]) -> Tuple[int, int]:
    if Image is None:
        raise ImportError("Pillow is required to read tissue mask JPEG dimensions")
    with Image.open(mask_path) as img:
        return tuple(int(v) for v in img.size)


def _get_analysis_level_from_mask_image(
    svs_path: Union[str, Path],
    mask_path: Union[str, Path],
) -> Tuple[float, Tuple[int, int]]:
    """Use the saved CellViT++ mask.jpeg resolution as the analysis mask grid."""
    full_w, full_h = _get_svs_full_dimensions(svs_path)
    mask_w, mask_h = _get_mask_image_dimensions(mask_path)
    if mask_w <= 0 or mask_h <= 0:
        raise ValueError(f"Invalid mask image dimensions for {mask_path}: {(mask_w, mask_h)}")
    downsample = float(((full_w / mask_w) + (full_h / mask_h)) / 2.0)
    return downsample, (int(mask_w), int(mask_h))


def _get_safe_analysis_level_info(
    svs_path: Union[str, Path],
    mask_path: Union[str, Path],
    requested_vis_level: int,
    max_level_pixels: int = 80_000_000,
) -> Tuple[float, Tuple[int, int], int, str]:
    """Choose a memory-safe analysis grid, matching the previous CRC run behavior.

    Prefer the requested SVS pyramid level when it exists and is not enormous.
    For single-level SVS files, use the associated thumbnail if present; this is
    the path that allowed the previous full CRC run to process large single-level
    slides such as 05-0034438. Fall back to mask.jpeg dimensions when no safe SVS
    thumbnail is available.
    """
    if openslide is None:
        downsample, vis_dim = _get_analysis_level_from_mask_image(svs_path, mask_path)
        return downsample, vis_dim, int(requested_vis_level), "mask.jpeg_dimensions"

    slide = openslide.OpenSlide(str(svs_path))
    try:
        level = min(int(requested_vis_level), slide.level_count - 1)
        level_dim = tuple(int(v) for v in slide.level_dimensions[level])
        level_pixels = int(level_dim[0]) * int(level_dim[1])
        if level > 0 and level_pixels <= int(max_level_pixels):
            return float(slide.level_downsamples[level]), level_dim, int(level), "svs_level"

        thumb = slide.associated_images.get("thumbnail")
        if thumb is not None:
            thumb_dim = tuple(int(v) for v in thumb.size)
            if thumb_dim[0] > 0 and thumb_dim[1] > 0:
                full_w, full_h = tuple(int(v) for v in slide.dimensions)
                downsample = float(((full_w / thumb_dim[0]) + (full_h / thumb_dim[1])) / 2.0)
                return downsample, thumb_dim, int(requested_vis_level), "svs_associated_thumbnail"
    finally:
        slide.close()

    downsample, vis_dim = _get_analysis_level_from_mask_image(svs_path, mask_path)
    return downsample, vis_dim, int(requested_vis_level), "mask.jpeg_dimensions"


def _load_associated_thumbnail_image(svs_path: Union[str, Path], target_shape: Tuple[int, int]) -> np.ndarray:
    if openslide is None:
        raise ImportError("openslide-python is required to read SVS associated thumbnails")
    slide = openslide.OpenSlide(str(svs_path))
    try:
        thumb = slide.associated_images.get("thumbnail")
        if thumb is None:
            raise FileNotFoundError(f"No associated thumbnail found in {svs_path}")
        arr = np.asarray(thumb.convert("RGB"))
    finally:
        slide.close()
    if arr.shape[:2] != tuple(target_shape):
        if Image is None:
            raise ImportError("Pillow is required to resize QC thumbnails")
        target_h, target_w = int(target_shape[0]), int(target_shape[1])
        arr = np.asarray(Image.fromarray(arr).resize((target_w, target_h), resample=Image.Resampling.BILINEAR))
    return arr


def _load_qc_background_image(
    svs_path: Union[str, Path],
    mask_path: Union[str, Path],
    target_shape: Tuple[int, int],
    analysis_level_source: str,
    vis_level_used: int,
) -> Tuple[np.ndarray, str]:
    if analysis_level_source == "svs_associated_thumbnail":
        return _load_associated_thumbnail_image(svs_path, target_shape), "svs_associated_thumbnail"
    if analysis_level_source == "svs_level":
        image, _downsample, _dim, _level = _read_svs_level_image(svs_path, vis_level_used)
        if image.shape[:2] == tuple(target_shape):
            return image, f"svs_level_{vis_level_used}"
    return _load_rgb_mask_image(mask_path, target_shape=target_shape), "mask.jpeg"


def _load_rgb_mask_image(mask_path: Union[str, Path], target_shape: Optional[Tuple[int, int]] = None) -> np.ndarray:
    if Image is None:
        raise ImportError("Pillow is required to load mask images")
    arr = np.asarray(Image.open(mask_path).convert("RGB"))
    if target_shape is not None and arr.shape[:2] != tuple(target_shape):
        image = Image.fromarray(arr)
        target_h, target_w = int(target_shape[0]), int(target_shape[1])
        arr = np.asarray(image.resize((target_w, target_h), resample=Image.Resampling.NEAREST))
    return arr


def _require_skimage() -> None:
    missing = [
        name for name, value in {
            "skimage.draw.disk": draw_disk,
            "skimage.measure.label": sk_label,
            "skimage.morphology.binary_closing": binary_closing,
            "skimage.morphology.binary_dilation": binary_dilation,
            "skimage.morphology.disk": morph_disk,
            "skimage.morphology.remove_small_holes": remove_small_holes,
            "skimage.morphology.remove_small_objects": remove_small_objects,
        }.items() if value is None
    ]
    if missing:
        raise ImportError("scikit-image is required for mask computation; missing " + ", ".join(missing))


def load_green_grid_tissue_mask_and_labels(
    mask_path: Union[str, Path],
    target_shape: Optional[Tuple[int, int]] = None,
    min_green: int = 16,
    dominance_margin: int = 8,
    line_dilation_radius_px: int = 2,
    line_closing_radius_px: int = 2,
    min_grid_area_px: int = 100,
    min_grid_cell_area_px: int = 20,
    downsample: Optional[float] = None,
    mpp: float = 0.25,
    expected_grid_size_um: float = 240.0,
    max_grid_cell_area_factor: float = 1.8,
    final_grid_gap_closing_radius_px: int = 3,
    final_grid_gap_hole_area_factor: float = 0.25,
) -> Tuple[np.ndarray, np.ndarray, pd.DataFrame]:
    """Build the canonical tissue-grid mask from green grid lines in mask.jpeg."""
    _require_skimage()
    arr = _load_rgb_mask_image(mask_path, target_shape=target_shape)
    r = arr[..., 0].astype(np.int16)
    g = arr[..., 1].astype(np.int16)
    b = arr[..., 2].astype(np.int16)
    grid_line_mask = (
        (g >= int(min_green))
        & (g >= r + int(dominance_margin))
        & (g >= b + int(dominance_margin))
        & (r <= 160)
        & (b <= 160)
    )
    processed_lines = binary_dilation(grid_line_mask, footprint=morph_disk(max(0, line_dilation_radius_px)))
    closed_lines = binary_closing(processed_lines, footprint=morph_disk(max(0, line_closing_radius_px)))
    filled = ndi.binary_fill_holes(closed_lines).astype(bool)
    filled = remove_small_objects(filled, min_size=int(min_grid_area_px)).astype(bool)
    interiors = remove_small_objects((filled & ~closed_lines).astype(bool), min_size=int(min_grid_cell_area_px))
    labels = sk_label(interiors, connectivity=1).astype(np.int32)

    max_grid_cell_area_px = np.nan
    n_removed = 0
    if labels.max() > 0 and downsample and downsample > 0 and mpp > 0:
        expected_side_px = float(expected_grid_size_um) / (float(downsample) * float(mpp))
        max_grid_cell_area_px = (expected_side_px ** 2) * float(max_grid_cell_area_factor)
        ids0, counts0 = np.unique(labels[labels > 0], return_counts=True)
        oversized = ids0[counts0 > max_grid_cell_area_px]
        n_removed = int(oversized.size)
        if oversized.size:
            labels[np.isin(labels, oversized)] = 0

    accepted_interiors = labels > 0
    tissue_grid_mask = (accepted_interiors | grid_line_mask.astype(bool)) if accepted_interiors.any() else grid_line_mask.astype(bool)
    pre_cleanup_pixels = int(tissue_grid_mask.sum())
    if final_grid_gap_closing_radius_px > 0:
        tissue_grid_mask = binary_closing(tissue_grid_mask, footprint=morph_disk(int(final_grid_gap_closing_radius_px))).astype(bool)
    max_final_gap_hole_area_px = np.nan
    if tissue_grid_mask.any() and downsample and downsample > 0 and mpp > 0:
        expected_side_px = float(expected_grid_size_um) / (float(downsample) * float(mpp))
        max_final_gap_hole_area_px = (expected_side_px ** 2) * float(final_grid_gap_hole_area_factor)
        tissue_grid_mask = remove_small_holes(tissue_grid_mask, area_threshold=max(1, int(round(max_final_gap_hole_area_px)))).astype(bool)
    post_cleanup_pixels = int(tissue_grid_mask.sum())

    if labels.max() > 0:
        unlabeled_inside = tissue_grid_mask & (labels == 0)
        if unlabeled_inside.any():
            _, nearest = ndi.distance_transform_edt(labels == 0, return_indices=True)
            nearest_labels = labels[nearest[0], nearest[1]]
            labels[unlabeled_inside] = nearest_labels[unlabeled_inside]
    labels[~tissue_grid_mask] = 0
    ids, counts = np.unique(labels[labels > 0], return_counts=True)
    stats = pd.DataFrame({"tissue_grid_id": ids.astype(int), "n_mask_pixels": counts.astype(int)})
    stats["grid_fill_mask"] = "tissue_grid_keep_mask_level"
    stats["n_grid_components_removed_oversized"] = n_removed
    stats["max_grid_cell_area_px"] = max_grid_cell_area_px
    stats["pre_gap_cleanup_pixels"] = pre_cleanup_pixels
    stats["post_gap_cleanup_pixels"] = post_cleanup_pixels
    return tissue_grid_mask.astype(bool), labels.astype(np.int32), stats


def run_immune_dbscan(df: pd.DataFrame, params: LymphMaskParams) -> pd.DataFrame:
    """Assign DBSCAN labels to immune cells in full-resolution pixel space."""

    out = df.copy()
    out["immune_dbscan_cluster"] = -2
    immune = out.loc[out["is_immune"].astype(bool)].copy()
    if immune.empty:
        return out
    eps_px = float(params.dbscan_eps_um) / float(params.mpp)
    labels = DBSCAN(eps=eps_px, min_samples=int(params.dbscan_min_samples), n_jobs=-1).fit_predict(immune[["x", "y"]].to_numpy())
    out.loc[immune.index, "immune_dbscan_cluster"] = labels
    return out


def summarize_immune_cluster_knn_context(df: pd.DataFrame, k: int) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Summarize each immune cluster's local non-immune/non-connective context."""

    work = df.copy()
    if work.empty:
        return pd.DataFrame(), pd.DataFrame()
    nn = NearestNeighbors(n_neighbors=min(int(k) + 1, work.shape[0]), n_jobs=-1)
    nn.fit(work[["x", "y"]].to_numpy())
    query = work[work["is_immune"].astype(bool) & (work["immune_dbscan_cluster"] >= 0)].copy()
    if query.empty:
        return pd.DataFrame(), pd.DataFrame()
    neighbor_idx = nn.kneighbors(query[["x", "y"]].to_numpy(), return_distance=False)
    rows = []
    for row_i, cell_idx in enumerate(query.index):
        neigh = work.iloc[neighbor_idx[row_i]].copy()
        neigh = neigh.loc[neigh.index != cell_idx].iloc[: int(k)]
        if neigh.empty:
            continue
        rows.append({
            "cell_index": int(cell_idx),
            "immune_dbscan_cluster": int(work.loc[cell_idx, "immune_dbscan_cluster"]),
            "n_neighbors_used": int(neigh.shape[0]),
            "frac_knn_not_immune_not_connective": float(((~neigh["is_immune"].astype(bool)) & (~neigh["is_connective"].astype(bool))).mean()),
            "frac_knn_immune": float(neigh["is_immune"].astype(bool).mean()),
            "frac_knn_connective": float(neigh["is_connective"].astype(bool).mean()),
        })
    cell_summary = pd.DataFrame(rows)
    if cell_summary.empty:
        return pd.DataFrame(), cell_summary
    cluster_summary = cell_summary.groupby("immune_dbscan_cluster", as_index=False).agg(
        n_immune_cells=("cell_index", "size"),
        median_frac_knn_not_immune_not_connective=("frac_knn_not_immune_not_connective", "median"),
        mean_frac_knn_not_immune_not_connective=("frac_knn_not_immune_not_connective", "mean"),
        median_frac_knn_immune=("frac_knn_immune", "median"),
        median_frac_knn_connective=("frac_knn_connective", "median"),
    )
    return cluster_summary.sort_values("n_immune_cells", ascending=False).reset_index(drop=True), cell_summary


def flag_ln_like_clusters(cluster_summary: pd.DataFrame, params: LymphMaskParams) -> pd.DataFrame:
    """Apply size and local-context filters before the density confirmation step."""

    out = cluster_summary.copy()
    if out.empty:
        out["exclude_as_ln_like"] = []
        return out
    metric = params.lymph_node_cluster_metric_col
    if metric not in out.columns:
        raise ValueError(f"LN cluster metric {metric!r} not found in cluster summary")
    out["pass_size_for_ln_like"] = out["n_immune_cells"] >= int(params.min_immune_cells_for_ln)
    out["pass_purity_for_ln_like"] = out[metric] <= float(params.lymph_node_cluster_thres)
    out["exclude_as_ln_like_before_density_filter"] = out["pass_size_for_ln_like"] & out["pass_purity_for_ln_like"]
    return out


def compute_cluster_core_density(df: pd.DataFrame, cluster_summary: pd.DataFrame, params: LymphMaskParams) -> pd.DataFrame:
    """Confirm candidate LN-like clusters using immune density in occupied core bins."""

    if cluster_summary.empty:
        return cluster_summary.copy()
    work = df.copy()
    res = int(params.cluster_core_area_grid_res_px)
    bin_area_mm2 = ((res * float(params.mpp)) / 1000.0) ** 2
    work["_core_xi"] = np.floor(work["x"].to_numpy(dtype=float) / res).astype(int)
    work["_core_yi"] = np.floor(work["y"].to_numpy(dtype=float) / res).astype(int)
    work["_core_bin_key"] = list(zip(work["_core_xi"], work["_core_yi"]))
    rows = []
    for cluster_id in sorted(work.loc[work["is_immune"] & (work["immune_dbscan_cluster"] >= 0), "immune_dbscan_cluster"].astype(int).unique()):
        cluster_immune = work[work["is_immune"] & work["immune_dbscan_cluster"].eq(cluster_id)]
        occupied = set(cluster_immune["_core_bin_key"])
        in_core = work["_core_bin_key"].isin(occupied)
        sub = work.loc[in_core]
        core_area_mm2 = len(occupied) * bin_area_mm2
        n_immune = int(sub["is_immune"].sum())
        rows.append({
            "immune_dbscan_cluster": int(cluster_id),
            "core_area_mm2": float(core_area_mm2),
            "n_cells_in_core_region": int(sub.shape[0]),
            "n_cluster_immune_cells": int(cluster_immune.shape[0]),
            "n_immune_in_core_region": n_immune,
            "immune_density_per_mm2": float(n_immune / core_area_mm2) if core_area_mm2 > 0 else np.nan,
            "cluster_immune_density_per_mm2": float(cluster_immune.shape[0] / core_area_mm2) if core_area_mm2 > 0 else np.nan,
        })
    density = pd.DataFrame(rows)
    out = cluster_summary.merge(density, on="immune_dbscan_cluster", how="left")
    metric = params.cluster_core_density_metric_col
    if metric not in out.columns:
        raise ValueError(f"Cluster-core density metric {metric!r} not found")
    if params.cluster_core_density_thres is None:
        out["pass_cluster_core_density_filter"] = True
    else:
        out["pass_cluster_core_density_filter"] = out[metric] >= float(params.cluster_core_density_thres)
    out["exclude_as_ln_like"] = out["exclude_as_ln_like_before_density_filter"] & out["pass_cluster_core_density_filter"]
    return out


def make_ln_mask_from_clusters(
    df: pd.DataFrame,
    clusters_to_remove: Sequence[int],
    mask_shape: Tuple[int, int],
    downsample: float,
    params: LymphMaskParams,
) -> np.ndarray:
    """Rasterize confirmed LN-like immune clusters onto the analysis mask grid."""

    _require_skimage()
    mask_h, mask_w = int(mask_shape[0]), int(mask_shape[1])
    mask = np.zeros((mask_h, mask_w), dtype=bool)
    clusters = set(int(c) for c in clusters_to_remove)
    sel = df[df["is_immune"].astype(bool) & df["immune_dbscan_cluster"].isin(clusters)].copy()
    if sel.empty:
        return mask
    x_lv = np.rint(sel["x"].to_numpy(dtype=float) / float(downsample)).astype(int)
    y_lv = np.rint(sel["y"].to_numpy(dtype=float) / float(downsample)).astype(int)
    for x, y in zip(x_lv, y_lv):
        if 0 <= x < mask_w and 0 <= y < mask_h:
            rr, cc = draw_disk((y, x), radius=int(params.cell_disk_radius_level_px), shape=mask.shape)
            mask[rr, cc] = True
    mask = binary_dilation(mask, footprint=morph_disk(int(params.mask_dilation_radius_px)))
    mask = binary_closing(mask, footprint=morph_disk(int(params.mask_closing_radius_px)))
    mask = ndi.binary_fill_holes(mask).astype(bool)
    mask = remove_small_objects(mask, min_size=int(params.mask_min_object_size_px)).astype(bool)
    mask = remove_small_holes(mask, area_threshold=int(params.mask_hole_area_threshold_px)).astype(bool)
    return mask


def detect_epi_neo_qc_region(
    df: pd.DataFrame,
    params: EpiNeoQCParams,
    x_col: str = "x",
    y_col: str = "y",
) -> Dict[str, Any]:
    """Build epithelial/neoplastic-rich QC regions on a coarse full-res grid.

    Neoplastic and epithelial CellViT++ cells are expanded by `grow_radius_px`
    and connected components with at least `min_region_cells` target cells are
    retained. The resulting mask is later intersected with the final tested
    region only for the paper QC fraction.
    """
    if sk_label is None:
        raise ImportError("scikit-image is required for epithelial/neoplastic QC region detection")

    work = df.copy()
    type_col = "type_adjusted" if params.use_adjusted_type_for_region and "type_adjusted" in work.columns else "type"
    target_mask = work[type_col].isin(tuple(params.target_type_codes))
    if params.type_prob_min is not None and "type_prob" in work.columns:
        target_mask &= pd.to_numeric(work["type_prob"], errors="coerce") >= float(params.type_prob_min)

    max_x = float(pd.to_numeric(work[x_col], errors="coerce").max()) if not work.empty else 0.0
    max_y = float(pd.to_numeric(work[y_col], errors="coerce").max()) if not work.empty else 0.0
    grid_res = max(1, int(params.grid_res_px))
    nx = int(math.floor(max_x / grid_res) + 2)
    ny = int(math.floor(max_y / grid_res) + 2)
    binary_grid = np.zeros((ny, nx), dtype=bool)

    target = work.loc[target_mask].copy()
    if not target.empty:
        tx = np.clip(np.floor(target[x_col].to_numpy(float) / grid_res).astype(int), 0, nx - 1)
        ty = np.clip(np.floor(target[y_col].to_numpy(float) / grid_res).astype(int), 0, ny - 1)
        binary_grid[ty, tx] = True

    radius_bins = max(1, int(round(float(params.grow_radius_px) / float(grid_res))))
    yy, xx = np.ogrid[-radius_bins : radius_bins + 1, -radius_bins : radius_bins + 1]
    footprint = (xx * xx + yy * yy) <= (radius_bins * radius_bins)
    dilated_grid = ndi.binary_dilation(binary_grid, structure=footprint)
    labeled_grid = sk_label(dilated_grid, connectivity=2)

    if target.empty:
        accepted_ids = np.array([], dtype=int)
        component_stats = pd.DataFrame(columns=[
            "component_id",
            "n_target_cells",
            "n_grid_bins",
            "area_px2",
            "area_mm2",
            "diameter_um",
            "accepted",
        ])
    else:
        target_components = labeled_grid[ty, tx]
        target_components = target_components[target_components > 0]
        counts = pd.Series(target_components).value_counts().sort_index()
        accepted_ids = counts[counts >= int(params.min_region_cells)].index.to_numpy(dtype=int)
        bin_counts = pd.Series(labeled_grid[labeled_grid > 0].ravel()).value_counts().sort_index()
        component_stats = pd.DataFrame({
            "component_id": counts.index.astype(int),
            "n_target_cells": counts.values.astype(int),
        })
        component_stats["n_grid_bins"] = component_stats["component_id"].map(bin_counts).fillna(0).astype(int)
        component_stats["area_px2"] = component_stats["n_grid_bins"] * (grid_res ** 2)
        component_stats["area_mm2"] = component_stats["area_px2"] * (float(params.mpp) / 1000.0) ** 2
        component_stats["diameter_um"] = 2.0 * np.sqrt(component_stats["area_px2"] / np.pi) * float(params.mpp)
        component_stats["accepted"] = component_stats["component_id"].isin(accepted_ids)
        component_stats = component_stats.sort_values("n_target_cells", ascending=False).reset_index(drop=True)

    accepted_grid = np.isin(labeled_grid, accepted_ids)
    all_x = np.clip(np.floor(work[x_col].to_numpy(float) / grid_res).astype(int), 0, nx - 1)
    all_y = np.clip(np.floor(work[y_col].to_numpy(float) / grid_res).astype(int), 0, ny - 1)
    component_id_per_cell = labeled_grid[all_y, all_x]

    out_cells = work.copy()
    out_cells["epi_neo_region_component_id"] = component_id_per_cell.astype(int)
    out_cells["in_epi_neo_region"] = np.isin(component_id_per_cell, accepted_ids).astype(bool)
    out_cells["is_epi_neo_target_cell"] = target_mask.to_numpy(dtype=bool)
    out_cells["epi_neo_region_type_col_used"] = type_col
    out_cells["epi_neo_region_type_prob_min"] = params.type_prob_min

    return {
        "cells": out_cells,
        "binary_grid": binary_grid,
        "dilated_grid": dilated_grid,
        "labeled_grid": labeled_grid,
        "accepted_mask_grid": accepted_grid,
        "accepted_component_ids": accepted_ids.astype(int),
        "component_stats": component_stats,
        "params": asdict(params),
    }


def make_epi_neo_mask_at_vis_level(
    epi_neo_result: Mapping[str, Any],
    level_shape: Tuple[int, int],
    downsample: float,
    grid_res_px: float,
) -> np.ndarray:
    """Project the coarse epi/neo QC grid to the same SVS level as the saved masks."""
    accepted_grid = np.asarray(epi_neo_result["accepted_mask_grid"]).astype(bool)
    h, w = int(level_shape[0]), int(level_shape[1])
    zoom = float(grid_res_px) / float(downsample)
    projected = ndi.zoom(accepted_grid.astype(float), zoom=zoom, order=0) >= 0.5

    out = np.zeros((h, w), dtype=bool)
    hh = min(h, int(projected.shape[0]))
    ww = min(w, int(projected.shape[1]))
    out[:hh, :ww] = projected[:hh, :ww]
    return out


def _sample_bool_mask_at_cells(df: pd.DataFrame, mask: np.ndarray, downsample: float) -> Tuple[np.ndarray, np.ndarray]:
    h, w = mask.shape[:2]
    x = np.rint(df["x"].to_numpy(dtype=float) / float(downsample)).astype(int)
    y = np.rint(df["y"].to_numpy(dtype=float) / float(downsample)).astype(int)
    inside = (x >= 0) & (x < w) & (y >= 0) & (y < h)
    vals = np.zeros(df.shape[0], dtype=bool)
    vals[inside] = mask[y[inside], x[inside]].astype(bool)
    return vals, inside


def assign_cells_from_mask(df: pd.DataFrame, mask: np.ndarray, downsample: float, out_col: str) -> pd.DataFrame:
    out = df.copy()
    vals, inside = _sample_bool_mask_at_cells(out, mask, downsample)
    out[out_col] = vals
    out[out_col + "_assignment_in_bounds"] = inside
    return out


def assign_cells_to_label_mask(df: pd.DataFrame, labels: np.ndarray, downsample: float, out_col: str = "tissue_grid_id") -> pd.DataFrame:
    out = df.copy()
    h, w = labels.shape[:2]
    x = np.rint(out["x"].to_numpy(dtype=float) / float(downsample)).astype(int)
    y = np.rint(out["y"].to_numpy(dtype=float) / float(downsample)).astype(int)
    inside = (x >= 0) & (x < w) & (y >= 0) & (y < h)
    vals = np.zeros(out.shape[0], dtype=np.int64)
    vals[inside] = labels[y[inside], x[inside]].astype(np.int64)
    series = pd.Series(vals, index=out.index, dtype="Int64").mask(lambda s: s.eq(0), pd.NA)
    out[out_col] = series
    out[out_col + "_assignment_in_bounds"] = inside
    return out


def save_bool_mask(mask: np.ndarray, npy_path: Union[str, Path], png_path: Optional[Union[str, Path]] = None) -> str:
    mask_bool = mask.astype(bool)
    npy_path = Path(npy_path)
    npy_path.parent.mkdir(parents=True, exist_ok=True)
    np.save(npy_path, mask_bool)
    if png_path is not None:
        if Image is None:
            raise ImportError("Pillow is required to save PNG masks")
        png_path = Path(png_path)
        png_path.parent.mkdir(parents=True, exist_ok=True)
        Image.fromarray(mask_bool.astype(np.uint8) * 255).save(png_path)
    return str(npy_path)


def save_label_mask(label_mask: np.ndarray, npy_path: Union[str, Path]) -> str:
    npy_path = Path(npy_path)
    npy_path.parent.mkdir(parents=True, exist_ok=True)
    np.save(npy_path, label_mask.astype(np.int32))
    return str(npy_path)


def _safe_fraction(numerator: float, denominator: float) -> float:
    if denominator is None or pd.isna(denominator) or float(denominator) == 0.0:
        return np.nan
    return float(numerator) / float(denominator)


def compute_mask_area_mm2(mask: np.ndarray, downsample: float, mpp: float = 0.25) -> Dict[str, Any]:
    """Compute area directly from saved binary-mask pixels.

    This is the denominator used by the paper metric: mask pixels multiplied by
    `(downsample * mpp)^2`, converted from square microns to square millimeters.
    It intentionally does not estimate area from occupied cell grids.
    """

    mask_bool = mask.astype(bool)
    n_pixels = int(mask_bool.sum())
    mask_pixel_size_um = float(downsample) * float(mpp)
    mask_pixel_area_mm2 = (mask_pixel_size_um / 1000.0) ** 2
    return {
        "area_method": "saved_mask_pixels",
        "mask_pixels": n_pixels,
        "mask_downsample": float(downsample),
        "mask_pixel_size_um": mask_pixel_size_um,
        "mask_pixel_area_mm2": mask_pixel_area_mm2,
        "area_mm2": float(n_pixels * mask_pixel_area_mm2),
    }


def _resolve_required_file(path: Path, description: str) -> Path:
    if not path.exists():
        raise FileNotFoundError(f"Missing {description}: {path}")
    return path


def _find_sample_svs(sample_dir: Path, sample_id: str) -> Path:
    preferred = sample_dir / f"{sample_id}.svs"
    if preferred.exists():
        return preferred
    hits = sorted(sample_dir.glob("*.svs")) + sorted(sample_dir.glob("*.SVS"))
    if not hits:
        raise FileNotFoundError(f"No SVS file found in {sample_dir}")
    return hits[0]


def _read_svs_level_image(svs_path: Union[str, Path], vis_level: int) -> Tuple[np.ndarray, float, Tuple[int, int], int]:
    if openslide is None:
        raise ImportError("openslide-python is required to read SVS QC thumbnails")
    slide = openslide.OpenSlide(str(svs_path))
    try:
        if vis_level >= slide.level_count:
            vis_level = slide.level_count - 1
        vis_dim = tuple(slide.level_dimensions[vis_level])
        downsample = float(slide.level_downsamples[vis_level])
        img = slide.read_region((0, 0), vis_level, vis_dim).convert("RGB")
        return np.asarray(img), downsample, vis_dim, int(vis_level)
    finally:
        slide.close()


def save_relevant_mask_qc(
    image_rgb: np.ndarray,
    tissue_grid_mask: np.ndarray,
    lymph_mask: np.ndarray,
    tested_mask: np.ndarray,
    output_path: Union[str, Path],
    title: str,
) -> str:
    """Save one QC overlay for the masks used by the paper denominator."""
    if plt is None:
        raise ImportError("matplotlib is required to save mask QC overlays")
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    fig, ax = plt.subplots(figsize=(10, 10), dpi=180)
    ax.imshow(image_rgb)
    if tested_mask.any():
        ax.imshow(np.ma.masked_where(~tested_mask.astype(bool), tested_mask), cmap="Blues", alpha=0.18)
        ax.contour(tested_mask.astype(float), levels=[0.5], colors="deepskyblue", linewidths=0.8)
    if tissue_grid_mask.any():
        ax.contour(tissue_grid_mask.astype(float), levels=[0.5], colors="lime", linewidths=0.8)
    if lymph_mask.any():
        ax.imshow(np.ma.masked_where(~lymph_mask.astype(bool), lymph_mask), cmap="Reds", alpha=0.30)
        ax.contour(lymph_mask.astype(float), levels=[0.5], colors="red", linewidths=1.0)
    ax.set_title(title + "\nblue = tested grid tissue after LN exclusion; green = tissue grid; red = LN-like exclusion")
    ax.axis("off")
    fig.savefig(output_path, bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)
    return str(output_path)


def save_epi_neo_qc(
    image_rgb: np.ndarray,
    tissue_grid_mask: np.ndarray,
    epi_neo_mask: np.ndarray,
    output_path: Union[str, Path],
    title: str,
) -> str:
    """Save an epi/neo-rich region QC overlay without using it as the metric denominator."""
    if plt is None:
        raise ImportError("matplotlib is required to save mask QC overlays")
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    fig, ax = plt.subplots(figsize=(10, 10), dpi=180)
    ax.imshow(image_rgb)
    if epi_neo_mask.any():
        rgba = np.zeros((*epi_neo_mask.shape, 4), dtype=float)
        rgba[..., 0] = 1.0
        rgba[..., 1] = 0.85
        rgba[..., 3] = epi_neo_mask.astype(float) * 0.28
        ax.imshow(rgba)
        ax.contour(epi_neo_mask.astype(float), levels=[0.5], colors="gold", linewidths=0.9)
    if tissue_grid_mask.any():
        ax.contour(tissue_grid_mask.astype(float), levels=[0.5], colors="lime", linewidths=0.7)
    ax.set_title(title + "\nyellow = epithelial/neoplastic-rich QC region; green = tissue grid")
    ax.axis("off")
    fig.savefig(output_path, bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)
    return str(output_path)


def run_cellvit_region_pipeline(
    sample_id: str,
    input_dir: Union[str, Path],
    metadata_xlsx: Union[str, Path],
    output_dir: Union[str, Path],
    type_prob_min: float = 0.8,
    min_cellvit_cells: int = 5000,
    vis_level: int = 2,
    save_qc: bool = False,
    validate_mask_columns: bool = False,
    lymph_params: Optional[LymphMaskParams] = None,
    epi_neo_qc_params: Optional[EpiNeoQCParams] = None,
) -> Dict[str, Any]:
    """Compute paper region and QC masks for one sample from raw inputs.

    The final tested mask is `tissue_grid_keep_mask_level & ~lymph_region_mask_level`.
    The epithelial/neoplastic mask is saved for QC and post-aggregate filtering
    only; it is not used as the immune-density denominator.
    """
    del validate_mask_columns  # Publication pipeline keeps only the denominator-mask QC overlay.
    sample_id = normalize_crc_image_id(sample_id)
    input_dir = Path(input_dir)
    sample_dir = _resolve_required_file(input_dir / sample_id, "sample directory")
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    cells_json = _resolve_required_file(sample_dir / "cells.json", "CellViT++ cells.json")
    svs_path = _find_sample_svs(sample_dir, sample_id)
    mask_jpeg = _resolve_required_file(sample_dir / "masks" / "mask.jpeg", "mask.jpeg")
    mask_nogrid_jpeg = _resolve_required_file(sample_dir / "masks" / "mask_nogrid.jpeg", "mask_nogrid.jpeg")

    lymph_params = lymph_params or LymphMaskParams()
    epi_neo_qc_params = epi_neo_qc_params or EpiNeoQCParams(mpp=lymph_params.mpp)
    sample_info = get_sample_info_from_metadata_xlsx(sample_id, metadata_xlsx)
    raw_df, type_map = load_cellvit_cells_json(cells_json, type_prob_min=type_prob_min, filter_low_type_prob=True)
    n_before = int(raw_df.attrs.get("cellvit_json_n_cells_before_type_prob_filter", raw_df.shape[0]))
    n_after = int(raw_df.attrs.get("cellvit_json_n_cells_after_type_prob_filter", raw_df.shape[0]))
    n_removed = int(raw_df.attrs.get("cellvit_json_n_cells_removed_by_type_prob_filter", n_before - n_after))
    if min_cellvit_cells is not None and n_after < int(min_cellvit_cells):
        raise TooFewCellVitCellsError(sample_id, n_after, int(min_cellvit_cells), n_before, n_removed, type_prob_min, cells_json)

    df = attach_adjusted_cell_types(raw_df, sample_info=sample_info, type_map=type_map)
    downsample, vis_dim, vis_level_used, analysis_level_source = _get_safe_analysis_level_info(svs_path, mask_jpeg, int(vis_level))
    mask_shape = (int(vis_dim[1]), int(vis_dim[0]))

    df = run_immune_dbscan(df, lymph_params)
    cluster_summary, immune_knn_cell_summary = summarize_immune_cluster_knn_context(df, k=lymph_params.knn_k)
    cluster_summary = flag_ln_like_clusters(cluster_summary, lymph_params)
    cluster_summary = compute_cluster_core_density(df, cluster_summary, lymph_params)
    ln_clusters = sorted(cluster_summary.loc[cluster_summary.get("exclude_as_ln_like", False).astype(bool), "immune_dbscan_cluster"].astype(int).tolist()) if not cluster_summary.empty else []
    lymph_mask = make_ln_mask_from_clusters(df, ln_clusters, mask_shape, downsample, lymph_params)

    tissue_grid_mask, tissue_grid_labels, tissue_grid_stats = load_green_grid_tissue_mask_and_labels(
        mask_jpeg,
        target_shape=mask_shape,
        downsample=downsample,
        mpp=lymph_params.mpp,
    )
    tested_mask = tissue_grid_mask & ~lymph_mask

    epi_neo_result = detect_epi_neo_qc_region(df, epi_neo_qc_params)
    df = epi_neo_result["cells"]
    df["in_epi_neo_region_region_grid"] = df["in_epi_neo_region"].astype(bool)
    epi_neo_mask = make_epi_neo_mask_at_vis_level(
        epi_neo_result=epi_neo_result,
        level_shape=mask_shape,
        downsample=downsample,
        grid_res_px=epi_neo_qc_params.grid_res_px,
    )

    df = assign_cells_from_mask(df, epi_neo_mask, downsample, out_col="in_epi_neo_region")
    df = assign_cells_from_mask(df, lymph_mask, downsample, out_col="in_ln_region_mask")
    df = assign_cells_from_mask(df, tissue_grid_mask, downsample, out_col="in_mask_grid_tissue")
    df = assign_cells_from_mask(df, tested_mask, downsample, out_col="include_non_ln_mask_grid_tissue")
    df = assign_cells_to_label_mask(df, tissue_grid_labels, downsample, out_col="tissue_grid_id")
    epi_neo_result["cells"] = df

    cells_csv = output_dir / "cells_with_region_mask_annotations.csv"
    df.to_csv(cells_csv, index=False)
    cluster_summary.to_csv(output_dir / "lymph_cluster_summary.csv", index=False)
    immune_knn_cell_summary.to_csv(output_dir / "lymph_immune_knn_cell_summary.csv", index=False)
    tissue_grid_stats.to_csv(output_dir / "tissue_grid_component_stats.csv", index=False)
    epi_neo_result["component_stats"].to_csv(output_dir / "epi_neo_region_component_stats.csv", index=False)

    saved_masks = {
        "lymph_region_mask_level_npy": save_bool_mask(lymph_mask, output_dir / "lymph_region_mask_level.npy", output_dir / "lymph_region_mask_level.png"),
        "tissue_grid_keep_mask_level_npy": save_bool_mask(tissue_grid_mask, output_dir / "tissue_grid_keep_mask_level.npy", output_dir / "tissue_grid_keep_mask_level.png"),
        "keep_non_ln_mask_grid_tissue_level_npy": save_bool_mask(tested_mask, output_dir / "keep_non_ln_mask_grid_tissue_level.npy", output_dir / "keep_non_ln_mask_grid_tissue_level.png"),
        "epi_neo_region_keep_mask_level_npy": save_bool_mask(epi_neo_mask, output_dir / "epi_neo_region_keep_mask_level.npy", output_dir / "epi_neo_region_keep_mask_level.png"),
        "tissue_grid_id_label_mask_level_npy": save_label_mask(tissue_grid_labels, output_dir / "tissue_grid_id_label_mask_level.npy"),
    }

    epi_neo_tested_mask = epi_neo_mask & tested_mask
    tissue_grid_area = compute_mask_area_mm2(tissue_grid_mask, downsample=downsample, mpp=lymph_params.mpp)
    epi_neo_tested_area = compute_mask_area_mm2(epi_neo_tested_mask, downsample=downsample, mpp=lymph_params.mpp)
    epi_neo_qc_area_summary = {
        "epi_neo_qc_area_method": "area(epi_neo_region_keep_mask_level & keep_non_ln_mask_grid_tissue_level) / area(tissue_grid_keep_mask_level)",
        "epi_neo_tested_region_mask_pixels": int(epi_neo_tested_area["mask_pixels"]),
        "epi_neo_tested_region_area_mm2": float(epi_neo_tested_area["area_mm2"]),
        "tissue_grid_mask_pixels": int(tissue_grid_area["mask_pixels"]),
        "tissue_grid_area_mm2": float(tissue_grid_area["area_mm2"]),
        "epi_neo_tested_to_grid_area_fraction": _safe_fraction(epi_neo_tested_area["area_mm2"], tissue_grid_area["area_mm2"]),
    }

    qc_paths: Dict[str, str] = {}
    qc_background_source = None
    if save_qc:
        qc_image, qc_background_source = _load_qc_background_image(
            svs_path=svs_path,
            mask_path=mask_jpeg,
            target_shape=mask_shape,
            analysis_level_source=analysis_level_source,
            vis_level_used=int(vis_level_used),
        )
        qc_paths["tested_region_overlay"] = save_relevant_mask_qc(
            image_rgb=qc_image,
            tissue_grid_mask=tissue_grid_mask,
            lymph_mask=lymph_mask,
            tested_mask=tested_mask,
            output_path=output_dir / "qc_tested_region_grid_minus_ln_overlay.png",
            title=f"{sample_id} paper tested region",
        )
        qc_paths["epi_neo_region_overlay"] = save_epi_neo_qc(
            image_rgb=qc_image,
            tissue_grid_mask=tissue_grid_mask,
            epi_neo_mask=epi_neo_mask,
            output_path=output_dir / "qc_epi_neo_region_overlay.png",
            title=f"{sample_id} epithelial/neoplastic QC region",
        )

    metadata = {
        "sample_id": sample_id,
        "created_at": datetime.now(timezone.utc).isoformat(),
        "input_dir": str(input_dir),
        "sample_dir": str(sample_dir),
        "cells_json": str(cells_json),
        "svs_path": str(svs_path),
        "mask_jpeg": str(mask_jpeg),
        "mask_nogrid_jpeg": str(mask_nogrid_jpeg),
        "metadata_xlsx": str(metadata_xlsx),
        "metadata_found": bool(sample_info.get("metadata_found", False)),
        "type_prob_min": float(type_prob_min),
        "min_cellvit_cells": int(min_cellvit_cells) if min_cellvit_cells is not None else None,
        "vis_level": int(vis_level_used),
        "analysis_level_source": analysis_level_source,
        "qc_background_source": qc_background_source,
        "downsample": float(downsample),
        "vis_dim_wh": [int(vis_dim[0]), int(vis_dim[1])],
        "mask_shape_yx": [int(mask_shape[0]), int(mask_shape[1])],
        "lymph_mask_parameters": asdict(lymph_params),
        "epi_neo_qc_parameters": asdict(epi_neo_qc_params),
        "saved_masks": saved_masks,
        "qc_paths": qc_paths,
        "include_columns": ["include_non_ln_mask_grid_tissue"],
        "qc_columns": ["in_epi_neo_region"],
        "epi_neo_region_component_stats_csv": str(output_dir / "epi_neo_region_component_stats.csv"),
        "epi_neo_qc_area_summary": epi_neo_qc_area_summary,
        "mask_semantics": {
            "tissue_grid_keep_mask_level": "filled tissue grid from mask.jpeg green grid lines",
            "lymph_region_mask_level": "dense lymph-node-like immune aggregates identified by DBSCAN, KNN context, and core-density filtering",
            "keep_non_ln_mask_grid_tissue_level": "tissue_grid_keep_mask_level AND NOT lymph_region_mask_level",
            "epi_neo_region_keep_mask_level": "epithelial/neoplastic-rich QC region projected to the mask.jpeg analysis grid; not used as the immune-density denominator",
            "epi_neo_tested_to_grid_area_fraction": "area(epi_neo_region_keep_mask_level AND keep_non_ln_mask_grid_tissue_level) / area(tissue_grid_keep_mask_level)",
        },
    }
    metadata_json = output_dir / "region_mask_metadata.json"
    metadata_json.write_text(json.dumps(metadata, indent=2))

    summary = {
        "sample_id": sample_id,
        "status": "success",
        "output_dir": str(output_dir),
        "cells_csv": str(cells_csv),
        "metadata_json": str(metadata_json),
        "n_cells_before_type_prob_filter": n_before,
        "n_cells_after_type_prob_filter": n_after,
        "n_cells_removed_by_type_prob_filter": n_removed,
        "n_cells_in_ln_mask": int(df["in_ln_region_mask"].sum()),
        "n_cells_in_mask_grid_tissue": int(df["in_mask_grid_tissue"].sum()),
        "n_include_non_ln_mask_grid_tissue": int(df["include_non_ln_mask_grid_tissue"].sum()),
        "n_cells_in_epi_neo_region": int(df["in_epi_neo_region"].sum()),
        "n_epi_neo_qc_target_cells": int(df["is_epi_neo_target_cell"].sum()),
        "n_epi_neo_qc_components": int(epi_neo_result["component_stats"].shape[0]),
        "epi_neo_tested_to_grid_area_fraction": epi_neo_qc_area_summary["epi_neo_tested_to_grid_area_fraction"],
        "epi_neo_tested_region_area_mm2": epi_neo_qc_area_summary["epi_neo_tested_region_area_mm2"],
        "tissue_grid_area_mm2": epi_neo_qc_area_summary["tissue_grid_area_mm2"],
        "n_tissue_grid_components": int(tissue_grid_stats.shape[0]),
        "n_ln_clusters_total": int(cluster_summary.shape[0]),
        "n_ln_clusters_excluded": int(len(ln_clusters)),
        "analysis_level_source": analysis_level_source,
        "qc_background_source": qc_background_source,
        "downsample": float(downsample),
        "vis_level_used": int(vis_level_used),
        "lymph_mpp": float(lymph_params.mpp),
        "lymph_dbscan_eps_um": float(lymph_params.dbscan_eps_um),
        "lymph_dbscan_min_samples": int(lymph_params.dbscan_min_samples),
        "lymph_knn_k": int(lymph_params.knn_k),
        "lymph_min_immune_cells_for_ln": int(lymph_params.min_immune_cells_for_ln),
        "lymph_node_cluster_thres": float(lymph_params.lymph_node_cluster_thres),
        "lymph_cluster_core_density_thres": None if lymph_params.cluster_core_density_thres is None else float(lymph_params.cluster_core_density_thres),
        "epi_neo_grow_radius_px": int(epi_neo_qc_params.grow_radius_px),
        "epi_neo_grid_res_px": int(epi_neo_qc_params.grid_res_px),
        "epi_neo_min_region_cells": int(epi_neo_qc_params.min_region_cells),
        "grid_fill_mask": "tissue_grid_keep_mask_level",
        "qc_tested_region_overlay": qc_paths.get("tested_region_overlay"),
        "qc_epi_neo_region_overlay": qc_paths.get("epi_neo_region_overlay"),
    }
    return {
        "cells": df,
        "summary": summary,
        "sample_info": sample_info,
        "output_dir": str(output_dir),
        "cells_csv": str(cells_csv),
        "metadata_json": str(metadata_json),
        "masks": {
            "lymph_region_mask_level": lymph_mask,
            "tissue_grid_keep_mask_level": tissue_grid_mask,
            "keep_non_ln_mask_grid_tissue_level": tested_mask,
            "epi_neo_region_keep_mask_level": epi_neo_mask,
        },
        "tissue_grid_labels": tissue_grid_labels,
        "lymph_cluster_summary": cluster_summary,
        "lymph_immune_knn_cell_summary": immune_knn_cell_summary,
        "lymph_clusters_to_remove": ln_clusters,
        "qc_paths": qc_paths,
        "epi_neo_qc_area_summary": epi_neo_qc_area_summary,
        "slide_downsample": downsample,
        "slide_vis_dim": vis_dim,
        "slide_vis_level": vis_level_used,
        "analysis_level_source": analysis_level_source,
    }
