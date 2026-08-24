#!/usr/bin/env python3
"""Compute compact CRC paper immune density from fresh tested-region masks.

The only denominator used here is the paper tested region:
`tissue_grid_keep_mask_level & ~lymph_region_mask_level`. Epithelial/neoplastic
regions are saved by the region pipeline for QC only and are not used to skip
samples or define this metric.
"""

from __future__ import annotations

import argparse
import gc
import json
from datetime import UTC, datetime
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from paper_crc_region_core import (
    add_basic_til_type_flags,
    compute_mask_area_mm2,
    read_crc_mss_msi_metadata,
    save_bool_mask,
)
from paper_merge_hovernext_cell_types import merge_hovernext_sample


SCRIPT_DIR = Path(__file__).resolve().parent
REPOSITORY_ROOT = SCRIPT_DIR.parents[1]
DEFAULT_RUN_ROOT = REPOSITORY_ROOT / "results" / "immune_density"
DEFAULT_REGION_OUTPUT_ROOT = DEFAULT_RUN_ROOT / "per_sample" / "region_pipeline"
DEFAULT_DOWNLOADED_ROOT = REPOSITORY_ROOT / "data" / "raw" / "immune_density_samples"
DEFAULT_HOVERNEXT_MERGED_ROOT = DEFAULT_RUN_ROOT / "work" / "hovernext_merged_tmp"
DEFAULT_OUTPUT_ROOT = DEFAULT_RUN_ROOT / "per_sample" / "paper_immune_density"
DEFAULT_METADATA_XLSX = REPOSITORY_ROOT / "data" / "raw" / "immune_density" / "combined_metadata_CRC_AA.xlsx"

PAPER_TIL_SCOPE = "non_ln_mask_grid_tissue"
PAPER_REGION_LABEL = "grid tissue after lymph-node-like aggregate exclusion"
PAPER_TESTED_MASK_NPY = "paper_tested_region_grid_minus_ln.npy"
PAPER_TESTED_MASK_PNG = "paper_tested_region_grid_minus_ln.png"
EXISTING_TESTED_MASK_NPY = "keep_non_ln_mask_grid_tissue_level.npy"
EXISTING_INCLUDE_COL = "include_non_ln_mask_grid_tissue"
TISSUE_GRID_MASK_NPY = "tissue_grid_keep_mask_level.npy"
LYMPH_REGION_MASK_NPY = "lymph_region_mask_level.npy"

CELLVIT_SOURCE = "cellvit_pannuke"
HOVERNEXT_SOURCE = "hovernext_lizard_large"
HOVERNEXT_TYPE_COL = "hovernext_cell_type"
HOVERNEXT_LYMPHOCYTE_TYPE = "lymphocyte"


def json_ready(value: Any) -> Any:
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, dict):
        return {str(k): json_ready(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_ready(v) for v in value]
    if isinstance(value, np.generic):
        return value.item()
    return value


def write_json(path: Path, data: Mapping[str, Any]) -> None:
    path = path.expanduser()
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(json_ready(dict(data)), indent=2, sort_keys=True))


def read_sample_id_file(path: Path) -> List[str]:
    return [
        line.strip()
        for line in path.expanduser().read_text().splitlines()
        if line.strip() and not line.strip().startswith("#")
    ]


def unique_preserve_order(values: Iterable[Any]) -> List[str]:
    seen = set()
    out: List[str] = []
    for value in values:
        text = str(value).strip()
        if text and text not in seen:
            seen.add(text)
            out.append(text)
    return out


def discover_sample_ids(region_output_root: Path) -> List[str]:
    root = region_output_root.expanduser()
    if not root.exists():
        return []
    return sorted(
        p.name
        for p in root.iterdir()
        if p.is_dir() and (p / "region_mask_metadata.json").exists()
    )


def resolve_sample_ids(args: argparse.Namespace) -> List[str]:
    sample_ids: List[str] = []
    if args.sample_id_file is not None:
        sample_ids.extend(read_sample_id_file(args.sample_id_file))
    sample_ids.extend(args.sample_ids)
    if not sample_ids:
        sample_ids = discover_sample_ids(args.region_output_root)
    sample_ids = unique_preserve_order(sample_ids)
    if not sample_ids:
        raise RuntimeError("No sample IDs provided or discovered.")
    return sample_ids


def load_region_metadata(region_sample_dir: Path) -> Dict[str, Any]:
    path = region_sample_dir / "region_mask_metadata.json"
    if not path.exists():
        raise FileNotFoundError(f"Missing region metadata: {path}")
    with path.open("r") as handle:
        return json.load(handle)


def get_merged_hovernext_csv(
    sample_id: str,
    downloaded_root: Path,
    hovernext_merged_root: Path,
    hovernext_subdir: str,
    force_merge: bool = False,
    check_overlap: bool = False,
) -> Path:
    """Return a merged HoVer-NeXt cell table, creating it from raw TSVs if needed."""

    merged_csv = hovernext_merged_root.expanduser() / str(sample_id) / f"{sample_id}_hovernext_merged_cells.csv"
    if force_merge or not merged_csv.exists():
        metadata = merge_hovernext_sample(
            sample_id=str(sample_id),
            input_root=downloaded_root.expanduser(),
            hovernext_subdir=hovernext_subdir,
            output_root=hovernext_merged_root.expanduser(),
            check_overlap=check_overlap,
        )
        return Path(metadata["merged_cells_csv"])
    return merged_csv


def add_hovernext_til_flags(cells: pd.DataFrame) -> pd.DataFrame:
    """Mark HoVer-NeXt lymphocytes as the paper immune-cell class."""

    if HOVERNEXT_TYPE_COL not in cells.columns:
        raise ValueError(f"Missing required HoVer-NeXt type column: {HOVERNEXT_TYPE_COL}")
    out = cells.copy()
    type_s = out[HOVERNEXT_TYPE_COL].fillna("NA").astype(str)
    out["til_is_lymphocyte"] = type_s.eq(HOVERNEXT_LYMPHOCYTE_TYPE)
    out["til_is_immune"] = out["til_is_lymphocyte"]
    return out


def safe_divide(num: float, den: float) -> float:
    if den is None or pd.isna(den) or float(den) == 0.0:
        return np.nan
    return float(num) / float(den)


def sample_bool_mask_round(mask: np.ndarray, x: pd.Series, y: pd.Series, downsample: float) -> np.ndarray:
    """Sample a mask at CellViT++ centroid coordinates using the historical round rule."""
    x_float = pd.to_numeric(x, errors="coerce").to_numpy(dtype=float)
    y_float = pd.to_numeric(y, errors="coerce").to_numpy(dtype=float)
    finite = np.isfinite(x_float) & np.isfinite(y_float)
    x_level = np.zeros(len(x_float), dtype=np.int64)
    y_level = np.zeros(len(y_float), dtype=np.int64)
    x_level[finite] = np.rint(x_float[finite] / float(downsample)).astype(np.int64)
    y_level[finite] = np.rint(y_float[finite] / float(downsample)).astype(np.int64)
    valid = finite & (x_level >= 0) & (y_level >= 0) & (y_level < mask.shape[0]) & (x_level < mask.shape[1])
    out = np.zeros(len(x_float), dtype=bool)
    if valid.any():
        out[valid] = mask.astype(bool)[y_level[valid], x_level[valid]]
    return out


def sample_bool_mask_floor(mask: np.ndarray, x: pd.Series, y: pd.Series, downsample: float) -> np.ndarray:
    """Sample a mask at HoVer-NeXt coordinates using the historical floor rule."""
    x_float = pd.to_numeric(x, errors="coerce").to_numpy(dtype=float)
    y_float = pd.to_numeric(y, errors="coerce").to_numpy(dtype=float)
    finite = np.isfinite(x_float) & np.isfinite(y_float)
    x_level = np.zeros(len(x_float), dtype=np.int64)
    y_level = np.zeros(len(y_float), dtype=np.int64)
    x_level[finite] = np.floor(x_float[finite] / float(downsample)).astype(np.int64)
    y_level[finite] = np.floor(y_float[finite] / float(downsample)).astype(np.int64)
    valid = finite & (x_level >= 0) & (y_level >= 0) & (y_level < mask.shape[0]) & (x_level < mask.shape[1])
    out = np.zeros(len(x_float), dtype=bool)
    if valid.any():
        out[valid] = mask.astype(bool)[y_level[valid], x_level[valid]]
    return out


def save_paper_tested_region_mask(region_sample_dir: Path, downsample: float, mpp: float) -> Dict[str, Any]:
    """Save `tissue_grid & ~lymph_region` under paper-facing mask names.

    The function also carries forward the epi/neo QC area summary from the
    region metadata, or recomputes it from masks if older metadata lacks the
    summary. The epi/neo value is reported for post-aggregate QC selection only.
    """
    tissue_path = region_sample_dir / TISSUE_GRID_MASK_NPY
    lymph_path = region_sample_dir / LYMPH_REGION_MASK_NPY
    if not tissue_path.exists():
        raise FileNotFoundError(f"Missing tissue grid mask: {tissue_path}")
    if not lymph_path.exists():
        raise FileNotFoundError(f"Missing lymph-region mask: {lymph_path}")

    tissue = np.load(tissue_path).astype(bool)
    lymph = np.load(lymph_path).astype(bool)
    if tissue.shape != lymph.shape:
        raise ValueError(f"Tissue and lymph masks have different shapes: {tissue.shape} vs {lymph.shape}")

    tested = tissue & ~lymph
    paper_npy = region_sample_dir / PAPER_TESTED_MASK_NPY
    paper_png = region_sample_dir / PAPER_TESTED_MASK_PNG
    save_bool_mask(tested, npy_path=paper_npy, png_path=paper_png)

    existing_path = region_sample_dir / EXISTING_TESTED_MASK_NPY
    existing_equal: Any = pd.NA
    existing_mismatch_pixels: Any = pd.NA
    if existing_path.exists():
        existing = np.load(existing_path).astype(bool)
        existing_equal = bool(np.array_equal(tested, existing))
        existing_mismatch_pixels = int(np.count_nonzero(tested != existing))

    metadata_info: Dict[str, Any] = {}
    metadata_path = region_sample_dir / "region_mask_metadata.json"
    if metadata_path.exists():
        metadata = load_region_metadata(region_sample_dir)
        saved_masks = metadata.get("saved_masks", {}) or {}
        qc_paths = metadata.get("qc_paths", {}) or {}
        epi_summary = metadata.get("epi_neo_qc_area_summary", {}) or {}
        paper_epi_keys = [
            "epi_neo_qc_area_method",
            "epi_neo_tested_region_mask_pixels",
            "epi_neo_tested_region_area_mm2",
            "tissue_grid_mask_pixels",
            "tissue_grid_area_mm2",
            "epi_neo_tested_to_grid_area_fraction",
        ]
        metadata_info = {
            "epi_neo_region_mask_npy": saved_masks.get("epi_neo_region_keep_mask_level_npy"),
            "qc_tested_region_overlay": qc_paths.get("tested_region_overlay"),
            "qc_epi_neo_region_overlay": qc_paths.get("epi_neo_region_overlay"),
        }
        metadata_info.update({key: epi_summary[key] for key in paper_epi_keys if key in epi_summary})

    epi_path = region_sample_dir / "epi_neo_region_keep_mask_level.npy"
    if epi_path.exists() and "epi_neo_tested_to_grid_area_fraction" not in metadata_info:
        epi = np.load(epi_path).astype(bool)
        if epi.shape != tissue.shape:
            raise ValueError(f"Epi/neo QC mask has shape {epi.shape}, expected {tissue.shape}: {epi_path}")
        epi_tested = epi & tested
        tissue_area = compute_mask_area_mm2(tissue, downsample=downsample, mpp=mpp)
        epi_tested_area = compute_mask_area_mm2(epi_tested, downsample=downsample, mpp=mpp)
        metadata_info.update({
            "epi_neo_region_mask_npy": str(epi_path),
            "epi_neo_qc_area_method": "area(epi_neo_region_keep_mask_level & keep_non_ln_mask_grid_tissue_level) / area(tissue_grid_keep_mask_level)",
            "epi_neo_tested_region_mask_pixels": int(epi_tested_area["mask_pixels"]),
            "epi_neo_tested_region_area_mm2": float(epi_tested_area["area_mm2"]),
            "tissue_grid_mask_pixels": int(tissue_area["mask_pixels"]),
            "tissue_grid_area_mm2": float(tissue_area["area_mm2"]),
            "epi_neo_tested_to_grid_area_fraction": safe_divide(epi_tested_area["area_mm2"], tissue_area["area_mm2"]),
        })

    return {
        "tested_region_mask_npy": str(paper_npy),
        "tested_region_mask_png": str(paper_png),
        "tested_region_definition": "tissue_grid_keep_mask_level & ~lymph_region_mask_level",
        "tissue_mask_npy": str(tissue_path),
        "ln_mask_npy": str(lymph_path),
        "existing_tested_region_mask_npy": str(existing_path) if existing_path.exists() else None,
        "tested_region_mask_equal_existing": existing_equal,
        "tested_region_mask_existing_mismatch_pixels": existing_mismatch_pixels,
        "tested_region_mask_pixels": int(tested.sum()),
        "tested_region_mask_shape_yx": [int(tested.shape[0]), int(tested.shape[1])],
        **metadata_info,
    }


def load_paper_mask_and_area(region_sample_dir: Path, downsample: float, mpp: float) -> Tuple[np.ndarray, Dict[str, Any]]:
    """Load the saved paper tested-region mask and compute its area from pixels."""

    mask_path = region_sample_dir / PAPER_TESTED_MASK_NPY
    if not mask_path.exists():
        raise FileNotFoundError(f"Missing saved paper tested-region mask: {mask_path}")
    mask = np.load(mask_path).astype(bool)
    return mask, compute_mask_area_mm2(mask, downsample=downsample, mpp=mpp)


def base_success_row(
    sample_id: str,
    til_source: str,
    immune_definition: str,
    region_sample_dir: Path,
    mask_info: Mapping[str, Any],
    mask_area: Mapping[str, Any],
    n_immune: int,
    include_assignment_method: str,
    source_cells_csv: Path,
    mpp: float,
) -> Dict[str, Any]:
    """Assemble the compact success row shared by both TIL sources."""

    area_mm2 = float(mask_area["area_mm2"])
    return {
        "sample_id": str(sample_id),
        "til_source": til_source,
        "til_scope": PAPER_TIL_SCOPE,
        "region_label": PAPER_REGION_LABEL,
        "immune_density_per_mm2": safe_divide(n_immune, area_mm2),
        "n_immune": int(n_immune),
        "area_mm2": area_mm2,
        "mask_pixels": int(mask_area["mask_pixels"]),
        "mask_downsample": float(mask_area["mask_downsample"]),
        "mask_pixel_size_um": float(mask_area["mask_pixel_size_um"]),
        "mask_pixel_area_mm2": float(mask_area["mask_pixel_area_mm2"]),
        "area_method": mask_area["area_method"],
        "mpp": float(mpp),
        "immune_definition": immune_definition,
        "include_assignment_method": include_assignment_method,
        "source_cells_csv": str(source_cells_csv),
        "region_metadata_json": str(region_sample_dir / "region_mask_metadata.json"),
        "status": "success",
        "skip_reason": pd.NA,
        **dict(mask_info),
    }


def compute_cellvit_row(
    sample_id: str,
    region_output_root: Path,
    output_root: Path,
    mpp: float,
    type_prob_min: Optional[float],
) -> Dict[str, Any]:
    """Compute CellViT++ immune density using inflammatory-class cells."""

    region_sample_dir = region_output_root.expanduser() / str(sample_id)
    sample_out = output_root.expanduser() / str(sample_id)
    sample_out.mkdir(parents=True, exist_ok=True)

    metadata = load_region_metadata(region_sample_dir)
    downsample = float(metadata["downsample"])
    mask_info = save_paper_tested_region_mask(region_sample_dir, downsample=downsample, mpp=mpp)
    paper_mask, mask_area = load_paper_mask_and_area(region_sample_dir, downsample=downsample, mpp=mpp)

    cells_csv = region_sample_dir / "cells_with_region_mask_annotations.csv"
    if not cells_csv.exists():
        raise FileNotFoundError(f"Missing CellViT++ annotated cells CSV: {cells_csv}")
    cells = pd.read_csv(cells_csv, low_memory=False)
    if type_prob_min is not None and "type_prob" in cells.columns:
        cells = cells[pd.to_numeric(cells["type_prob"], errors="coerce") >= float(type_prob_min)].copy()
    cells = add_basic_til_type_flags(cells, type_col="type_name_adjusted")

    if EXISTING_INCLUDE_COL in cells.columns:
        include = cells[EXISTING_INCLUDE_COL].fillna(False).astype(bool).to_numpy()
        include_method = f"existing_column:{EXISTING_INCLUDE_COL}"
    else:
        include = sample_bool_mask_round(paper_mask, cells["x"], cells["y"], downsample=downsample)
        include_method = "sample_paper_mask_round"

    n_immune = int(cells.loc[include, "til_is_immune"].sum())
    return base_success_row(
        sample_id=sample_id,
        til_source=CELLVIT_SOURCE,
        immune_definition="cellvit_adjusted_inflammatory",
        region_sample_dir=region_sample_dir,
        mask_info=mask_info,
        mask_area=mask_area,
        n_immune=n_immune,
        include_assignment_method=include_method,
        source_cells_csv=cells_csv,
        mpp=mpp,
    )


def compute_hovernext_row(
    sample_id: str,
    region_output_root: Path,
    downloaded_root: Path,
    hovernext_merged_root: Path,
    output_root: Path,
    hovernext_subdir: str,
    force_merge: bool,
    check_overlap: bool,
    mpp: float,
) -> Dict[str, Any]:
    """Compute HoVer-NeXt immune density using lymphocyte-class cells."""

    region_sample_dir = region_output_root.expanduser() / str(sample_id)
    sample_out = output_root.expanduser() / str(sample_id)
    sample_out.mkdir(parents=True, exist_ok=True)

    metadata = load_region_metadata(region_sample_dir)
    downsample = float(metadata["downsample"])
    mask_info = save_paper_tested_region_mask(region_sample_dir, downsample=downsample, mpp=mpp)
    paper_mask, mask_area = load_paper_mask_and_area(region_sample_dir, downsample=downsample, mpp=mpp)

    cells_csv = get_merged_hovernext_csv(
        sample_id=str(sample_id),
        downloaded_root=downloaded_root.expanduser(),
        hovernext_merged_root=hovernext_merged_root.expanduser(),
        hovernext_subdir=hovernext_subdir,
        force_merge=force_merge,
        check_overlap=check_overlap,
    )
    cells = pd.read_csv(cells_csv, low_memory=False)
    cells = add_hovernext_til_flags(cells)

    if EXISTING_INCLUDE_COL in cells.columns:
        include = cells[EXISTING_INCLUDE_COL].fillna(False).astype(bool).to_numpy()
        include_method = f"existing_column:{EXISTING_INCLUDE_COL}"
    else:
        include = sample_bool_mask_floor(paper_mask, cells["x"], cells["y"], downsample=downsample)
        include_method = "sample_paper_mask_floor"

    n_immune = int(cells.loc[include, "til_is_lymphocyte"].sum())
    return base_success_row(
        sample_id=sample_id,
        til_source=HOVERNEXT_SOURCE,
        immune_definition="hovernext_lizard_large_lymphocyte",
        region_sample_dir=region_sample_dir,
        mask_info=mask_info,
        mask_area=mask_area,
        n_immune=n_immune,
        include_assignment_method=include_method,
        source_cells_csv=Path(cells_csv),
        mpp=mpp,
    )


def failure_row(
    sample_id: str,
    til_source: str,
    status: str,
    error: str,
    skip_reason: Optional[str] = None,
    extra: Optional[Mapping[str, Any]] = None,
) -> Dict[str, Any]:
    row: Dict[str, Any] = {
        "sample_id": str(sample_id),
        "til_source": til_source,
        "til_scope": PAPER_TIL_SCOPE,
        "region_label": PAPER_REGION_LABEL,
        "immune_density_per_mm2": np.nan,
        "n_immune": pd.NA,
        "area_mm2": np.nan,
        "mask_pixels": pd.NA,
        "mask_downsample": np.nan,
        "mpp": np.nan,
        "immune_definition": pd.NA,
        "status": status,
        "skip_reason": skip_reason,
        "error": error,
    }
    if extra:
        row.update(dict(extra))
    return row


def compute_batch(args: argparse.Namespace, sample_ids: Sequence[str]) -> pd.DataFrame:
    """Compute compact per-sample rows and append metadata needed for pairing."""

    rows: List[Dict[str, Any]] = []
    sources = [args.source] if args.source != "both" else ["cellvit", "hovernext"]
    for sample_id in sample_ids:
        sample_rows: List[Dict[str, Any]] = []
        for source in sources:
            til_source = CELLVIT_SOURCE if source == "cellvit" else HOVERNEXT_SOURCE
            try:
                if source == "cellvit":
                    row = compute_cellvit_row(
                        sample_id=sample_id,
                        region_output_root=args.region_output_root,
                        output_root=args.output_root,
                        mpp=args.mpp,
                        type_prob_min=args.type_prob_min,
                    )
                else:
                    row = compute_hovernext_row(
                        sample_id=sample_id,
                        region_output_root=args.region_output_root,
                        downloaded_root=args.downloaded_root,
                        hovernext_merged_root=args.hovernext_merged_root,
                        output_root=args.output_root,
                        hovernext_subdir=args.hovernext_subdir,
                        force_merge=args.force_merge,
                        check_overlap=args.check_overlap,
                        mpp=args.mpp,
                    )
            except Exception as exc:
                row = failure_row(
                    sample_id=sample_id,
                    til_source=til_source,
                    status="failed",
                    error=str(exc),
                )
            sample_rows.append(row)
            rows.append(row)
            gc.collect()

        sample_out = args.output_root.expanduser() / str(sample_id)
        sample_out.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(sample_rows).to_csv(sample_out / f"{sample_id}_paper_immune_density.csv", index=False)

    out = pd.DataFrame(rows)
    if args.metadata_xlsx is not None and not args.no_metadata:
        metadata_xlsx = args.metadata_xlsx.expanduser()
        if metadata_xlsx.exists():
            meta = read_crc_mss_msi_metadata(metadata_xlsx)
            keep_cols = [
                c
                for c in ["image_id", "PatientId", "MSI_status", "tissue_status", "msi_tissue_group"]
                if c in meta.columns
            ]
            out = out.merge(meta[keep_cols].drop_duplicates(subset=["image_id"]), left_on="sample_id", right_on="image_id", how="left")
    return out


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Compute compact paper-only CRC immune-density metrics.")
    parser.add_argument("sample_ids", nargs="*", help="Sample IDs. Defaults to all region-output sample directories.")
    parser.add_argument("--sample-id-file", type=Path, default=None, help="Text file with one sample ID per line.")
    parser.add_argument("--source", choices=["cellvit", "hovernext", "both"], default="both", help="Metric source to compute.")
    parser.add_argument("--region-output-root", type=Path, default=DEFAULT_REGION_OUTPUT_ROOT)
    parser.add_argument("--downloaded-root", type=Path, default=DEFAULT_DOWNLOADED_ROOT)
    parser.add_argument("--hovernext-merged-root", type=Path, default=DEFAULT_HOVERNEXT_MERGED_ROOT)
    parser.add_argument("--output-root", type=Path, default=DEFAULT_OUTPUT_ROOT)
    parser.add_argument("--metadata-xlsx", type=Path, default=DEFAULT_METADATA_XLSX)
    parser.add_argument("--no-metadata", action="store_true")
    parser.add_argument("--save-csv", type=Path, default=None, help="Aggregate output CSV.")
    parser.add_argument("--params-json", type=Path, default=None)
    parser.add_argument("--mpp", type=float, default=0.25)
    parser.add_argument("--type-prob-min", type=float, default=None, help="Optional extra CellViT++ type_prob filter. Default: none.")
    parser.add_argument("--hovernext-subdir", default="hovernext_lizard_large")
    parser.add_argument("--force-merge", action="store_true")
    parser.add_argument("--check-overlap", action="store_true")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    args.region_output_root = args.region_output_root.expanduser()
    args.downloaded_root = args.downloaded_root.expanduser()
    args.hovernext_merged_root = args.hovernext_merged_root.expanduser()
    args.output_root = args.output_root.expanduser()
    args.output_root.mkdir(parents=True, exist_ok=True)

    sample_ids = resolve_sample_ids(args)
    out = compute_batch(args, sample_ids)
    save_csv = args.save_csv.expanduser() if args.save_csv else args.output_root / "paper_immune_density.csv"
    save_csv.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(save_csv, index=False)

    params_json = args.params_json.expanduser() if args.params_json else save_csv.with_name(f"{save_csv.stem}_run_parameters.json")
    status_counts = {str(k): int(v) for k, v in out["status"].value_counts(dropna=False).items()} if "status" in out else {}
    write_json(params_json, {
        "script": str(Path(__file__).resolve()),
        "run_finished_at_utc": datetime.now(UTC).isoformat(),
        "sample_ids": list(sample_ids),
        "n_samples": len(sample_ids),
        "source": args.source,
        "region_output_root": args.region_output_root,
        "downloaded_root": args.downloaded_root,
        "hovernext_merged_root": args.hovernext_merged_root,
        "output_root": args.output_root,
        "save_csv": save_csv,
        "metadata_xlsx": None if args.no_metadata else args.metadata_xlsx,
        "mpp": args.mpp,
        "type_prob_min": args.type_prob_min,
        "paper_til_scope": PAPER_TIL_SCOPE,
        "paper_tested_region_definition": "tissue_grid_keep_mask_level & ~lymph_region_mask_level",
        "epi_neo_region_usage": "QC only; not used as denominator or skip criterion",
        "status_counts": status_counts,
        "n_rows": int(len(out)),
    })
    print(f"Saved paper immune-density CSV: {save_csv}")
    print(f"Saved run parameters: {params_json}")
    print(f"Rows: {len(out)} | statuses: {status_counts}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
