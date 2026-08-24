#!/usr/bin/env python3
"""Compute paper-required region masks from CellViT++ outputs and SVS files.

This is the paper-facing wrapper around the maintained CRC CellViT++ region
pipeline. It starts from raw per-sample inputs:

  downloaded_root/<sample_id>/cells.json
  downloaded_root/<sample_id>/<sample_id>.svs
  downloaded_root/<sample_id>/masks/mask.jpeg
  downloaded_root/<sample_id>/masks/mask_nogrid.jpeg

and writes the tested-region masks consumed by paper_compute_immune_density.py, plus focused QC masks.
"""

from __future__ import annotations

import argparse
import gc
import json
import traceback
from dataclasses import asdict
from datetime import UTC, datetime
from pathlib import Path
from typing import Any, Iterable, List

import pandas as pd


from paper_crc_region_core import EpiNeoQCParams, LymphMaskParams, run_cellvit_region_pipeline


SCRIPT_DIR = Path(__file__).resolve().parent
REPOSITORY_ROOT = SCRIPT_DIR.parents[1]
DEFAULT_RUN_ROOT = REPOSITORY_ROOT / "results" / "immune_density"
DEFAULT_DOWNLOADED_ROOT = REPOSITORY_ROOT / "data" / "raw" / "immune_density_samples"
DEFAULT_REGION_OUTPUT_ROOT = DEFAULT_RUN_ROOT / "per_sample" / "region_pipeline"
DEFAULT_METADATA_XLSX = REPOSITORY_ROOT / "data" / "raw" / "immune_density" / "combined_metadata_CRC_AA.xlsx"

REQUIRED_REGION_OUTPUTS = {
    "region_mask_metadata.json",
    "cells_with_region_mask_annotations.csv",
    "tissue_grid_keep_mask_level.npy",
    "lymph_region_mask_level.npy",
    "keep_non_ln_mask_grid_tissue_level.npy",
    "epi_neo_region_keep_mask_level.npy",
    "epi_neo_region_keep_mask_level.png",
    "epi_neo_region_component_stats.csv",
}


def utc_now() -> str:
    return datetime.now(UTC).isoformat().replace("+00:00", "Z")


def json_ready(value: Any) -> Any:
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, dict):
        return {str(k): json_ready(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_ready(v) for v in value]
    return value


def write_json(path: Path, data: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(json_ready(data), indent=2, sort_keys=True))


def read_sample_file(path: Path) -> List[str]:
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


def resolve_sample_ids(args: argparse.Namespace) -> List[str]:
    sample_ids: List[str] = []
    if args.sample_id_file is not None:
        sample_ids.extend(read_sample_file(args.sample_id_file))
    sample_ids.extend(args.sample_ids)
    sample_ids = unique_preserve_order(sample_ids)
    if not sample_ids:
        raise RuntimeError("Provide at least one sample ID or --sample-id-file.")
    return sample_ids


def region_done(region_output_root: Path, sample_id: str) -> bool:
    sample_dir = region_output_root / str(sample_id)
    return sample_dir.exists() and all((sample_dir / name).exists() for name in REQUIRED_REGION_OUTPUTS)


def compute_one(args: argparse.Namespace, sample_id: str) -> dict[str, Any]:
    started_at = utc_now()
    output_dir = args.region_output_root / str(sample_id)
    if args.reuse_existing and region_done(args.region_output_root, sample_id):
        return {
            "sample_id": str(sample_id),
            "status": "reused_existing",
            "started_at": started_at,
            "finished_at": utc_now(),
            "output_dir": str(output_dir),
            "error": None,
        }

    result = None
    try:
        result = run_cellvit_region_pipeline(
            sample_id=str(sample_id),
            input_dir=args.downloaded_root,
            metadata_xlsx=args.metadata_xlsx,
            output_dir=output_dir,
            type_prob_min=args.type_prob_min,
            min_cellvit_cells=args.min_cellvit_cells,
            vis_level=args.vis_level,
            save_qc=not args.no_qc,
            validate_mask_columns=args.validate_mask_columns,
        )
        summary = dict(result["summary"])
        summary.update({
            "status": "success",
            "started_at": started_at,
            "finished_at": utc_now(),
            "paper_region_mask_stage": "computed_from_cellvit_cells_svs_and_mask_jpeg",
        })
        return summary
    finally:
        try:
            del result
        except Exception:
            pass
        try:
            import matplotlib.pyplot as plt

            plt.close("all")
        except Exception:
            pass
        gc.collect()


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Compute CRC paper region masks from CellViT++ outputs and SVS.")
    parser.add_argument("sample_ids", nargs="*", help="Sample IDs to process.")
    parser.add_argument("--sample-id-file", type=Path, default=None)
    parser.add_argument("--downloaded-root", type=Path, default=DEFAULT_DOWNLOADED_ROOT)
    parser.add_argument("--region-output-root", type=Path, default=DEFAULT_REGION_OUTPUT_ROOT)
    parser.add_argument("--metadata-xlsx", type=Path, default=DEFAULT_METADATA_XLSX)
    parser.add_argument("--type-prob-min", type=float, default=0.8)
    parser.add_argument("--min-cellvit-cells", type=int, default=5000)
    parser.add_argument("--vis-level", type=int, default=2)
    parser.add_argument("--no-qc", action="store_true")
    parser.add_argument("--validate-mask-columns", action="store_true")
    parser.add_argument("--reuse-existing", action="store_true", help="Skip samples whose required region outputs already exist.")
    parser.add_argument("--save-summary-csv", type=Path, default=None)
    parser.add_argument("--summary-json", type=Path, default=None)
    parser.add_argument("--params-json", type=Path, default=None)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    args.downloaded_root = args.downloaded_root.expanduser()
    args.region_output_root = args.region_output_root.expanduser()
    args.metadata_xlsx = args.metadata_xlsx.expanduser()
    args.region_output_root.mkdir(parents=True, exist_ok=True)

    sample_ids = resolve_sample_ids(args)
    rows: list[dict[str, Any]] = []
    failures: list[dict[str, Any]] = []
    for sample_id in sample_ids:
        try:
            row = compute_one(args, sample_id)
        except Exception as exc:
            row = {
                "sample_id": str(sample_id),
                "status": "failed",
                "started_at": utc_now(),
                "finished_at": utc_now(),
                "output_dir": str(args.region_output_root / str(sample_id)),
                "error_type": type(exc).__name__,
                "error": str(exc),
                "traceback": traceback.format_exc(),
            }
            extra_fields = getattr(exc, "failure_fields", None)
            if isinstance(extra_fields, dict):
                row.update(extra_fields)
            failures.append(row)
            print(f"[FAILED] {sample_id}: {exc}", flush=True)
        rows.append(row)

    out = pd.DataFrame(rows)
    summary_csv = args.save_summary_csv.expanduser() if args.save_summary_csv else args.region_output_root / "paper_region_mask_summary.csv"
    summary_csv.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(summary_csv, index=False)

    summary_json = args.summary_json.expanduser() if args.summary_json else summary_csv.with_name(f"{summary_csv.stem}.json")
    write_json(summary_json, {
        "script": str(Path(__file__).resolve()),
        "run_finished_at_utc": datetime.now(UTC).isoformat(),
        "sample_ids": sample_ids,
        "n_samples": len(sample_ids),
        "n_failures": len(failures),
        "status_counts": {str(k): int(v) for k, v in out["status"].value_counts(dropna=False).items()},
        "downloaded_root": args.downloaded_root,
        "region_output_root": args.region_output_root,
        "metadata_xlsx": args.metadata_xlsx,
        "type_prob_min": args.type_prob_min,
        "min_cellvit_cells": args.min_cellvit_cells,
        "vis_level": args.vis_level,
        "lymph_mask_parameters": asdict(LymphMaskParams()),
        "epi_neo_qc_parameters": asdict(EpiNeoQCParams(mpp=LymphMaskParams().mpp)),
        "safe_svs_analysis_level": "requested SVS level when safe; associated thumbnail for large/single-level slides; mask.jpeg dimensions as fallback",
        "region_masks_computed_from": [
            "cells.json",
            "sample SVS",
            "masks/mask.jpeg",
            "masks/mask_nogrid.jpeg",
        ],
        "summary_csv": summary_csv,
    })

    params_json = args.params_json.expanduser() if args.params_json else summary_csv.with_name(f"{summary_csv.stem}_run_parameters.json")
    write_json(params_json, {
        "script": str(Path(__file__).resolve()),
        "sample_ids": sample_ids,
        "downloaded_root": args.downloaded_root,
        "region_output_root": args.region_output_root,
        "metadata_xlsx": args.metadata_xlsx,
        "type_prob_min": args.type_prob_min,
        "min_cellvit_cells": args.min_cellvit_cells,
        "vis_level": args.vis_level,
        "lymph_mask_parameters": asdict(LymphMaskParams()),
        "epi_neo_qc_parameters": asdict(EpiNeoQCParams(mpp=LymphMaskParams().mpp)),
        "safe_svs_analysis_level": "requested SVS level when safe; associated thumbnail for large/single-level slides; mask.jpeg dimensions as fallback",
        "save_qc": not args.no_qc,
        "validate_mask_columns": args.validate_mask_columns,
        "reuse_existing": args.reuse_existing,
    })
    print(f"Saved region-mask summary CSV: {summary_csv}")
    print(f"Saved region-mask summary JSON: {summary_json}")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
