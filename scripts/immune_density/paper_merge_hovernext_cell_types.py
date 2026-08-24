#!/usr/bin/env python3
"""Merge Hover-Next per-cell-type TSV files for one CRC sample.

The Hover-Next output stores one TSV per predicted cell type. This helper checks
whether any cell coordinates appear in more than one type file, then writes one
combined table with a single identity column per row.
"""

from __future__ import annotations

import argparse
import json
from itertools import combinations
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree


SCRIPT_DIR = Path(__file__).resolve().parent
REPOSITORY_ROOT = SCRIPT_DIR.parents[1]
DEFAULT_INPUT_ROOT = REPOSITORY_ROOT / 'data' / 'raw' / 'immune_density_samples'
DEFAULT_OUTPUT_ROOT = REPOSITORY_ROOT / 'results' / 'immune_density' / 'work' / 'hovernext_merged_tmp'


CLASS_ID_TO_TYPE = {
    1: 'neutrophil',
    2: 'epithelial-cell',
    3: 'lymphocyte',
    4: 'plasma-cell',
    5: 'eosinophil',
    6: 'connective-tissue-cell',
}


IMMUNE_TYPES = {'lymphocyte', 'plasma-cell', 'neutrophil', 'eosinophil'}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description='Merge Hover-Next per-type TSV files for a CRC sample.')
    parser.add_argument('sample_id', help='Sample ID, e.g. 05-0003798')
    parser.add_argument('--input-root', type=Path, default=DEFAULT_INPUT_ROOT, help=f'Downloaded sample root. Default: {DEFAULT_INPUT_ROOT}')
    parser.add_argument('--hovernext-subdir', default='hovernext_lizard_large', help='Hover-Next result subdirectory under each sample.')
    parser.add_argument('--output-root', type=Path, default=DEFAULT_OUTPUT_ROOT, help=f'Output root. Default: {DEFAULT_OUTPUT_ROOT}')
    parser.add_argument('--output-file', type=Path, default=None, help='Optional explicit merged CSV path.')
    parser.add_argument('--check-overlap', action='store_true', help='Enable rounded-coordinate and cross-type centroid overlap checks. Default: skip for speed.')
    parser.add_argument('--overlap-distance-px', type=float, default=1.0, help='Cross-type centroid distance considered possible overlap when --check-overlap is used. Default: 1 px')
    parser.add_argument('--coordinate-round-decimals', type=int, default=3, help='Rounding precision for duplicate check when --check-overlap is used. Default: 3')
    parser.add_argument('--max-overlap-examples', type=int, default=50, help='Maximum overlap examples to save when --check-overlap is used. Default: 50')
    return parser.parse_args()


def find_hovernext_dir(sample_id: str, input_root: Path, hovernext_subdir: str) -> Path:
    sample_root = input_root.expanduser() / sample_id
    candidate = sample_root / hovernext_subdir / sample_id
    if candidate.exists():
        return candidate
    direct = sample_root / hovernext_subdir
    if direct.exists() and any(direct.glob('pred_*.tsv')):
        return direct
    raise FileNotFoundError(f'Could not find Hover-Next pred_*.tsv directory for {sample_id}: tried {candidate} and {direct}')


def type_from_pred_path(path: Path) -> str:
    name = path.stem
    if name.startswith('pred_'):
        return name[len('pred_'):]
    return name


def read_pred_tsv(path: Path, sample_id: str) -> pd.DataFrame:
    cell_type = type_from_pred_path(path)
    df = pd.read_csv(path, sep='\t')
    required = {'x', 'y'}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f'{path} is missing required columns: {sorted(missing)}')
    if df.empty:
        return pd.DataFrame(columns=['sample_id', 'hovernext_cell_type', 'hovernext_group', 'x', 'y', 'source_file'])
    out = df.copy()
    out['x'] = pd.to_numeric(out['x'], errors='coerce')
    out['y'] = pd.to_numeric(out['y'], errors='coerce')
    out = out[out['x'].notna() & out['y'].notna()].copy()
    name_type = out['name'].astype(str) if 'name' in out.columns else pd.Series(cell_type, index=out.index)
    if not name_type.eq(cell_type).all():
        out['hovernext_cell_type_from_name'] = name_type
    out.insert(0, 'hovernext_cell_type', cell_type)
    out.insert(0, 'sample_id', sample_id)
    out['hovernext_group'] = np.where(out['hovernext_cell_type'].isin(IMMUNE_TYPES), 'immune', 'non_immune')
    out.loc[out['hovernext_cell_type'].eq('epithelial-cell'), 'hovernext_group'] = 'epithelial_or_crc_tumor'
    out.loc[out['hovernext_cell_type'].eq('connective-tissue-cell'), 'hovernext_group'] = 'connective'
    out['source_file'] = path.name
    keep_first = ['sample_id', 'hovernext_cell_type', 'hovernext_group', 'x', 'y', 'source_file']
    return out[keep_first + [c for c in out.columns if c not in keep_first]]


def read_all_pred_files(hovernext_dir: Path, sample_id: str) -> Tuple[pd.DataFrame, pd.DataFrame]:
    rows = []
    file_rows = []
    for path in sorted(hovernext_dir.glob('pred_*.tsv')):
        cell_type = type_from_pred_path(path)
        df = read_pred_tsv(path, sample_id=sample_id)
        file_rows.append({'source_file': path.name, 'hovernext_cell_type': cell_type, 'n_cells': int(len(df))})
        if not df.empty:
            rows.append(df)
    if not file_rows:
        raise FileNotFoundError(f'No pred_*.tsv files found in {hovernext_dir}')
    merged = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=['sample_id', 'hovernext_cell_type', 'hovernext_group', 'x', 'y', 'source_file'])
    return merged, pd.DataFrame(file_rows)


def empty_rounded_coordinate_duplicates() -> pd.DataFrame:
    return pd.DataFrame(columns=['x_round', 'y_round', 'n_rows', 'n_types', 'cell_types', 'source_files'])


def check_rounded_coordinate_duplicates(df: pd.DataFrame, decimals: int) -> pd.DataFrame:
    if df.empty:
        return empty_rounded_coordinate_duplicates()
    work = df[['hovernext_cell_type', 'x', 'y', 'source_file']].copy()
    work['x_round'] = work['x'].round(decimals)
    work['y_round'] = work['y'].round(decimals)
    grouped = (
        work.groupby(['x_round', 'y_round'], dropna=False)
        .agg(
            n_rows=('hovernext_cell_type', 'size'),
            n_types=('hovernext_cell_type', 'nunique'),
            cell_types=('hovernext_cell_type', lambda x: ';'.join(sorted(set(map(str, x))))),
            source_files=('source_file', lambda x: ';'.join(sorted(set(map(str, x))))),
        )
        .reset_index()
    )
    return grouped[(grouped['n_rows'] > 1) | (grouped['n_types'] > 1)].copy()


def check_cross_type_distance_overlaps(
    df: pd.DataFrame,
    distance_px: float,
    max_examples: int,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    summary_cols = ['type_a', 'type_b', 'distance_threshold_px', 'n_overlap_pairs', 'min_overlap_distance_px']
    example_cols = ['type_a', 'type_b', 'distance_px', 'x_a', 'y_a', 'x_b', 'y_b']
    if df.empty:
        return pd.DataFrame(columns=summary_cols), pd.DataFrame(columns=example_cols)
    summary_rows: List[Dict[str, Any]] = []
    example_rows: List[Dict[str, Any]] = []
    by_type = {k: v[['x', 'y']].to_numpy(dtype=float) for k, v in df.groupby('hovernext_cell_type')}
    for type_a, type_b in combinations(sorted(by_type), 2):
        a = by_type[type_a]
        b = by_type[type_b]
        if len(a) == 0 or len(b) == 0:
            n_pairs = 0
            min_dist = np.nan
        else:
            tree = cKDTree(b)
            hits = tree.query_ball_point(a, r=float(distance_px))
            n_pairs = int(sum(len(hit) for hit in hits))
            if n_pairs:
                distances = []
                for i, js in enumerate(hits):
                    for j in js:
                        dist = float(np.linalg.norm(a[i] - b[j]))
                        distances.append(dist)
                        if len(example_rows) < max_examples:
                            example_rows.append({
                                'type_a': type_a,
                                'type_b': type_b,
                                'distance_px': dist,
                                'x_a': float(a[i, 0]),
                                'y_a': float(a[i, 1]),
                                'x_b': float(b[j, 0]),
                                'y_b': float(b[j, 1]),
                            })
                min_dist = float(np.min(distances))
            else:
                min_dist = np.nan
        summary_rows.append({'type_a': type_a, 'type_b': type_b, 'distance_threshold_px': float(distance_px), 'n_overlap_pairs': n_pairs, 'min_overlap_distance_px': min_dist})
    return pd.DataFrame(summary_rows, columns=summary_cols), pd.DataFrame(example_rows, columns=example_cols)


def class_inst_summary(hovernext_dir: Path) -> Optional[Dict[str, Any]]:
    path = hovernext_dir / 'class_inst.json'
    if not path.exists():
        return None
    with path.open('r') as f:
        obj = json.load(f)
    counts: Dict[str, int] = {}
    for value in obj.values():
        if not isinstance(value, Sequence) or len(value) < 1:
            continue
        try:
            class_id = int(value[0])
        except Exception:
            continue
        cell_type = CLASS_ID_TO_TYPE.get(class_id, f'class_{class_id}')
        counts[cell_type] = counts.get(cell_type, 0) + 1
    return {'path': str(path), 'n_instances': int(len(obj)), 'counts_by_type': counts}


def merge_hovernext_sample(
    sample_id: str,
    input_root: Path = DEFAULT_INPUT_ROOT,
    hovernext_subdir: str = 'hovernext_lizard_large',
    output_root: Path = DEFAULT_OUTPUT_ROOT,
    output_file: Optional[Path] = None,
    overlap_distance_px: float = 1.0,
    coordinate_round_decimals: int = 3,
    max_overlap_examples: int = 50,
    check_overlap: bool = False,
) -> Dict[str, Any]:
    hovernext_dir = find_hovernext_dir(sample_id, input_root=input_root, hovernext_subdir=hovernext_subdir)
    merged, file_counts = read_all_pred_files(hovernext_dir, sample_id=sample_id)
    merged.insert(1, 'hovernext_cell_id', [f'{sample_id}_hovernext_{i:08d}' for i in range(1, len(merged) + 1)])

    if check_overlap:
        rounded_dups = check_rounded_coordinate_duplicates(merged, decimals=coordinate_round_decimals)
        distance_summary, distance_examples = check_cross_type_distance_overlaps(
            merged,
            distance_px=overlap_distance_px,
            max_examples=max_overlap_examples,
        )
    else:
        rounded_dups = empty_rounded_coordinate_duplicates()
        distance_summary, distance_examples = check_cross_type_distance_overlaps(
            pd.DataFrame(columns=['hovernext_cell_type', 'x', 'y']),
            distance_px=overlap_distance_px,
            max_examples=max_overlap_examples,
        )

    output_root = output_root.expanduser()
    sample_out = output_root / sample_id
    sample_out.mkdir(parents=True, exist_ok=True)
    if output_file is None:
        output_file = sample_out / f'{sample_id}_hovernext_merged_cells.csv'
    else:
        output_file = output_file.expanduser()
        output_file.parent.mkdir(parents=True, exist_ok=True)

    file_counts_path = sample_out / f'{sample_id}_hovernext_file_counts.csv'
    rounded_dups_path = sample_out / f'{sample_id}_hovernext_rounded_coordinate_duplicates.csv'
    distance_summary_path = sample_out / f'{sample_id}_hovernext_cross_type_overlap_summary.csv'
    distance_examples_path = sample_out / f'{sample_id}_hovernext_cross_type_overlap_examples.csv'
    metadata_path = sample_out / f'{sample_id}_hovernext_merge_metadata.json'

    merged.to_csv(output_file, index=False)
    file_counts.to_csv(file_counts_path, index=False)
    rounded_dups.to_csv(rounded_dups_path, index=False)
    distance_summary.to_csv(distance_summary_path, index=False)
    distance_examples.to_csv(distance_examples_path, index=False)

    n_distance_overlap_pairs = int(distance_summary['n_overlap_pairs'].sum()) if not distance_summary.empty else 0
    inst_summary = class_inst_summary(hovernext_dir)
    metadata = {
        'sample_id': sample_id,
        'hovernext_dir': str(hovernext_dir),
        'merged_cells_csv': str(output_file),
        'file_counts_csv': str(file_counts_path),
        'rounded_coordinate_duplicates_csv': str(rounded_dups_path),
        'cross_type_overlap_summary_csv': str(distance_summary_path),
        'cross_type_overlap_examples_csv': str(distance_examples_path),
        'n_merged_cells': int(len(merged)),
        'n_input_files': int(len(file_counts)),
        'overlap_check_enabled': bool(check_overlap),
        'coordinate_round_decimals': int(coordinate_round_decimals),
        'n_rounded_duplicate_coordinate_groups': int(len(rounded_dups)),
        'overlap_distance_px': float(overlap_distance_px),
        'n_cross_type_overlap_pairs': n_distance_overlap_pairs,
        'has_cross_type_overlap_warning': bool(n_distance_overlap_pairs > 0 or len(rounded_dups) > 0),
        'file_counts': file_counts.to_dict(orient='records'),
        'class_inst_summary': inst_summary,
    }
    if inst_summary is not None:
        metadata['class_inst_count_matches_merged_rows'] = bool(inst_summary['n_instances'] == len(merged))
    with metadata_path.open('w') as f:
        json.dump(metadata, f, indent=2)
    metadata['metadata_json'] = str(metadata_path)
    return metadata


def main() -> int:
    args = parse_args()
    metadata = merge_hovernext_sample(
        sample_id=args.sample_id,
        input_root=args.input_root,
        hovernext_subdir=args.hovernext_subdir,
        output_root=args.output_root,
        output_file=args.output_file,
        overlap_distance_px=args.overlap_distance_px,
        coordinate_round_decimals=args.coordinate_round_decimals,
        max_overlap_examples=args.max_overlap_examples,
        check_overlap=args.check_overlap,
    )
    print(f"Merged cells: {metadata['merged_cells_csv']}")
    print(f"Rows: {metadata['n_merged_cells']}")
    if metadata['overlap_check_enabled']:
        print(f"Rounded duplicate coordinate groups: {metadata['n_rounded_duplicate_coordinate_groups']}")
        print(f"Cross-type overlap pairs within {metadata['overlap_distance_px']} px: {metadata['n_cross_type_overlap_pairs']}")
    else:
        print('Overlap check: skipped by default; rerun with --check-overlap to enable it')
    if metadata.get('class_inst_summary') is not None:
        print(f"class_inst count matches merged rows: {metadata['class_inst_count_matches_merged_rows']}")
    print(f"Metadata: {metadata['metadata_json']}")
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
