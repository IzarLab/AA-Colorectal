#!/usr/bin/env python3
"""Paper-only immune-density statistics and plots for CRC paired samples."""

from __future__ import annotations

import argparse
import json
from datetime import UTC, datetime
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats


METRIC = "immune_density_per_mm2"
PAPER_SCOPE = "non_ln_mask_grid_tissue"
DEFAULT_MIN_EPI_NEO_FRACTION = 0.15
PAPER_EPI_NEO_FRACTION_COL = "epi_neo_tested_to_grid_area_fraction"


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


def write_json(path: Path, data: Dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(json_ready(data), indent=2, sort_keys=True))


def format_p_value(p_value: float) -> str:
    if pd.isna(p_value):
        return "NA"
    if p_value < 1e-4:
        return f"{p_value:.1e}"
    if p_value < 0.001:
        return f"{p_value:.4f}"
    return f"{p_value:.3f}"


def load_metrics(
    metrics_csv: Path,
    selection_csv: Path | None = None,
    min_epi_neo_fraction: float | None = DEFAULT_MIN_EPI_NEO_FRACTION,
    apply_epi_neo_filter: bool = False,
) -> pd.DataFrame:
    """Load successful paper-scope rows and optionally apply post-output epi/neo QC."""

    df = pd.read_csv(metrics_csv, low_memory=False)
    if "til_scope" in df.columns:
        df = df[df["til_scope"].eq(PAPER_SCOPE)].copy()
    if "status" in df.columns:
        df = df[df["status"].eq("success")].copy()

    if selection_csv is not None and selection_csv.exists():
        sel = pd.read_csv(selection_csv).rename(columns={"MSI_sheet": "MSI_status_selected", "T_or_N": "T_or_N_selected"})
        keep = [c for c in ["sample_id", "MSI_status_selected", "PatientId", "T_or_N_selected"] if c in sel.columns]
        df = df.merge(sel[keep], on="sample_id", how="left", suffixes=("", "_selection"))
        if "MSI_status_selected" in df.columns:
            df["MSI_status"] = df["MSI_status"].combine_first(df["MSI_status_selected"]) if "MSI_status" in df.columns else df["MSI_status_selected"]
        if "T_or_N_selected" in df.columns:
            mapped = df["T_or_N_selected"].map({"N": "Normal", "T": "Tumor"})
            df["tissue_status"] = df["tissue_status"].combine_first(mapped) if "tissue_status" in df.columns else mapped
        if "PatientId_selection" in df.columns:
            df["PatientId"] = df["PatientId"].combine_first(df["PatientId_selection"])

    filter_info = {
        "apply_epi_neo_filter": bool(apply_epi_neo_filter),
        "epi_neo_fraction_col": PAPER_EPI_NEO_FRACTION_COL if apply_epi_neo_filter else None,
        "min_epi_neo_fraction": min_epi_neo_fraction if apply_epi_neo_filter else None,
        "rows_before_epi_neo_filter": int(len(df)),
        "samples_before_epi_neo_filter": int(df["sample_id"].nunique()) if "sample_id" in df.columns else None,
    }
    if apply_epi_neo_filter:
        if min_epi_neo_fraction is None:
            raise ValueError("min_epi_neo_fraction must be set when the epi/neo filter is enabled")
        if PAPER_EPI_NEO_FRACTION_COL not in df.columns:
            raise ValueError(f"Metrics table is missing paper epi/neo filter column: {PAPER_EPI_NEO_FRACTION_COL}")
        fraction = pd.to_numeric(df[PAPER_EPI_NEO_FRACTION_COL], errors="coerce")
        keep_mask = fraction >= float(min_epi_neo_fraction)
        missing_fraction_rows = int(fraction.isna().sum())
        df = df[keep_mask].copy()
        filter_info.update({
            "rows_after_epi_neo_filter": int(len(df)),
            "samples_after_epi_neo_filter": int(df["sample_id"].nunique()) if "sample_id" in df.columns else None,
            "rows_excluded_by_epi_neo_filter": int((~keep_mask).sum()),
            "rows_missing_epi_neo_fraction": missing_fraction_rows,
            "filter_expression": f"{PAPER_EPI_NEO_FRACTION_COL} >= {float(min_epi_neo_fraction)}",
        })
    else:
        filter_info.update({
            "rows_after_epi_neo_filter": int(len(df)),
            "samples_after_epi_neo_filter": int(df["sample_id"].nunique()) if "sample_id" in df.columns else None,
            "rows_excluded_by_epi_neo_filter": 0,
            "rows_missing_epi_neo_fraction": 0,
            "filter_expression": None,
        })

    required = ["sample_id", "til_source", "PatientId", "MSI_status", "tissue_status", METRIC]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(f"Metrics table is missing required columns for stats: {missing}")
    df.attrs["epi_neo_filter_info"] = filter_info
    return df


def average_repeated_samples(df: pd.DataFrame) -> pd.DataFrame:
    """Average repeated samples before patient-level paired testing."""

    group_cols = ["til_source", "til_scope", "PatientId", "MSI_status", "tissue_status"]
    out = (
        df[group_cols + [METRIC]]
        .dropna(subset=["PatientId", "MSI_status", "tissue_status", METRIC])
        .groupby(group_cols, dropna=False, as_index=False)
        .agg(
            immune_density_per_mm2=(METRIC, "mean"),
            n_samples_averaged=(METRIC, "size"),
        )
    )
    return out


def paired_wilcoxon_tests(avg_df: pd.DataFrame) -> pd.DataFrame:
    """Test paired tumor-normal immune-density differences within MSS and MSI."""

    rows: List[Dict[str, Any]] = []
    for source in sorted(avg_df["til_source"].dropna().unique()):
        for msi in ["MSS", "MSI"]:
            sub = avg_df[avg_df["til_source"].eq(source) & avg_df["MSI_status"].eq(msi)].copy()
            wide = sub.pivot_table(index="PatientId", columns="tissue_status", values=METRIC, aggfunc="first")
            paired = wide[["Normal", "Tumor"]].dropna().copy() if {"Normal", "Tumor"}.issubset(wide.columns) else pd.DataFrame(columns=["Normal", "Tumor"])
            n_pairs = int(len(paired))
            delta = paired["Tumor"] - paired["Normal"] if n_pairs else pd.Series(dtype=float)
            n_nonzero = int((delta != 0).sum()) if n_pairs else 0
            if n_pairs >= 2 and n_nonzero > 0:
                stat, p_value = stats.wilcoxon(paired["Tumor"], paired["Normal"], alternative="two-sided", zero_method="wilcox")
            elif n_pairs >= 1 and n_nonzero == 0:
                stat, p_value = 0.0, 1.0
            else:
                stat, p_value = np.nan, np.nan
            rows.append({
                "til_source": source,
                "til_scope": PAPER_SCOPE,
                "MSI_status": msi,
                "test": "paired_wilcoxon_signed_rank_two_sided",
                "n_pairs": n_pairs,
                "n_nonzero_delta": n_nonzero,
                "normal_median": float(paired["Normal"].median()) if n_pairs else np.nan,
                "tumor_median": float(paired["Tumor"].median()) if n_pairs else np.nan,
                "median_delta_tumor_minus_normal": float(delta.median()) if n_pairs else np.nan,
                "mean_delta_tumor_minus_normal": float(delta.mean()) if n_pairs else np.nan,
                "statistic": float(stat) if not pd.isna(stat) else np.nan,
                "p_value": float(p_value) if not pd.isna(p_value) else np.nan,
            })
    return pd.DataFrame(rows)


def fold_change_rows(avg_df: pd.DataFrame) -> pd.DataFrame:
    """Calculate paired-patient Tumor/Normal fold change after averaging."""

    rows: List[Dict[str, Any]] = []
    for source in sorted(avg_df["til_source"].dropna().unique()):
        for msi in ["MSS", "MSI"]:
            sub = avg_df[avg_df["til_source"].eq(source) & avg_df["MSI_status"].eq(msi)].copy()
            wide = sub.pivot_table(index="PatientId", columns="tissue_status", values=METRIC, aggfunc="first")
            if not {"Normal", "Tumor"}.issubset(wide.columns):
                continue
            paired = wide[["Normal", "Tumor"]].dropna().copy()
            paired = paired[(paired["Normal"] > 0) & (paired["Tumor"] > 0)].copy()
            if paired.empty:
                continue
            paired["fold_change_tumor_over_normal"] = paired["Tumor"] / paired["Normal"]
            paired["log2_fold_change_tumor_over_normal"] = np.log2(paired["fold_change_tumor_over_normal"])
            for patient_id, row in paired.iterrows():
                rows.append({
                    "til_source": source,
                    "til_scope": PAPER_SCOPE,
                    "MSI_status": msi,
                    "PatientId": patient_id,
                    "normal_value": float(row["Normal"]),
                    "tumor_value": float(row["Tumor"]),
                    "fold_change_tumor_over_normal": float(row["fold_change_tumor_over_normal"]),
                    "log2_fold_change_tumor_over_normal": float(row["log2_fold_change_tumor_over_normal"]),
                })
    return pd.DataFrame(rows)


def mann_whitney_fold_change_tests(fc_df: pd.DataFrame) -> pd.DataFrame:
    """Compare MSS vs MSI log2 fold-change distributions with Mann-Whitney U."""

    rows: List[Dict[str, Any]] = []
    for source in sorted(fc_df["til_source"].dropna().unique()) if not fc_df.empty else []:
        vals = {}
        med_fc = {}
        for msi in ["MSS", "MSI"]:
            sub = fc_df[fc_df["til_source"].eq(source) & fc_df["MSI_status"].eq(msi)]
            vals[msi] = pd.to_numeric(sub["log2_fold_change_tumor_over_normal"], errors="coerce").dropna().to_numpy(dtype=float)
            raw_fc = pd.to_numeric(sub["fold_change_tumor_over_normal"], errors="coerce").dropna()
            med_fc[msi] = float(raw_fc.median()) if not raw_fc.empty else np.nan
        if len(vals["MSS"]) and len(vals["MSI"]):
            stat, p_value = stats.mannwhitneyu(vals["MSI"], vals["MSS"], alternative="two-sided")
            rank_biserial = (2.0 * float(stat) / (len(vals["MSI"]) * len(vals["MSS"]))) - 1.0
        else:
            stat, p_value, rank_biserial = np.nan, np.nan, np.nan
        rows.append({
            "til_source": source,
            "til_scope": PAPER_SCOPE,
            "test": "mann_whitney_u_two_sided_on_log2_fold_change",
            "n_mss_pairs": int(len(vals["MSS"])),
            "n_msi_pairs": int(len(vals["MSI"])),
            "mss_median_fold_change": med_fc["MSS"],
            "msi_median_fold_change": med_fc["MSI"],
            "mss_median_log2_fold_change": float(np.nanmedian(vals["MSS"])) if len(vals["MSS"]) else np.nan,
            "msi_median_log2_fold_change": float(np.nanmedian(vals["MSI"])) if len(vals["MSI"]) else np.nan,
            "median_log2fc_difference_msi_minus_mss": float(np.nanmedian(vals["MSI"]) - np.nanmedian(vals["MSS"])) if len(vals["MSS"]) and len(vals["MSI"]) else np.nan,
            "median_fc_ratio_msi_over_mss": float(med_fc["MSI"] / med_fc["MSS"]) if np.isfinite(med_fc["MSS"]) and med_fc["MSS"] != 0 and np.isfinite(med_fc["MSI"]) else np.nan,
            "mann_whitney_u": float(stat) if not pd.isna(stat) else np.nan,
            "p_value": float(p_value) if not pd.isna(p_value) else np.nan,
            "rank_biserial_msi_vs_mss": float(rank_biserial) if not pd.isna(rank_biserial) else np.nan,
        })
    return pd.DataFrame(rows)


def draw_plots(avg_df: pd.DataFrame, fc_df: pd.DataFrame, mw_df: pd.DataFrame, output_dir: Path) -> List[Path]:
    """Save compact paper plots from patient-level values and fold changes."""

    paths: List[Path] = []
    colors = {"MSS": "#4c78a8", "MSI": "#e45756"}
    for source in sorted(avg_df["til_source"].dropna().unique()):
        sub = avg_df[avg_df["til_source"].eq(source)].copy()
        fig, ax = plt.subplots(figsize=(5.5, 4.5), dpi=180)
        positions = {("MSS", "Normal"): 0, ("MSS", "Tumor"): 1, ("MSI", "Normal"): 3, ("MSI", "Tumor"): 4}
        labels = ["MSS N", "MSS T", "MSI N", "MSI T"]
        values = []
        for key in positions:
            values.append(sub[sub["MSI_status"].eq(key[0]) & sub["tissue_status"].eq(key[1])][METRIC].dropna().to_numpy())
        ax.boxplot(values, positions=list(positions.values()), widths=0.5, showfliers=False)
        rng = np.random.default_rng(7)
        for key, vals in zip(positions, values):
            if len(vals):
                ax.scatter(positions[key] + rng.normal(0, 0.035, len(vals)), vals, s=22, alpha=0.85, color=colors[key[0]])
        ax.set_xticks(list(positions.values()))
        ax.set_xticklabels(labels, rotation=25, ha="right")
        ax.set_ylabel("Immune density / mm2")
        ax.set_title(f"{source}: immune density")
        ax.grid(axis="y", alpha=0.25)
        path = output_dir / f"{source}__immune_density_boxplot.png"
        fig.tight_layout()
        fig.savefig(path, bbox_inches="tight")
        plt.close(fig)
        paths.append(path)

        sub_fc = fc_df[fc_df["til_source"].eq(source)].copy() if not fc_df.empty else pd.DataFrame()
        if not sub_fc.empty:
            fig, ax = plt.subplots(figsize=(4.8, 4.4), dpi=180)
            vals = [
                sub_fc[sub_fc["MSI_status"].eq("MSS")]["log2_fold_change_tumor_over_normal"].dropna().to_numpy(),
                sub_fc[sub_fc["MSI_status"].eq("MSI")]["log2_fold_change_tumor_over_normal"].dropna().to_numpy(),
            ]
            ax.boxplot(vals, positions=[0, 1], widths=0.45, showfliers=False)
            for x, msi, arr in zip([0, 1], ["MSS", "MSI"], vals):
                if len(arr):
                    ax.scatter(x + rng.normal(0, 0.035, len(arr)), arr, s=24, alpha=0.85, color=colors[msi])
            comp = mw_df[mw_df["til_source"].eq(source)] if not mw_df.empty else pd.DataFrame()
            title = f"{source}: log2 tumor/normal"
            if not comp.empty:
                title += f"\nMSS vs MSI p={format_p_value(comp.iloc[0]['p_value'])}"
            ax.axhline(0, color="black", linestyle="--", linewidth=1.0)
            ax.set_xticks([0, 1])
            ax.set_xticklabels(["MSS", "MSI"])
            ax.set_ylabel("log2(Tumor / Normal)\nImmune density")
            ax.set_title(title)
            ax.grid(axis="y", alpha=0.25)
            path = output_dir / f"{source}__immune_density_log2fc_by_msi.png"
            fig.tight_layout()
            fig.savefig(path, bbox_inches="tight")
            plt.close(fig)
            paths.append(path)
    return paths


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Compute paper-only paired immune-density statistics.")
    parser.add_argument("--metrics-csv", type=Path, required=True)
    parser.add_argument("--selection-csv", type=Path, default=None)
    parser.add_argument("--output-dir", type=Path, default=None)
    parser.add_argument("--apply-epi-neo-filter", action="store_true", help="Apply the paper epi/neo QC filter before stats.")
    parser.add_argument("--min-epi-neo-fraction", type=float, default=DEFAULT_MIN_EPI_NEO_FRACTION, help="Minimum paper epi/neo QC fraction used with --apply-epi-neo-filter. Default: 0.15.")
    parser.add_argument("--no-plots", action="store_true")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    if args.output_dir:
        output_dir = args.output_dir.expanduser()
    else:
        default_dir_name = "paper_immune_density_stats_epi15" if args.apply_epi_neo_filter else "paper_immune_density_stats"
        output_dir = args.metrics_csv.expanduser().parent / default_dir_name
    output_dir.mkdir(parents=True, exist_ok=True)
    df = load_metrics(
        args.metrics_csv.expanduser(),
        args.selection_csv.expanduser() if args.selection_csv else None,
        min_epi_neo_fraction=args.min_epi_neo_fraction,
        apply_epi_neo_filter=bool(args.apply_epi_neo_filter),
    )
    epi_neo_filter_info = df.attrs.get("epi_neo_filter_info", {})
    avg_df = average_repeated_samples(df)
    wilcoxon_df = paired_wilcoxon_tests(avg_df)
    fc_df = fold_change_rows(avg_df)
    mw_df = mann_whitney_fold_change_tests(fc_df)

    avg_path = output_dir / "paper_patient_averaged_immune_density.csv"
    wilcoxon_path = output_dir / "paper_paired_tumor_normal_wilcoxon_tests.csv"
    fc_path = output_dir / "paper_paired_tumor_normal_fold_change.csv"
    mw_path = output_dir / "paper_mss_vs_msi_log2_fold_change_mann_whitney.csv"
    avg_df.to_csv(avg_path, index=False)
    wilcoxon_df.to_csv(wilcoxon_path, index=False)
    fc_df.to_csv(fc_path, index=False)
    mw_df.to_csv(mw_path, index=False)

    plot_paths: List[Path] = []
    if not args.no_plots:
        plot_paths = draw_plots(avg_df, fc_df, mw_df, output_dir)

    params_path = output_dir / "paper_stats_run_parameters.json"
    write_json(params_path, {
        "script": str(Path(__file__).resolve()),
        "run_finished_at_utc": datetime.now(UTC).isoformat(),
        "metrics_csv": args.metrics_csv.expanduser(),
        "selection_csv": args.selection_csv.expanduser() if args.selection_csv else None,
        "output_dir": output_dir,
        "metric": METRIC,
        "til_scope": PAPER_SCOPE,
        "epi_neo_filter": epi_neo_filter_info,
        "averaging_unit": "PatientId + MSI_status + tissue_status + til_source + til_scope",
        "wilcoxon_tests_csv": wilcoxon_path,
        "fold_change_csv": fc_path,
        "mann_whitney_tests_csv": mw_path,
        "plot_files": plot_paths,
    })
    print(f"Saved patient-averaged table: {avg_path}")
    print(f"Saved paired Wilcoxon tests: {wilcoxon_path}")
    print(f"Saved MSS-vs-MSI fold-change tests: {mw_path}")
    if plot_paths:
        print("Saved plots:")
        for path in plot_paths:
            print(path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
