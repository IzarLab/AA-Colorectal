#!/usr/bin/env python3
# Extract maintained R scripts from the authoritative final notebook.
from __future__ import annotations
import json
import os
import re
from pathlib import Path

REPOSITORY = Path(__file__).resolve().parents[1]
NOTEBOOK = REPOSITORY / "notebooks" / "CRC_AA_final_clean_rerun.ipynb"
CELL_MAP = {
    "scripts/config.R": [3],
    "scripts/common.R": [5],
    "scripts/workflow/00_validate_inputs.R": [8],
    "scripts/workflow/01_merge_mafs.R": [11],
    "scripts/workflow/02_purity_ccf_hypermutator.R": [13],
    "scripts/workflow/03_enrich_and_select.R": [15],
    "scripts/workflow/04_cnv_signatures.R": [17],
    "scripts/workflow/05_snv_id_nmf.R": [19],
    "scripts/workflow/06_tcra.R": [21],
    "scripts/workflow/07_hla.R": [23],
    "scripts/workflow/08_finalize_cohort.R": [25],
    "scripts/fig1/fig1b_ancestry.R": [28],
    "scripts/fig1/fig1c_cnv_landscape.R": [30],
    "scripts/fig1/fig1d.R": [32],
    "scripts/fig1/fig1ef.R": [34],
    "scripts/fig2/fig2ab_tcra.R": [36],
    "scripts/fig2/fig2cd_immune_density.R": [38],
    "scripts/fig2/fig2fi_mif.R": [40],
    "scripts/fig3/fig3e_preprocessing.R": [42],
    "scripts/fig3/fig3ad_s9_s10.R": [44, 45, 46],
    "scripts/fig4/fig4_sparcc.R": [48],
    "scripts/supplementary/common.R": [51],
    "scripts/supplementary/figS1.R": [53],
    "scripts/supplementary/figS2.R": [55],
    "scripts/supplementary/figS3a.R": [57],
    "scripts/supplementary/figS3b.R": [59],
    "scripts/supplementary/figS4.R": [61],
    "scripts/supplementary/figS6_rank_survey.R": [63],
    "scripts/supplementary/figS7.R": [65],
    "scripts/supplementary/figS8.R": [67],
    "scripts/supplementary/figS12.R": [69],
    "scripts/supplementary/figS13.R": [71],
    "scripts/supplementary/figS14a.R": [73],
}

BOOTSTRAP = '''if (!exists("PROJECT_ROOT", inherits = TRUE)) {
  script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (!length(script_arg)) stop("Run this script with Rscript or source scripts/config.R first.")
  script_path <- normalizePath(sub("^--file=", "", script_arg[1]), mustWork = TRUE)
  repository_root <- normalizePath(file.path(dirname(script_path), "..", ".."), mustWork = TRUE)
  Sys.setenv(CRC_RUN_ROOT = repository_root)
  source(file.path(repository_root, "scripts", "config.R"))
}
if (!exists("save_gg", inherits = TRUE)) {
  source(file.path(PROJECT_ROOT, "scripts", "common.R"))
}
'''
SUPPLEMENTARY_BOOTSTRAP = '''if (!exists("SUPPLEMENTARY_DIMENSIONS", inherits = TRUE)) {
  source(file.path(PROJECT_ROOT, "scripts", "supplementary", "common.R"))
}
'''

def cell_text(notebook: dict, index: int) -> str:
    return "".join(notebook["cells"][index].get("source", [])).rstrip() + "\n"

def extract() -> None:
    notebook = json.loads(NOTEBOOK.read_text())
    for relative, cells in CELL_MAP.items():
        destination = REPOSITORY / relative
        destination.parent.mkdir(parents=True, exist_ok=True)
        body = "\n".join(cell_text(notebook, index) for index in cells)
        body = re.sub(r"^#!/usr/bin/env Rscript\s*\n", "", body)
        header = f'''#!/usr/bin/env Rscript
# {destination.stem.replace("_", " ")}
#
# Authoritative source: notebooks/CRC_AA_final_clean_rerun.ipynb
# Notebook code cell(s): {", ".join(map(str, cells))}
# Input root: CRC_INPUT_ROOT (default: <repo>/data/raw)
# Input inventory: data/input_manifest.csv
# Checkpoints: <repo>/data/checkpoints
# Outputs: <repo>/results/figures and <repo>/results/tables
#
# This maintained script is extracted from the final notebook. Update the
# notebook first if analytical logic changes, then run sync_from_notebook.py.

'''
        if relative in {"scripts/config.R", "scripts/common.R"}:
            content = header + body
        else:
            content = header + BOOTSTRAP + "\n"
            if relative.startswith("scripts/supplementary/") and relative != "scripts/supplementary/common.R":
                content += SUPPLEMENTARY_BOOTSTRAP + "\n"
            content += body
        destination.write_text(content)
        os.chmod(destination, 0o755)

    ordered = [
        path for path in CELL_MAP
        if path not in {"scripts/config.R", "scripts/common.R", "scripts/supplementary/common.R"}
    ]
    lines = [
        "#!/usr/bin/env Rscript",
        "# Run the complete maintained workflow in notebook order.",
        "# Authoritative source: notebooks/CRC_AA_final_clean_rerun.ipynb",
        "",
        'script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)',
        'if (!length(script_arg)) stop("Run with Rscript scripts/run_all.R")',
        'script_path <- normalizePath(sub("^--file=", "", script_arg[1]), mustWork = TRUE)',
        'PROJECT_ROOT <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)',
        'Sys.setenv(CRC_RUN_ROOT = PROJECT_ROOT)',
        'source(file.path(PROJECT_ROOT, "scripts", "config.R"))',
        'source(file.path(PROJECT_ROOT, "scripts", "common.R"))',
        "",
    ]
    for relative in ordered:
        if relative == "scripts/supplementary/figS1.R":
            lines.append('source(file.path(PROJECT_ROOT, "scripts", "supplementary", "common.R"))')
        lines.append(f'source(file.path(PROJECT_ROOT, "{relative}"))')
    lines.extend(["", 'message("AA-CUIMC maintained workflow completed.")', ""])
    run_all = REPOSITORY / "scripts" / "run_all.R"
    run_all.write_text("\n".join(lines))
    os.chmod(run_all, 0o755)

if __name__ == "__main__":
    extract()
