# Maintained scripts

These scripts are extracted from executable cells in `notebooks/CRC_AA_final_clean_rerun.ipynb`. The notebook is the authoritative maintained source. Each script includes its notebook cell number, path configuration, input inventory location, and output roots.

Set `CRC_INPUT_ROOT` and `CRC_CHECKPOINT_ROOT` to the external data bundle. Run the full workflow with `Rscript scripts/run_all.R`, or execute sections in the order documented under `workflow/` and the figure directories. Maintained scripts do not source `historical_scripts/`; historical paths in comments are provenance citations only.

After changing notebook code, regenerate the maintained R files with:

```bash
python3 scripts/sync_from_notebook.py
```


`immune_density/` is an additional upstream Python workflow rather than an extract of an R notebook cell. It contains the local CellViT++ and HoVer-NeXt processing that generated the immune-density CSV consumed by Figure 2C-D. It assumes the required slide and model-output files have already been downloaded.
