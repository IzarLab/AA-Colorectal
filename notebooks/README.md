# Full-run notebook

`CRC_AA_final_clean_rerun.ipynb` is the authoritative maintained implementation. It is self-contained, uses the `R (crc_repro_r)` kernel, and performs the workflow in dependency order without sourcing historical scripts.

Set `CRC_INPUT_ROOT` to the external raw-data directory and `CRC_CHECKPOINT_ROOT` to an external checkpoint directory, then run all cells from the repository root. Code-cell outputs are intentionally cleared in the distributed notebook so a new execution records only the current run.
