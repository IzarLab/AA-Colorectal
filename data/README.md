# External data layout

The GitHub repository does not include study data, large reference files, or generated analytical checkpoints. The complete relative-path inventory is maintained in `input_manifest.csv`.

Store data outside the repository using this layout:

```text
<external-data-root>/
├── raw/
│   ├── MAF_files/
│   ├── HLA_types/
│   └── ... files listed in input_manifest.csv
└── checkpoints/
    └── ... generated workflow objects
```

Configure the workflow before launching R or Jupyter:

```bash
export CRC_INPUT_ROOT=/absolute/path/to/external-data/raw
export CRC_CHECKPOINT_ROOT=/absolute/path/to/external-data/checkpoints
```

`raw/` contains restricted study inputs, third-party reference resources, and large files that must be obtained from their approved source. `checkpoints/` contains generated objects and can start empty for a complete rebuild. A separately distributed checkpoint bundle may be used for figure-only execution.

The `git_policy` column in `input_manifest.csv` distinguishes restricted, never-commit, externally licensed, large-cache, and unavailable inputs. Availability in the local development bundle does not imply permission for public redistribution.
