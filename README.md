# Re-Annotate

A configuration-driven pipeline for validating and revising gene-symbol annotations in ortholog datasets assembled across heterogeneous genome annotations.

## Repository layout

- `scripts/`: numbered Python programs and matching SLURM wrappers.
- `config/examples/`: public, generic example YAML files.
- `config/local/`: private run-specific YAML files containing real paths; excluded by `.gitignore`.
- `docs/`: extended documentation.

Each stage has matching names:

```text
scripts/3_GetGeneSymbols.py
scripts/3_GetGeneSymbols.sh
config/examples/3_GetGeneSymbols.yml
config/local/v9/3_GetGeneSymbols.yml
```

## Pipeline stages

0. Recover original protein sequences from per-species primary-transcript FASTAs (optional upstream stage).
1. Extract species and protein IDs from original protein FASTAs.
2. Attach annotation-file paths using the species key.
3. Retrieve gene symbols from NCBI, Ensembl, or in-house annotation files.
4. Summarize gene-symbol frequencies for each orthogroup.
5. Separate filename-symbol matches from mismatches.
6. Classify mismatches and generate reannotation and database-lookup tables.
7. Query NCBI Gene for unresolved LOC identifiers.
8. Collapse NCBI results to one summary row per orthogroup.
9. Add `Reannotated_Gene_Symbol` to downstream selection-result tables.

## Installation

```bash
conda env create -f environment.yml
conda activate reannotate
```

## Configure a run

Copy the public examples into the ignored local directory:

```bash
mkdir -p config/local/my_run
cp config/examples/*.yml config/local/my_run/
```

Edit each YAML with the paths and thresholds for that run.

## Run a stage

Directly through the SLURM-compatible wrapper:

```bash
bash scripts/1_ExtractProteinIDs.sh config/local/my_run/1_ExtractProteinIDs.yml
```

Or submit it:

```bash
sbatch scripts/1_ExtractProteinIDs.sh config/local/my_run/1_ExtractProteinIDs.yml
```

Step 3 can run sequentially or as an array. Determine the number of input CSVs and submit:

```bash
N=$(find /path/to/input -maxdepth 1 -name '*.csv' | wc -l)
sbatch --array=1-${N} scripts/3_GetGeneSymbols.sh   config/local/my_run/3_GetGeneSymbols.yml
```

## NCBI credentials

Do not place an NCBI API key in a tracked YAML or shell script. Export it at runtime:

```bash
export NCBI_API_KEY='your-key'
sbatch scripts/7_SearchNCBI.sh config/local/my_run/7_SearchNCBI.yml
```

The NCBI email may be stored in a private local YAML or supplied with `NCBI_EMAIL`.

## Manual review

After stages 6–8, review `Reannotation_input.csv` and `NCBI_collapsed_summary.csv`. Incorporate accepted database-supported replacements into the final reannotation key before stage 9.
