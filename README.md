# Gene Symbol Reannotation Pipeline

## Overview

This pipeline reannotates orthologous gene families using the original annotations associated with each protein sequence.

The original protein FASTA files, such as `protein.faa` or `protein.all.fa`, often contain only protein identifiers and do not include gene symbols or other annotation information directly in the FASTA headers. However, gene symbols are needed to interpret and annotate downstream comparative genomic and selection-test results.

The gene symbols initially assigned to these orthologous alignments were based largely on similarity to *Danio rerio*. These assignments are not always correct. In addition, the dataset includes genomes annotated by different programs and annotation pipelines, which can create inconsistencies in gene naming across species.

This pipeline therefore:

1. retrieves the original protein identifiers for each orthologous gene family
2. links each protein to its original genome annotation file
3. searches the annotation file for the corresponding gene symbol or gene identifier
4. summarizes how frequently each gene symbol occurs across species
5. compares the most common annotation with the gene symbol already assigned to the ortholog alignment
6. classifies disagreements
7. performs NCBI database searches for unresolved identifiers
8. produces a final reannotation table
9. adds the corrected annotation to downstream selection-test result files

The original annotation columns are preserved. Corrected annotations are added separately rather than overwriting the original values.

---

# Pipeline Steps

## Preliminary Step: Recover Original Protein Sequences

### Scripts

```text
GetOriginalProts_V1.py
GetOriginalProts_V1.sh
```

This step is performed earlier in the broader Orthocaller processing workflow.

Orthocaller output contains protein identifiers associated with processed ortholog alignments. `GetOriginalProts_V1.py` uses those identifiers to search the original OrthoFinder input directory, specifically the species-level `primary_transcripts` protein files.

For each orthologous gene family, the script retrieves the complete, unedited protein sequences from the original genome input files.

The resulting directory contains FASTA files of original protein sequences:

```text
ORIGINALSEQS_Unaligned/
```

These original sequences are used as the starting input for the gene symbol reannotation pipeline.

---

## Step 0: Extract Species Names and Protein Identifiers

### Scripts

```text
ExtractProteinIDs.py
ExtractProteinIDs.sh
```

### Input

A directory containing the original, unaligned protein FASTA files produced by `GetOriginalProts_V1.py`.

Example:

```text
ORIGINALSEQS_Unaligned/
```

### Purpose

Each FASTA file represents one orthologous gene family and contains the original protein sequences from the species included in that family.

This step converts each FASTA file into a CSV containing:

```text
Species
ProteinID
```

Each row represents one protein sequence from one species.

### Output

A directory of CSV files:

```text
ProteinIDs/
```

Each output CSV contains the species name and protein identifier for every sequence in the corresponding orthologous gene family.

---

## Step 1: Add Annotation File Paths

### Scripts

```text
PathToNameKey.py
PathToNameKey.sh
```

### Input

The CSV files generated in Step 0:

```text
ProteinIDs/
```

The script also uses a genome key file containing the locations of the original annotation files for each species.

Example genome key:

```text
125_Fish_Genome_Key.csv
```

### Purpose

For each species and protein identifier, the script identifies the corresponding genome annotation file.

Depending on the genome source, the annotation may be stored in a file such as:

```text
annotations.gtf
annotations.txt
```

The script adds the annotation file path to each row.

The resulting records contain:

```text
Species
ProteinID
AnnotationFilePath
```

### Output

A directory of keyed CSV files, for example:

```text
ProteinIDs_WithKeys/
```

These files provide the information needed to search each species' annotation file for the corresponding protein identifier.

---

## Step 2: Retrieve Gene Symbols from the Original Annotations

### Scripts

```text
GetGeneSymbols.py
GetGeneSymbols.sh
```

### Input

The directory containing the CSV files produced by `PathToNameKey.py`.

Each row contains:

```text
Species
ProteinID
AnnotationFilePath
```

### Purpose

For each protein identifier, the script searches the appropriate original annotation file and retrieves the associated gene annotation.

Because the genomes come from different sources and annotation pipelines, the script handles multiple annotation formats, including:

* Ensembl annotations
* NCBI annotations
* in-house annotations

Depending on the annotation source, the script searches for fields such as:

```text
gene_name
gene
gene_id
GeneID
```

### Per-sequence output

For each orthologous gene family, the script produces a CSV containing one row per sequence with fields such as:

```text
header
rest
PathToNameKey
geneSymbol
geneSymbolStatus
```

The `geneSymbolStatus` field records whether the search was successful or encountered a problem.

Possible statuses include:

* successful match
* multiple matches
* no match
* missing annotation path
* unknown annotation type
* parsing error

### Summary output

The script also produces a summary table containing one row per orthologous gene family.

Example columns:

```text
file
rows
ok
multiple_matches
no_match
missing_path
unknown_type
errors
```

Example:

```text
1_generax-Gene-2__ACKR2__ENSDARG00000086314_OG0014110_Dclean_GeneSymbols_GeneIDs_MajorityOnly_realigned_mod_cleaned_ORIGINALSEQS.faa.csv,42,42,0,0,0,0,0
```

This indicates that:

* the file contains 42 sequences
* gene symbols were successfully retrieved for all 42 sequences
* there were no multiple matches
* there were no missing identifiers
* there were no missing paths
* there were no unknown annotation formats
* there were no parsing errors

### Output

The annotated per-sequence CSV files are written to:

```text
WithGeneSymbols/
```

---

## Step 3: Summarize Gene Symbol Frequencies

### Scripts

```text
AccountGeneSymbols.py
AccountGeneSymbols.sh
```

### Input

The per-sequence gene symbol CSV files produced in Step 2:

```text
WithGeneSymbols/
```

### Purpose

This step counts how frequently each gene symbol occurs within each orthologous gene family.

For each family, the script determines:

* the number of species with a recovered gene symbol
* the unique gene symbols present
* the count of each gene symbol
* the percentage of sequences assigned to each symbol
* the most frequently observed gene symbol

The goal is to determine whether the original annotation assigned to the orthologous alignment is supported by the original annotations across species.

### Output

A gene symbol frequency summary file, such as:

```text
GeneSymbolSummary_v8.csv
```

or:

```text
GeneSymbolSummary_v9.csv
```

---

## Step 4: Separate Matching and Mismatching Gene Symbols

### Scripts

```text
sortMisannotations2.py
sortMisannotations2.sh
```

### Input

The gene symbol frequency summary generated in Step 3.

Example:

```text
GeneSymbolSummary_v9.csv
```

### Purpose

The script extracts the gene symbol currently assigned to each orthologous gene family from the filename.

It then:

1. normalizes the filename gene symbol
2. normalizes the most frequent gene symbol recovered from the original annotations
3. compares the two values

Rows are separated into two groups:

* files where the assigned gene symbol matches the most frequent recovered symbol
* files where the assigned gene symbol does not match the most frequent recovered symbol

### Output

Matching annotations:

```text
GeneSymbolSummary_v9_matches.csv
```

Mismatching annotations:

```text
GeneSymbolSummary_v9_mismatches.csv
```

Equivalent v8 files are produced when the pipeline is run on the v8 dataset.

---

## Step 5: Classify Gene Symbol Mismatches

### Scripts

```text
ClassifyGeneSymbolMismatches3.py
ClassifyGeneSymbolMismatches3.sh
```

### Input

The mismatch table produced in Step 4.

Example:

```text
GeneSymbolSummary_v9_mismatches.csv
```

### Purpose

This step classifies each disagreement between the gene symbol in the ortholog filename and the most frequent gene symbol recovered from the original annotations.

Possible classifications include:

* supported filename annotation
* strong replacement candidate
* possible ohnolog match
* possible gene replacement
* formatting-only difference
* generic or uncharacterized annotation
* database lookup required
* unresolved mismatch

The classification uses the observed gene symbol frequencies, the existing filename annotation, and the pattern of annotations across species.

### Output

A complete audit table:

```text
Full_mismatch_classification.csv
```

This file records the evidence and classification for every mismatch.

A compact reannotation key:

```text
Reannotation_input.csv
```

This file contains the proposed replacement gene symbol for cases that can be resolved from the available annotation evidence.

A database lookup list:

```text
Database_lookup_input.csv
```

This file contains unresolved identifiers that require additional searches, often including identifiers such as:

```text
LOC...
```

---

## Step 6: Search NCBI for Unresolved Identifiers

### Scripts

```text
SearchDB.py
SearchDB.sh
```

### Input

The unresolved database lookup table:

```text
Database_lookup_input.csv
```

### Purpose

This step queries NCBI Gene for identifiers that could not be confidently resolved from the original annotation files.

The script may search identifiers such as:

* NCBI Gene IDs
* LOC identifiers
* protein accessions
* transcript accessions
* other database-specific identifiers

For each unresolved orthologous gene family, the script searches across the available species identifiers and records the gene symbols returned by NCBI.

The results are then summarized to determine whether a consensus annotation is supported across species.

### Output

The search produces:

* per-identifier NCBI lookup results
* per-orthogroup lookup summaries
* candidate consensus annotations
* a list of high-confidence gene symbol replacements

The results are written to a directory such as:

```text
NCBI_Gene_Lookups/
```

### NCBI API key

The NCBI API key should not be stored in the YAML configuration files or committed to Git.

It should be supplied as an environment variable:

```bash
export NCBI_API_KEY="your_api_key"
```

---

## Step 6B: Summarize NCBI Lookup Results

### Scripts

```text
Summarize_NCBILookups.py
Summarize_NCBILookups.sh
```

### Input

The raw NCBI lookup results produced by `SearchDB.py`.

### Purpose

This step collapses the per-identifier NCBI search results into a simpler orthogroup-level summary.

For each unresolved orthologous gene family, the script summarizes:

* the identifiers searched
* the gene symbols returned
* the number of species supporting each symbol
* the degree of consensus
* the best-supported replacement annotation

### Output

A collapsed summary table:

```text
NCBI_collapsed_summary.csv
```

This table is used during the final manual review.

---

## Step 7: Manual Review and Final Reannotation Table

Some mismatches cannot be resolved automatically and require manual inspection.

### Files reviewed

The primary reannotation table:

```text
Reannotation_input.csv
```

The summarized NCBI lookup results:

```text
NCBI_collapsed_summary.csv
```

### Manual procedure

1. Review the proposed reannotations in `Reannotation_input.csv`.
2. Review the NCBI consensus results in `NCBI_collapsed_summary.csv`.
3. Copy supported NCBI-derived replacements into the reannotation table.
4. Inspect ambiguous cases individually.
5. Assign unresolved proteins the annotation:

```text
Uncharacterized_protein
```

The original annotation remains available in the source result files.

For the v8 dataset, the final review produced:

```text
1,733 reannotations
12 unresolved proteins assigned as Uncharacterized_protein
```

---

## Step 8: Reannotate Selection-Test Results

### Scripts

```text
ReannotateResults.py
ReannotateResults.sh
```

### Input

The finalized reannotation table:

```text
Reannotation_input.csv
```

The script also reads the downstream selection-test result CSV files.

### Purpose

This step adds the finalized gene symbol annotation to the selection-test results.

The script matches each result file or result row to the corresponding orthologous gene family using the identifying information encoded in the filename or gene-family columns.

The corrected gene symbol is added as a separate field, such as:

```text
Reannotated_Gene_Symbol
```

The script does not overwrite the original:

```text
GeneSymbol
GeneID
ParsedGeneSymbol
```

or other original annotation fields.

### Output

A new set of reannotated selection-test result files containing both:

* the original annotation information
* the finalized reannotated gene symbol

These reannotated result files can then be used for downstream querying, database construction, candidate-gene interpretation, and enrichment analyses.

---

# Configuration

Each pipeline stage uses its own YAML configuration file.

Public generic examples are stored in:

```text
config/public/
```

Private machine- and dataset-specific configurations are stored in:

```text
config/local/v8/
config/local/v9/
```

The entire local configuration directory is excluded from Git:

```gitignore
config/local/
```

---

# Execution Model

The repository preserves the original execution model.

* Python worker scripts retain their original annotation and classification logic.
* SLURM array scripts still process one FASTA or CSV per task where originally designed.
* Directory-level scripts still iterate over the configured input directories.
* Output structures and column names remain unchanged.
* Configuration values are now read from YAML files instead of being hard-coded into the scripts.

Before submitting any SLURM array, confirm that the number of files in the relevant input directory matches the configured array range.
