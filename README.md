# Batch Sequence Alignment Pipeline

A lightweight, scalable bioinformatics pipeline for **large-scale reference-guided sequence alignment** and **metadata consolidation**. Designed for datasets with hundreds of thousands of viral or protein sequences (e.g., GISAID downloads), it accelerates alignment by deduplicating identical sequences, aligning unique sequences in batches with `MAFFT`, and restoring all original duplicates with their full FASTA headers.

## Features

- **Automatic FASTA merging**: Combines multiple `.fasta` / `.fa` / `.fas` files safely while ensuring proper trailing newlines.
- **Metadata consolidation**: Merges multiple `.xls` metadata tables into unified tab-delimited (`metadata.txt`) and Excel (`metadata.xlsx`) outputs, including automatic repair of left-shifted `EPI_ISL_` rows.
- **Sequence cleaning**: Strips stop codon symbols (`*`) and discards empty sequences, with detailed logging and examples.
- **Deduplication before alignment**: Uses `seqkit rmdup` to collapse identical sequences prior to alignment, dramatically reducing runtime and memory usage.
- **Batch reference-guided alignment**: Splits unique sequences into configurable batches and aligns each batch against a single reference sequence using `mafft --6merpair --keeplength --add`.
- **Full-header duplicate restoration**: Restores all previously deduplicated sequences into the final alignment while preserving their exact original FASTA headers.
- **Automatic cleanup & logging**: Saves full run statistics to `results/pipeline.log` and removes intermediate temporary files upon completion.

## Directory Structure

`run_pipeline.sh` automatically resolves the project root from its own location (`code/`), so keep the following folder layout:

```text
batch-sequence-alignment-pipeline/
├── code/
│   ├── run_pipeline.sh              # Main pipeline entry script
│   ├── merge_xls_meta.py            # Merges .xls metadata files into TSV and XLSX
│   └── restore_dups_full_header.py  # Restores deduplicated sequences with full headers
├── rawdata/                         # Input FASTA files (.fasta, .fa, .fas)
├── refseq/                          # Single reference FASTA file (exactly 1 file)
├── metadata/                        # Input .xls metadata files
├── results/                         # Generated outputs (created automatically)
├── requirements.txt
└── README.md
```

## Requirements

### Command-line tools
- **Bash** (Linux, macOS, or WSL on Windows; Bash 4+ for `mapfile`)
- **[SeqKit](https://bioinf.shenwei.me/seqkit/)** (`seqkit`)
- **[MAFFT](https://mafft.cbrc.jp/alignment/software/)** (`mafft`)
- **Python 3** (accessible as `python`)

### Python packages
- `xlrd` (for reading legacy `.xls` files)
- `openpyxl` (for writing `.xlsx` output)

### Example Installation (Conda)

```bash
conda create -n seq-align -c bioconda -c conda-forge python=3.11 seqkit mafft
conda activate seq-align
pip install -r requirements.txt
```

## Usage

1. **Prepare input folders** in the project root:
   ```bash
   mkdir -p rawdata refseq metadata
   ```
2. **Place your input files**:
   - Put one or more raw sequence files (`.fasta`, `.fa`, or `.fas`) into `rawdata/`.
   - Put **exactly one** reference sequence file (`.fasta`, `.fa`, or `.fas`) into `refseq/`.
   - Put one or more `.xls` metadata files into `metadata/`.
3. **Configure parameters (optional)**:
   Edit `THREADS` and `BATCH_SIZE` at the top of `code/run_pipeline.sh`:
   ```bash
   THREADS=8
   BATCH_SIZE=20000
   ```
4. **Run the pipeline**:
   ```bash
   bash code/run_pipeline.sh
   ```

## Pipeline Workflow

1. **Step 1 — Merge Raw FASTA**: Finds all `.fasta`, `.fa`, and `.fas` files in `rawdata/` and merges them using `awk '1'`, logging sequence statistics via `seqkit stats`.
2. **Step 2 — Merge Metadata**: Runs `code/merge_xls_meta.py` to combine all `.xls` files in `metadata/` into `results/metadata.txt` and `results/metadata.xlsx`, formatting dates as `YYYY-MM-DD` and fixing shifted rows starting with `EPI_ISL_`.
3. **Step 3 — Validate Reference**: Checks that `refseq/` contains exactly one FASTA file and logs its statistics.
4. **Step 4 — Clean & Deduplicate**:
   - Removes `*` (stop codon) characters and drops empty sequences, printing summary counts and up to 5 examples.
   - Deduplicates identical sequences using `seqkit rmdup -s`, saving a duplicate ID map and reporting redundancy rate and top 5 representative clusters.
5. **Step 5 — Batch Alignment & Restoration**:
   - Splits unique sequences into batches of `BATCH_SIZE` via `seqkit split`.
   - Aligns each batch to the reference using `mafft --thread $THREADS --6merpair --keeplength --add`.
   - Removes the mounted reference (record 1) from each batch via `seqkit range -r 2:-1` to avoid duplicate reference entries.
   - Runs `code/restore_dups_full_header.py` to restore all duplicate sequences with their complete original FASTA headers into `results/aligned.fasta`.
6. **Step 6 — Cleanup**: Deletes all intermediate files and temporary batch directories.

## Outputs

All final outputs are written to `results/`:

| File | Description |
| --- | --- |
| `results/aligned.fasta` | Final reference-aligned FASTA containing all cleaned sequences (including restored duplicates with full headers) |
| `results/metadata.txt` | Consolidated tab-delimited metadata table |
| `results/metadata.xlsx` | Consolidated Excel workbook (`Metadata` sheet) |
| `results/pipeline.log` | Complete execution log with timestamps and step-by-step sequence statistics |

## Notes

- Because `mafft` is run with `--keeplength`, insertions relative to the reference sequence are omitted so that all aligned sequences retain the exact length and coordinate system of the reference.
- If your dataset already contains the reference sequence inside `rawdata/`, dropping the first sequence of each MAFFT batch prevents duplicate reference entries in the merged unique alignment.
- Individual helper scripts can also be executed standalone:
  ```bash
  python code/merge_xls_meta.py <metadata_dir> <out_txt> <out_xlsx>
  python code/restore_dups_full_header.py <unique_aligned> <dup_map> <orig_fasta> <out_fasta>
  ```
