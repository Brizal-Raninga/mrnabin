
# DIAMOND Protein Homology Search Workflow

This workflow performs protein homology searches against a prebuilt reference protein database using DIAMOND. It processes multiple protein FASTA files, selects the best hit for each query protein, and generates individual and combined summary reports.

The workflow is designed to work with any number of datasets and does not require fixed dataset names.

## 1. Reference database

**Example reference database:** EukProt v3

**Source:** [EukProt v3 – Figshare](https://figshare.com/articles/dataset/EukProt_a_database_of_genome-scale_predicted_proteins_across_the_diversity_of_eukaryotic_life/12417881)

**Direct download:** [EukProt v3 FASTA](https://figshare.com/ndownloader/files/34434377)

The scripts require an already-built DIAMOND database. They do not download reference sequences or build DIAMOND databases.

Database preparation can be performed separately using `diamond makedb`.

## 2. Requirements

- DIAMOND
- TransDecoder (if protein sequences need to be predicted from transcriptomes)
- Python 3
- Bash

No additional Python packages are required.

## 3. Workflow overview

The workflow consists of three main stages:

1. Predict protein sequences from transcriptomes using TransDecoder, if necessary.
2. Search the predicted proteins against a prebuilt DIAMOND database.
3. Analyse the DIAMOND results and generate summary reports.

## 4. Protein prediction using TransDecoder

If predicted protein sequences are not already available, TransDecoder can be used to predict proteins from transcriptome assemblies.

Example commands:

```bash
TransDecoder.LongOrfs -t sample1_transcripts.fasta
TransDecoder.Predict -t sample1_transcripts.fasta
```

The predicted peptide file is typically:

```text
sample1_transcripts.fasta.transdecoder.pep
```

For consistency with the example commands below, copy or rename the resulting peptide files into the protein input directory using simple dataset names, such as:

```text
proteins/
├── sample1.pep
└── sample2.pep
```

If predicted proteins are already available, this step can be skipped.

## 5. Input directory structure

An example project structure:

```text
project/
├── proteins/
│   ├── sample1.pep
│   └── sample2.pep
├── diamond_db/
│   └── eukprot.dmnd
├── results/
└── scripts/
    └── diamond/
        ├── run_diamond.sh
        ├── analyze_diamond.py
        └── make_master_summary.py
```

The protein input directory can contain any number of protein FASTA files.

Supported extensions:

- `.faa`
- `.pep`
- `.fa`
- `.fasta`

Only files directly inside the specified input directory are processed; subdirectories are not searched.

## 6. Run DIAMOND searches

Run the DIAMOND workflow from the project root:

```bash
bash scripts/diamond/run_diamond.sh \
    --input-dir proteins \
    --database diamond_db/eukprot \
    --output-dir results \
    --threads 4
```

If DIAMOND is not available through the system PATH, provide the executable location:

```bash
bash scripts/diamond/run_diamond.sh \
    --input-dir proteins \
    --database diamond_db/eukprot \
    --output-dir results \
    --threads 4 \
    --diamond ./diamond_source/diamond
```

### DIAMOND parameters

The workflow uses:

| Parameter | Value |
|---|---|
| Search mode | `blastp` |
| E-value threshold | `1e-5` |
| Maximum target sequences | `25` |
| Default threads | `4` |
| Output format | Tabular, format 6 |

The output contains six columns:

```text
qseqid sseqid pident length evalue bitscore
```

Each input protein file produces a corresponding DIAMOND result file:

```text
results/
├── sample1_diamond.tsv
└── sample2_diamond.tsv
```

## 7. Analyse individual DIAMOND results

Run the analysis script for each dataset.

Example:

```bash
python3 scripts/diamond/analyze_diamond.py \
    --dataset sample1 \
    --proteins proteins/sample1.pep \
    --diamond-tsv results/sample1_diamond.tsv \
    --outdir results/sample1_search
```

Repeat this command for each dataset, changing the dataset name and input/output paths.

The analysis script:

- Counts predicted proteins in the input FASTA file.
- Selects one best hit per query protein.
- Selects the highest bit score, using the lowest E-value to resolve ties.
- Extracts species names from EukProt subject identifiers.
- Calculates the percentage of proteins with and without reported hits.
- Generates a species-level summary.

### Individual analysis outputs

For each dataset, three files are generated:

| Output file | Description |
|---|---|
| `sample1_best_hits.tsv` | Best hit for each query protein |
| `sample1_species_summary.tsv` | Number and percentage of best hits assigned to each species |
| `sample1_analysis_summary.txt` | Overall dataset statistics |

The species parser expects EukProt subject identifiers in the format:

```text
EP<number>_<species_name>_P<number>
```

Subject identifiers that do not match this format are labelled `Unparsed_subject_ID`. When using another reference database, the species parsing function may need to be adapted.

## 8. Generate a master summary

After analysing all datasets, combine their individual analysis summaries:

```bash
python3 scripts/diamond/make_master_summary.py \
    --results-dir results \
    --output results/master_diamond_summary.tsv
```

The script automatically discovers files ending in:

```text
_analysis_summary.txt
```

It generates a combined table containing:

- Dataset name
- Number of predicted proteins
- Number of proteins with best hits
- Number of proteins without hits
- Percentage of proteins with hits
- Number of distinct top-hit species
- Dominant species
- Number and percentage of hits assigned to the dominant species

The resulting file is:

```text
results/master_diamond_summary.tsv
```

## 9. Interpretation

The best-hit species represents the species associated with the highest-scoring DIAMOND match for each query protein.

These results provide an overview of protein similarity to the selected reference database. A best hit should not automatically be interpreted as a definitive taxonomic assignment.

Results depend on reference database coverage, sequence similarity, and the quality of the predicted proteins.

## 10. Workflow summary

```text
Transcriptome assemblies
          |
          v
     TransDecoder
          |
          v
   Predicted proteins
          |
          v
   DIAMOND blastp
          |
          v
 Individual DIAMOND TSV files
          |
          v
   Best-hit analysis
          |
          v
 Individual dataset summaries
          |
          v
    Master summary
```

## 11. Scripts

| Script | Purpose |
|---|---|
| `run_diamond.sh` | Runs DIAMOND searches for protein FASTA files |
| `analyze_diamond.py` | Selects best hits and generates dataset-level summaries |
| `make_master_summary.py` | Combines dataset summaries into a master report |

