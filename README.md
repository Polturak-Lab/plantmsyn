# Plant-mSyn

A comparative microsynteny analysis pipeline for angiosperms using protein-based MCScan (JCVI).

This repository contains the Nextflow pipelines used to perform pairwise microsynteny analysis across 411 angiosperm genomes, as described in:

> **Plant-mSyn: A Database For Comparative Microsynteny Analysis In Angiosperms**
> Yoshiahu Goldstein and Guy Polturak
> *[Journal and DOI to be added upon publication]*

## Overview

Plant-mSyn identifies conserved microsynteny blocks between plant genomes using the MCScan algorithm implemented in the JCVI library. The pipeline performs all pairwise genome comparisons in parallel using Nextflow, enabling scalable execution on local machines, HPC clusters, or cloud platforms (AWS Batch).

### Pipeline workflow

```
1. Prepare genomes (BED + PEP files from GFF3/FASTA)
        |
        v
2. Generate genome pairs manifest
        |
        v
3. Run pairwise MCScan analysis (mcscan_pairwise.nf)
   - Build LAST databases
   - Find orthologs (CSCORE = 0.99)
   - Detect synteny blocks (MIN_SIZE = 4)
        |
        v
4. Filter LAST alignments by synteny blocks (filter_last.nf)
        |
        v
5. Results: .i1.blocks, .last.filtered, .lifted.anchors per pair
```

## Prerequisites

- **Python** >= 3.10
- **Nextflow** >= 21.04.0
- **JCVI** >= 1.5.8 (`pip install jcvi`)
- **LAST aligner** (`sudo apt-get install last-align` or `conda install -c bioconda last`)

Install Python dependencies:

```bash
pip install -r requirements.txt
```

## Data sources

Genome protein sequences and annotations were obtained from [Ensembl Plants](https://plants.ensembl.org/) and [Phytozome](https://phytozome-next.jgi.doe.gov/). The full list of 411 genomes with their versions and sources is provided in [`genome_assembly_sources.tsv`](genome_assembly_sources.tsv).

## Usage

### 1. Prepare genome data

Each genome requires a `.bed` and `.pep` file in its own subdirectory under a genomes directory:

```
genomes/
  arabidopsis_thaliana/
    arabidopsis_thaliana.bed
    arabidopsis_thaliana.pep
  oryza_sativa/
    oryza_sativa.bed
    oryza_sativa.pep
  ...
```

BED files are derived from GFF3 annotations and PEP files contain the corresponding protein sequences, with gene IDs normalized for compatibility with JCVI.

### 2. Generate pairs manifest

```bash
python nextflow/scripts/generate_manifest.py \
    --genomes-dir /path/to/genomes \
    --output genome_pairs.csv
```

### 3. Run MCScan pairwise analysis

```bash
cd nextflow

# Local execution
nextflow run mcscan_pairwise.nf \
    --manifest genome_pairs.csv \
    --genomes_dir /path/to/genomes \
    --output_dir /path/to/output

# Resume after interruption
nextflow run mcscan_pairwise.nf \
    --manifest genome_pairs.csv \
    -resume
```

### 4. Filter LAST alignments

```bash
nextflow run filter_last.nf \
    --mcscan_results /path/to/output
```

### MCScan parameters

| Parameter | Value | Description |
|-----------|-------|-------------|
| CSCORE | 0.99 | Reciprocal best-hit threshold for ortholog detection |
| DBTYPE | prot | Protein-based analysis using LAST aligner |
| DIST | 20 | Maximum distance (genes) for chaining anchors into blocks |
| MIN_SIZE | 4 | Minimum number of anchor pairs per synteny block |
| TANDEM_NMAX | 10 | Maximum tandem duplicate array size |

### Execution profiles

The pipeline supports multiple execution profiles via `nextflow.config`:

- `standard` (default): Local execution
- `docker`: Local with Docker container
- `conda`: Local with Conda environment
- `aws`: AWS Batch with spot instances
- `test`: Reduced resources for testing

```bash
nextflow run mcscan_pairwise.nf -profile docker --manifest pairs.csv
```

## Output

Each pairwise comparison produces:

| File | Description |
|------|-------------|
| `*.i1.blocks` | Detected microsynteny blocks |
| `*.last.filtered` | Filtered LAST alignment hits |
| `*.lifted.anchors` | Anchor gene pairs between genomes |

## Repository structure

```
plantmsyn/
├── README.md
├── LICENSE
├── .gitignore
├── requirements.txt
├── genome_assembly_sources.tsv
└── nextflow/
    ├── mcscan_pairwise.nf
    ├── filter_last.nf
    ├── nextflow.config
    └── scripts/
        ├── run_single_mcscan_pair.py
        ├── filter_single_pair.py
        └── generate_manifest.py
```

## License

This project is licensed under the MIT License - see [LICENSE](LICENSE) for details.
