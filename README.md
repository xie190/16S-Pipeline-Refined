# 16S-Pipeline-Refined

`16S-Pipeline-Refined` processes single-cell or spatial 16S sequencing data and performs microbial classification. It includes FASTQ quality control, barcode and UMI extraction, UMI deduplication, 16S reference alignment, QIIME2 or PathSeq classification, result export, and QC summary generation.

Current version: `1.0.0`

## Repository layout

```text
16S-Pipeline-Refined/
├── pipeline.py              # Main analysis workflow
├── fastp.py                 # FASTQ quality-control entry point
├── QC_summary_table.py      # QC metric aggregation
├── export.py                # Export existing QIIME2 or PathSeq results
├── compare_results.py       # Compare two result directories
├── env.yml                  # Recommended Conda environment
├── env-lock.yml             # Full development-environment snapshot
├── pyproject.toml           # Black, Ruff, and isort configuration
├── micropep_seqs/           # Microbial genome and peptide sequences
└── src/                     # Core modules and bundled resources
```

## Platform requirements

- Linux x86_64
- Conda or Mamba
- GATK 4.6.1.0 when the `pathseq` method is selected

The bundled `src/scutil` executable is a statically linked Linux x86_64 binary.

## Installation

Create and activate the recommended environment:

```bash
conda env create -f env.yml
conda activate 16s-pipeline-refined
```

The larger `env-lock.yml` file preserves the complete development environment:

```bash
conda env create -f env-lock.yml
conda activate 16s-pipeline-refined-lock
```

Check the program version:

```bash
python pipeline.py --version
```

For PathSeq, install [GATK 4.6.1.0](https://github.com/broadinstitute/gatk/releases/tag/4.6.1.0). The `--gatk_path` option accepts any of these forms:

```bash
--gatk_path gatk
--gatk_path /absolute/path/to/gatk
--gatk_path "java -jar /absolute/path/to/gatk-package.jar"
```

## Reference data

### QIIME2 classify-consensus-vsearch

The recommended environment uses QIIME2 2023.2. Download matching SILVA references:

```bash
mkdir -p ref_data/vsearch
cd ref_data/vsearch
wget -c https://data.qiime2.org/2023.2/common/silva-138-99-seqs.qza
wget -c https://data.qiime2.org/2023.2/common/silva-138-99-tax.qza
```

Expected layout:

```text
ref_data/vsearch/
├── silva-138-99-seqs.qza
└── silva-138-99-tax.qza
```

### QIIME2 classify-sklearn

Provide a classifier compatible with the installed QIIME2 version under the required filename:

```text
ref_data/sklearn/
└── gg_2022_10_backbone_full_length.nb.qza
```

### PathSeq

The PathSeq method requires GATK 4.6.1.0 and the following files:

```text
ref_data/pathseq/
├── pathseq_host.bfi
├── pathseq_host.fa.img
├── pathseq_microbe.dict
├── pathseq_microbe.fa.img
└── pathseq_taxonomy.db
```

Build these files with GATK PathSeq reference-building tools or obtain suitable files from a trusted GATK Resource Bundle.

## Input data

Example layout:

```text
data/sampleA/
├── rawdata/
│   ├── sampleA_R1.fastq.gz
│   └── sampleA_R2.fastq.gz
└── filtered_feature_bc_matrix/
    ├── barcodes.tsv.gz
    ├── features.tsv.gz
    └── matrix.mtx.gz
```

## Main options

- `--fq1`: one or more read-1 FASTQ files.
- `--fq2`: one or more read-2 FASTQ files.
- `--samplename`: sample identifier used in output names.
- `--reverse_primer`: primer expected at the start of read 2.
- `--forward_primer`: optional forward primer for FF+16S products.
- `--barcode`: optional cell-barcode file. Barcodes are extracted from valid FASTQ reads when omitted.
- `--outdir`: output root directory.
- `--ref_data`: reference root containing the required `vsearch`, `sklearn`, and/or `pathseq` subdirectories.
- `--threads`: number of worker threads.
- `--methods`: classification method. Supported values are `classify-consensus-vsearch`, `classify-sklearn`, and `pathseq`.
- `--gatk_path`: GATK executable, absolute path, or `java -jar ...` command.
- `--java_options`: JVM options for GATK, such as `-Xmx16g`.

## Example workflow

Run fastp:

```bash
python fastp.py \
    --fq1 data/sampleA/rawdata/sampleA_R1.fastq.gz \
    --fq2 data/sampleA/rawdata/sampleA_R2.fastq.gz \
    --outfq1 output/fastp/sampleA_R1.fastq.gz \
    --outfq2 output/fastp/sampleA_R2.fastq.gz \
    --out_json output/fastp/sampleA_fastp.json \
    --out_html output/fastp/sampleA_fastp.html \
    --params '{"cut_tail_window_size": 1, "cut_tail_mean_quality": 3, "cut_tail": ""}'
```

Run a 5+16S sample:

```bash
mkdir -p output/16s
python pipeline.py \
    --fq1 output/fastp/sampleA_R1.fastq.gz \
    --fq2 output/fastp/sampleA_R2.fastq.gz \
    --samplename sampleA \
    --barcode data/sampleA/filtered_feature_bc_matrix/barcodes.tsv.gz \
    --reverse_primer TCACGRCACGAGCTGACGAC \
    --threads 8 \
    --ref_data ref_data \
    --outdir output/16s
```

Run an FF+16S sample:

```bash
python pipeline.py \
    --fq1 output/fastp/sampleA_R1.fastq.gz \
    --fq2 output/fastp/sampleA_R2.fastq.gz \
    --samplename sampleA \
    --barcode data/sampleA/filtered_feature_bc_matrix/barcodes.tsv.gz \
    --forward_primer TCACGRCACGAGCTGACGAC \
    --reverse_primer CAACGCGAAGAACCTTACC \
    --threads 8 \
    --ref_data ref_data \
    --outdir output/16s
```

Generate the QC summary:

```bash
python QC_summary_table.py \
    --samplename sampleA \
    --input_folder output
```

## Processing stages

1. Extract and correct barcodes and UMIs with `scutil`.
2. Filter read 2 by reverse primer and product-specific target sequence.
3. Convert FASTQ to BAM and sort reads by name.
4. Perform directional UMI clustering with edit-distance threshold 1.
5. Calculate the per-barcode filter threshold as `max(N50 × 0.02, 1)`.
6. Select a representative sequence for each retained corrected UMI cluster.
7. Align deduplicated reads to the bundled E. coli 16S reference.
8. Run QIIME2 and/or PathSeq classification.
9. Export taxonomic abundance matrices and QC metrics.

## Key outputs

For each sample, the workflow creates:

```text
sampleA/
├── align/
│   ├── sampleA_ecoli_mapped.fq.gz
│   ├── sampleA_summary.tsv.gz
│   ├── sampleA_valid_summary.tsv.gz
│   └── sampleA_flagstat.txt
├── debarcode/
├── deduplicate/
│   ├── sampleA_dedup.fq.gz
│   ├── sampleA_detail.tsv.gz
│   ├── sampleA_filter.tsv.gz
│   └── sampleA_summary.tsv.gz
├── qiime/
│   └── classify-consensus-vsearch/
│       ├── feature_phylum_cells.tsv
│       ├── feature_class_cells.tsv
│       ├── feature_order_cells.tsv
│       ├── feature_family_cells.tsv
│       └── feature_genus_cells.tsv
├── pathseq/
└── summary.json
```

`align/sampleA_summary.tsv.gz` contains the complete alignment-stage UMI summary. `align/sampleA_valid_summary.tsv.gz` contains UMIs from valid primary alignments written to the downstream FASTQ.
