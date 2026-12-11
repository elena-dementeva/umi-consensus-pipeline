# BRCA1/BRCA2 UMI Consensus Variant Calling & Annotation Pipeline

> **Educational & Benchmarking Project:** This is a lightweight educational bioinformatics pipeline built on a small synthetic dataset (`BRCA-UMI-demo-1..3`) to demonstrate how **Unique Molecular Identifiers (UMIs)** and consensus read collapsing (`fgbio`) suppress PCR/sequencing artifacts and improve variant calling accuracy compared to a standard non-UMI workflow (`quick`).

A modular bioinformatics pipeline for targeted sequencing of **BRCA1** (`chr17`) and **BRCA2** (`chr13`) using Unique Molecular Identifiers (**UMIs**). The workflow supports both full consensus-read processing via `fgbio` and a standard non-UMI baseline mode (`quick`) for direct benchmarking, followed by functional region & ClinVar annotation, variant-level QC, and visualization.

---

## Repository Structure

```text
umi-consensus-pipeline/
├── README.md
├── .gitignore
├── environment.yml
├── config/
│   └── pipeline.env.example
├── samples/
├── scripts/
│   ├── inspect_umi_reads.py
│   ├── run_umi_and_baseline.sh
│   ├── evaluate_pipeline_metrics.py
│   ├── annotate_brca_variants.sh
│   └── evaluate_variants_and_plots.py
└── workflows/
    └── run_pipeline.sh
```

---

## Pipeline Overview

1. **Read Structure Inspection** (`scripts/inspect_umi_reads.py`)  
   Inspects paired-end `R1`/`R2` FASTQ files (single pair or entire directory) to verify read lengths and base composition across leading positions (`UMI` + linker structure) before `fgbio ExtractUmisFromBam`.

2. **Alignment, UMI Consensus & Variant Calling** (`scripts/run_umi_and_baseline.sh`)  
   - **`fgbio` mode:** `FastqToBam` → `ExtractUmisFromBam` (`8M12S+T` / `+T` by default) → `bwa mem` (preserving `RX` tag) → `GroupReadsByUmi` (`edit`, `--edits=1`) → `CallMolecularConsensusReads` → re-alignment with `bwa mem` → `FilterConsensusReads` (`--min-reads=2`, `--min-base-quality=20`, `--max-base-error-rate=0.1`) → `bcftools mpileup` (`DP4`, `AD`) `| bcftools call`.
   - **`quick` mode:** Standard alignment (`bwa mem`) and variant calling (`bcftools mpileup | bcftools call`) without UMI collapsing.
   - **`both` mode:** Runs both tracks side-by-side and writes per-sample target coverage and UMI family statistics to `results/fgbio/summary/pipeline_summary.tsv`.

3. **Run & Target Locus Evaluation** (`scripts/evaluate_pipeline_metrics.py`)  
   Computes variant counts, primary mapped reads (`-F 260`), mean consensus read length, and per-locus depth/quality metrics in `quick`, `fgbio`, or `both` (comparison) modes.

4. **Variant Normalization & Annotation** (`scripts/annotate_brca_variants.sh`)  
   Subsets and indexes GENCODE GFF3 (`chr13`/`chr17` genomic features: `gene`, `exon`, `CDS`, `5'UTR`, `3'UTR`) and ClinVar VCF (`ID`, `CLNSIG`, `CLNDN`) into a local cache; splits multiallelic records (`bcftools norm -m -any`); annotates normalized VCFs via `bcftools annotate`; computes sample allele frequency (`sample_af`) from `AD`; and exports a unified TSV (`all_samples_raw_query.tsv`).

5. **Variant QC & Visualization** (`scripts/evaluate_variants_and_plots.py`)  
   Evaluates variant-level QC thresholds (`MIN_DP`, `MIN_QUAL`, `MIN_VAF`), summarizes sample-level QC metrics, mirrors per-sample evaluated tables into `results/fgbio/samples/<SAMPLE>/final/`, and generates diagnostic figures:
   - `01_vaf_vs_depth_qual.png` — VAF vs. depth (`FMT/DP`) and `QUAL` with heterozygous band (`0.35–0.65`).
   - `02_variant_sample_heatmap.png` — Variant × sample consensus VAF matrix.
   - `03_brca1_brca2_locus_map.png` — Genomic localization along `BRCA1` and `BRCA2`.

---

## Requirements

### Quick Environment Installation

Create and activate the Conda/Mamba environment from `environment.yml`:

```bash
mamba env create -f environment.yml
conda activate umi_env
```

### Dependencies

- **Command-Line Tools:** `fgbio` (>= 2.1, tested with 4.1.1), `bwa` (>= 0.7.17), `samtools` (>= 1.17), `bcftools` (>= 1.17), `htslib` (`bgzip`, `tabix`)
- **Python (>= 3.10):** `numpy`, `pandas`, `matplotlib`

---

## Input Data Preparation

Prepare the reference files, annotations, and input reads before running the workflow:

- **Indexed reference FASTA (`ref/hg38_chr13_chr17.fa` + `.fai` + `bwa` index files)**
- **Target regions BED (`ref/brca1_brca2_hg38.bed`)** defining `BRCA1` and `BRCA2` coordinates on `hg38`
- **GENCODE GFF3 (`ref/annotations/gencode.v47.annotation.gff3.gz`)** configured via `GENCODE_GFF` in `config/pipeline.env`
- **ClinVar VCF (`ref/annotations/clinvar.vcf.gz` + `.tbi`)** configured via `CLINVAR_VCF` in `config/pipeline.env`
- **Paired-end FASTQ reads (`samples/` or `FASTQ_DIR`):** Synthetic demo test files (`fastq.gz`) are included in `samples/` (`<SAMPLE>_R1.fastq.gz` / `_R2.fastq.gz` or Illumina `<SAMPLE>_S<N>_L001_R1_001.fastq.gz` naming).

### Preparing Reference Files for the Demo Samples (`samples/`)

```bash
mkdir -p ref/annotations
cd ref

wget -c [https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr13.fa.gz](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr13.fa.gz)
wget -c [https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr17.fa.gz](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr17.fa.gz)
zcat chr13.fa.gz chr17.fa.gz > hg38_chr13_chr17.fa
rm -f chr13.fa.gz chr17.fa.gz

samtools faidx hg38_chr13_chr17.fa
bwa index hg38_chr13_chr17.fa

cat <<'EOF' > brca1_brca2_hg38.bed
chr13	32314972	32400768	BRCA2
chr17	43044295	43125483	BRCA1
EOF
cd ..
```

---

## Quick Start

1. **Create your local environment config:**

```bash
cp config/pipeline.env.example config/pipeline.env
```

2. **Configure paths in `config/pipeline.env`** (assuming the repository root is `/path/to/umi-consensus-pipeline`):

```bash
export PROJECT_ROOT="/path/to/umi-consensus-pipeline"
export FASTQ_DIR="${PROJECT_ROOT}/samples"
export REF_FA="${PROJECT_ROOT}/ref/hg38_chr13_chr17.fa"
export BED_FILE="${PROJECT_ROOT}/ref/brca1_brca2_hg38.bed"
export GENCODE_GFF="${PROJECT_ROOT}/ref/annotations/gencode.v47.annotation.gff3.gz"
export CLINVAR_VCF="${PROJECT_ROOT}/ref/annotations/clinvar.vcf.gz"
export GNOMAD_VCF=""

export FGBIO_DIR="${PROJECT_ROOT}/results/fgbio"
export QUICK_DIR="${PROJECT_ROOT}/results/quick"
export ANN_DIR="${FGBIO_DIR}/summary"
```

3. **Run the pipeline (all steps or step-by-step):**

```bash
# Run the full pipeline comparing UMI consensus (fgbio) vs. non-UMI baseline (quick)
bash workflows/run_pipeline.sh --step all --mode both

# Or execute individual stages:
bash workflows/run_pipeline.sh --step inspect
bash workflows/run_pipeline.sh --step call --mode both
bash workflows/run_pipeline.sh --step metrics --mode both
bash workflows/run_pipeline.sh --step annotate --mode both
```

To restrict execution to specific samples, pass `--samples`:

```bash
bash workflows/run_pipeline.sh --step all --mode both --samples BRCA-UMI-demo-1
```

---

## Key Outputs

- `results/fgbio/summary/pipeline_summary.tsv` — Read, UMI family, target coverage, and variant counts per sample.
- `results/fgbio/summary/both_locus_metrics.tsv` — Target locus depth and variant call comparison (`quick` vs. `fgbio`).
- `results/fgbio/summary/all_samples_raw_query.tsv` — Normalized variants across all samples with `AD`, `DP4`, `sample_af`, GENCODE feature overlap, and ClinVar annotations.
- `results/fgbio/summary/variant_qc_summary.tsv` — Sample-level QC pass/fail counts and depth/QUAL/VAF distributions.
- `results/fgbio/summary/figures/` — Diagnostic PNG plots (`01_vaf_vs_depth_qual.png`, `02_variant_sample_heatmap.png`, `03_brca1_brca2_locus_map.png`).
- `results/fgbio/samples/<SAMPLE>/final/` — Per-sample consensus BAMs, normalized/annotated VCFs (`*.csq_clinvar.vcf.gz`), and evaluated variant tables (`*_variants_evaluated.tsv`, `*_clinical_variant_summary.tsv`, `*_qc_summary.tsv`).