#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
SCRIPTS_DIR="${REPO_ROOT}/scripts"

STEP="all"
MODE="fgbio"
ENV_FILE="${REPO_ROOT}/config/pipeline.env"
SAMPLES=()

usage() {
  echo "Usage: $0 [--env FILE] [--step all|inspect|call|metrics|annotate] [--mode fgbio|quick|both] [--samples S1 S2 ...]" >&2
  exit 1
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --env) ENV_FILE="$2"; shift 2 ;;
    --step) STEP="$2"; shift 2 ;;
    --mode) MODE="$2"; shift 2 ;;
    --samples)
      shift
      while [[ $# -gt 0 && ! "$1" =~ ^-- ]]; do
        SAMPLES+=("$1")
        shift
      done
      ;;
    *) echo "Unknown argument: $1" >&2; usage ;;
  esac
done

sed -i 's/\r$//' "${ENV_FILE}" "${SCRIPT_DIR}"/*.sh "${SCRIPTS_DIR}"/*.sh "${REPO_ROOT}"/config/*.env "${REPO_ROOT}"/config/*.env.example 2>/dev/null || true
chmod +x "${SCRIPT_DIR}"/*.sh "${SCRIPTS_DIR}"/*.sh "${SCRIPTS_DIR}"/*.py 2>/dev/null || true
for f in "${SCRIPT_DIR}"/*.sh "${SCRIPTS_DIR}"/*.sh; do
  [[ -f "$f" ]] && bash -n "$f"
done

[[ -f "${ENV_FILE}" ]] || { echo "Missing env file: ${ENV_FILE}" >&2; exit 1; }
# shellcheck disable=SC1090
source "${ENV_FILE}"

for var in PROJECT_ROOT FASTQ_DIR REF_FA BED_FILE GENCODE_GFF CLINVAR_VCF GNOMAD_VCF \
           FGBIO_DIR QUICK_DIR ANN_DIR LOGS_DIR THREADS READ_STRUCTURE_1 READ_STRUCTURE_2 \
           MIN_READS MIN_BQ MIN_MQ MAX_DEPTH MIN_DP MIN_QUAL MIN_VAF \
           BRCA2_REGION BRCA1_REGION BRCA2_CANONICAL_TX BRCA1_CANONICAL_TX; do
  if [[ -n "${!var:-}" ]]; then
    printf -v "$var" '%s' "${!var//$'\r'/}"
  fi
done

: "${FASTQ_DIR:?}" "${REF_FA:?}" "${BED_FILE:?}" "${GENCODE_GFF:?}" "${CLINVAR_VCF:?}"
: "${FGBIO_DIR:?}" "${QUICK_DIR:?}" "${ANN_DIR:?}"

LOGS_DIR="${LOGS_DIR:-$(dirname "${FGBIO_DIR}")/logs}"
mkdir -p "${LOGS_DIR}"
RUN_LOG="${LOGS_DIR}/pipeline_${STEP}_${MODE}_$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "${RUN_LOG}") 2>&1

THREADS="${THREADS:-4}"
READ_STRUCTURE_1="${READ_STRUCTURE_1:-8M12S+T}"
READ_STRUCTURE_2="${READ_STRUCTURE_2:-+T}"
MIN_READS="${MIN_READS:-2}"
MIN_BQ="${MIN_BQ:-20}"
MIN_MQ="${MIN_MQ:-20}"
MAX_DEPTH="${MAX_DEPTH:-250}"
MIN_DP="${MIN_DP:-20}"
MIN_QUAL="${MIN_QUAL:-100.0}"
MIN_VAF="${MIN_VAF:-0.20}"
BRCA2_REGION="${BRCA2_REGION:-chr13:32314972-32400768}"
BRCA1_REGION="${BRCA1_REGION:-chr17:43044295-43125483}"
BRCA2_CANONICAL_TX="${BRCA2_CANONICAL_TX:-ENST00000380152}"
BRCA1_CANONICAL_TX="${BRCA1_CANONICAL_TX:-ENST00000357654}"
GNOMAD_VCF="${GNOMAD_VCF:-}"

find_r1_r2() {
  local sample="$1"
  local r1="" r2="" f
  shopt -s nullglob
  for f in "${FASTQ_DIR}/${sample}"*_R1*.fastq.gz \
           "${FASTQ_DIR}/${sample}"*_R1*.fastq \
           "${FASTQ_DIR}/${sample}"*_1.fastq.gz \
           "${FASTQ_DIR}/${sample}"*_1.fastq \
           "${FASTQ_DIR}/${sample}"*.R1*.fastq.gz \
           "${FASTQ_DIR}/${sample}"*.R1*.fastq; do
    if [[ -f "$f" ]]; then r1="$f"; break; fi
  done
  for f in "${FASTQ_DIR}/${sample}"*_R2*.fastq.gz \
           "${FASTQ_DIR}/${sample}"*_R2*.fastq \
           "${FASTQ_DIR}/${sample}"*_2.fastq.gz \
           "${FASTQ_DIR}/${sample}"*_2.fastq \
           "${FASTQ_DIR}/${sample}"*.R2*.fastq.gz \
           "${FASTQ_DIR}/${sample}"*.R2*.fastq; do
    if [[ -f "$f" ]]; then r2="$f"; break; fi
  done
  shopt -u nullglob
  echo "${r1}|${r2}"
}

detect_samples() {
  if [[ "${#SAMPLES[@]}" -gt 0 ]]; then
    printf '%s\n' "${SAMPLES[@]}"
    return 0
  fi
  local f base name
  shopt -s nullglob
  for f in "${FASTQ_DIR}"/*_R1*.fastq.gz \
           "${FASTQ_DIR}"/*_R1*.fastq \
           "${FASTQ_DIR}"/*_1.fastq.gz \
           "${FASTQ_DIR}"/*_1.fastq \
           "${FASTQ_DIR}"/*.R1*.fastq.gz \
           "${FASTQ_DIR}"/*.R1*.fastq; do
    base=$(basename "$f")
    name="${base%%_S[0-9]*_L00*}"
    name="${name%%_R1*}"
    name="${name%%_1.*}"
    name="${name%%.R1*}"
    [[ -n "$name" ]] && printf '%s\n' "$name"
  done | sort -u
  shopt -u nullglob
}

run_inspect() {
  while IFS= read -r s; do
    [[ -z "$s" ]] && continue
    IFS='|' read -r r1 r2 <<< "$(find_r1_r2 "$s")"
    [[ -n "$r1" && -f "$r1" ]] || { echo "Missing R1 for sample $s in ${FASTQ_DIR}" >&2; exit 1; }
    local s_qc="${FGBIO_DIR}/samples/${s}/qc"
    mkdir -p "${s_qc}"
    local args=(
      --r1 "$r1"
      --out-json "${s_qc}/${s}.umi_read_structure.json"
      --out-tsv "${s_qc}/${s}.umi_per_cycle.tsv"
    )
    [[ -n "$r2" && -f "$r2" ]] && args+=(--r2 "$r2")
    python3 "${SCRIPTS_DIR}/inspect_umi_reads.py" "${args[@]}"
  done < <(detect_samples)
}

run_call() {
  if [[ "${MODE}" == "fgbio" || "${MODE}" == "both" ]]; then
    rm -f "${FGBIO_DIR}/summary/pipeline_summary.tsv"
  fi
  local args=(
    --mode "${MODE}"
    --ref "${REF_FA}"
    --bed "${BED_FILE}"
    --fastq-dir "${FASTQ_DIR}"
    --out-dir "${FGBIO_DIR}"
    --quick-out-dir "${QUICK_DIR}"
    --threads "${THREADS}"
    --read-structure-r1 "${READ_STRUCTURE_1}"
    --read-structure-r2 "${READ_STRUCTURE_2}"
    --min-reads "${MIN_READS}"
    --min-bq "${MIN_BQ}"
    --min-mq "${MIN_MQ}"
    --max-depth "${MAX_DEPTH}"
  )
  if [[ "${#SAMPLES[@]}" -gt 0 ]]; then
    args+=(--samples "${SAMPLES[@]}")
  fi
  bash "${SCRIPTS_DIR}/run_umi_and_baseline.sh" "${args[@]}"
}

run_metrics() {
  local summary_dir="${FGBIO_DIR}/summary"
  mkdir -p "${summary_dir}"
  local metrics_tsv="${summary_dir}/${MODE}_locus_metrics.tsv"
  local counts_tsv="${summary_dir}/quick_vs_fgbio_counts.tsv"
  local summary_tsv="${summary_dir}/pipeline_summary.tsv"

  local sample_list=()
  while IFS= read -r s; do
    [[ -n "$s" ]] && sample_list+=("$s")
  done < <(detect_samples)

  local args=(
    --mode "${MODE}"
    --out-tsv "${metrics_tsv}"
    --counts-tsv "${counts_tsv}"
  )
  if [[ -f "${summary_tsv}" ]]; then
    args+=(--summary-tsv "${summary_tsv}")
  fi
  if [[ "${MODE}" == "quick" || "${MODE}" == "both" ]]; then
    args+=(--quick-dir "${QUICK_DIR}")
  fi
  if [[ "${MODE}" == "fgbio" || "${MODE}" == "both" ]]; then
    args+=(--fgbio-dir "${FGBIO_DIR}")
  fi
  if [[ "${#sample_list[@]}" -gt 0 ]]; then
    args+=(--samples "${sample_list[@]}")
  fi
  python3 "${SCRIPTS_DIR}/evaluate_pipeline_metrics.py" "${args[@]}"
}

run_annotate() {
  local vcf_suffix=".fgbio_consensus.vcf"
  if [[ "${MODE}" == "quick" ]]; then
    vcf_suffix=".quick_raw.vcf"
  fi

  local ann_args=(
    --ref "${REF_FA}"
    --bed "${BED_FILE}"
    --gencode-gff "${GENCODE_GFF}"
    --clinvar-vcf "${CLINVAR_VCF}"
    --var-dir "${FGBIO_DIR}/samples"
    --out-dir "${ANN_DIR}"
    --vcf-suffix "${vcf_suffix}"
    --brca2-region "${BRCA2_REGION}"
    --brca1-region "${BRCA1_REGION}"
  )
  if [[ -n "${GNOMAD_VCF}" ]]; then
    ann_args+=(--gnomad-vcf "${GNOMAD_VCF}")
  fi
  if [[ "${#SAMPLES[@]}" -gt 0 ]]; then
    ann_args+=(--samples "${SAMPLES[@]}")
  fi

  bash "${SCRIPTS_DIR}/annotate_brca_variants.sh" "${ann_args[@]}"

  local eval_args=(
    --in-tsv "${ANN_DIR}/all_samples_raw_query.tsv"
    --out-dir "${ANN_DIR}"
    --min-dp "${MIN_DP}"
    --min-qual "${MIN_QUAL}"
    --min-vaf "${MIN_VAF}"
    --brca2-region "${BRCA2_REGION}"
    --brca1-region "${BRCA1_REGION}"
    --brca2-tx "${BRCA2_CANONICAL_TX}"
    --brca1-tx "${BRCA1_CANONICAL_TX}"
  )
  if [[ -f "${FGBIO_DIR}/summary/pipeline_summary.tsv" ]]; then
    eval_args+=(--summary-tsv "${FGBIO_DIR}/summary/pipeline_summary.tsv")
  fi
  python3 "${SCRIPTS_DIR}/evaluate_variants_and_plots.py" "${eval_args[@]}"
}

case "${STEP}" in
  inspect) run_inspect ;;
  call) run_call ;;
  metrics) run_metrics ;;
  annotate) run_annotate ;;
  all)
    run_inspect
    run_call
    run_metrics
    run_annotate
    ;;
  *) echo "Unknown step: ${STEP}" >&2; usage ;;
esac