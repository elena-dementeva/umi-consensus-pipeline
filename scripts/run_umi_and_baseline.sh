#!/usr/bin/env bash
set -euo pipefail

MODE="fgbio"
REF_FA=""
BED_FILE=""
FASTQ_DIR=""
OUT_DIR=""
QUICK_OUT_DIR=""
THREADS="4"
RS_R1="8M12S+T"
RS_R2="+T"
MIN_READS="2"
MIN_BQ="20"
MIN_MQ="20"
MAX_DEPTH="250"
SAMPLES=()

usage() {
  echo "Usage: $0 --mode fgbio|quick|both --ref FA --bed BED --fastq-dir DIR --out-dir DIR [--quick-out-dir DIR] [--threads N] [--read-structure-r1 RS] [--read-structure-r2 RS] [--min-reads N] [--min-bq N] [--min-mq N] [--max-depth N] [--samples S1 S2 ...]" >&2
  exit 1
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --mode) MODE="$2"; shift 2 ;;
    --ref) REF_FA="$2"; shift 2 ;;
    --bed) BED_FILE="$2"; shift 2 ;;
    --fastq-dir) FASTQ_DIR="$2"; shift 2 ;;
    --out-dir) OUT_DIR="$2"; shift 2 ;;
    --quick-out-dir) QUICK_OUT_DIR="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    --read-structure-r1) RS_R1="$2"; shift 2 ;;
    --read-structure-r2) RS_R2="$2"; shift 2 ;;
    --min-reads) MIN_READS="$2"; shift 2 ;;
    --min-bq) MIN_BQ="$2"; shift 2 ;;
    --min-mq) MIN_MQ="$2"; shift 2 ;;
    --max-depth) MAX_DEPTH="$2"; shift 2 ;;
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

: "${REF_FA:?}" "${BED_FILE:?}" "${FASTQ_DIR:?}" "${OUT_DIR:?}"
[[ -n "${QUICK_OUT_DIR}" ]] || QUICK_OUT_DIR="$(dirname "${OUT_DIR}")/quick"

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

mean_depth_from_file() {
  local dfile="$1"
  awk '{sum+=$3; n++} END {if (n>0) printf "%.2f", sum/n; else print "0.00"}' "${dfile}"
}

pct_ge_depth() {
  local dfile="$1"
  local thresh="$2"
  awk -v t="${thresh}" '{n++; if ($3>=t) ge++} END {if (n>0) printf "%.2f", ge*100/n; else print "0.00"}' "${dfile}"
}

run_quick_sample() {
  local s="$1" r1="$2" r2="$3"
  local base_dir="${QUICK_OUT_DIR}"
  [[ "${MODE}" == "quick" ]] && base_dir="${OUT_DIR}"

  local s_qc="${base_dir}/samples/${s}/qc"
  local s_work="${base_dir}/samples/${s}/work"
  local s_final="${base_dir}/samples/${s}/final"
  mkdir -p "${s_qc}" "${s_work}" "${s_final}"

  local raw_bam="${s_work}/${s}.quick.sorted.bam"
  local out_vcf="${s_final}/${s}.quick_raw.vcf"
  local flagstat_txt="${s_qc}/${s}.quick.flagstat.txt"
  local depth_txt="${s_qc}/${s}.quick.depth.txt"

  if [[ -n "$r2" && -f "$r2" ]]; then
    bwa mem -t "${THREADS}" -R "@RG\tID:${s}\tSM:${s}\tPL:ILLUMINA" "${REF_FA}" "${r1}" "${r2}" \
      | samtools sort -@ "${THREADS}" -o "${raw_bam}" -
  else
    bwa mem -t "${THREADS}" -R "@RG\tID:${s}\tSM:${s}\tPL:ILLUMINA" "${REF_FA}" "${r1}" \
      | samtools sort -@ "${THREADS}" -o "${raw_bam}" -
  fi
  samtools index "${raw_bam}"
  samtools flagstat "${raw_bam}" > "${flagstat_txt}"
  samtools depth -b "${BED_FILE}" -d "${MAX_DEPTH}" "${raw_bam}" > "${depth_txt}"

  bcftools mpileup -f "${REF_FA}" -L "${BED_FILE}" -d "${MAX_DEPTH}" \
  --min-BQ "${MIN_BQ}" --min-MQ "${MIN_MQ}" -a DP,AD,DP4 "${raw_bam}" \
  | bcftools call -mv -Ov -o "${out_vcf}"
}

run_fgbio_sample() {
  local s="$1" r1="$2" r2="$3"
  local s_qc="${OUT_DIR}/samples/${s}/qc"
  local s_ubam="${OUT_DIR}/samples/${s}/work/ubam"
  local s_aln="${OUT_DIR}/samples/${s}/work/aligned"
  local s_cons="${OUT_DIR}/samples/${s}/work/consensus"
  local s_final="${OUT_DIR}/samples/${s}/final"
  mkdir -p "${s_qc}" "${s_ubam}" "${s_aln}" "${s_cons}" "${s_final}"

  local raw_ubam="${s_ubam}/${s}.unmapped.bam"
  local umi_ubam="${s_ubam}/${s}.umi_extracted.bam"
  local raw_bam="${s_aln}/${s}.raw.sorted.bam"
  local grouped_bam="${s_cons}/${s}.grouped.bam"
  local cons_ubam="${s_cons}/${s}.consensus.unmapped.bam"
  local cons_qn_bam="${s_cons}/${s}.consensus.qname.bam"
  local cons_filt_unsorted="${s_cons}/${s}.consensus.filtered.unsorted.bam"
  local cons_filt_bam="${s_cons}/${s}.consensus.filtered.sorted.bam"
  local out_vcf="${s_final}/${s}.fgbio_consensus.vcf"

  local raw_flagstat="${s_qc}/${s}.raw.flagstat.txt"
  local cons_flagstat="${s_qc}/${s}.cons_filtered.flagstat.txt"
  local raw_depth="${s_qc}/${s}.raw.depth.txt"
  local cons_depth="${s_qc}/${s}.cons_filtered.depth.txt"
  local fam_hist="${s_qc}/${s}.umi_family_size_histogram.tsv"
  local call_log="${s_qc}/${s}.call_consensus.log"
  local filt_log="${s_qc}/${s}.filter_consensus.log"

  local fq_inputs=("${r1}")
  [[ -n "$r2" && -f "$r2" ]] && fq_inputs+=("${r2}")

  fgbio FastqToBam \
    --input "${fq_inputs[@]}" \
    --output "${raw_ubam}" \
    --sample "${s}" \
    --library "${s}_lib"

  fgbio ExtractUmisFromBam \
    --input "${raw_ubam}" \
    --output "${umi_ubam}" \
    --read-structure "${RS_R1}" "${RS_R2}" \
    --molecular-index-tags ZA \
    --single-tag RX

  samtools fastq -T RX "${umi_ubam}" \
    | bwa mem -t "${THREADS}" -p -C -R "@RG\tID:${s}\tSM:${s}\tPL:ILLUMINA" "${REF_FA}" - \
    | samtools sort -@ "${THREADS}" -o "${raw_bam}" -
  samtools index "${raw_bam}"
  samtools flagstat "${raw_bam}" > "${raw_flagstat}"
  samtools depth -b "${BED_FILE}" -d "${MAX_DEPTH}" "${raw_bam}" > "${raw_depth}"

  fgbio GroupReadsByUmi \
    --input "${raw_bam}" \
    --output "${grouped_bam}" \
    --strategy=edit --edits=1 --raw-tag=RX \
    --family-size-histogram "${fam_hist}"

  fgbio CallMolecularConsensusReads \
    --input "${grouped_bam}" \
    --output "${cons_ubam}" \
    --min-reads=1 --min-input-base-quality="${MIN_BQ}" | tee "${call_log}"

  samtools fastq -T RX,MI,cM,cD,cE,aM,aD,aE,bM,bD,bE "${cons_ubam}" \
    | bwa mem -t "${THREADS}" -p -C -R "@RG\tID:${s}_cons\tSM:${s}\tPL:ILLUMINA" "${REF_FA}" - \
    | samtools sort -n -@ "${THREADS}" -o "${cons_qn_bam}" -

  fgbio FilterConsensusReads \
    --input "${cons_qn_bam}" \
    --output "${cons_filt_unsorted}" \
    --ref "${REF_FA}" --min-reads="${MIN_READS}" \
    --min-base-quality="${MIN_BQ}" --max-base-error-rate=0.1 | tee "${filt_log}"

  samtools sort -@ "${THREADS}" -o "${cons_filt_bam}" "${cons_filt_unsorted}"
  samtools index "${cons_filt_bam}"
  samtools flagstat "${cons_filt_bam}" > "${cons_flagstat}"
  samtools depth -b "${BED_FILE}" -d "${MAX_DEPTH}" "${cons_filt_bam}" > "${cons_depth}"

  bcftools mpileup -f "${REF_FA}" -L "${BED_FILE}" -d "${MAX_DEPTH}" \
  --min-BQ "${MIN_BQ}" --min-MQ "${MIN_MQ}" -a DP,AD,DP4 "${cons_filt_bam}" \
  | bcftools call -mv -Ov -o "${out_vcf}"

  local raw_total raw_mapped raw_cov cons_emitted cons_filtered cons_cov pct20 pct100 pct500 var_calls
  raw_total=$(awk '/in total/ {print $1; exit}' "${raw_flagstat}")
  raw_mapped=$(awk '/mapped \(/ {print $1; exit}' "${raw_flagstat}")
  raw_cov=$(mean_depth_from_file "${raw_depth}")
  cons_cov=$(mean_depth_from_file "${cons_depth}")
  pct20=$(pct_ge_depth "${cons_depth}" 20)
  pct100=$(pct_ge_depth "${cons_depth}" 100)
  pct500=$(pct_ge_depth "${cons_depth}" 500)
  cons_emitted=$(awk '/records emitted/ {print $1; exit}' "${call_log}" || true)
  [[ -n "${cons_emitted}" ]] || cons_emitted=$(samtools view -c "${cons_qn_bam}" || echo "0")
  cons_filtered=$(awk '/filtered consensus reads/ {print $1; exit}' "${filt_log}" || true)
  [[ -n "${cons_filtered}" ]] || cons_filtered=$(samtools view -c "${cons_filt_bam}" || echo "0")
  var_calls=$(grep -v '^#' "${out_vcf}" | wc -l | tr -d ' ')

  local summary_dir="${OUT_DIR}/summary"
  mkdir -p "${summary_dir}"
  local summary_tsv="${summary_dir}/pipeline_summary.tsv"
  if [[ ! -f "${summary_tsv}" ]]; then
    printf "sample\traw_reads\traw_mapped\tmean_target_cov_raw\tmean_target_cov_cons\tpct_target_ge_20x\tpct_target_ge_100x\tpct_target_ge_500x\tcons_emitted_reads\tcons_filtered_reads\tconsensus_variants\n" > "${summary_tsv}"
  fi
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
    "${s}" "${raw_total}" "${raw_mapped}" "${raw_cov}" "${cons_cov}" \
    "${pct20}" "${pct100}" "${pct500}" "${cons_emitted}" "${cons_filtered}" "${var_calls}" >> "${summary_tsv}"
}

while IFS= read -r s; do
  [[ -z "$s" ]] && continue
  IFS='|' read -r r1 r2 <<< "$(find_r1_r2 "$s")"
  [[ -n "$r1" && -f "$r1" ]] || { echo "Missing R1 for sample $s in ${FASTQ_DIR}" >&2; exit 1; }
  case "${MODE}" in
    fgbio) run_fgbio_sample "$s" "$r1" "$r2" ;;
    quick) run_quick_sample "$s" "$r1" "$r2" ;;
    both)
      run_fgbio_sample "$s" "$r1" "$r2"
      run_quick_sample "$s" "$r1" "$r2"
      ;;
    *) echo "Unknown mode: ${MODE}" >&2; usage ;;
  esac
done < <(detect_samples)