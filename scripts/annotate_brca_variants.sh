#!/usr/bin/env bash
set -euo pipefail

REF_FA=""
BED_FILE=""
GENCODE_GFF=""
CLINVAR_VCF=""
GNOMAD_VCF=""
VAR_DIR=""
OUT_DIR=""
VCF_SUFFIX=".fgbio_consensus.vcf"
BRCA2_REGION="chr13:32314972-32400768"
BRCA1_REGION="chr17:43044295-43125483"
SAMPLES=()

usage() {
  echo "Usage: $0 --ref FA --bed BED --gencode-gff GFF --clinvar-vcf VCF --var-dir DIR --out-dir DIR [--vcf-suffix SUF] [--gnomad-vcf VCF] [--brca2-region REG] [--brca1-region REG] [--samples S1 S2 ...]" >&2
  exit 1
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --ref) REF_FA="$2"; shift 2 ;;
    --bed) BED_FILE="$2"; shift 2 ;;
    --gencode-gff) GENCODE_GFF="$2"; shift 2 ;;
    --clinvar-vcf) CLINVAR_VCF="$2"; shift 2 ;;
    --gnomad-vcf) GNOMAD_VCF="$2"; shift 2 ;;
    --var-dir) VAR_DIR="$2"; shift 2 ;;
    --out-dir) OUT_DIR="$2"; shift 2 ;;
    --vcf-suffix) VCF_SUFFIX="$2"; shift 2 ;;
    --brca2-region) BRCA2_REGION="$2"; shift 2 ;;
    --brca1-region) BRCA1_REGION="$2"; shift 2 ;;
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

: "${REF_FA:?}" "${BED_FILE:?}" "${GENCODE_GFF:?}" "${CLINVAR_VCF:?}" "${VAR_DIR:?}" "${OUT_DIR:?}"

mkdir -p "${OUT_DIR}"
CACHE_DIR="${OUT_DIR}/cache"
mkdir -p "${CACHE_DIR}"

echo "[INFO] Preparing annotation cache in ${CACHE_DIR}" >&2

FIXED_GFF="${CACHE_DIR}/brca1_brca2_csq_fixed.gff3.gz"
if [[ ! -f "${FIXED_GFF}" || ! -f "${FIXED_GFF}.tbi" ]]; then
  echo "[INFO] Filtering and sorting GENCODE GFF3 for BRCA1/BRCA2..." >&2
  tmp_gff="$(mktemp /tmp/brca_csq.XXXXXX.gff3)"
  trap 'rm -f "${tmp_gff}"' EXIT
  {
    zcat "${GENCODE_GFF}" | awk -F'\t' '/^#/'
    zcat "${GENCODE_GFF}" \
      | awk -F'\t' -v OFS='\t' '!/^#/ {
          if ($1=="chr13" && $5>=32300000 && $4<=32420000) print;
          else if ($1=="chr17" && $5>=43030000 && $4<=43140000) print;
        }' \
      | sort -t$'\t' -S 1G -T /tmp -s -k1,1 -k4,4n
  } > "${tmp_gff}"
  bgzip -f -c "${tmp_gff}" > "${FIXED_GFF}"
  tabix -f -p gff "${FIXED_GFF}"
  rm -f "${tmp_gff}"
  trap - EXIT
fi

CLINVAR_SUB="${CACHE_DIR}/clinvar_brca.vcf.gz"
if [[ ! -f "${CLINVAR_SUB}" || ! -f "${CLINVAR_SUB}.tbi" ]]; then
  echo "[INFO] Subsetting ClinVar to BRCA2 and BRCA1 regions..." >&2
  bcftools view -r "${BRCA2_REGION},${BRCA1_REGION}" -Oz -o "${CLINVAR_SUB}" "${CLINVAR_VCF}"
  tabix -f -p vcf "${CLINVAR_SUB}"
fi

GFF_FEATURES_TSV="${CACHE_DIR}/brca_gff_features.tsv"
if [[ ! -f "${GFF_FEATURES_TSV}" ]]; then
  zgrep -v '^#' "${FIXED_GFF}" \
    | awk -F'\t' -v OFS='\t' '
      $3=="exon" || $3=="CDS" || $3=="five_prime_UTR" || $3=="three_prime_UTR" || $3=="gene" {
        gname="."; tid=".";
        n=split($9, a, ";");
        for (i=1; i<=n; i++) {
          if (a[i] ~ /^gene_name=/) { sub(/^gene_name=/, "", a[i]); gname=a[i]; }
          if (a[i] ~ /^transcript_id=/) { sub(/^transcript_id=/, "", a[i]); tid=a[i]; }
        }
        print $1, $4, $5, $3, gname, tid;
      }' > "${GFF_FEATURES_TSV}"
fi

find_sample_vcf() {
  local s="$1"
  local base_root
  base_root="$(dirname "${VAR_DIR}")"
  local candidates=(
    "${base_root}/samples/${s}/final/${s}${VCF_SUFFIX}"
    "${VAR_DIR}/${s}/final/${s}${VCF_SUFFIX}"
    "${VAR_DIR}/${s}${VCF_SUFFIX}"
  )
  for c in "${candidates[@]}"; do
    if [[ -f "$c" ]]; then
      echo "$c"
      return 0
    fi
  done
  return 1
}

sample_list=()
if [[ "${#SAMPLES[@]}" -gt 0 ]]; then
  sample_list=("${SAMPLES[@]}")
else
  shopt -s nullglob
  for v in "${VAR_DIR}"/*/final/*"${VCF_SUFFIX}" "${VAR_DIR}"/*"${VCF_SUFFIX}"; do
    [[ -f "$v" ]] || continue
    bn=$(basename "$v")
    sample_list+=("${bn%"${VCF_SUFFIX}"}")
  done
  shopt -u nullglob
fi

IFS=$'\n' read -r -d '' -a uniq_samples < <(printf '%s\n' "${sample_list[@]}" | awk 'NF && !seen[$0]++') || true

ALL_TSV="${OUT_DIR}/all_samples_raw_query.tsv"
HEADER="sample\tchrom\tpos\tref\talt\tqual\tfilter\tgt\tfmt_dp\tinfo_dp\tad\tdp4\tbcsq\tclinvar_id\tclnsig\tclndn\tsample_af\tgnomad_af"
printf "%b\n" "${HEADER}" > "${ALL_TSV}"

for s in "${uniq_samples[@]}"; do
  in_vcf="$(find_sample_vcf "$s" || true)"
  [[ -n "${in_vcf}" && -f "${in_vcf}" ]] || { echo "[WARN] VCF not found for sample $s; skipping." >&2; continue; }

  echo "[INFO] Annotating sample ${s} from ${in_vcf}..." >&2
  s_final="$(dirname "${in_vcf}")"
  mkdir -p "${s_final}"
  ann_vcf="${s_final}/${s}.csq_clinvar.vcf.gz"
  s_tsv="${s_final}/${s}.raw_query.tsv"

  tmp_norm="$(mktemp /tmp/brca_norm.XXXXXX.vcf.gz)"
  bcftools norm -m -any -f "${REF_FA}" -Oz -o "${tmp_norm}" "${in_vcf}"
  bcftools index -f -t "${tmp_norm}"

  bcftools annotate -a "${CLINVAR_SUB}" -c ID,INFO/CLNSIG,INFO/CLNDN -Oz -o "${ann_vcf}" "${tmp_norm}"
  tabix -f -p vcf "${ann_vcf}"
  rm -f "${tmp_norm}" "${tmp_norm}.tbi"

  tmp_query="$(mktemp /tmp/brca_q.XXXXXX.tsv)"
  bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER[\t%GT][\t%DP]\t%INFO/DP[\t%AD]\t%INFO/DP4\t%ID\t%INFO/CLNSIG\t%INFO/CLNDN\n' "${ann_vcf}" > "${tmp_query}"

  printf "%b\n" "${HEADER}" > "${s_tsv}"
  python3 - "${GFF_FEATURES_TSV}" "${tmp_query}" "$s" >> "${s_tsv}" << 'PYEOF'
import sys

gff_path, q_path, sample_name = sys.argv[1:4]
features = []
with open(gff_path, encoding="utf-8") as fh:
    for line in fh:
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 6:
            continue
        chrom, start, end, ftype, gname, tid = parts[0], int(parts[1]), int(parts[2]), parts[3], parts[4], parts[5]
        features.append((chrom, start, end, ftype, gname, tid))

def calc_af(ad_str):
    if not ad_str or ad_str == ".":
        return "."
    vals = []
    for x in ad_str.split(","):
        x = x.strip()
        if x.isdigit():
            vals.append(int(x))
    if len(vals) >= 2 and sum(vals) > 0:
        return f"{vals[1] / sum(vals):.4f}"
    return "."

with open(q_path, encoding="utf-8") as qh:
    for line in qh:
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 14:
            continue
        chrom, pos, ref, alt, qual, flt, gt, fmt_dp, info_dp, ad, dp4, cv_id, clnsig, clndn = parts[:14]
        p = int(pos)
        hits = []
        for fchrom, fstart, fend, ftype, gname, tid in features:
            if fchrom == chrom and fstart <= p <= fend:
                hits.append(f"{ftype}:{gname}:{tid}")
        bcsq = "|".join(hits) if hits else "intergenic_or_intronic"
        saf = calc_af(ad)
        print("\t".join([
            sample_name, chrom, pos, ref, alt, qual, flt, gt,
            fmt_dp, info_dp, ad, dp4, bcsq, cv_id, clnsig, clndn, saf, "."
        ]))
PYEOF
  rm -f "${tmp_query}"
  tail -n +2 "${s_tsv}" >> "${ALL_TSV}"
done