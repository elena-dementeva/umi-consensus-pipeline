#!/usr/bin/env python3
"""Evaluate and compare quick (no-UMI) vs fgbio UMI-consensus pipeline metrics per sample."""

import argparse
import csv
from pathlib import Path
import subprocess


def count_vcf_variants(vcf_path: Path) -> int:
    if not vcf_path.is_file():
        return 0
    cnt = 0
    with open(vcf_path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line and not line.startswith("#"):
                cnt += 1
    return cnt


def count_primary_mapped_reads(bam_path: Path) -> int:
    if not bam_path.is_file():
        return 0
    res = subprocess.run(
        ["samtools", "view", "-c", "-F", "260", str(bam_path)],
        capture_output=True,
        text=True,
        check=True,
    )
    return int(res.stdout.strip() or 0)


def mean_consensus_read_length(bam_path: Path) -> float:
    if not bam_path.is_file():
        return 0.0
    res = subprocess.run(
        ["samtools", "view", "-F", "260", str(bam_path)],
        capture_output=True,
        text=True,
        check=True,
    )
    total_len = 0
    n_reads = 0
    for line in res.stdout.splitlines():
        parts = line.split("\t")
        if len(parts) >= 10 and parts[9] != "*":
            total_len += len(parts[9])
            n_reads += 1
    return round(total_len / n_reads, 2) if n_reads > 0 else 0.0


def target_point_depths(bam_path: Path, coords: list[tuple[str, int]]) -> dict[str, int]:
    depths = {f"{chrom}:{pos}": 0 for chrom, pos in coords}
    if not bam_path.is_file() or not coords:
        return depths
    for chrom, pos in coords:
        region = f"{chrom}:{pos}-{pos}"
        res = subprocess.run(
            ["samtools", "depth", "-r", region, str(bam_path)],
            capture_output=True,
            text=True,
            check=True,
        )
        for line in res.stdout.splitlines():
            parts = line.split("\t")
            if len(parts) >= 3:
                depths[f"{parts[0]}:{parts[1]}"] = int(parts[2])
    return depths


def load_summary_map(summary_tsv: Path) -> dict[str, dict[str, str]]:
    out = {}
    if not summary_tsv or not summary_tsv.is_file():
        return out
    with open(summary_tsv, "r", encoding="utf-8", errors="replace") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            s = row.get("sample", "").strip()
            if s:
                out[s] = row
    return out


def parse_coords(coords_list: list[str]) -> list[tuple[str, int]]:
    parsed = []
    for item in coords_list:
        chrom, pos_s = item.strip().split(":")
        parsed.append((chrom.strip(), int(pos_s.strip())))
    return parsed


def resolve_sample_paths(base_dir: Path | None, sample: str, kind: str) -> Path:
    """Support per-sample layout (samples/<s">/...) with fallback to legacy flat layout."""
    if base_dir is None:
        return Path("/nonexistent")
    candidates = {
        "quick_vcf": [
            base_dir / "samples" / sample / "variants" / f"{sample}.quick_raw.vcf",
            base_dir / "variants" / f"{sample}.quick_raw.vcf",
        ],
        "quick_bam": [
            base_dir / "samples" / sample / "bam" / f"{sample}.quick.sorted.bam",
            base_dir / "bam" / f"{sample}.quick.sorted.bam",
        ],
        "fgbio_vcf": [
            base_dir / "samples" / sample / "variants" / f"{sample}.fgbio_consensus.vcf",
            base_dir / "variants" / f"{sample}.fgbio_consensus.vcf",
        ],
        "fgbio_bam": [
            base_dir / "samples" / sample / "consensus" / f"{sample}.cons.filtered.sorted.bam",
            base_dir / "consensus" / f"{sample}.cons.filtered.sorted.bam",
        ],
    }[kind]
    for p in candidates:
        if p.is_file():
            return p
    return candidates[0]


def main():
    parser = argparse.ArgumentParser(description="Compare quick vs fgbio pipeline metrics.")
    parser.add_argument("--mode", choices=["quick", "fgbio", "both"], default="both")
    parser.add_argument("--samples", nargs="+", required=True)
    parser.add_argument("--fgbio-dir", default="")
    parser.add_argument("--quick-dir", default="")
    parser.add_argument("--summary-tsv", default="")
    parser.add_argument("--coords", nargs="*", default=["chr13:32332592", "chr13:32337751", "chr17:43082453", "chr17:43092919"])
    parser.add_argument("--out-tsv", required=True)
    parser.add_argument("--counts-tsv", required=False, default="")
    args = parser.parse_args()

    coords = parse_coords(args.coords)
    summary_map = load_summary_map(Path(args.summary_tsv)) if args.summary_tsv else {}
    fgbio_dir = Path(args.fgbio_dir) if args.fgbio_dir else None
    quick_dir = Path(args.quick_dir) if args.quick_dir else None

    out_path = Path(args.out_tsv)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    counts_path = Path(args.counts_tsv) if args.counts_tsv else out_path.parent / "quick_vs_fgbio_counts.tsv"
    counts_path.parent.mkdir(parents=True, exist_ok=True)

    coord_cols = []
    for c_key in [f"{c}:{p}" for c, p in coords]:
        coord_cols.extend([f"quick_dp_{c_key}", f"fgbio_dp_{c_key}"])

    fieldnames = [
        "sample",
        "quick_variants",
        "fgbio_variants",
        "quick_primary_mapped_reads",
        "fgbio_primary_mapped_reads",
        "fgbio_cons_mean_len",
        "umi_families_total",
        "cons_retention_pct",
        "cons_masked_rate_pct",
        "mean_target_cov_raw",
        "mean_target_cov_cons",
        "pct_target_ge20x_cons",
        "pct_target_ge100x_cons",
        "pct_target_ge500x_cons",
    ] + coord_cols

    counts_fields = [
        "sample",
        "quick_variants",
        "fgbio_variants",
        "variant_delta_fgbio_minus_quick",
        "quick_primary_mapped_reads",
        "fgbio_primary_mapped_reads",
        "fgbio_cons_mean_len",
    ]

    main_rows = []
    count_rows = []

    for s in args.samples:
        q_vcf = resolve_sample_paths(quick_dir, s, "quick_vcf")
        q_bam = resolve_sample_paths(quick_dir, s, "quick_bam")
        f_vcf = resolve_sample_paths(fgbio_dir, s, "fgbio_vcf")
        f_bam = resolve_sample_paths(fgbio_dir, s, "fgbio_bam")

        q_vars = count_vcf_variants(q_vcf) if args.mode in ("quick", "both") else 0
        f_vars = count_vcf_variants(f_vcf) if args.mode in ("fgbio", "both") else 0

        q_reads = count_primary_mapped_reads(q_bam) if args.mode in ("quick", "both") else 0
        f_reads = count_primary_mapped_reads(f_bam) if args.mode in ("fgbio", "both") else 0
        f_mean_len = mean_consensus_read_length(f_bam) if args.mode in ("fgbio", "both") else 0.0

        q_depths = target_point_depths(q_bam, coords) if args.mode in ("quick", "both") else {f"{c}:{p}": 0 for c, p in coords}
        f_depths = target_point_depths(f_bam, coords) if args.mode in ("fgbio", "both") else {f"{c}:{p}": 0 for c, p in coords}

        s_info = summary_map.get(s, {})
        row = {
            "sample": s,
            "quick_variants": q_vars,
            "fgbio_variants": f_vars,
            "quick_primary_mapped_reads": q_reads,
            "fgbio_primary_mapped_reads": f_reads,
            "fgbio_cons_mean_len": f_mean_len,
            "umi_families_total": s_info.get("umi_families_total", "NA"),
            "cons_retention_pct": s_info.get("cons_retention_pct", "NA"),
            "cons_masked_rate_pct": s_info.get("cons_masked_rate_pct", "NA"),
            "mean_target_cov_raw": s_info.get("mean_target_cov_raw", "NA"),
            "mean_target_cov_cons": s_info.get("mean_target_cov_cons", "NA"),
            "pct_target_ge20x_cons": s_info.get("pct_target_ge20x_cons", "NA"),
            "pct_target_ge100x_cons": s_info.get("pct_target_ge100x_cons", "NA"),
            "pct_target_ge500x_cons": s_info.get("pct_target_ge500x_cons", "NA"),
        }
        for c, p in coords:
            key = f"{c}:{p}"
            row[f"quick_dp_{key}"] = q_depths[key]
            row[f"fgbio_dp_{key}"] = f_depths[key]

        main_rows.append(row)
        count_rows.append({
            "sample": s,
            "quick_variants": q_vars,
            "fgbio_variants": f_vars,
            "variant_delta_fgbio_minus_quick": f_vars - q_vars,
            "quick_primary_mapped_reads": q_reads,
            "fgbio_primary_mapped_reads": f_reads,
            "fgbio_cons_mean_len": f_mean_len,
        })

    with open(out_path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(main_rows)

    with open(counts_path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=counts_fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(count_rows)

    print(f"[INFO] Wrote pipeline comparison TSV: {out_path}")
    print(f"[INFO] Wrote quick vs fgbio counts TSV: {counts_path}")


if __name__ == "__main__":
    main()