#!/usr/bin/env python3
"""Inspect R1/R2 FASTQ reads: lengths, base composition, Phred Q20/Q30, GC, and read duplicates."""

import argparse
from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path


def open_maybe_gz(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace")


def iter_fastq_records(path: Path, max_reads: int):
    count = 0
    with open_maybe_gz(path) as fh:
        while True:
            header = fh.readline()
            if not header:
                break
            seq = fh.readline().strip()
            plus = fh.readline()
            qual = fh.readline().strip()
            if not plus or not qual:
                break
            yield seq, qual
            count += 1
            if max_reads > 0 and count >= max_reads:
                break


def analyze_mate(
    path: Path,
    max_reads: int,
    phred_offset: int,
    umi_len: int,
    spacer_len: int,
    linker_seq: str,
    prefix_len: int = 20,
):
    lengths = Counter()
    pos_bases = defaultdict(Counter)
    pos_q_sum = defaultdict(int)
    pos_q_cnt = defaultdict(int)
    umi_counter = Counter()
    seq_counter = Counter()

    total = 0
    total_bases = 0
    gc_bases = 0
    q_sum_all = 0
    q20_bases = 0
    q30_bases = 0
    n_in_umi = 0
    linker_matches = 0

    for seq, qual in iter_fastq_records(path, max_reads):
        total += 1
        seq_u = seq.upper()
        rlen = len(seq_u)
        lengths[rlen] += 1
        seq_counter[seq_u] += 1

        for idx, base in enumerate(seq_u):
            pos_bases[idx][base] += 1
            if base in ("G", "C"):
                gc_bases += 1

        # Match quality length safely even if a read is truncated or padded
        q_len = min(len(qual), rlen)
        for idx in range(q_len):
            q_val = max(0, ord(qual[idx]) - phred_offset)
            q_sum_all += q_val
            total_bases += 1
            if q_val >= 20:
                q20_bases += 1
            if q_val >= 30:
                q30_bases += 1
            if idx < prefix_len:
                pos_q_sum[idx] += q_val
                pos_q_cnt[idx] += 1

        if umi_len > 0 and rlen >= umi_len:
            umi = seq_u[:umi_len]
            umi_counter[umi] += 1
            if "N" in umi:
                n_in_umi += 1

        if linker_seq:
            start = umi_len + spacer_len
            end = start + len(linker_seq)
            if rlen >= end and seq_u[start:end] == linker_seq.upper():
                linker_matches += 1

    dup_reads = sum(cnt - 1 for cnt in seq_counter.values() if cnt > 1)
    dup_rate_pct = round(dup_reads * 100.0 / total, 2) if total > 0 else 0.0
    gc_pct = round(gc_bases * 100.0 / total_bases, 2) if total_bases > 0 else 0.0
    mean_q = round(q_sum_all / total_bases, 2) if total_bases > 0 else 0.0
    pct_q20 = round(q20_bases * 100.0 / total_bases, 2) if total_bases > 0 else 0.0
    pct_q30 = round(q30_bases * 100.0 / total_bases, 2) if total_bases > 0 else 0.0

    cycle_summary = []
    max_pos = max(pos_bases.keys(), default=-1)
    for pos in range(max_pos + 1):
        c = pos_bases[pos]
        denom = sum(c.values()) or 1
        mean_pos_q = round(pos_q_sum[pos] / pos_q_cnt[pos], 2) if pos_q_cnt[pos] > 0 else None
        cycle_summary.append({
            "pos_0based": pos,
            "pos_1based": pos + 1,
            "A_pct": round(c["A"] / denom * 100, 2),
            "C_pct": round(c["C"] / denom * 100, 2),
            "G_pct": round(c["G"] / denom * 100, 2),
            "T_pct": round(c["T"] / denom * 100, 2),
            "N_pct": round(c["N"] / denom * 100, 2),
            "mean_q": mean_pos_q,
        })

    return {
        "file": str(path),
        "reads_inspected": total,
        "total_bases": total_bases,
        "gc_pct": gc_pct,
        "mean_q": mean_q,
        "pct_q20": pct_q20,
        "pct_q30": pct_q30,
        "exact_seq_duplicate_reads": dup_reads,
        "exact_seq_duplicate_pct": dup_rate_pct,
        "length_distribution": dict(sorted(lengths.items())),
        "unique_umi_prefixes": len(umi_counter) if umi_len > 0 else 0,
        "reads_with_N_in_umi": n_in_umi if umi_len > 0 else 0,
        "reads_with_N_in_umi_pct": round(n_in_umi / total * 100, 3) if (umi_len > 0 and total > 0) else 0.0,
        "linker_matches": linker_matches if linker_seq else None,
        "linker_match_pct": round(linker_matches / total * 100, 2) if (linker_seq and total > 0) else None,
        "per_cycle_composition": cycle_summary,
    }


def main():
    parser = argparse.ArgumentParser(description="Inspect R1/R2 FASTQ structure and quality before UMI extraction.")
    parser.add_argument("--r1", required=True, help="Input R1 FASTQ(.gz)")
    parser.add_argument("--r2", required=False, default="", help="Optional input R2 FASTQ(.gz)")
    parser.add_argument("--max-reads", type=int, default=50000, help="Max reads per mate to inspect (0 = all)")
    parser.add_argument("--phred-offset", type=int, default=33, help="FASTQ Phred ASCII offset (default: 33)")
    parser.add_argument("--umi-len", type=int, default=8, help="Expected UMI length at 5' start of R1")
    parser.add_argument("--spacer-len", type=int, default=12, help="Expected spacer/skip length after UMI before linker")
    parser.add_argument("--linker-seq", default="", help="Optional linker sequence expected after UMI + spacer")
    parser.add_argument("--out-json", required=True, help="Output JSON report path")
    parser.add_argument("--out-tsv", required=False, default="", help="Optional per-cycle TSV path")
    parser.add_argument("--out-metrics-tsv", required=False, default="", help="Optional flat QC metrics TSV path")
    args = parser.parse_args()

    r1_path = Path(args.r1)
    if not r1_path.is_file():
        raise FileNotFoundError(f"R1 file not found: {r1_path}")

    report = {
        "r1": analyze_mate(r1_path, args.max_reads, args.phred_offset, args.umi_len, args.spacer_len, args.linker_seq)
    }
    if args.r2:
        r2_path = Path(args.r2)
        if not r2_path.is_file():
            raise FileNotFoundError(f"R2 file not found: {r2_path}")
        report["r2"] = analyze_mate(r2_path, args.max_reads, args.phred_offset, 0, 0, "")

    out_json = Path(args.out_json)
    out_json.parent.mkdir(parents=True, exist_ok=True)
    with open(out_json, "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2, ensure_ascii=False)

    if args.out_tsv:
        out_tsv = Path(args.out_tsv)
        out_tsv.parent.mkdir(parents=True, exist_ok=True)
        with open(out_tsv, "w", encoding="utf-8") as fh:
            fh.write("mate\tpos_1based\tA_pct\tC_pct\tG_pct\tT_pct\tN_pct\tmean_q\n")
            for mate_name, mate_data in report.items():
                for row in mate_data["per_cycle_composition"]:
                    q_out = row["mean_q"] if row["mean_q"] is not None else "NA"
                    fh.write(
                        f"{mate_name}\t{row['pos_1based']}\t{row['A_pct']}\t{row['C_pct']}\t"
                        f"{row['G_pct']}\t{row['T_pct']}\t{row['N_pct']}\t{q_out}\n"
                    )

    if args.out_metrics_tsv:
        out_m = Path(args.out_metrics_tsv)
        out_m.parent.mkdir(parents=True, exist_ok=True)
        with open(out_m, "w", encoding="utf-8") as fh:
            fh.write(
                "mate\treads_inspected\ttotal_bases\tgc_pct\tmean_q\tpct_q20\tpct_q30\t"
                "exact_seq_duplicate_reads\texact_seq_duplicate_pct\tunique_umi_prefixes\treads_with_N_in_umi_pct\n"
            )
            for mate_name, m in report.items():
                fh.write(
                    f"{mate_name}\t{m['reads_inspected']}\t{m['total_bases']}\t{m['gc_pct']}\t"
                    f"{m['mean_q']}\t{m['pct_q20']}\t{m['pct_q30']}\t{m['exact_seq_duplicate_reads']}\t"
                    f"{m['exact_seq_duplicate_pct']}\t{m['unique_umi_prefixes']}\t{m['reads_with_N_in_umi_pct']}\n"
                )

    r1_m = report["r1"]
    print(
        f"[INFO] R1: reads={r1_m['reads_inspected']}, mean_q={r1_m['mean_q']}, "
        f"Q20={r1_m['pct_q20']}%, Q30={r1_m['pct_q30']}%, GC={r1_m['gc_pct']}%, dup={r1_m['exact_seq_duplicate_pct']}%"
    )
    if "r2" in report:
        r2_m = report["r2"]
        print(
            f"[INFO] R2: reads={r2_m['reads_inspected']}, mean_q={r2_m['mean_q']}, "
            f"Q20={r2_m['pct_q20']}%, Q30={r2_m['pct_q30']}%, GC={r2_m['gc_pct']}%, dup={r2_m['exact_seq_duplicate_pct']}%"
        )
    print(f"[INFO] Wrote UMI read QC report: {out_json}")


if __name__ == "__main__":
    main()