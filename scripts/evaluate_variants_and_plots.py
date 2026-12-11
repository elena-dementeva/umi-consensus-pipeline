#!/usr/bin/env python3
"""Compute variant QC/VAF/strand-bias metrics, clinical summary, and cohort + per-sample plots."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


CONSEQUENCE_PRIORITY = [
    "frameshift",
    "stop_gained",
    "stop_lost",
    "start_lost",
    "splice_donor",
    "splice_acceptor",
    "missense",
    "inframe_insertion",
    "inframe_deletion",
    "synonymous",
    "5_prime_utr",
    "3_prime_utr",
    "intron",
    "non_coding",
]


def parse_region_span(region_str: str, fallback_start: int, fallback_end: int) -> tuple[str, int, int]:
    if not region_str or ":" not in region_str or "-" not in region_str:
        return "", fallback_start, fallback_end
    chrom, span = region_str.strip().split(":", 1)
    start_s, end_s = span.split("-", 1)
    try:
        return chrom.strip(), int(start_s.strip()), int(end_s.strip())
    except ValueError:
        return chrom.strip(), fallback_start, fallback_end


def parse_ad_and_vaf(ad_str: str):
    if not ad_str or ad_str in (".", "NA"):
        return None, None, None
    parts = str(ad_str).split(",")
    if len(parts) < 2:
        return None, None, None
    try:
        ref_d = int(parts[0])
        alt_d = sum(int(x) for x in parts[1:] if x not in (".", ""))
        tot = ref_d + alt_d
        vaf = (alt_d / tot) if tot > 0 else None
        return ref_d, alt_d, vaf
    except ValueError:
        return None, None, None


def parse_dp4_strand_bias(dp4_str: str):
    if not dp4_str or dp4_str in (".", "NA"):
        return None, None, None, None, None, False
    parts = str(dp4_str).split(",")
    if len(parts) != 4:
        return None, None, None, None, None, False
    try:
        rf, rr, af_f, af_r = [int(x) for x in parts]
        alt_tot = af_f + af_r
        fwd_pct = round(af_f * 100.0 / alt_tot, 1) if alt_tot > 0 else None
        single_strand = (alt_tot > 0) and ((af_f == 0) or (af_r == 0))
        return rf, rr, af_f, af_r, fwd_pct, single_strand
    except ValueError:
        return None, None, None, None, None, False


def consequence_rank(csq_term: str) -> int:
    low = csq_term.lower()
    for idx, key in enumerate(CONSEQUENCE_PRIORITY):
        if key in low:
            return idx
    return len(CONSEQUENCE_PRIORITY)


def parse_bcsq(bcsq_str: str, chrom: str, canonical_pref: dict[str, str]):
    if not bcsq_str or bcsq_str in (".", "NA"):
        return "unknown", "NA", "NA", "NA"

    entries = [e.strip() for e in str(bcsq_str).split(",") if e.strip()]
    parsed = []
    uniq_consequences = []

    for e in entries:
        fields = e.split("|")
        csq = fields[0] if len(fields) >= 1 else "unknown"
        tx = fields[2] if len(fields) >= 3 else "NA"
        biotype = fields[3] if len(fields) >= 4 else "NA"
        aa_chg = fields[5] if len(fields) >= 6 and fields[5] else "NA"
        dna_chg = fields[6] if len(fields) >= 7 and fields[6] else "NA"

        short_csq = csq.split("&")[0]
        if short_csq not in uniq_consequences:
            uniq_consequences.append(short_csq)

        pref_tx = canonical_pref.get(chrom, "")
        is_canon = 1 if (pref_tx and tx.startswith(pref_tx)) else 0
        is_coding = 1 if biotype == "protein_coding" else 0
        rank = consequence_rank(csq)
        parsed.append((-is_canon, -is_coding, rank, short_csq, tx, aa_chg, dna_chg))

    parsed.sort()
    _, _, _, best_csq, best_tx, best_aa, best_dna = parsed[0]
    summary_csq = ",".join(uniq_consequences[:4]) + ("..." if len(uniq_consequences) > 4 else "")
    return best_csq, summary_csq, best_tx, f"{best_dna} ({best_aa})" if best_aa != "NA" else best_dna


def infer_gene(chrom: str, bcsq_str: str, brca2_chr: str, brca1_chr: str) -> str:
    if bcsq_str and "ENSG00000139618" in bcsq_str:
        return "BRCA2"
    if bcsq_str and "ENSG00000012048" in bcsq_str:
        return "BRCA1"
    if chrom == brca2_chr:
        return "BRCA2"
    if chrom == brca1_chr:
        return "BRCA1"
    return chrom


def acmg_preliminary_note(clnsig: str, gnomad_af_str: str, vaf_val):
    sig = (clnsig or "").lower()
    af_val = None
    try:
        if gnomad_af_str not in ("", ".", "NA", None):
            af_val = float(str(gnomad_af_str).split(",")[0])
    except ValueError:
        af_val = None

    if "benign" in sig and "likely" not in sig:
        return "Review-only: ClinVar Benign (BA1/BS1 context; confirm manually)"
    if "likely_benign" in sig:
        return "Review-only: ClinVar Likely benign (confirm manually)"
    if "pathogenic" in sig and "likely" not in sig:
        return "Priority review: ClinVar Pathogenic (PVS1/PS/PM curation required)"
    if "likely_pathogenic" in sig:
        return "Priority review: ClinVar Likely pathogenic (curate ACMG criteria)"
    if "uncertain" in sig or "vus" in sig:
        return "Manual curation needed: ClinVar VUS (PM2/PP3/functional check)"
    if af_val is not None and af_val > 0.05:
        return "Review-only: High population AF > 0.05"
    if vaf_val is not None and vaf_val < 0.05:
        return "Low-VAF candidate (<5%): check UMI support & strand bias"
    return "Manual ACMG/AMP review required"


def plot_vaf_qc(df: pd.DataFrame, out_png: Path, min_dp: int, min_qual: float, min_vaf: float):
    fig, axes = plt.subplots(1, 2, figsize=(14, 5.8), sharey=True)
    fig.patch.set_facecolor("white")

    consequences = sorted(df["consequence_group"].dropna().unique())
    palette = plt.cm.tab10(np.linspace(0, 0.9, max(len(consequences), 1)))
    color_map = {c: palette[i] for i, c in enumerate(consequences)}

    markers = ["o", "s", "^", "D", "P", "X", "v", "<", ">"]
    samples = sorted(df["sample"].dropna().unique())
    marker_map = {s: markers[i % len(markers)] for i, s in enumerate(samples)}

    for ax in axes:
        ax.axhspan(0.35, 0.65, color="#e6f2fa", alpha=0.65)
        ax.axhline(0.50, color="#1f4e78", linestyle="--", linewidth=1.0, alpha=0.8)
        ax.axhline(min_vaf, color="#b22222", linestyle=":", linewidth=1.1, alpha=0.85)
        ax.grid(True, linestyle="--", alpha=0.35)
        ax.set_ylabel("VAF (ALT / (REF + ALT))")
        ax.set_ylim(-0.03, 1.05)

    axes[0].axvline(min_dp, color="#555555", linestyle=":", linewidth=1.1)
    axes[0].set_xlabel("Allelic Depth / Read Depth (DP)")
    axes[0].set_title("VAF vs Depth (DP)")

    axes[1].axvline(min_qual, color="#555555", linestyle=":", linewidth=1.1)
    axes[1].set_xlabel("Variant Quality (QUAL)")
    axes[1].set_title("VAF vs QUAL")

    left_labels = []
    right_labels = []

    for _, r in df.iterrows():
        c = color_map.get(r["consequence_group"], "#333333")
        m = marker_map.get(r["sample"], "o")
        lbl = f"{r['gene']}:{r['pos_num']}{r['ref']}>{r['alt']}"
        axes[0].scatter(r["dp_num"], r["vaf"], color=c, marker=m, s=70, edgecolors="black", linewidths=0.7, zorder=4)
        axes[1].scatter(r["qual_num"], r["vaf"], color=c, marker=m, s=70, edgecolors="black", linewidths=0.7, zorder=4)
        left_labels.append((r["dp_num"], r["vaf"], lbl))
        right_labels.append((r["qual_num"], r["vaf"], lbl))

    def place_non_overlapping(ax, items, x_min, x_max):
        items_sorted = sorted(items, key=lambda t: (-t[1], t[0]))
        placed_y = []
        span_x = max(x_max - x_min, 1.0)
        for x_val, y_val, text in items_sorted:
            dx = 0.02 * span_x if x_val < x_min + 0.72 * span_x else -0.18 * span_x
            y_cand = min(max(y_val + 0.02, 0.02), 0.98)
            attempts = 0
            while any(abs(y_cand - py) < 0.045 for py in placed_y) and attempts < 12:
                y_cand = y_cand - 0.05 if y_cand > 0.25 else y_cand + 0.05
                attempts += 1
            placed_y.append(y_cand)
            ax.annotate(
                text,
                xy=(x_val, y_val),
                xytext=(x_val + dx, y_cand),
                fontsize=7.5,
                ha="left" if dx >= 0 else "right",
                va="center",
                arrowprops=dict(arrowstyle="-", lw=0.6, color="#666666", alpha=0.7),
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.75),
                zorder=5,
            )

    if len(df) > 0:
        x0_min, x0_max = axes[0].get_xlim()
        x1_min, x1_max = axes[1].get_xlim()
        place_non_overlapping(axes[0], left_labels, x0_min, x0_max)
        place_non_overlapping(axes[1], right_labels, x1_min, x1_max)

    handles = [
        plt.Line2D([0], [0], marker="o", color="w", label=c, markerfacecolor=color_map[c], markeredgecolor="black", markersize=7)
        for c in consequences
    ] + [
        plt.Line2D([0], [0], marker=marker_map[s], color="w", label=f"Sample: {s}", markerfacecolor="#888888", markeredgecolor="black", markersize=7)
        for s in samples
    ] + [
        plt.Line2D([0], [0], color="#1f4e78", linestyle="--", label="Expected het VAF (0.50)"),
        plt.Line2D([0], [0], color="#b22222", linestyle=":", label=f"Min VAF cutoff ({min_vaf:.2f})"),
    ]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 1.03), ncol=min(len(handles), 4), frameon=True, fontsize=8)
    fig.tight_layout(rect=[0, 0, 1, 0.90])
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=200, bbox_inches="tight")
    plt.close(fig)


def plot_variant_matrix(df: pd.DataFrame, out_png: Path):
    samples = sorted(df["sample"].unique())
    df = df.copy()
    df["var_label"] = df.apply(
        lambda r: f"{r['gene']} {r['chrom']}:{r['pos_num']} {r['ref']}>{r['alt']} ({r['aa_dna']})", axis=1
    )

    out_png.parent.mkdir(parents=True, exist_ok=True)
    if len(samples) >= 2:
        piv = df.pivot_table(index="var_label", columns="sample", values="vaf", aggfunc="max", fill_value=0.0)
        fig, ax = plt.subplots(figsize=(max(6, 1.5 * len(samples) + 4), max(4, 0.45 * len(piv) + 2)))
        im = ax.imshow(piv.values, aspect="auto", vmin=0.0, vmax=1.0, cmap="YlGnBu")
        ax.set_xticks(range(len(piv.columns)))
        ax.set_xticklabels(piv.columns, rotation=25, ha="right", fontsize=9)
        ax.set_yticks(range(len(piv.index)))
        ax.set_yticklabels(piv.index, fontsize=8.5)
        for i in range(piv.shape[0]):
            for j in range(piv.shape[1]):
                val = piv.values[i, j]
                txt_col = "white" if val > 0.55 else "black"
                ax.text(j, i, f"{val:.2f}" if val > 0 else "—", ha="center", va="center", color=txt_col, fontsize=8)
        cbar = fig.colorbar(im, ax=ax)
        cbar.set_label("VAF")
        ax.set_title("Variant x Sample Matrix (VAF)")
    else:
        s_name = samples[0]
        sub = df.sort_values(["chrom", "pos_num"])
        fig, ax = plt.subplots(figsize=(9, max(3.5, 0.65 * len(sub) + 1.8)))
        y_pos = np.arange(len(sub))
        bars = ax.barh(y_pos, sub["vaf"], color="#2b6cb0", alpha=0.85, height=0.55)
        ax.axvline(0.50, color="#1f4e78", linestyle="--", linewidth=1.0, label="Het VAF (0.50)")
        ax.set_yticks(y_pos)
        ax.set_yticklabels(sub["var_label"], fontsize=8.5)
        ax.set_xlim(0, 1.05)
        ax.set_xlabel("VAF")
        ax.set_title(f"Detected Variants & VAF — {s_name}")
        for bar, (_, r) in zip(bars, sub.iterrows()):
            w = bar.get_width()
            ax.text(
                w + 0.02,
                bar.get_y() + bar.get_height() / 2,
                f"VAF={w:.2f} | DP={int(r['dp_num'])} | QUAL={r['qual_num']:.1f}",
                va="center",
                ha="left",
                fontsize=8,
            )
        ax.legend(loc="lower right", fontsize=8)

    fig.tight_layout()
    fig.savefig(out_png, dpi=200, bbox_inches="tight")
    plt.close(fig)


def plot_locus_map(
    df: pd.DataFrame,
    out_png: Path,
    brca2_spec: tuple[str, int, int],
    brca1_spec: tuple[str, int, int],
    brca2_tx: str,
    brca1_tx: str,
):
    fig, axes = plt.subplots(2, 1, figsize=(13, 6.6))
    c2_chr, c2_start, c2_end = brca2_spec
    c1_chr, c1_start, c1_end = brca1_spec
    specs = [
        (axes[0], c2_chr, f"BRCA2 ({brca2_tx})", c2_start, c2_end),
        (axes[1], c1_chr, f"BRCA1 ({brca1_tx})", c1_start, c1_end),
    ]

    for ax, chrom, title, start_bp, end_bp in specs:
        ax.hlines(0, start_bp, end_bp, colors="#5c728a", linewidth=5, zorder=2)
        ax.set_xlim(start_bp - 1000, end_bp + 1000)
        ax.set_ylim(-1.6, 1.6)
        ax.set_yticks([])
        ax.set_xlabel(f"GRCh38 ({chrom}, bp)")
        ax.set_title(title, loc="left", fontweight="bold", fontsize=10)
        ax.grid(True, axis="x", linestyle="--", alpha=0.35)
        for spine in ["top", "left", "right"]:
            ax.spines[spine].set_visible(False)

        sub = df[df["chrom"] == chrom].sort_values("pos_num")
        for idx, (_, r) in enumerate(sub.iterrows()):
            pos = r["pos_num"]
            is_above = (idx % 2 == 0)
            y_box = 0.85 if is_above else -0.85
            col = "#d95f02" if "missense" in r["consequence_group"] else ("#1b9e77" if "synonymous" in r["consequence_group"] else "#7570b3")
            ax.scatter([pos], [0], color=col, s=65, edgecolors="black", zorder=4)
            clin_txt = f"CV:{r['clinvar_id']} ({r['clnsig']})" if r["clinvar_id"] not in ("", ".", "NA") else "ClinVar:NA"
            box_txt = f"{r['aa_dna']} ({r['ref']}>{r['alt']})\n{r['sample']} | VAF={r['vaf']:.2f} | {clin_txt}"
            ax.annotate(
                box_txt,
                xy=(pos, 0),
                xytext=(pos, y_box),
                ha="center",
                va="center",
                fontsize=7.5,
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=col, lw=1.2),
                arrowprops=dict(arrowstyle="-", color=col, lw=1.1),
                zorder=5,
            )

    fig.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=200, bbox_inches="tight")
    plt.close(fig)


def plot_umi_coverage_qc(summary_df: pd.DataFrame, out_png: Path):
    if summary_df is None or summary_df.empty:
        return
    req_cols = {"sample", "mean_target_cov_raw", "mean_target_cov_cons", "cons_emitted_reads", "cons_filtered_reads"}
    if not req_cols.issubset(set(summary_df.columns)):
        return

    df_s = summary_df.copy()
    for c in ["mean_target_cov_raw", "mean_target_cov_cons", "cons_emitted_reads", "cons_filtered_reads"]:
        df_s[c] = pd.to_numeric(df_s[c], errors="coerce").fillna(0)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5))
    x = np.arange(len(df_s))
    w = 0.36

    ax1.bar(x - w / 2, df_s["mean_target_cov_raw"], width=w, label="Raw mean target cov (X)", color="#90a4ae")
    ax1.bar(x + w / 2, df_s["mean_target_cov_cons"], width=w, label="Consensus mean target cov (X)", color="#1f78b4")
    ax1.set_xticks(x)
    ax1.set_xticklabels(df_s["sample"], rotation=20, ha="right", fontsize=8.5)
    ax1.set_ylabel("Mean Target Depth (X)")
    ax1.set_title("Target Coverage: Raw vs Filtered Consensus")
    ax1.legend(fontsize=8)
    ax1.grid(True, axis="y", linestyle="--", alpha=0.35)

    ax2.bar(x - w / 2, df_s["cons_emitted_reads"], width=w, label="Consensus emitted reads", color="#4daf4a")
    ax2.bar(x + w / 2, df_s["cons_filtered_reads"], width=w, label="Consensus filtered reads", color="#006d2c")
    ax2.set_xticks(x)
    ax2.set_xticklabels(df_s["sample"], rotation=20, ha="right", fontsize=8.5)
    ax2.set_ylabel("Consensus Read Count")
    ax2.set_title("Consensus Reads: Emitted vs Filtered")
    ax2.legend(fontsize=8)
    ax2.grid(True, axis="y", linestyle="--", alpha=0.35)

    fig.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=200, bbox_inches="tight")
    plt.close(fig)


def write_sample_outputs(
    s: str,
    s_df: pd.DataFrame,
    s_qc_df: pd.DataFrame,
    s_clin_df: pd.DataFrame,
    sample_out_dir: Path,
    min_dp: int,
    min_qual: float,
    min_vaf: float,
    brca2_spec: tuple[str, int, int],
    brca1_spec: tuple[str, int, int],
    brca2_tx: str,
    brca1_tx: str,
    s_summary_df: pd.DataFrame | None,
):
    sample_out_dir.mkdir(parents=True, exist_ok=True)
    passed_df = s_df[s_df["qc_pass"]].copy()

    passed_df.to_csv(sample_out_dir / f"{s}.filtered_variants.tsv", sep="\t", index=False)
    s_df.to_csv(sample_out_dir / f"{s}.all_evaluated_variants.tsv", sep="\t", index=False)
    s_qc_df.to_csv(sample_out_dir / f"{s}.qc_summary.tsv", sep="\t", index=False)
    s_clin_df.to_csv(sample_out_dir / f"{s}.clinical_variant_summary.tsv", sep="\t", index=False)

    plot_vaf_qc(s_df, sample_out_dir / "01_vaf_vs_depth_qual.png", min_dp, min_qual, min_vaf)
    plot_variant_matrix(s_df, sample_out_dir / "02_variant_vaf_profile.png")
    plot_locus_map(s_df, sample_out_dir / "03_brca1_brca2_locus_map.png", brca2_spec, brca1_spec, brca2_tx, brca1_tx)
    if s_summary_df is not None and not s_summary_df.empty:
        plot_umi_coverage_qc(s_summary_df, sample_out_dir / "04_umi_coverage_qc.png")


def main():
    parser = argparse.ArgumentParser(description="Variant QC, clinical summary table, and cohort/per-sample plots.")
    parser.add_argument("--in-tsv", required=True, help="all_samples_raw_query.tsv")
    parser.add_argument("--summary-tsv", default="", help="Optional pipeline_summary.tsv")
    parser.add_argument("--samples-root", default="", help="Optional root dir containing samples/<sample>/annotated")
    parser.add_argument("--out-dir", required=True, help="Output directory for cohort tables, plots, and by_sample/")
    parser.add_argument("--min-dp", type=int, default=20)
    parser.add_argument("--min-qual", type=float, default=100.0)
    parser.add_argument("--min-vaf", type=float, default=0.20)
    parser.add_argument("--brca2-region", default="chr13:32314972-32400768")
    parser.add_argument("--brca1-region", default="chr17:43044295-43125483")
    parser.add_argument("--brca2-tx", default="ENST00000380152")
    parser.add_argument("--brca1-tx", default="ENST00000357654")
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    by_sample_root = out_dir / "by_sample"
    by_sample_root.mkdir(parents=True, exist_ok=True)

    c2_chr, c2_start, c2_end = parse_region_span(args.brca2_region, 32314972, 32400768)
    c1_chr, c1_start, c1_end = parse_region_span(args.brca1_region, 43044295, 43125483)
    canonical_pref = {c2_chr: args.brca2_tx, c1_chr: args.brca1_tx}

    df = pd.read_csv(args.in_tsv, sep="\t", dtype=str).fillna("")
    if df.empty:
        print("[WARN] Input variant TSV is empty; writing empty outputs.")
        return

    parsed_rows = []
    for _, r in df.iterrows():
        chrom = r.get("chrom", "")
        pos_num = int(r.get("pos", 0) or 0)
        ref = r.get("ref", "")
        alt = r.get("alt", "")
        qual_num = float(r.get("qual", 0) or 0.0)
        fmt_dp = r.get("fmt_dp", "")
        info_dp = r.get("info_dp", "")
        dp_val = int(fmt_dp) if fmt_dp.isdigit() else (int(info_dp) if info_dp.isdigit() else 0)

        ref_d, alt_d, vaf = parse_ad_and_vaf(r.get("ad", ""))
        if vaf is None:
            continue

        rf, rr, af_f, af_r, alt_fwd_pct, single_strand_alt = parse_dp4_strand_bias(r.get("dp4", ""))
        gene = infer_gene(chrom, r.get("bcsq", ""), c2_chr, c1_chr)
        best_csq, all_csq, best_tx, aa_dna = parse_bcsq(r.get("bcsq", ""), chrom, canonical_pref)
        gt = r.get("gt", "")
        qc_pass = (dp_val >= args.min_dp) and (qual_num >= args.min_qual) and (vaf >= args.min_vaf)
        het_cluster_ok = (gt in ("0/1", "0|1", "1|0")) and (0.35 <= vaf <= 0.65)
        gnomad_col = r.get("gnomad_af", ".")
        acmg_note = acmg_preliminary_note(r.get("clnsig", ""), gnomad_col, vaf)

        parsed_rows.append({
            "sample": r.get("sample", ""),
            "gene": gene,
            "chrom": chrom,
            "pos_num": pos_num,
            "ref": ref,
            "alt": alt,
            "gt": gt,
            "qual_num": qual_num,
            "dp_num": dp_val,
            "info_dp": info_dp,
            "ad": r.get("ad", ""),
            "vaf": vaf,
            "vaf_pct": f"{vaf * 100:.2f}%",
            "dp4": r.get("dp4", "."),
            "alt_fwd_pct": alt_fwd_pct if alt_fwd_pct is not None else "NA",
            "single_strand_alt": single_strand_alt,
            "consequence_group": best_csq,
            "all_consequences": all_csq,
            "canonical_transcript": best_tx,
            "aa_dna": aa_dna,
            "clinvar_id": r.get("clinvar_id", "."),
            "clnsig": r.get("clnsig", "."),
            "clndn": r.get("clndn", "."),
            "sample_af": r.get("sample_af", r.get("af", ".")),
            "gnomad_af": gnomad_col if gnomad_col else ".",
            "qc_pass": qc_pass,
            "het_cluster_ok": het_cluster_ok,
            "acmg_review_note": acmg_note,
        })

    vdf = pd.DataFrame(parsed_rows)
    vdf.to_csv(out_dir / "variants_evaluated.tsv", sep="\t", index=False)

    qc_rows = []
    for s, grp in vdf.groupby("sample"):
        passed = grp[grp["qc_pass"]]
        qc_rows.append({
            "sample": s,
            "variants_before_qc": len(grp),
            "variants_after_qc": len(passed),
            "variants_filtered_out": len(grp) - len(passed),
            "single_strand_alt_count": int(grp["single_strand_alt"].sum()),
            "median_dp": round(float(grp["dp_num"].median()), 1),
            "median_qual": round(float(grp["qual_num"].median()), 2),
            "median_vaf": round(float(grp["vaf"].median()), 4),
            "het_cluster_035_065_count": int(grp["het_cluster_ok"].sum()),
        })
    qc_df = pd.DataFrame(qc_rows)
    qc_df.to_csv(out_dir / "sample_variant_qc_summary.tsv", sep="\t", index=False)

    clin_cols = [
        "sample", "gene", "chrom", "pos_num", "ref", "alt", "canonical_transcript",
        "aa_dna", "consequence_group", "all_consequences", "vaf_pct", "dp_num",
        "ad", "dp4", "single_strand_alt", "clinvar_id", "clnsig", "gnomad_af", "acmg_review_note"
    ]
    clin_df = vdf[clin_cols]
    clin_df.to_csv(out_dir / "clinical_variant_summary.tsv", sep="\t", index=False)

    plot_vaf_qc(vdf, out_dir / "01_vaf_vs_depth_qual.png", args.min_dp, args.min_qual, args.min_vaf)
    plot_variant_matrix(vdf, out_dir / "02_variant_sample_heatmap.png")
    plot_locus_map(
        vdf,
        out_dir / "03_brca1_brca2_locus_map.png",
        (c2_chr, c2_start, c2_end),
        (c1_chr, c1_start, c1_end),
        args.brca2_tx,
        args.brca1_tx,
    )

    s_df_all = None
    if args.summary_tsv and Path(args.summary_tsv).is_file():
        s_df_all = pd.read_csv(args.summary_tsv, sep="\t")
        plot_umi_coverage_qc(s_df_all, out_dir / "04_umi_coverage_qc.png")

    samples_root = Path(args.samples_root) if args.samples_root else None
    for s, grp in vdf.groupby("sample"):
        s_qc = qc_df[qc_df["sample"] == s]
        s_clin = clin_df[clin_df["sample"] == s]
        s_sum = s_df_all[s_df_all["sample"] == s] if s_df_all is not None and "sample" in s_df_all.columns else None

        write_sample_outputs(
            s=s,
            s_df=grp.copy(),
            s_qc_df=s_qc.copy(),
            s_clin_df=s_clin.copy(),
            sample_out_dir=by_sample_root / s,
            min_dp=args.min_dp,
            min_qual=args.min_qual,
            min_vaf=args.min_vaf,
            brca2_spec=(c2_chr, c2_start, c2_end),
            brca1_spec=(c1_chr, c1_start, c1_end),
            brca2_tx=args.brca2_tx,
            brca1_tx=args.brca1_tx,
            s_summary_df=s_sum,
        )

        # Also mirror sample-level tables into <samples_root>/<sample>/annotated if present
        if samples_root is not None and (samples_root / s / "annotated").is_dir():
            mirror_dir = samples_root / s / "annotated"
            grp[grp["qc_pass"]].to_csv(mirror_dir / f"{s}.filtered_variants.tsv", sep="\t", index=False)
            s_qc.to_csv(mirror_dir / f"{s}.qc_summary.tsv", sep="\t", index=False)

    out_path = Path(args.out_dir)
    print(f"[INFO] Evaluated {len(vdf)} variant rows across {vdf['sample'].nunique()} sample(s) -> {out_path}")

    samples_root = out_path.parent / "samples"
    for s_name, grp in vdf.groupby("sample"):
        s_final = samples_root / str(s_name) / "final"
        if s_final.parent.is_dir():
            s_final.mkdir(parents=True, exist_ok=True)
            grp.to_csv(s_final / f"{s_name}_variants_evaluated.tsv", sep="\t", index=False)
            if "clin_cols" in locals():
                valid_cols = [c for c in clin_cols if c in grp.columns]
                if valid_cols:
                    grp[valid_cols].to_csv(s_final / f"{s_name}_clinical_variant_summary.tsv", sep="\t", index=False)
            if "qc_df" in locals() and "sample" in qc_df.columns:
                qc_df[qc_df["sample"] == s_name].to_csv(s_final / f"{s_name}_qc_summary.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()