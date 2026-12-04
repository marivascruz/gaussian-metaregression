"""
Command-line interface for bgmr (Exact Closed-Form Bayesian Gaussian Meta-Regression).

Subcommands:
  bgmr inspect   --input FILE                  Inspect columns, schema, and consequence breakdown
  bgmr run       --input FILE --out DIR        Run full QC + calibration + exact Gaussian BMA scan
  bgmr audit     --input FILE --gene GENE      Variant-level dose-response audit & plot
  bgmr rank      --input FILE --results FILE   Rank gene/variant effect sizes vs. benchmark gene
  bgmr validate  --results FILE                Exome-wide calibration & giant-gene null audit
  bgmr demo      --out DIR                     Run 3-second synthetic quantitative exome benchmark
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time
from typing import Dict, List, Optional

import numpy as np
import pandas as pd

from . import __version__
from .demo import generate_synthetic_quantitative_exome
from .engine import (
    BGMRConfig,
    audit_gene_variants,
    calibrate_gaussian_cohort,
    fit_gaussian_metaregression,
    rank_effect_sizes,
)
from .plots import (
    plot_benchmark_rankings,
    plot_exome_scan_and_calibration,
    plot_four_axis_heatmap,
    plot_gene_dose_response,
)
from .qc import (
    curate_coding_variants,
    greedy_ld_prune,
    load_ld_adjacency,
    load_variant_table,
    resolve_columns,
)


def _parse_col_map(items: Optional[List[str]]) -> Dict[str, str]:
    mapping: Dict[str, str] = {}
    if not items:
        return mapping
    for item in items:
        if "=" not in item:
            raise ValueError(f"Invalid --col-map entry '{item}'. Expected canonical=source_column.")
        k, v = item.split("=", 1)
        mapping[k.strip()] = v.strip()
    return mapping


def _parse_float_tuple(spec: str) -> tuple:
    vals = tuple(float(x.strip()) for x in spec.split(",") if x.strip())
    if not vals:
        raise ValueError("Prior scales must contain at least one positive float.")
    return vals


def cmd_inspect(args: argparse.Namespace) -> int:
    df = load_variant_table(args.input, nrows=args.nrows)
    print(f"File: {args.input} (sampled {len(df):,} rows, {len(df.columns)} columns)")
    print("Raw columns:", ", ".join(df.columns))
    try:
        std_df, resolved = resolve_columns(df, _parse_col_map(args.col_map))
        print("\nResolved canonical columns:")
        for k, v in resolved.items():
            print(f"  {k:20s} <- {v}")
        print("\nConsequence counts (top 12):")
        print(std_df["consequence"].value_counts(dropna=False).head(12).to_string())
        am_cov = (
            100.0 * std_df["am_pathogenicity"].notna().mean()
            if "am_pathogenicity" in std_df.columns
            else 0.0
        )
        con_cov = 100.0 * std_df["prob_0"].notna().mean() if "prob_0" in std_df.columns else 0.0
        print(f"\nAnnotation coverage: AlphaMissense={am_cov:.1f}%, Constraint(prob_0)={con_cov:.1f}%")
    except Exception as exc:
        print(f"\nColumn auto-resolution notice: {exc}")
        print("Use --col-map canonical=source (e.g., --col-map effect=BETA se=SE gene_name=SYMBOL)")
        return 1
    return 0


def cmd_run(args: argparse.Namespace) -> int:
    t0 = time.time()
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f"[bgmr v{__version__}] Loading quantitative summary statistics: {args.input}")
    raw_df = load_variant_table(args.input)
    std_df, resolved = resolve_columns(raw_df, _parse_col_map(args.col_map))

    exclude_genes = (
        [g.strip() for g in args.exclude_genes.split(",") if g.strip()]
        if args.exclude_genes is not None
        else None
    )
    cur_df, excl_df, qc_counts = curate_coding_variants(
        std_df,
        max_af=args.max_af,
        min_mac=args.min_mac,
        strict_coding_only=not args.allow_noncoding,
        exclude_genes=exclude_genes,
    )
    print(
        f"  QC curated {qc_counts['n_curated_variants']:,} variants across "
        f"{qc_counts['n_curated_genes']:,} genes "
        f"(removed {qc_counts['n_noncoding_or_splice_region_removed']:,} synonymous/non-coding/splice_region; "
        f"excluded {qc_counts['n_shm_excluded_variants']:,} SHM/paralog audit variants)"
    )

    ld_removed = 0
    if args.ld_pairs:
        print(f"  Applying MAC-ordered greedy within-gene LD pruning (|r| > {args.r_thresh})...")
        vids = set(cur_df["variant_id"].astype(str))
        adj = load_ld_adjacency(args.ld_pairs, r_threshold=args.r_thresh, target_vids=vids)
        cur_df, ld_removed = greedy_ld_prune(cur_df, adj)
        print(f"  LD pruning removed {ld_removed:,} coupled variants; {len(cur_df):,} remain.")

    cfg = BGMRConfig(
        min_variants=args.min_variants,
        prior_scales=_parse_float_tuple(args.prior_scales),
        n_workers=args.workers,
    )
    print(
        f"  Fitting exact closed-form conjugate Bayesian Gaussian BMA "
        f"(min_variants={cfg.min_variants}, prior_scales={cfg.prior_scales}, workers={cfg.n_workers})..."
    )
    res_df, cal_summaries = fit_gaussian_metaregression(cur_df, cfg)

    res_path = out_dir / "bgmr_gene_results.tsv"
    res_df.to_csv(res_path, sep="\t", index=False)

    excl_audit = []
    if not excl_df.empty:
        excl_res, _ = fit_gaussian_metaregression(
            excl_df, BGMRConfig(min_variants=1, prior_scales=cfg.prior_scales, n_workers=1)
        )
        if not excl_res.empty:
            excl_res.to_csv(out_dir / "bgmr_excluded_shm_audit.tsv", sep="\t", index=False)
            excl_audit = excl_res[["gene_name", "n_variants", "log10_BF_joint"]].to_dict("records")

    summary_payload = {
        "bgmr_version": __version__,
        "input": str(args.input),
        "elapsed_seconds": round(time.time() - t0, 2),
        "resolved_columns": resolved,
        "qc_counts": qc_counts,
        "ld_pruned_removed": int(ld_removed),
        "config": {
            "max_af": args.max_af,
            "min_mac": args.min_mac,
            "min_variants": cfg.min_variants,
            "prior_scales": list(cfg.prior_scales),
            "r_thresh": args.r_thresh if args.ld_pairs else None,
        },
        "calibration": [c.to_dict() for c in cal_summaries],
        "discoveries": {
            "log10_BF_ge_2": int((res_df["log10_BF_joint"] >= 2.0).sum()) if len(res_df) else 0,
            "log10_BF_ge_3": int((res_df["log10_BF_joint"] >= 3.0).sum()) if len(res_df) else 0,
            "log10_BF_ge_4": int((res_df["log10_BF_joint"] >= 4.0).sum()) if len(res_df) else 0,
        },
        "excluded_shm_audit": excl_audit,
    }
    (out_dir / "bgmr_calibration_summary.json").write_text(
        json.dumps(summary_payload, indent=2), encoding="utf-8"
    )

    print(f"\nCompleted in {summary_payload['elapsed_seconds']:.2f}s -> {res_path}")
    for c in cal_summaries:
        print(
            f"  Cohort [{c.group}]: genes={c.n_genes_tested:,}, lam_meta={c.lam_meta:.4f}, "
            f"tau0={c.tau0_null_sd:.4f}, median_log10_BF={c.median_log10_bf_joint:.3f}, "
            f"giant>=2.0={c.n_giant_genes_ge_2}/{c.n_giant_genes_tested}"
        )

    if len(res_df):
        hits = res_df[res_df["log10_BF_joint"] >= args.bf_threshold]
        print(f"\nTop discoveries (log10_BF_joint >= {args.bf_threshold:.1f}: {len(hits)} genes):")
        if not hits.empty:
            cols = [
                "gene_name",
                "n_variants",
                "n_pLoF",
                "log10_BF_joint",
                "log10_BF_intercept",
                "log10_BF_beta_M1_LoF_only",
                "log10_BF_beta_M2_AM_only",
                "log10_BF_beta_M3_Constraint_only",
                "primary_driver",
                "trait_direction",
            ]
            print(hits[cols].head(20).to_string(index=False))

    if args.plot and len(res_df):
        p1 = plot_exome_scan_and_calibration(
            res_df, out_dir / "exome_scan_and_calibration.png", bf_threshold=args.bf_threshold
        )
        p2 = plot_four_axis_heatmap(
            res_df, out_dir / "four_axis_attribution.png", bf_threshold=args.bf_threshold
        )
        print(f"\nSaved plots: {p1}" + (f", {p2}" if p2 else ""))

    if args.benchmark_gene and len(res_df):
        lam = cal_summaries[0].lam_meta if cal_summaries else 1.0
        mu = cal_summaries[0].mu_meta if cal_summaries else 0.0
        rk = rank_effect_sizes(
            cur_df,
            res_df,
            bf_threshold=args.bf_threshold,
            lam_meta=lam,
            mu_meta=mu,
            benchmark_gene=args.benchmark_gene,
            unit_scale=args.unit_scale,
        )
        rk["gene_rankings"].to_csv(out_dir / f"effect_rankings_vs_{args.benchmark_gene}.tsv", sep="\t", index=False)
        if not rk["variant_rankings"].empty:
            rk["variant_rankings"].to_csv(out_dir / "top_single_variants.tsv", sep="\t", index=False)
        if args.plot:
            p3 = plot_benchmark_rankings(
                rk["gene_rankings"],
                out_dir / f"effect_rankings_vs_{args.benchmark_gene}.png",
                benchmark_gene=args.benchmark_gene,
            )
            if p3:
                print(f"Saved benchmark ranking plot: {p3}")

    return 0


def cmd_audit(args: argparse.Namespace) -> int:
    raw_df = load_variant_table(args.input)
    std_df, _ = resolve_columns(raw_df, _parse_col_map(args.col_map))
    cur_df, excl_df, _ = curate_coding_variants(
        std_df, max_af=args.max_af, min_mac=1, strict_coding_only=not args.allow_noncoding
    )
    combined = pd.concat([cur_df, excl_df], ignore_index=True)
    _, _, cal_info = calibrate_gaussian_cohort(combined, BGMRConfig())
    aud = audit_gene_variants(
        combined, args.gene, lam_meta=cal_info["lam_meta"], mu_meta=cal_info["mu_meta"]
    )
    if aud.empty:
        print(f"No curated coding variants found for gene '{args.gene}'.")
        return 1

    print(f"\n=== Variant-Level Dose-Response Audit: {args.gene} (AF <= {args.max_af}) ===")
    print(aud.to_string(index=False))

    if args.out:
        out_dir = Path(args.out)
        out_dir.mkdir(parents=True, exist_ok=True)
        tsv_p = out_dir / f"audit_{args.gene}.tsv"
        aud.to_csv(tsv_p, sep="\t", index=False)
        print(f"\nSaved audit table: {tsv_p}")
        if args.plot:
            fig_p = plot_gene_dose_response(aud, args.gene, out_dir / f"dose_response_{args.gene}.png")
            if fig_p:
                print(f"Saved dose-response plot: {fig_p}")
    return 0


def cmd_rank(args: argparse.Namespace) -> int:
    raw_df = load_variant_table(args.input)
    std_df, _ = resolve_columns(raw_df, _parse_col_map(args.col_map))
    cur_df, _, _ = curate_coding_variants(
        std_df, max_af=args.max_af, min_mac=1, strict_coding_only=not args.allow_noncoding
    )
    res_df = load_variant_table(args.results)
    _, _, cal_info = calibrate_gaussian_cohort(cur_df, BGMRConfig())

    rk = rank_effect_sizes(
        cur_df,
        res_df,
        bf_threshold=args.bf_threshold,
        lam_meta=cal_info["lam_meta"],
        mu_meta=cal_info["mu_meta"],
        benchmark_gene=args.benchmark,
        unit_scale=args.unit_scale,
    )
    gr = rk["gene_rankings"]
    print(f"\n=== Effect-Size Rankings" + (f" vs. {args.benchmark}" if args.benchmark else "") + " ===")
    print(gr.head(20).to_string(index=False))

    if args.out:
        out_dir = Path(args.out)
        out_dir.mkdir(parents=True, exist_ok=True)
        tag = f"vs_{args.benchmark}" if args.benchmark else "all"
        gr.to_csv(out_dir / f"gene_effect_rankings_{tag}.tsv", sep="\t", index=False)
        if not rk["variant_rankings"].empty:
            rk["variant_rankings"].to_csv(out_dir / "single_variant_rankings.tsv", sep="\t", index=False)
        if args.plot:
            p = plot_benchmark_rankings(
                gr, out_dir / f"effect_rankings_{tag}.png", benchmark_gene=args.benchmark
            )
            if p:
                print(f"\nSaved benchmark ranking plot: {p}")
    return 0


def cmd_validate(args: argparse.Namespace) -> int:
    res_df = load_variant_table(args.results)
    if "log10_BF_joint" not in res_df.columns:
        print("Input results file does not contain 'log10_BF_joint'.")
        return 1

    bf = res_df["log10_BF_joint"].to_numpy(np.float64)
    nv = res_df["n_variants"].to_numpy(np.float64)
    giant = res_df[nv >= 1500]
    med = float(np.median(bf))
    p95 = float(np.quantile(bf, 0.95))
    p99 = float(np.quantile(bf, 0.99))
    n_g_hits = int((giant["log10_BF_joint"] >= 2.0).sum()) if len(giant) else 0
    overdisp_n = int(res_df["overdisp_triggered"].sum()) if "overdisp_triggered" in res_df.columns else 0

    checks = {
        "median_log10_bf_negative": med < 0.0,
        "p95_log10_bf_controlled": p95 < 0.5,
        "giant_gene_false_positive_rate_low": (n_g_hits / max(len(giant), 1)) < 0.02,
    }
    passed = all(checks.values())

    report = {
        "status": "PASS" if passed else "WARNING",
        "n_genes_tested": int(len(res_df)),
        "median_log10_BF_joint": round(med, 4),
        "p95_log10_BF_joint": round(p95, 4),
        "p99_log10_BF_joint": round(p99, 4),
        "n_discoveries_ge_2": int((bf >= 2.0).sum()),
        "n_discoveries_ge_3": int((bf >= 3.0).sum()),
        "n_discoveries_ge_4": int((bf >= 4.0).sum()),
        "n_giant_genes_ge_1500": int(len(giant)),
        "n_giant_genes_ge_2": n_g_hits,
        "n_overdisp_safeguard_triggered": overdisp_n,
        "checks": checks,
    }
    print(json.dumps(report, indent=2))
    return 0 if passed else 2


def cmd_demo(args: argparse.Namespace) -> int:
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f"[bgmr v{__version__}] Generating synthetic quantitative exome benchmark (N = 500,000)...")
    df, truth = generate_synthetic_quantitative_exome(seed=args.seed)
    in_path = out_dir / "synthetic_quant_variants.tsv.gz"
    df.to_csv(in_path, sep="\t", index=False, compression="gzip")
    print(f"  Wrote {len(df):,} synthetic variants across {df['gene_name'].nunique()} genes -> {in_path}")

    cfg = BGMRConfig(min_variants=25, n_workers=args.workers)
    t0 = time.time()
    res_df, cal = fit_gaussian_metaregression(df, cfg)
    elapsed = time.time() - t0

    res_path = out_dir / "demo_gene_results.tsv"
    res_df.to_csv(res_path, sep="\t", index=False)
    (out_dir / "demo_calibration.json").write_text(
        json.dumps([c.to_dict() for c in cal], indent=2), encoding="utf-8"
    )

    c0 = cal[0]
    print(
        f"\nDemo completed in {elapsed:.2f}s:\n"
        f"  Calibration: lam_meta={c0.lam_meta:.4f} (true=1.05), tau0={c0.tau0_null_sd:.4f}, "
        f"median_log10_BF={c0.median_log10_bf_joint:.3f}, "
        f"giant_null>=2.0: {c0.n_giant_genes_ge_2}/{c0.n_giant_genes_tested}"
    )

    hits = res_df[res_df["log10_BF_joint"] >= 2.0]
    cols = [
        "gene_name",
        "n_variants",
        "log10_BF_joint",
        "log10_BF_intercept",
        "log10_BF_beta_M1_LoF_only",
        "log10_BF_beta_M2_AM_only",
        "log10_BF_beta_M3_Constraint_only",
        "primary_driver",
        "trait_direction",
    ]
    print("\nRecovered discoveries (log10_BF_joint >= 2.0):")
    print(hits[cols].to_string(index=False))

    art_row = res_df[res_df["gene_name"] == "GENE_OVERDISP_ARTIFACT"]
    if not art_row.empty:
        r = art_row.iloc[0]
        print(
            f"\nOverdispersion artifact check: GENE_OVERDISP_ARTIFACT -> "
            f"mad_gene={r['mad_gene']:.2f} (triggered={r['overdisp_triggered']}), "
            f"log10_BF_joint={r['log10_BF_joint']:+.3f}"
        )

    rk = rank_effect_sizes(
        df, res_df, lam_meta=c0.lam_meta, mu_meta=c0.mu_meta, benchmark_gene="GENE_BENCH_PLOF"
    )
    print("\nEffect-size benchmark vs. GENE_BENCH_PLOF (ACAN-like singleton vs. pooled dilution):")
    print(
        rk["gene_rankings"][
            ["gene_name", "plof_sing_sd", "plof_pooled_sd", "am85_sd", "ratio_sing_vs_bench", "ratio_am85_vs_bench"]
        ].to_string(index=False)
    )

    if args.plot:
        p1 = plot_exome_scan_and_calibration(res_df, out_dir / "demo_scan_and_calibration.png")
        p2 = plot_four_axis_heatmap(res_df, out_dir / "demo_four_axis_heatmap.png")
        p3 = plot_benchmark_rankings(
            rk["gene_rankings"], out_dir / "demo_benchmark_rankings.png", benchmark_gene="GENE_BENCH_PLOF"
        )
        aud = audit_gene_variants(df, "GENE_AM_GRADIENT", lam_meta=c0.lam_meta, mu_meta=c0.mu_meta)
        p4 = plot_gene_dose_response(aud, "GENE_AM_GRADIENT", out_dir / "demo_dose_response_GENE_AM_GRADIENT.png")
        print(f"\nSaved demo plots: {p1}, {p2}, {p3}, {p4}")

    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="bgmr",
        description="Exact Closed-Form Bayesian Gaussian Meta-Regression (Rivas Lab)",
    )
    p.add_argument("--version", action="version", version=f"bgmr {__version__}")
    sub = p.add_subparsers(dest="command", required=True)

    pi = sub.add_parser("inspect", help="Inspect quantitative summary table schema and annotations")
    pi.add_argument("--input", required=True, help="Path to TSV/CSV/Parquet/.gz/.bgz variant table")
    pi.add_argument("--nrows", type=int, default=50000)
    pi.add_argument("--col-map", nargs="*")
    pi.set_defaults(func=cmd_inspect)

    pr = sub.add_parser("run", help="Run full QC, calibration, and exact closed-form Gaussian BMA")
    pr.add_argument("--input", required=True)
    pr.add_argument("--out", required=True)
    pr.add_argument("--col-map", nargs="*")
    pr.add_argument("--max-af", type=float, default=1e-3)
    pr.add_argument("--min-mac", type=int, default=1)
    pr.add_argument("--min-variants", type=int, default=25)
    pr.add_argument("--prior-scales", default="0.25,0.50,1.00")
    pr.add_argument("--ld-pairs", default=None)
    pr.add_argument("--r-thresh", type=float, default=0.05)
    pr.add_argument("--exclude-genes", default=None)
    pr.add_argument("--allow-noncoding", action="store_true")
    pr.add_argument("--bf-threshold", type=float, default=2.0)
    pr.add_argument("--benchmark-gene", default=None, help="Optional benchmark gene (e.g., ACAN, PCSK9)")
    pr.add_argument("--unit-scale", type=float, default=1.0, help="Multiply SD by this factor for physical units (e.g., 8.0 for cm)")
    pr.add_argument("--workers", type=int, default=1)
    pr.add_argument("--plot", action="store_true")
    pr.set_defaults(func=cmd_run)

    pa = sub.add_parser("audit", help="Precision-weighted dose-response audit for one gene")
    pa.add_argument("--input", required=True)
    pa.add_argument("--gene", required=True)
    pa.add_argument("--col-map", nargs="*")
    pa.add_argument("--max-af", type=float, default=1e-3)
    pa.add_argument("--allow-noncoding", action="store_true")
    pa.add_argument("--out", default=None)
    pa.add_argument("--plot", action="store_true")
    pa.set_defaults(func=cmd_audit)

    prk = sub.add_parser("rank", help="Rank gene and variant effect sizes vs. a benchmark gene")
    prk.add_argument("--input", required=True)
    prk.add_argument("--results", required=True)
    prk.add_argument("--benchmark", default=None, help="Benchmark gene symbol (e.g., ACAN)")
    prk.add_argument("--unit-scale", type=float, default=1.0)
    prk.add_argument("--bf-threshold", type=float, default=2.0)
    prk.add_argument("--max-af", type=float, default=1e-3)
    prk.add_argument("--col-map", nargs="*")
    prk.add_argument("--allow-noncoding", action="store_true")
    prk.add_argument("--out", default=None)
    prk.add_argument("--plot", action="store_true")
    prk.set_defaults(func=cmd_rank)

    pv = sub.add_parser("validate", help="Audit exome-wide calibration & giant-gene null behavior")
    pv.add_argument("--results", required=True)
    pv.set_defaults(func=cmd_validate)

    pd_cmd = sub.add_parser("demo", help="Run built-in 3-second synthetic quantitative exome benchmark")
    pd_cmd.add_argument("--out", default="./bgmr_demo_out")
    pd_cmd.add_argument("--seed", type=int, default=42)
    pd_cmd.add_argument("--workers", type=int, default=1)
    pd_cmd.add_argument("--plot", action="store_true")
    pd_cmd.set_defaults(func=cmd_demo)

    return p


def main(argv: Optional[List[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    sys.exit(main())
