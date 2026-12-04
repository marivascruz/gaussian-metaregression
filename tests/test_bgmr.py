"""
Unit and statistical calibration test suite for bgmr.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import multivariate_normal

from bgmr.cli import main as cli_main
from bgmr.demo import generate_synthetic_quantitative_exome
from bgmr.engine import (
    BGMRConfig,
    audit_gene_variants,
    fit_gaussian_exact,
    fit_gaussian_metaregression,
    rank_effect_sizes,
)
from bgmr.qc import curate_coding_variants, greedy_ld_prune, resolve_columns


def test_exact_conjugate_marginal_likelihood_matches_multivariate_normal():
    """
    Exact closed-form log Bayes factor from fit_gaussian_exact must equal the exact
    multivariate Gaussian marginal likelihood ratio to machine precision (< 1e-10).
    """
    rng = np.random.default_rng(123)
    n = 60
    se = rng.uniform(0.08, 0.90, size=n)
    w = 1.0 / (se ** 2)
    X = np.column_stack([np.ones(n), rng.normal(size=n), rng.binomial(1, 0.15, size=n)])
    b = X @ np.array([0.05, -0.25, -0.60]) + rng.normal(0.0, se)

    prior_sd = np.array([0.50, 0.50, 0.50])
    lml_alt, _, _ = fit_gaussian_exact(b, w, X, prior_sd)
    lml_null, _, _ = fit_gaussian_exact(b, w, np.ones((n, 1)), np.array([0.01]))
    bf_closed = lml_alt - lml_null

    # Exact marginal covariance: b ~ N(0, diag(se^2) + X diag(prior_sd^2) X^T)
    cov_alt = np.diag(se ** 2) + (X * (prior_sd ** 2)) @ X.T
    cov_null = np.diag(se ** 2) + (0.01 ** 2) * np.ones((n, n))
    bf_mvn = float(
        multivariate_normal.logpdf(b, mean=np.zeros(n), cov=cov_alt)
        - multivariate_normal.logpdf(b, mean=np.zeros(n), cov=cov_null)
    )
    assert abs(bf_closed - bf_mvn) < 1e-10


def test_precision_weighted_centering_exact_orthogonality():
    """Precision-weighted centering guarantees exact block-diagonal orthogonality between alpha and slopes."""
    rng = np.random.default_rng(7)
    n = 100
    w = rng.uniform(1.0, 50.0, size=n)
    X_raw = rng.normal(loc=2.0, scale=1.5, size=(n, 3))
    Xc = X_raw - (w @ X_raw) / np.sum(w)
    X = np.hstack([np.ones((n, 1)), Xc])
    H = (X * w[:, None]).T @ X
    np.testing.assert_allclose(H[0, 1:], 0.0, atol=1e-11)
    np.testing.assert_allclose(H[1:, 0], 0.0, atol=1e-11)


def test_qc_excludes_synonymous_splice_region_and_igll5():
    df = pd.DataFrame(
        {
            "SYMBOL": ["H1-10", "H1-10", "H1-10", "H1-10", "IGLL5"],
            "Consequence": [
                "missense_variant",
                "synonymous_variant",
                "splice_region_variant",
                "stop_gained",
                "missense_variant",
            ],
            "BETA": [-0.45, 0.01, -0.02, -0.80, 0.12],
            "SE": [0.10, 0.05, 0.08, 0.25, 0.15],
            "AAF": [2e-5, 1e-4, 5e-5, 1e-6, 1e-4],
            "MAC": [10, 50, 25, 1, 50],
        }
    )
    std_df, _ = resolve_columns(df)
    cur, excl, counts = curate_coding_variants(std_df, max_af=1e-3)
    assert len(cur) == 2
    assert set(cur["consequence"]) == {"missense_variant", "stop_gained"}
    assert len(excl) == 1 and excl.iloc[0]["gene_name"] == "IGLL5"
    assert counts["n_noncoding_or_splice_region_removed"] == 2


def test_mac_ordered_greedy_ld_pruning():
    df = pd.DataFrame(
        {
            "variant_id": ["v_high", "v_low", "v_indep"],
            "gene_id": ["G1", "G1", "G1"],
            "group": ["ALL", "ALL", "ALL"],
            "mac": [20, 2, 5],
            "se": [0.22, 0.70, 0.44],
        }
    )
    adj = {"v_high": {"v_low"}, "v_low": {"v_high"}}
    pruned, n_rem = greedy_ld_prune(df, adj)
    assert n_rem == 1
    assert set(pruned["variant_id"]) == {"v_high", "v_indep"}


def test_synthetic_quantitative_calibration_and_bidirectional_recovery():
    """
    End-to-end statistical test on synthetic quantitative exome:
      - Null median log10_BF_joint < 0
      - 0/8 giant coding genes (n >= 1,500) produce false positives (>= 2.0)
      - Per-gene MAD safeguard triggers on GENE_OVERDISP_ARTIFACT and keeps it null (< 2.0)
      - All 5 planted bidirectional signals recovered at log10_BF_joint >= 2.0 with exact drivers
      - Benchmark ranking reveals GENE_BENCH_PLOF singleton vs. pooled alt-splice dilution
    """
    df, _ = generate_synthetic_quantitative_exome(n_null_genes=120, n_giant_null_genes=8, seed=101)
    res, cal = fit_gaussian_metaregression(df, BGMRConfig(min_variants=25))

    c0 = cal[0]
    assert c0.median_log10_bf_joint < 0.0
    assert c0.n_giant_genes_tested == 8
    assert c0.n_giant_genes_ge_2 == 0
    assert 1.0 <= c0.lam_meta < 1.25

    by_gene = res.set_index("gene_name")
    assert by_gene.loc["GENE_BENCH_PLOF", "log10_BF_joint"] >= 2.0
    assert by_gene.loc["GENE_BENCH_PLOF", "trait_direction"] == "Decreasing (-)"

    assert by_gene.loc["GENE_TALL_PLOF", "log10_BF_joint"] >= 2.0
    assert by_gene.loc["GENE_TALL_PLOF", "primary_driver"] == "pLoF (M1)"
    assert by_gene.loc["GENE_TALL_PLOF", "trait_direction"] == "Increasing (+)"

    assert by_gene.loc["GENE_AM_GRADIENT", "log10_BF_joint"] >= 2.0
    assert by_gene.loc["GENE_AM_GRADIENT", "primary_driver"] == "AlphaMissense (M2)"
    assert by_gene.loc["GENE_AM_GRADIENT", "trait_direction"] == "Decreasing (-)"

    assert by_gene.loc["GENE_CONSTRAINT", "log10_BF_joint"] >= 2.0
    assert by_gene.loc["GENE_CONSTRAINT", "primary_driver"] == "Constraint (M3)"
    assert by_gene.loc["GENE_CONSTRAINT", "trait_direction"] == "Increasing (+)"

    assert by_gene.loc["GENE_INTERCEPT", "log10_BF_joint"] >= 2.0
    assert by_gene.loc["GENE_INTERCEPT", "primary_driver"] == "Intercept"

    assert bool(by_gene.loc["GENE_OVERDISP_ARTIFACT", "overdisp_triggered"]) is True
    assert by_gene.loc["GENE_OVERDISP_ARTIFACT", "log10_BF_joint"] < 2.0

    rk = rank_effect_sizes(df, res, lam_meta=c0.lam_meta, mu_meta=c0.mu_meta, benchmark_gene="GENE_BENCH_PLOF")
    bench = rk["gene_rankings"].set_index("gene_name").loc["GENE_BENCH_PLOF"]
    assert abs(bench["plof_sing_sd"]) > 2.0 * abs(bench["plof_pooled_sd"])

    aud = audit_gene_variants(df, "GENE_AM_GRADIENT", lam_meta=c0.lam_meta, mu_meta=c0.mu_meta)
    assert not aud.empty and "AM >= 0.85 (High-Pathogenicity)" in set(aud["stratum"])


def test_cli_demo_validate_audit_rank_smoke(tmp_path):
    demo_dir = tmp_path / "demo"
    assert cli_main(["demo", "--out", str(demo_dir), "--seed", "42"]) == 0
    res_file = demo_dir / "demo_gene_results.tsv"
    assert res_file.exists()
    assert cli_main(["validate", "--results", str(res_file)]) == 0
    assert (
        cli_main([
            "audit",
            "--input",
            str(demo_dir / "synthetic_quant_variants.tsv.gz"),
            "--gene",
            "GENE_AM_GRADIENT",
            "--out",
            str(tmp_path / "audit"),
        ])
        == 0
    )
    assert (
        cli_main([
            "rank",
            "--input",
            str(demo_dir / "synthetic_quant_variants.tsv.gz"),
            "--results",
            str(res_file),
            "--benchmark",
            "GENE_BENCH_PLOF",
            "--out",
            str(tmp_path / "rank"),
        ])
        == 0
    )
