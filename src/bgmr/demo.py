"""
Synthetic quantitative-trait exome benchmark generator for verifying bgmr
exact closed-form conjugate Gaussian inference, giant-gene null calibration,
per-gene MAD overdispersion safeguard, bidirectional polarity, and
effect-size benchmarking against a reference gene (GENE_BENCH_PLOF, modeling ACAN).
"""
from __future__ import annotations

from typing import Dict, Tuple

import numpy as np
import pandas as pd
from scipy.stats import norm


def generate_synthetic_quantitative_exome(
    n_samples: int = 500_000,
    n_null_genes: int = 180,
    n_giant_null_genes: int = 10,
    lam_true: float = 1.05,
    seed: int = 42,
) -> Tuple[pd.DataFrame, Dict[str, str]]:
    """
    Generate a realistic RIN-transformed quantitative-trait exome summary dataset
    (N = 500,000, lambda = 1.05) containing:
      - `n_null_genes` standard null genes (70-220 variants)
      - `n_giant_null_genes` giant coding-gene negative controls (1,600-2,200 variants)
      - 1 overdispersed artifact gene (`GENE_OVERDISP_ARTIFACT`, within-gene MAD ~ 2.4)
      - 5 planted bidirectional signals spanning all 4 axes:
          1. GENE_BENCH_PLOF   : strong singleton pLoF (-2.0 SD) + benign high-MAC splice
                                 variant (+0.12 SD, MAC=120) illustrating ACAN-like pooled dilution
          2. GENE_TALL_PLOF    : strong trait-increasing pLoF (+0.90 SD, like GDF11 / SOCS2)
          3. GENE_AM_GRADIENT  : continuous AlphaMissense decreasing slope (like HP1BP3 / H1-10)
          4. GENE_CONSTRAINT   : regional evolutionary constraint increasing slope
          5. GENE_INTERCEPT    : uniform coding decreasing shift (like H2AC21)
    """
    rng = np.random.default_rng(seed)
    planted_truth = {
        "GENE_BENCH_PLOF": "pLoF (M1) Decreasing (-) [Benchmark; sing -2.0 SD + benign alt-splice]",
        "GENE_TALL_PLOF": "pLoF (M1) Increasing (+)",
        "GENE_AM_GRADIENT": "AlphaMissense (M2) Decreasing (-)",
        "GENE_CONSTRAINT": "Constraint (M3) Increasing (+)",
        "GENE_INTERCEPT": "Intercept Decreasing (-)",
    }

    gene_specs = [
        ("GENE_BENCH_PLOF", 340, 0.0, 0.0, -0.07, -2.05, 1.0),
        ("GENE_TALL_PLOF", 240, 0.0, 0.0, 0.0, +0.92, 1.0),
        ("GENE_AM_GRADIENT", 260, 0.0, 0.0, -0.22, 0.0, 1.0),
        ("GENE_CONSTRAINT", 260, 0.0, +0.24, 0.0, 0.0, 1.0),
        ("GENE_INTERCEPT", 200, -0.24, 0.0, 0.0, 0.0, 1.0),
        ("GENE_OVERDISP_ARTIFACT", 180, 0.0, 0.0, 0.0, 0.0, 2.4),
    ]
    for k in range(1, n_giant_null_genes + 1):
        gene_specs.append((f"GIANT_NULL_{k:02d}", int(rng.integers(1600, 2200)), 0.0, 0.0, 0.0, 0.0, 1.0))
    for k in range(1, n_null_genes + 1):
        gene_specs.append((f"NULL_GENE_{k:03d}", int(rng.integers(70, 220)), 0.0, 0.0, 0.0, 0.0, 1.0))

    frames = []
    vid_counter = 1
    for gname, n_v, alpha, b_con, b_am, b_lof, extra_sd in gene_specs:
        is_s = rng.random(n_v) < 0.52
        mac = np.where(is_s, 1, np.clip(rng.zipf(1.85, size=n_v) + 1, 2, 160))
        aaf = mac / (2.0 * n_samples)
        # Standard quantitative SE ~ 1 / sqrt(mac) (for unit-variance RIN trait)
        se = np.clip(1.0 / np.sqrt(mac * 1.02), 0.04, 1.05)

        is_plof = rng.random(n_v) < (0.20 if gname == "GENE_BENCH_PLOF" else (0.14 if "PLOF" in gname else 0.08))
        csq = np.where(
            is_plof,
            rng.choice(["stop_gained", "frameshift_variant", "splice_donor_variant"], size=n_v),
            "missense_variant",
        ).astype(object)
        mix_am = rng.random(n_v) < 0.30
        am_p = np.where(mix_am, rng.beta(5.5, 1.1, size=n_v), rng.beta(1.1, 4.5, size=n_v))
        am_p = np.where(is_plof, np.nan, np.clip(am_p, 0.01, 0.99))

        mix_con = rng.random(n_v) < 0.30
        con_p = np.where(mix_con, rng.beta(5.5, 1.1, size=n_v), rng.beta(1.2, 4.2, size=n_v))
        con_p = np.clip(con_p, 0.01, 0.99)

        x_con = -np.log1p(-np.clip(con_p, 0.01, 0.99))
        x_am = -np.log1p(-np.clip(np.where(np.isnan(am_p), 0.35, am_p), 0.01, 0.99))
        x_lof = is_plof.astype(np.float64)

        true_eff = (
            alpha
            + b_con * (x_con - np.mean(x_con))
            + b_am * (x_am - np.mean(x_am))
            + b_lof * x_lof
        )

        # In GENE_BENCH_PLOF, inject one benign higher-MAC alternative-exon splice acceptor (ACAN analog)
        if gname == "GENE_BENCH_PLOF":
            pl_idx = np.flatnonzero(is_plof)
            if len(pl_idx) >= 2:
                # Ensure plenty of singletons for clean singleton benchmark
                mac[pl_idx[1:]] = 1
                aaf[pl_idx[1:]] = 1.0 / (2.0 * n_samples)
                se[pl_idx[1:]] = 0.98
                # Benign higher-MAC splice acceptor (models ACAN chr15:88860325:G:A dilution)
                idx0 = pl_idx[0]
                csq[idx0] = "splice_acceptor_variant"
                mac[idx0] = 95
                aaf[idx0] = 95.0 / (2.0 * n_samples)
                se[idx0] = 1.0 / np.sqrt(95.0)
                true_eff[idx0] = +0.08

        noise_sd = se * np.sqrt(lam_true) * extra_sd
        obs_eff = true_eff + rng.normal(0.0, noise_sd)
        # Keep artifact gene mean near zero while strongly overdispersed
        if gname == "GENE_OVERDISP_ARTIFACT":
            obs_eff = obs_eff - np.average(obs_eff, weights=1.0 / (se ** 2))
        z = obs_eff / se
        pval = 2.0 * norm.sf(np.abs(z))

        vids = [f"chr1:{200000 + vid_counter + i}:C:T" for i in range(n_v)]
        vid_counter += n_v + 10

        frames.append(
            pd.DataFrame(
                {
                    "variant_id": vids,
                    "gene_id": f"ENSG_{gname}",
                    "gene_name": gname,
                    "consequence": csq,
                    "effect": np.round(obs_eff, 6),
                    "se": np.round(se, 6),
                    "pval": pval,
                    "mac": mac.astype(np.int64),
                    "aaf": aaf,
                    "n_obs": n_samples,
                    "am_pathogenicity": np.round(am_p, 4),
                    "prob_0": np.round(con_p, 4),
                }
            )
        )

    df = pd.concat(frames, ignore_index=True)
    return df, planted_truth
