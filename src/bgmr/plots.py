"""
Publication-grade diagnostic, attribution, dose-response, and benchmark ranking
plots for bgmr (optional matplotlib dependency).
"""
from __future__ import annotations

from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd


def _require_matplotlib():
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        return plt
    except ImportError as exc:
        raise ImportError(
            "matplotlib is required for plotting. Install with: pip install 'bgmr[plot]'"
        ) from exc


def plot_exome_scan_and_calibration(
    results_df: pd.DataFrame,
    out_path: str | Path,
    bf_threshold: float = 2.0,
    title: str = "Exact Bayesian Gaussian Meta-Regression Scan & Null Calibration",
) -> Path:
    """Two-panel summary: (A) ranked bidirectional log10_BF_joint scan and (B) gene-length audit."""
    plt = _require_matplotlib()
    df = results_df.copy()
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.2), facecolor="#ffffff")
    fig.suptitle(title, fontsize=13.0, fontweight="bold", color="#0f172a", y=0.98)

    df_s = df.sort_values("log10_BF_joint", ascending=False).reset_index(drop=True)
    x = np.arange(1, len(df_s) + 1)
    y = df_s["log10_BF_joint"].to_numpy(np.float64)
    is_hit = y >= bf_threshold
    is_inc = df_s.get("trait_direction", pd.Series("Increasing (+)", index=df_s.index)) == "Increasing (+)"

    ax1.scatter(x[~is_hit], y[~is_hit], s=14, color="#94a3b8", alpha=0.65, label="Null genes")
    ax1.scatter(
        x[is_hit & is_inc],
        y[is_hit & is_inc],
        s=38,
        color="#059669",
        edgecolor="#0f172a",
        lw=0.6,
        zorder=4,
        label=f"Increasing (+) ≥ {bf_threshold:.1f}",
    )
    ax1.scatter(
        x[is_hit & (~is_inc)],
        y[is_hit & (~is_inc)],
        s=38,
        color="#dc2626",
        edgecolor="#0f172a",
        lw=0.6,
        zorder=4,
        label=f"Decreasing (−) ≥ {bf_threshold:.1f}",
    )
    ax1.axhline(bf_threshold, color="#0284c7", ls="--", lw=1.1, label=f"Threshold ({bf_threshold:.1f})")
    ax1.axhline(0.0, color="#334155", ls=":", lw=0.8)

    prev_y = None
    for idx in range(min(10, int(is_hit.sum()))):
        r = df_s.iloc[idx]
        dy = 3
        if prev_y is not None and abs(prev_y - y[idx]) < 1.8:
            dy = -9
        prev_y = y[idx]
        ax1.annotate(
            str(r["gene_name"]),
            (x[idx], y[idx]),
            xytext=(6, dy),
            textcoords="offset points",
            fontsize=7.6,
            fontweight="bold",
            color="#0f172a",
        )

    ax1.set_xscale("log")
    ax1.set_xlabel("Gene Rank (log scale)", fontsize=9.5, fontweight="bold")
    ax1.set_ylabel("Omnibus log10 BF_joint", fontsize=9.5, fontweight="bold")
    ax1.set_title("A. Exome-Wide Bidirectional Discovery Rank Plot", fontsize=10.5, fontweight="bold")
    ax1.grid(alpha=0.22)
    ax1.legend(fontsize=8.0, frameon=True, loc="upper right")

    nv = df["n_variants"].to_numpy(np.float64)
    bv = df["log10_BF_joint"].to_numpy(np.float64)
    giant = nv >= 1500
    ax2.scatter(nv[~giant], bv[~giant], s=14, color="#64748b", alpha=0.55, label="Standard genes")
    if np.any(giant):
        ax2.scatter(
            nv[giant],
            bv[giant],
            s=30,
            color="#d97706",
            edgecolor="#0f172a",
            lw=0.5,
            zorder=4,
            label=f"Giant genes (n ≥ 1,500; {int((bv[giant] >= bf_threshold).sum())}/{int(giant.sum())} ≥ {bf_threshold:.1f})",
        )
    ax2.axhline(bf_threshold, color="#0284c7", ls="--", lw=1.1)
    ax2.axhline(float(np.median(bv)), color="#059669", ls="-.", lw=1.1, label=f"Median = {np.median(bv):.3f}")
    ax2.axhline(0.0, color="#334155", ls=":", lw=0.8)
    ax2.set_xscale("log")
    ax2.set_xlabel("LD-Pruned Coding Variants per Gene (n_g)", fontsize=9.5, fontweight="bold")
    ax2.set_ylabel("Omnibus log10 BF_joint", fontsize=9.5, fontweight="bold")
    ax2.set_title("B. Gene-Length Calibration & Giant-Gene Audit", fontsize=10.5, fontweight="bold")
    ax2.grid(alpha=0.22)
    ax2.legend(fontsize=8.0, frameon=True, loc="upper right")

    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(out, dpi=200, facecolor="#ffffff")
    plt.close(fig)
    return out


def plot_four_axis_heatmap(
    results_df: pd.DataFrame,
    out_path: str | Path,
    top_n: int = 20,
    bf_threshold: float = 2.0,
) -> Optional[Path]:
    """Four-axis atomic log10 BF attribution heatmap for top discoveries."""
    plt = _require_matplotlib()
    hits = results_df[results_df["log10_BF_joint"] >= bf_threshold].head(top_n).copy()
    if hits.empty:
        return None

    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    cols = [
        "log10_BF_intercept",
        "log10_BF_beta_M1_LoF_only",
        "log10_BF_beta_M2_AM_only",
        "log10_BF_beta_M3_Constraint_only",
        "log10_BF_joint",
    ]
    col_labels = ["Intercept\n(alpha)", "pLoF\n(M1)", "AlphaMissense\n(M2)", "Constraint\n(M3)", "Omnibus\nlog10 BF"]
    mat = hits[cols].to_numpy(np.float64)

    fig, ax = plt.subplots(figsize=(8.8, max(3.6, 0.44 * len(hits) + 1.5)), facecolor="#ffffff")
    vmax = max(4.0, float(np.nanpercentile(mat, 95)))
    im = ax.imshow(mat, cmap="RdYlBu_r", aspect="auto", vmin=-1.5, vmax=vmax)

    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat[i, j]
            txt_c = "#ffffff" if (v > 0.65 * vmax or v < -1.1) else "#0f172a"
            ax.text(j, i, f"{v:+.2f}", ha="center", va="center", fontsize=8.0, fontweight="bold", color=txt_c)

    ax.set_xticks(np.arange(len(col_labels)))
    ax.set_xticklabels(col_labels, fontsize=8.8, fontweight="bold")
    ax.set_yticks(np.arange(len(hits)))
    ylabels = [
        f"{r.gene_name}  [{'+' if r.trait_direction.startswith('Increasing') else '−'}]"
        for r in hits.itertuples()
    ]
    ax.set_yticklabels(ylabels, fontsize=8.5, fontweight="bold")
    ax.set_title("Exact Four-Axis Atomic log10 Bayes Factor Attribution", fontsize=11.0, fontweight="bold", pad=12)
    cbar = fig.colorbar(im, ax=ax, shrink=0.85, pad=0.03)
    cbar.set_label("log10 Bayes factor", fontsize=8.5)

    plt.tight_layout()
    fig.savefig(out, dpi=200, facecolor="#ffffff")
    plt.close(fig)
    return out


def plot_gene_dose_response(
    audit_df: pd.DataFrame,
    gene_name: str,
    out_path: str | Path,
) -> Optional[Path]:
    """Precision-weighted mean trait shift (±95% CI) across AlphaMissense & pLoF strata."""
    plt = _require_matplotlib()
    if audit_df.empty:
        return None
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    fig, ax = plt.subplots(figsize=(9.0, 4.8), facecolor="#ffffff")
    y = np.arange(len(audit_df))
    effs = audit_df["mean_effect_sd"].to_numpy(np.float64)
    ses = audit_df["se_sd"].to_numpy(np.float64)
    colors = ["#059669" if v >= 0 else "#dc2626" for v in effs]

    ax.barh(
        y,
        effs,
        xerr=1.96 * ses,
        height=0.58,
        color=colors,
        edgecolor="#0f172a",
        lw=0.7,
        alpha=0.88,
        error_kw={"lw": 1.0, "ecolor": "#334155", "capsize": 2.5},
    )
    ax.axvline(0.0, color="#0f172a", lw=1.0)

    span = max(0.8, float(np.max(np.abs(effs) + 1.96 * ses)))
    for i, r in enumerate(audit_df.itertuples()):
        lbl = f"{r.mean_effect_sd:+.2f} ± {r.se_sd:.2f} SD (n={r.n_variants})"
        if effs[i] >= 0:
            ax.text(effs[i] + 1.96 * ses[i] + 0.04 * span, i, lbl, va="center", ha="left", fontsize=7.6, color="#1e293b")
        else:
            ax.text(effs[i] - 1.96 * ses[i] - 0.04 * span, i, lbl, va="center", ha="right", fontsize=7.6, color="#1e293b")

    ax.set_yticks(y)
    ax.set_yticklabels(audit_df["stratum"].tolist(), fontsize=8.3, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(-span * 1.65, span * 1.65)
    ax.set_xlabel("Precision-Weighted Mean Trait Effect (SD units, ±95% CI)", fontsize=9.2, fontweight="bold")
    ax.set_title(f"{gene_name} — Variant-Level Dose-Response Audit", fontsize=10.8, fontweight="bold")
    ax.grid(axis="x", alpha=0.22)

    plt.tight_layout()
    fig.savefig(out, dpi=200, facecolor="#ffffff")
    plt.close(fig)
    return out


def plot_benchmark_rankings(
    gene_rank_df: pd.DataFrame,
    out_path: str | Path,
    benchmark_gene: Optional[str] = None,
    unit_label: str = "SD",
    top_n: int = 18,
) -> Optional[Path]:
    """Two-panel effect-size ranking plot (pLoF pooled + singleton vs. AM >= 0.85) against benchmark."""
    plt = _require_matplotlib()
    if gene_rank_df.empty:
        return None
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    plof_df = gene_rank_df[gene_rank_df["plof_pooled_sd"].notna()].copy()
    plof_df = plof_df.assign(
        _k=np.maximum(plof_df["plof_pooled_sd"].abs(), plof_df["plof_sing_sd"].abs().fillna(0.0))
    ).sort_values("_k", ascending=False).head(top_n).reset_index(drop=True)

    am_df = gene_rank_df[gene_rank_df["am85_sd"].notna() & (gene_rank_df["n_am85"] >= 5)].copy()
    am_df = am_df.assign(_k=am_df["am85_sd"].abs()).sort_values("_k", ascending=False).head(top_n).reset_index(drop=True)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, max(5.2, 0.36 * max(len(plof_df), len(am_df)) + 1.8)), facecolor="#ffffff")
    ttl = f"Effect-Size Rankings Across Discovered Genes" + (f" vs. {benchmark_gene}" if benchmark_gene else "")
    fig.suptitle(ttl, fontsize=13.0, fontweight="bold", color="#0f172a", y=0.98)

    # Panel A: pLoF pooled bars + singleton diamonds
    if not plof_df.empty:
        ref_sing = None
        for i, r in enumerate(plof_df.itertuples()):
            is_b = benchmark_gene and r.gene_name == benchmark_gene
            c = "#f59e0b" if is_b else ("#059669" if r.plof_pooled_sd >= 0 else "#dc2626")
            ax1.barh(i, r.plof_pooled_sd, xerr=1.96 * r.plof_pooled_se, height=0.62, color=c, alpha=0.88, edgecolor="#0f172a", lw=0.6, error_kw={"lw": 0.8, "ecolor": "#334155", "capsize": 2.0})
            if pd.notna(r.plof_sing_sd) and r.n_plof_sing >= 3:
                ax1.scatter([r.plof_sing_sd], [i], marker="D", s=44 if not is_b else 62, color="#0f172a" if not is_b else "#b45309", edgecolor="#ffffff", lw=0.7, zorder=5)
                if is_b:
                    ref_sing = r.plof_sing_sd
        ax1.axvline(0.0, color="#0f172a", lw=0.9)
        if ref_sing is not None:
            ax1.axvline(ref_sing, color="#d97706", ls="--", lw=1.2)
            ax1.axvline(-ref_sing, color="#d97706", ls=":", lw=0.9)
        ax1.set_yticks(np.arange(len(plof_df)))
        ax1.set_yticklabels(plof_df["gene_name"].tolist(), fontsize=8.4, fontweight="bold")
        ax1.invert_yaxis()
        ax1.set_xlabel(f"pLoF Effect ({unit_label}; Bars = Pooled, ◆ = Singleton)", fontsize=9.0, fontweight="bold")
        ax1.set_title("A. Gene-Level pLoF Effect Sizes", fontsize=10.4, fontweight="bold")
        ax1.grid(axis="x", alpha=0.22)

    # Panel B: High-AM missense
    if not am_df.empty:
        ref_am = None
        for i, r in enumerate(am_df.itertuples()):
            is_b = benchmark_gene and r.gene_name == benchmark_gene
            c = "#f59e0b" if is_b else ("#059669" if r.am85_sd >= 0 else "#0284c7")
            ax2.barh(i, r.am85_sd, xerr=1.96 * r.am85_se, height=0.62, color=c, alpha=0.88, edgecolor="#0f172a", lw=0.6, error_kw={"lw": 0.8, "ecolor": "#334155", "capsize": 2.0})
            if is_b:
                ref_am = r.am85_sd
        ax2.axvline(0.0, color="#0f172a", lw=0.9)
        if ref_am is not None:
            ax2.axvline(ref_am, color="#d97706", ls="--", lw=1.2)
        ax2.set_yticks(np.arange(len(am_df)))
        ax2.set_yticklabels(am_df["gene_name"].tolist(), fontsize=8.4, fontweight="bold")
        ax2.invert_yaxis()
        ax2.set_xlabel(f"Mean AM ≥ 0.85 Effect ({unit_label})", fontsize=9.0, fontweight="bold")
        ax2.set_title("B. High-Pathogenicity Missense (AM ≥ 0.85)", fontsize=10.4, fontweight="bold")
        ax2.grid(axis="x", alpha=0.22)

    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(out, dpi=200, facecolor="#ffffff")
    plt.close(fig)
    return out
