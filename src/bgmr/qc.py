"""
Variant loading, column resolution, germline protein-altering coding curation,
and MAC-ordered greedy within-gene LD pruning utilities for bgmr.
"""
from __future__ import annotations

import collections
import gzip
from pathlib import Path
from typing import Dict, Iterable, Mapping, Optional, Sequence, Set, Tuple

import numpy as np
import pandas as pd

DEFAULT_PLOF_CONSEQUENCES: Set[str] = {
    "stop_gained",
    "splice_acceptor_variant",
    "splice_donor_variant",
    "frameshift_variant",
}

CANONICAL_CODING_CONSEQUENCES: Set[str] = {
    "missense_variant",
    "frameshift_variant",
    "stop_gained",
    "splice_donor_variant",
    "splice_acceptor_variant",
    "inframe_deletion",
    "inframe_insertion",
    "start_lost",
    "stop_lost",
    "protein_altering_variant",
}

DEFAULT_EXCLUDED_CONSEQUENCES: Set[str] = {
    "synonymous_variant",
    "splice_region_variant",
    "splice_polypyrimidine_tract_variant",
    "splice_donor_region_variant",
    "splice_donor_5th_base_variant",
    "intron_variant",
    "5_prime_UTR_variant",
    "3_prime_UTR_variant",
    "non_coding_transcript_exon_variant",
    "upstream_gene_variant",
    "downstream_gene_variant",
    "intergenic_variant",
    "stop_retained_variant",
    "start_retained_variant",
}

DEFAULT_SHM_EXCLUSION_GENES: Set[str] = {"IGLL5"}

COLUMN_ALIASES: Dict[str, Sequence[str]] = {
    "variant_id": (
        "variant_id", "variantID", "variant", "Name", "ID", "SNP", "MarkerName", "varid"
    ),
    "gene_id": ("gene_id", "ENSEMBL", "ensembl_gene_id", "GeneID", "gene_ensembl"),
    "gene_name": ("gene_name", "SYMBOL", "gene", "GENE", "Gene", "hgnc_symbol", "gene_symbol"),
    "group": ("group", "cohort", "ancestry", "trait", "phenotype", "stratum"),
    "consequence": (
        "consequence", "Consequence", "csq", "CSQ", "most_severe_consequence",
        "functional_class", "annotation", "var_type"
    ),
    "effect": ("effect", "Effect", "beta", "BETA", "b", "slope", "est"),
    "se": ("se", "SE", "stderr", "StdErr", "standard_error"),
    "pval": ("pval", "Pval", "P", "p", "p_value", "PVALUE", "P_BOLT_LMM"),
    "aaf": ("aaf", "AAF", "af", "AF", "alt_af", "A1FREQ", "EAF", "maf", "MAF"),
    "mac": ("mac", "MAC", "ac", "AC", "allele_count"),
    "n_obs": ("n_obs", "N", "n", "Num_Cases", "n_samples", "NMISS"),
    "am_pathogenicity": (
        "am_pathogenicity", "alphamissense", "AlphaMissense", "am_score", "AM_score", "AM"
    ),
    "prob_0": (
        "prob_0", "constraint", "hmm_constraint", "regional_constraint", "p_constraint", "oe_prob"
    ),
    "protein_variant": ("protein_variant", "HGVSp", "aa_change", "protein_change"),
    "chr": ("chr", "CHR", "chrom", "CHROM", "chromosome"),
    "pos": ("pos", "POS", "position", "bp", "BP"),
}


def load_variant_table(path: str | Path, nrows: Optional[int] = None) -> pd.DataFrame:
    """Load quantitative variant summary statistics from Parquet, TSV, CSV, .gz, or .bgz."""
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"Variant summary-statistic file not found: {p}")
    lower = p.name.lower()
    if lower.endswith(".parquet") or lower.endswith(".pq"):
        df = pd.read_parquet(p)
        return df.head(nrows) if nrows is not None else df

    compression = "gzip" if (lower.endswith(".gz") or lower.endswith(".bgz")) else "infer"
    if compression == "gzip":
        with gzip.open(p, "rt", encoding="utf-8", errors="replace") as fh:
            first_line = fh.readline()
    else:
        with open(p, "rt", encoding="utf-8", errors="replace") as fh:
            first_line = fh.readline()
    sep = "\t" if "\t" in first_line else ","
    return pd.read_csv(p, sep=sep, compression=compression, nrows=nrows, low_memory=False)


def resolve_columns(
    df: pd.DataFrame,
    col_map: Optional[Mapping[str, str]] = None,
) -> Tuple[pd.DataFrame, Dict[str, str]]:
    """Standardize column names to canonical bgmr names."""
    col_map = dict(col_map or {})
    existing = list(df.columns)
    lower_lookup = {c.lower(): c for c in existing}
    resolved: Dict[str, str] = {}
    rename_dict: Dict[str, str] = {}

    for canonical, aliases in COLUMN_ALIASES.items():
        if canonical in col_map:
            src = col_map[canonical]
            if src not in df.columns:
                raise KeyError(
                    f"Mapped column '{src}' for '{canonical}' not found. "
                    f"Available columns: {existing}"
                )
            resolved[canonical] = src
            if src != canonical:
                rename_dict[src] = canonical
            continue

        for alias in aliases:
            if alias in df.columns:
                resolved[canonical] = alias
                if alias != canonical:
                    rename_dict[alias] = canonical
                break
            if alias.lower() in lower_lookup:
                src = lower_lookup[alias.lower()]
                resolved[canonical] = src
                if src != canonical:
                    rename_dict[src] = canonical
                break

    out = df.rename(columns=rename_dict).copy()

    # Validate required quantitative summary columns
    missing_req = [c for c in ("effect", "se") if c not in out.columns]
    if missing_req:
        raise ValueError(
            f"Missing required quantitative summary columns: {missing_req}. "
            f"Pass explicit --col-map or rename columns. Found: {list(df.columns)}"
        )

    if "gene_name" not in out.columns and "gene_id" not in out.columns:
        raise ValueError(
            "Input must include a gene identifier column (e.g., gene_name, SYMBOL, or gene_id)."
        )
    if "gene_name" not in out.columns:
        out["gene_name"] = out["gene_id"].astype(str)
    if "gene_id" not in out.columns:
        out["gene_id"] = out["gene_name"].astype(str)

    if "group" not in out.columns:
        out["group"] = "ALL"

    if "variant_id" not in out.columns:
        if "chr" in out.columns and "pos" in out.columns:
            out["variant_id"] = (
                out["chr"].astype(str) + ":" + out["pos"].astype(str) + ":" + out.index.astype(str)
            )
        else:
            out["variant_id"] = out["gene_name"].astype(str) + ":" + out.index.astype(str)

    if "consequence" not in out.columns:
        out["consequence"] = "missense_variant"

    # Derive MAC or AAF if one is missing and n_obs is present
    if "mac" not in out.columns and "aaf" in out.columns and "n_obs" in out.columns:
        out["mac"] = np.round(
            2.0
            * pd.to_numeric(out["aaf"], errors="coerce")
            * pd.to_numeric(out["n_obs"], errors="coerce")
        )
    if "aaf" not in out.columns and "mac" in out.columns and "n_obs" in out.columns:
        out["aaf"] = pd.to_numeric(out["mac"], errors="coerce") / np.clip(
            2.0 * pd.to_numeric(out["n_obs"], errors="coerce"), 1.0, None
        )

    return out, resolved


def _normalize_consequence(series: pd.Series) -> pd.Series:
    s = series.fillna("unknown").astype(str).str.strip()

    def pick(val: str) -> str:
        if "&" not in val:
            return val
        parts = [p.strip() for p in val.split("&")]
        for p in parts:
            if p in DEFAULT_PLOF_CONSEQUENCES:
                return p
        for p in parts:
            if p in CANONICAL_CODING_CONSEQUENCES:
                return p
        return parts[0]

    return s.map(pick)


def curate_coding_variants(
    df: pd.DataFrame,
    max_af: float = 1e-3,
    min_mac: int = 1,
    strict_coding_only: bool = True,
    exclude_genes: Optional[Iterable[str]] = None,
) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, int]]:
    """Filter quantitative summary statistics to rare protein-altering germline coding variants."""
    n_raw = len(df)
    work = df.copy()
    work["effect"] = pd.to_numeric(work["effect"], errors="coerce")
    work["se"] = pd.to_numeric(work["se"], errors="coerce")

    valid = (
        np.isfinite(work["effect"].to_numpy(np.float64))
        & np.isfinite(work["se"].to_numpy(np.float64))
        & (work["se"].to_numpy(np.float64) > 0.0)
    )
    work = work.loc[valid].copy()
    n_valid = len(work)

    if "aaf" in work.columns:
        af = pd.to_numeric(work["aaf"], errors="coerce")
        work = work.loc[(af > 0.0) & (af <= max_af)].copy()
    if "mac" in work.columns:
        mc = pd.to_numeric(work["mac"], errors="coerce")
        work = work.loc[mc >= min_mac].copy()
    n_af = len(work)

    work["consequence"] = _normalize_consequence(work["consequence"])
    if strict_coding_only:
        is_coding = work["consequence"].isin(CANONICAL_CODING_CONSEQUENCES) & (
            ~work["consequence"].isin(DEFAULT_EXCLUDED_CONSEQUENCES)
        )
        n_noncoding_removed = int((~is_coding).sum())
        work = work.loc[is_coding].copy()
    else:
        n_noncoding_removed = 0

    excl_set = set(DEFAULT_SHM_EXCLUSION_GENES if exclude_genes is None else exclude_genes)
    is_excl_gene = work["gene_name"].astype(str).isin(excl_set)
    excluded_audit_df = work.loc[is_excl_gene].copy().reset_index(drop=True)
    curated_df = work.loc[~is_excl_gene].copy().reset_index(drop=True)

    qc_counts = {
        "n_raw_rows": int(n_raw),
        "n_valid_effect_se": int(n_valid),
        "n_after_af_mac_filter": int(n_af),
        "n_noncoding_or_splice_region_removed": int(n_noncoding_removed),
        "n_shm_excluded_variants": int(len(excluded_audit_df)),
        "n_curated_variants": int(len(curated_df)),
        "n_curated_genes": int(curated_df["gene_name"].nunique()) if len(curated_df) else 0,
    }
    return curated_df, excluded_audit_df, qc_counts


def load_ld_adjacency(
    ld_pairs_path: str | Path,
    r_threshold: float = 0.05,
    target_vids: Optional[Set[str]] = None,
) -> Dict[str, Set[str]]:
    """Load an external within-gene LD edge list (var1, var2, r [or r2]) for |r| > r_threshold."""
    p = Path(ld_pairs_path)
    if not p.exists():
        raise FileNotFoundError(f"LD pairs file not found: {p}")
    ldf = load_variant_table(p)
    cols = {c.lower(): c for c in ldf.columns}
    c1 = cols.get("var1") or cols.get("variant1") or cols.get("id1") or ldf.columns[0]
    c2 = cols.get("var2") or cols.get("variant2") or cols.get("id2") or ldf.columns[1]
    cr = cols.get("r") or cols.get("corr")
    cr2 = cols.get("r2") or cols.get("rsq")

    if cr is not None:
        mask = np.abs(pd.to_numeric(ldf[cr], errors="coerce").to_numpy()) > r_threshold
    elif cr2 is not None:
        mask = pd.to_numeric(ldf[cr2], errors="coerce").to_numpy() > (r_threshold ** 2)
    else:
        mask = np.ones(len(ldf), dtype=bool)

    sub = ldf.loc[mask, [c1, c2]]
    adj: Dict[str, Set[str]] = collections.defaultdict(set)
    for u, v in zip(sub[c1].astype(str), sub[c2].astype(str)):
        if u == v:
            continue
        if target_vids is not None and (u not in target_vids or v not in target_vids):
            continue
        adj[u].add(v)
        adj[v].add(u)
    return adj


def greedy_ld_prune(
    df: pd.DataFrame,
    adj: Mapping[str, Set[str]],
) -> Tuple[pd.DataFrame, int]:
    """MAC-ordered (or precision-ordered if MAC absent) greedy within-gene LD pruning."""
    n = len(df)
    if n == 0 or not adj:
        return df.copy().reset_index(drop=True), 0

    keep_mask = np.ones(n, dtype=bool)
    vids = df["variant_id"].astype(str).to_numpy()
    if "mac" in df.columns and df["mac"].notna().all():
        priority = pd.to_numeric(df["mac"], errors="coerce").fillna(0.0).to_numpy(np.float64)
    else:
        priority = 1.0 / np.clip(pd.to_numeric(df["se"], errors="coerce").to_numpy(np.float64) ** 2, 1e-12, None)

    in_adj = np.fromiter((v in adj for v in vids), dtype=bool, count=n)
    if np.any(in_adj):
        sub_idx = np.flatnonzero(in_adj)
        gids = df["gene_id"].astype(str).to_numpy()[sub_idx]
        grps = df["group"].astype(str).to_numpy()[sub_idx]
        by_gg: Dict[Tuple[str, str], list] = collections.defaultdict(list)
        for pos_i, orig_i in enumerate(sub_idx):
            by_gg[(gids[pos_i], grps[pos_i])].append(int(orig_i))
        for idxs in by_gg.values():
            if len(idxs) <= 1:
                continue
            idxs.sort(key=lambda k: (-priority[k], vids[k]))
            pruned_vids: Set[str] = set()
            for k in idxs:
                v = vids[k]
                if v in pruned_vids:
                    keep_mask[k] = False
                else:
                    pruned_vids.update(adj[v])

    removed = int((~keep_mask).sum())
    return df.loc[keep_mask].copy().reset_index(drop=True), removed
