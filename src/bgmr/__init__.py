"""
bgmr: Exact Closed-Form Bayesian Gaussian Meta-Regression for Rare-Variant
Quantitative-Trait Exome & Genome Sequencing Summary Statistics.
"""

from .demo import generate_synthetic_quantitative_exome
from .engine import (
    BGMRConfig,
    CalibrationSummary,
    audit_gene_variants,
    calibrate_gaussian_cohort,
    fit_gaussian_exact,
    fit_gaussian_metaregression,
    rank_effect_sizes,
)
from .qc import (
    CANONICAL_CODING_CONSEQUENCES,
    DEFAULT_EXCLUDED_CONSEQUENCES,
    DEFAULT_PLOF_CONSEQUENCES,
    DEFAULT_SHM_EXCLUSION_GENES,
    curate_coding_variants,
    greedy_ld_prune,
    load_variant_table,
    resolve_columns,
)

__version__ = "1.0.0"

__all__ = [
    "__version__",
    "BGMRConfig",
    "CalibrationSummary",
    "audit_gene_variants",
    "calibrate_gaussian_cohort",
    "fit_gaussian_exact",
    "fit_gaussian_metaregression",
    "rank_effect_sizes",
    "CANONICAL_CODING_CONSEQUENCES",
    "DEFAULT_EXCLUDED_CONSEQUENCES",
    "DEFAULT_PLOF_CONSEQUENCES",
    "DEFAULT_SHM_EXCLUSION_GENES",
    "curate_coding_variants",
    "greedy_ld_prune",
    "load_variant_table",
    "resolve_columns",
    "generate_synthetic_quantitative_exome",
]
