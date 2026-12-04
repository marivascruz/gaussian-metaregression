<p align="center">
  <img src="docs/bgmr_logo.png" alt="bgmr — Bayesian Gaussian Meta-Regression" width="840" />
</p>

<h1 align="center"><code>bgmr</code>: Exact Closed-Form Bayesian Gaussian Meta-Regression</h1>

<p align="center">
  <strong>Installable Python package, CLI, and native Claude Code Skills plugin</strong> for rare-variant quantitative-trait WES &amp; WGS summary statistics — developed by the <strong>Rivas Lab (Stanford University)</strong>.
</p>

<p align="center">
  <a href="https://github.com/marivascruz/gaussian-metaregression/actions/workflows/ci.yml"><img src="https://github.com/marivascruz/gaussian-metaregression/actions/workflows/ci.yml/badge.svg" alt="CI" /></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/License-MIT-blue.svg" alt="License: MIT" /></a>
  <a href="pyproject.toml"><img src="https://img.shields.io/badge/python-3.9+-blue.svg" alt="Python 3.9+" /></a>
  <a href=".claude-plugin/marketplace.json"><img src="https://img.shields.io/badge/Claude_Code-Plugin_%26_Skills-10B981.svg" alt="Claude Code Plugin" /></a>
</p>

> **Looking for binary case-control traits?** Use the companion pseudocount-free Beta-Binomial package: **[`marivascruz/betabinom-metaregression` (`bbmr`)](https://github.com/marivascruz/betabinom-metaregression)**.

---

## Why Exact Bayesian Gaussian Meta-Regression?

Discrete rare-variant gene-burden tests force hard binary cutoffs on missense pathogenicity scores and pay steep multiple-testing penalties across dozens of allele-frequency and consequence masks. For quantitative traits (e.g., standing height, BMI, lipids, blood biomarkers) analyzed with rank-inverse-normal transformation and whole-genome regression (`regenie`, `SAIGE`, `BOLT-LMM`), single-variant effect estimates $`(\hat{\beta}_i, \mathrm{SE}_i)`$ are unbiased and Gaussian down to singletons ($`\mathrm{MAC} = 1`$).

`bgmr` exploits this exact conjugacy to deliver **100% analytical, closed-form Bayesian Gaussian meta-regression** across the entire exome in seconds:

- **Zero numerical approximation error:** Evaluates exact closed-form Gaussian log-marginal likelihoods across all 7 functional covariate subsets and prior scales with zero Laplace approximation or iterative optimization.
- **Exact block-diagonal orthogonality:** Precision-weighted within-gene covariate centering ($`\mathbf{1}^\top \mathbf{W}_g \tilde{\mathbf{X}}_g = \mathbf{0}`$) guarantees exact orthogonality between the baseline gene intercept ($`\alpha_g`$) and functional severity slopes ($`M_1`$ pLoF, $`M_2`$ continuous AlphaMissense, $`M_3`$ HMM evolutionary constraint).
- **Length-invariant exome calibration:** Cohort-wide MAD variance inflation ($`\lambda_{\mathrm{meta}}`$), bulk centering ($`\mu_{\mathrm{meta}}`$), 2.5%-trimmed Empirical-Bayes null intercept heterogeneity ($`\hat{\tau}_0`$), and a per-gene MAD safeguard ($`\mathrm{MAD}(Z_g) > 1.25`$) keep giant coding-gene negative controls strictly null.
- **Bidirectional polarity & multi-scale effect-size benchmarking:** Cleanly resolves `Increasing (+)` and `Decreasing (−)` loci and ships a dedicated `bgmr rank` engine to benchmark gene-level singleton pLoF, pooled pLoF, high-AlphaMissense ($`\mathrm{AM} \ge 0.85`$), and single rare coding variants directly against any clinical reference gene (e.g., `ACAN` for height, `PCSK9` for LDL-C, `MC4R` for BMI).
- **Proven at biobank scale:** Applied to 11.92M LD-pruned coding variants in 826,066 discovery exomes (Kosmicki, Ganel et al., *Nature* 2026), rescuing **43 new standing height genes** missed by `GENE_P_NonSyn` (including 23 missed by all 70+ published masks) with 0/11 giant-gene false positives.

```math
\hat{\beta}_i - \mu_{\mathrm{meta}} \sim \mathcal{N}\!\left(\alpha_g + \tilde{x}_{i,\mathrm{LoF}}\beta_{\mathrm{LoF}} + \tilde{x}_{i,\mathrm{AM}}\beta_{\mathrm{AM}} + \tilde{x}_{i,\mathrm{con}}\beta_{\mathrm{con}},\; w_i^{-1}\right), \qquad w_i = \frac{1}{\lambda_{\mathrm{meta}}\lambda_g\mathrm{SE}_i^2}
```

```math
\ln p(\mathbf{b}_g \mid M, \boldsymbol{\sigma}) - C_g = \frac{1}{2}\,\mathbf{r}^\top\mathbf{J}^{-1}\mathbf{r} - \frac{1}{2}\ln\det\!\left(\mathbf{I}_d + \mathbf{D}_\sigma\mathbf{H}_{\mathrm{lik}}\mathbf{D}_\sigma\right)
```

---

## Quickstart 1: Install as a Claude Code Plugin (Recommended for Claude Users)

Any independent **Claude Code** user can register this repository and install all three `bgmr` skills in two commands:

```bash
# Inside Claude Code:
/plugin marketplace add marivascruz/gaussian-metaregression
/plugin install bgmr@gaussian-metaregression
```

Install the Python runtime once in your terminal:

```bash
pip install "bgmr[all] @ git+https://github.com/marivascruz/gaussian-metaregression.git"
```

Now ask Claude directly (or invoke `/bgmr-run`, `/bgmr-audit`, `/bgmr-validate`):
- *"Run exact Bayesian Gaussian meta-regression on `height_sumstats.tsv.gz`, benchmark all discoveries against `ACAN` (8.0 cm per SD), and generate calibration and ranking plots."*
- *"Audit `HP1BP3` and `ACAN` across AlphaMissense bins and singleton vs. pooled pLoF strata."*
- *"Validate giant-gene calibration on `./bgmr_out/bgmr_gene_results.tsv` and check sensitivity at `AAF <= 1e-4`."*

### Alternative: Clone Locally (Auto-Loads `.claude/skills/` and `CLAUDE.md`)
```bash
git clone https://github.com/marivascruz/gaussian-metaregression.git
cd gaussian-metaregression
pip install -e ".[all]"
claude
```

### Alternative: Claude.ai / Claude Desktop Skill Upload
Run `./scripts/package_claude_skills.sh` to create standalone `.zip` archives (`dist/skills/bgmr-run.zip`, `bgmr-audit.zip`, `bgmr-validate.zip`) ready to upload under **Settings → Capabilities → Skills**.

---

## Quickstart 2: Standalone Python & CLI (No Claude Required)

### 1. Install
```bash
pip install "bgmr[all] @ git+https://github.com/marivascruz/gaussian-metaregression.git"
```

### 2. Run the 3-Second Synthetic Quantitative Exome Benchmark
Generates an $`N = 500{,}000`$ synthetic quantitative exome (10 giant null genes, 1 overdispersed artifact, 5 planted bidirectional 4-axis signals including an `ACAN`-like singleton-vs-pooled splice-dilution benchmark), fits `bgmr`, validates calibration, benchmarks effect sizes, and generates plots:

```bash
bgmr demo --out ./bgmr_demo_out --plot
```

![Synthetic quantitative exome discovery and giant-gene calibration](docs/demo_scan_and_calibration.png)

![Exact four-axis atomic log10 Bayes factor attribution](docs/demo_four_axis_heatmap.png)

### 3. Run on Your Own Quantitative Summary Statistics
```bash
# Step A: Inspect columns and annotation coverage
bgmr inspect --input your_quant_variants.tsv.gz

# Step B: Run full QC, calibration, exact Gaussian BMA, and benchmark rankings
bgmr run \
  --input your_quant_variants.tsv.gz \
  --out ./bgmr_results \
  --max-af 0.001 \
  --min-variants 25 \
  --benchmark-gene ACAN \
  --unit-scale 8.0 \
  --workers 4 \
  --plot

# Step C: Validate exome-wide null calibration and giant-gene invariance
bgmr validate --results ./bgmr_results/bgmr_gene_results.tsv

# Step D: Variant-level precision-weighted dose-response audit
bgmr audit \
  --input your_quant_variants.tsv.gz \
  --gene HP1BP3 \
  --out ./bgmr_results/audit \
  --plot
```

### 4. Python API
```python
from bgmr import (
    BGMRConfig,
    curate_coding_variants,
    fit_gaussian_metaregression,
    load_variant_table,
    rank_effect_sizes,
    resolve_columns,
)

raw_df = load_variant_table("your_quant_variants.tsv.gz")
std_df, _ = resolve_columns(raw_df)
cur_df, excl_df, qc = curate_coding_variants(std_df, max_af=1e-3)

results_df, calibration = fit_gaussian_metaregression(
    cur_df, BGMRConfig(min_variants=25, n_workers=4)
)
rankings = rank_effect_sizes(cur_df, results_df, benchmark_gene="ACAN", unit_scale=8.0)
print(results_df.head(10)[["gene_name", "log10_BF_joint", "primary_driver", "trait_direction"]])
```

---

## Input Format & Supported Column Aliases

`bgmr` reads **TSV, CSV, `.gz`, `.bgz`, and Parquet** files and auto-maps standard columns from REGENIE, RGC-ME, UK Biobank, Broad/Hail, and SAIGE (or accepts `--col-map canonical=source`):

| Canonical Column | Required? | Auto-Detected Aliases | Description |
|---|:---:|---|---|
| `gene_name` / `gene_id` | **Yes** | `SYMBOL`, `gene`, `GENE`, `ENSEMBL`, `hgnc_symbol` | Gene symbol and/or Ensembl gene ID |
| `effect` | **Yes** | `Effect`, `beta`, `BETA`, `b`, `slope`, `est` | Single-variant quantitative effect estimate (SD units) |
| `se` | **Yes** | `SE`, `stderr`, `StdErr`, `standard_error` | Standard error of `effect` ($`> 0`$) |
| `consequence` | Recommended | `Consequence`, `csq`, `CSQ`, `most_severe_consequence` | Sequence Ontology term (`stop_gained`, `frameshift_variant`, `splice_donor_variant`, `splice_acceptor_variant`, `missense_variant`, etc.) |
| `am_pathogenicity` | Recommended | `AlphaMissense`, `alphamissense`, `am_score`, `AM` | DeepMind AlphaMissense score in $`[0, 1]`$ |
| `prob_0` | Optional | `constraint`, `hmm_constraint`, `regional_constraint` | Regional evolutionary constraint probability in $`[0, 1]`$ |
| `aaf`, `mac`, `pval` | Optional | `AAF`, `AF`, `A1FREQ`, `MAC`, `Pval`, `P` | Used for AF/MAC filtering, singleton pLoF benchmarking, and top single-variant rankings |
| `group` | Optional | `cohort`, `ancestry`, `trait`, `phenotype` | Cohort/trait label calibrated independently |
| `variant_id` | Optional | `variantID`, `variant`, `Name`, `ID`, `SNP` | Variant identifier (used for `--ld-pairs` LD pruning) |

---

## Bundled Claude Code Skills

| Skill | Trigger / Purpose |
|---|---|
| **`bgmr-run`** | End-to-end guided analysis: inspects schema, enforces strict coding QC, runs exact conjugate Gaussian BMA, checks calibration, and summarizes bidirectional discoveries with explicit $`\log_{10}\mathrm{BF}`$ scores. |
| **`bgmr-audit`** | Variant-level dose-response forensics & multi-scale effect-size benchmarking (`bgmr rank`) comparing singleton pLoF, pooled pLoF, `AM >= 0.85` missense, and single rare variants against any reference gene (e.g., `ACAN`, `PCSK9`). |
| **`bgmr-validate`** | Calibration & robustness audit: verifies negative null median $`\log_{10}\mathrm{BF}_{\mathrm{joint}}`$, giant-gene length invariance ($`n_g \ge 1{,}500`$), and ultra-rare (`AAF <= 1e-4`) / tight-prior ($`\{0.10, 0.25, 0.50\}`$) stability. |

---

## Testing & Reproducibility

```bash
pip install -e ".[dev]"
pytest
```

The test suite (`tests/test_bgmr.py`) mathematically verifies:
1. Exact agreement (to $`< 10^{-10}`$ machine precision) between `fit_gaussian_exact` and the exact multivariate normal marginal likelihood (`scipy.stats.multivariate_normal.logpdf`).
2. Exact block-diagonal orthogonality under precision-weighted within-gene covariate centering.
3. Strict QC exclusion of `synonymous_variant`, `splice_region_variant`, and `IGLL5`, plus MAC-ordered greedy within-gene LD pruning.
4. End-to-end calibration (negative null median, 0 giant-gene false positives, per-gene MAD safeguard neutralization of overdispersed artifacts, exact recovery of all 5 planted bidirectional 4-axis signals, and benchmark dilution detection).

---

## Rivas Lab Meta-Regression Suite & Live Portals

- **Quantitative Traits (`bgmr`, this repo):** https://github.com/marivascruz/gaussian-metaregression
- **Binary Case-Control Traits (`bbmr`):** https://github.com/marivascruz/betabinom-metaregression
- **Standing Height Interactive Portal:** https://marivascruz.github.io/height-bayesian-metaregression/
- **Bipolar Disorder (BipEx v2) Portal:** https://marivascruz.github.io/bipex-bayesian-metaregression/
- **Rivas Lab Genomics Hub:** https://marivascruz.github.io/
