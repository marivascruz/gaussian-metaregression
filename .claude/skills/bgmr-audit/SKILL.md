---
name: bgmr-audit
description: Perform variant-level dose-response auditing and multi-scale effect-size benchmarking (singleton pLoF, pooled pLoF, high-AlphaMissense AM >= 0.85, and single rare coding variants) against any clinical benchmark gene (e.g., ACAN, PCSK9, MC4R) from a Bayesian Gaussian Meta-Regression (bgmr) run.
---

# `bgmr-audit`: Variant Dose-Response & Benchmark Effect-Size Auditor

Use this skill to dissect **why** a quantitative-trait gene reached significance, inspect its precision-weighted dose-response across AlphaMissense and pLoF bins, diagnose intra-gene pooled pLoF dilution (e.g., benign alternative-exon splice acceptors or somatic blood CHIP pLoFs), or rank genes and single rare coding variants against a clinical reference gene.

## Audit Workflow

### Step 1: Four-Axis `log10_BF` & Overdispersion Check
Inspect the gene's row in `<OUT_DIR>/bgmr_gene_results.tsv`:
- Omnibus `log10_BF_joint` and atomic axes: `log10_BF_intercept`, `log10_BF_beta_M1_LoF_only`, `log10_BF_beta_M2_AM_only`, `log10_BF_beta_M3_Constraint_only`.
- Check `mad_gene` and `overdisp_triggered`: if `mad_gene > 1.25`, `bgmr` automatically deflated variant precisions by `1 / mad_gene^2`.

### Step 2: Run Variant-Stratum Dose-Response Audit
```bash
bgmr audit \
  --input <USER_VARIANT_FILE> \
  --gene <GENE_SYMBOL> \
  --max-af 0.001 \
  --out <AUDIT_OUT_DIR> \
  --plot
```
Inspect precision-weighted mean effect (`mean_effect_sd ± se_sd`) across:
- `AM < 0.34`, `0.34-0.56`, `0.56-0.85`, `>= 0.85`
- `pLoF (Singleton MAC = 1)`, `pLoF (Exonic stop/fs)`, `pLoF (Canonical splice)`, `pLoF (All Pooled)`

Look specifically for:
1. **Continuous AlphaMissense gradient:** Monotonic shift across AM strata missed by rigid discrete masks.
2. **Singleton vs. pooled pLoF dilution:** Check whether a higher-MAC alternative-exon splice variant dilutes the pooled pLoF mean relative to `pLoF (Singleton MAC = 1)` (as seen in `ACAN`).
3. **Somatic vs. germline separation:** In whole-blood exomes, neutral adult-blood CHIP pLoFs (`M1 < 0`) can coexist with a clean germline AlphaMissense gradient (`M2 >= 2.0`, as seen in `TET2`).

### Step 3: Multi-Scale Effect-Size Benchmarking (`bgmr rank`)
To rank all discovered genes and single rare variants (`MAC >= 5`, `P < 5e-8`) against a clinical reference gene (e.g., `ACAN` with `--unit-scale 8.0` cm/SD):
```bash
bgmr rank \
  --input <USER_VARIANT_FILE> \
  --results <OUT_DIR>/bgmr_gene_results.tsv \
  --benchmark <BENCHMARK_GENE> \
  --unit-scale <SD_TO_PHYSICAL_UNIT> \
  --out <RANK_OUT_DIR> \
  --plot
```
Summarize singleton pLoF ratios, pooled pLoF ratios, `AM >= 0.85` ratios, and individual rare variants exceeding the benchmark gene.
