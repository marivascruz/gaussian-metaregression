---
name: bgmr-run
description: Run Exact Closed-Form Bayesian Gaussian Meta-Regression (bgmr) end-to-end on single-variant quantitative-trait WES/WGS summary statistics (TSV, CSV, BGZ, or Parquet), including schema inspection, strict protein-altering coding QC, optional within-gene LD pruning, cohort MAD variance calibration, exact analytical conjugate Gaussian Bayesian Model Averaging across M1-M7, optional effect-size benchmarking against a reference gene (e.g., ACAN, PCSK9, MC4R), and discovery reporting. Use whenever the user wants to analyze quantitative rare-variant sequencing summary statistics with the Rivas Lab Bayesian Gaussian meta-regression framework.
---

# `bgmr-run`: End-to-End Exact Bayesian Gaussian Meta-Regression

Run the Rivas Lab **Exact Closed-Form Bayesian Gaussian Meta-Regression (`bgmr`)** pipeline on quantitative-trait single-variant rare-coding summary statistics (such as REGENIE, SAIGE, BOLT-LMM, or RGC-ME outputs).

## Scientific Guardrails (Always Enforce)
1. **Strict $`\log_{10}\mathrm{BF}`$ notation:** Always report evidence explicitly as **`log10 Bayes factor`** (`log10_BF_joint`, `log10_BF_intercept`, `log10_BF_beta_M1_LoF_only`, `log10_BF_beta_M2_AM_only`, `log10_BF_beta_M3_Constraint_only`) — never bare "Bayes factor" for base-10 log values. (`log10_BF >= 2.0` = raw `BF >= 100`; `>= 3.0` = `1,000`; `>= 4.0` = `10,000`.)
2. **Exact closed-form conjugacy:** `bgmr` evaluates the exact analytical Gaussian marginal likelihood with zero Laplace error and exact block-diagonal orthogonality between baseline intercept (`alpha`) and functional slopes (`pLoF`, `AlphaMissense`, `Constraint`).
3. **Strict germline protein-altering coding universe:** Exclude 100% of `synonymous_variant`, intronic `splice_region_variant`, UTR, and intergenic annotations (`strict_coding_only=True`), and audit somatic hypermutation paralogs (`IGLL5`) separately.
4. **Bidirectional interpretation:** Quantitative traits exhibit both `Increasing (+)` (e.g., tall-stature growth brakes like `GDF11`, `SOCS2`, `SMAD3`, `CDKN1B`) and `Decreasing (-)` (e.g., `ACAN`, `IHH`, `HP1BP3`, `H1-10`) genes. Always report trait direction clearly.

## Step-by-Step Execution

### Step 1: Verify `bgmr` Installation
```bash
bgmr --version
```
If not installed:
```bash
pip install -e ".[all]"
# Or remotely:
pip install "bgmr[all] @ git+https://github.com/marivascruz/gaussian-metaregression.git"
```
Optional 3-second sanity benchmark:
```bash
bgmr demo --out ./bgmr_demo_out --plot
```

### Step 2: Inspect Input Schema & Annotation Coverage
```bash
bgmr inspect --input <USER_FILE> --nrows 50000
```
Minimum required columns (auto-detected across REGENIE/RGC/UKB/Broad/Hail/SAIGE aliases or mapped via `--col-map`):
- `gene_name` / `SYMBOL` (or `gene_id` / `ENSEMBL`)
- `effect` (`BETA`, `Effect`, `beta`) and `se` (`SE`, `stderr`)

Recommended columns:
- `consequence`, `aaf` (`AF`, `A1FREQ`), `mac`, `pval`, `am_pathogenicity`, `prob_0`, `protein_variant`, `group`

### Step 3: Run Exact Closed-Form Bayesian Gaussian BMA (`bgmr run`)
```bash
bgmr run \
  --input <USER_FILE> \
  --out <OUT_DIR> \
  --max-af 0.001 \
  --min-variants 25 \
  --prior-scales 0.25,0.50,1.00 \
  --workers 4 \
  --plot
```
If the user names a clinical benchmark gene (e.g., `ACAN` for height with `--unit-scale 8.0`, `PCSK9` for LDL, `MC4R` for BMI), append:
```bash
  --benchmark-gene ACAN --unit-scale 8.0
```
If an external within-gene LD edge list is provided (`var1`, `var2`, `r`), append `--ld-pairs <LD_FILE> --r-thresh 0.05`.

### Step 4: Validate Calibration & Present Results
```bash
bgmr validate --results <OUT_DIR>/bgmr_gene_results.tsv
```
Report concisely:
1. **QC & Calibration:** Curated variants & genes, `lam_meta`, `mu_meta`, `tau0_null_sd`, `median_log10_BF_joint` (should be `< 0`), and giant-gene audit (`n_variants >= 1,500`).
2. **Top Bidirectional Discoveries (`log10_BF_joint >= 2.0`):** Table with `gene_name`, `n_variants`, `n_pLoF`, `log10_BF_joint`, four atomic axes, `primary_driver`, `trait_direction`, and `overdisp_triggered`.
3. **Next Steps:** Recommend `/bgmr-audit` to inspect variant-level dose-response gradients or benchmark rankings, and `/bgmr-validate` for ultra-rare `AAF <= 1e-4` and tighter prior sensitivity checks.
