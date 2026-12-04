---
name: bgmr-validate
description: Validate exome-wide statistical calibration, giant-gene length invariance, ultra-rare AAF <= 1e-4 stability, and prior-scale robustness of an Exact Bayesian Gaussian Meta-Regression (bgmr) run. Use before sharing quantitative rare-variant discovery tables or manuscripts.
---

# `bgmr-validate`: Exome-Wide Quantitative Calibration & Sensitivity Auditor

Use this skill to verify that a `bgmr` quantitative exome scan is tightly calibrated across all genes and invariant to coding length, allele-frequency threshold, and prior scale.

## Validation Checklist

### Step 1: Run Automated Calibration Audit
```bash
bgmr validate --results <OUT_DIR>/bgmr_gene_results.tsv
```
Verify the JSON checks:
- **`median_log10_BF_joint < 0.0`** (typically `-0.45` to `-1.10`).
- **`p95_log10_BF_joint < 0.50`**.
- **Giant coding-gene negative controls (`n_variants >= 1,500`):** Confirm classic neutral giant genes (`MUC16`, `SYNE1`, `SYNE2`, `NEB`, `DST`, `DNAH11`, `USH2A`, `RYR1`, `RYR2`, `PCLO`, `DNAH5`) remain below `log10_BF_joint = 2.0` (ideally `< 0.0`). Note that genuine trait-associated giant structural genes (e.g., `HMCN1` or `TTN` in height) may legitimately rise above null; inspect them separately.
- **SHM/paralog audit:** Inspect `<OUT_DIR>/bgmr_excluded_shm_audit.tsv` (e.g., `IGLL5`).

### Step 2: Run Sensitivity Scans
1. **Ultra-rare restriction (`AAF <= 1e-4`):**
   ```bash
   bgmr run --input <USER_FILE> --out <OUT_DIR>_af1e4 --max-af 0.0001 --min-variants 25 --workers 4
   ```
2. **Tighter quantitative prior grid (`{0.10, 0.25, 0.50}` SD):**
   ```bash
   bgmr run --input <USER_FILE> --out <OUT_DIR>_S010_050 --prior-scales 0.10,0.25,0.50 --workers 4
   ```

### Step 3: Report Verdict
Summarize the `PASS`/`WARNING` status, calibration parameters (`lam_meta`, `mu_meta`, `tau0_null_sd`, `gene_level_lambda_gc`), giant-gene null behavior, and stability of top discoveries across primary, ultra-rare, and tight-prior runs.
