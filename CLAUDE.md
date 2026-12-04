# CLAUDE.md — Exact Bayesian Gaussian Meta-Regression (`bgmr`)

This repository provides **`bgmr`**, a pip-installable Python library, CLI, and Claude Code Skills plugin implementing the Rivas Lab **Exact Closed-Form Bayesian Gaussian Meta-Regression** framework for quantitative-trait rare-variant WES/WGS summary statistics.

*(For binary case-control traits with sparse counts, use the companion package [`bbmr`](https://github.com/marivascruz/betabinom-metaregression).)*

## Quick Commands
- Install editable with plotting & test dependencies:
  ```bash
  pip install -e ".[all]"
  ```
- Run unit & statistical exactness tests:
  ```bash
  pytest
  ```
- Run the 3-second synthetic quantitative exome benchmark (N = 500k, 10 giant null genes, 1 overdispersed artifact, 5 planted bidirectional signals + ACAN-like benchmark dilution):
  ```bash
  bgmr demo --out ./bgmr_demo_out --plot
  ```
- Run on quantitative single-variant summary statistics:
  ```bash
  bgmr inspect --input variants.tsv.gz
  bgmr run --input variants.tsv.gz --out ./bgmr_out --workers 4 --plot
  bgmr validate --results ./bgmr_out/bgmr_gene_results.tsv
  bgmr audit --input variants.tsv.gz --gene <GENE> --out ./bgmr_out/audit --plot
  bgmr rank --input variants.tsv.gz --results ./bgmr_out/bgmr_gene_results.tsv --benchmark <REF_GENE> --out ./bgmr_out/rank --plot
  ```

## Bundled Claude Skills
- `bgmr-run` (`skills/bgmr-run/SKILL.md`): End-to-end schema check, germline coding QC, optional LD pruning, calibration, and exact conjugate Gaussian BMA.
- `bgmr-audit` (`skills/bgmr-audit/SKILL.md`): Variant-level dose-response auditing and multi-scale effect-size benchmarking against any reference gene (e.g., `ACAN`, `PCSK9`).
- `bgmr-validate` (`skills/bgmr-validate/SKILL.md`): Exome-wide null calibration, giant-gene length invariance, and ultra-rare / tight-prior sensitivity checks.

## Non-Negotiable Scientific Conventions
1. **Strictly report `log10 Bayes factor` (`log10_BF_*`):** Never call a base-10 log Bayes factor a bare "Bayes factor".
2. **Exact closed-form conjugacy:** Zero Laplace approximation error; precision-weighted within-gene centering enforces exact orthogonality between intercept (`alpha`) and functional slopes (`M1`-`M3`).
3. **Exclude synonymous & intronic `splice_region_variant` rows** during primary coding discovery, and audit somatic hypermutation paralogs (`IGLL5`) separately.
4. **Always report bidirectional polarity** (`Increasing (+)` vs `Decreasing (-)`) and inspect calibration (`median_log10_BF_joint < 0`) before interpreting hits.
