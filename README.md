# NASI v3 — Nematode Anthropogenic Stress Index

A reference-condition, auditable and sensitivity-tested composite index that converts nematode community indicators into a 0–100 **anthropogenic stress score** (higher = greater hypothesised stress), with uncertainty estimates, validation statistics and linear gauge charts.

> **Status:** provisional / exploratory research code. NASI is not a validated universal standard. Read the [Limitations](#limitations) before interpreting results.

---

## Table of contents

- [Key features](#key-features)
- [How the index works](#how-the-index-works)
- [Installation](#installation)
- [Quick start](#quick-start)
- [Input data](#input-data)
- [Command-line options](#command-line-options)
- [Outputs](#outputs)
- [Applying a saved calibration to new data](#applying-a-saved-calibration-to-new-data)
- [Interpreting the results](#interpreting-the-results)
- [Testing](#testing)
- [Limitations](#limitations)
- [Citation](#citation)
- [License](#license)

---

## Key features

- **Reference-condition scoring.** Each indicator is scored relative to reference sites (default: `Urbanization == Natural`) instead of the whole dataset. Reference samples are scored leave-one-out.
- **Three scoring methods:** `reference_z` (default), `percentile`, `bounded`.
- **Two index versions:**
  - `NASI_Core`: maturity (MI 2–5) + food-web structure (SI).
  - `NASI_Extended`: Core + functional domain (FDiv or RaoQ) + optional extra domains.
- **Five stress classes** (reference-like → severe) with bootstrap class confidence.
- **Uncertainty:** stratified reference bootstrap and leave-one-transect-out (LOTO) rank stability.
- **Sensitivity analysis:** alternative scoring methods, reference definitions, maturity indicators, domain weights, functional-indicator direction, drop-one-domain.
- **Validation statistics:** Kruskal–Wallis, Jonckheere–Terpstra trend, pairwise Mann–Whitney with Cliff's δ, AUC/ROC, Spearman with Imperv/NDVI (bootstrap CI, partial ρ given transect, within-transect permutation tests), Moran's I.
- **Data audits:** range checks, outliers, `SI + BI = 100` check, compositional-data checks, redundancy, saturation, direction consistency, automatic flags.
- **Linear gauge charts** by group, for all samples (with bootstrap intervals) and, optionally, per sample.
- **Reproducibility:** fixed seeds, input SHA-256, versioned calibration JSON, JSON config, `--demo` data, `--selftest`.

## How the index works

1. **Align direction** of each indicator a priori so that higher = more stress  
   (MI 2–5: −1, SI: −1, FDiv: +1 by default; FDiv/RaoQ direction is a *hypothesis*).
2. **Score against the reference sites** (0–100):
   - `reference_z`: `S = 100 · Φ(z / c)`, where `z = (a − median_ref) / σ_ref`,  
     `σ_ref = max(1.4826·MAD, 0.5·SD)` and `c` = `--z-scale` (default 2).  
     50 = median reference site; ≈69/84/93 = 1/2/3 reference scale units above it.
   - `percentile`: empirical percentile in the reference distribution (clipped to 0–100).
   - `bounded`: min–max on theoretical bounds (e.g. MI 2–5: 2–5, SI: 0–100); no reference needed.
3. **Aggregate** domain scores with equal weights (one indicator per domain).
4. **Classify** with default breaks (`reference_z`): 50 / 70 / 85 / 95 → *Reference-like, Low, Moderate, High, Severe*.
5. **Quantify uncertainty and test** (bootstrap, LOTO, sensitivity, validation statistics).

Imperv, NDVI, soil properties and NSH scores are **never** used to choose indicators, directions or weights. `Urbanization` is used only to define the reference sites and for post-construction evaluation.

## Installation

Python ≥ 3.9.

```bash
git clone https://github.com/<your-user>/<your-repo>.git
cd <your-repo>
pip install pandas numpy scipy matplotlib openpyxl
```

## Quick start

```bash
# Run on your data
python NASI_v3.py --input data.xlsx --output NASI_output

# Try the pipeline on synthetic demonstration data
python NASI_v3.py --demo --output NASI_demo --sample-gauges

# Use coordinates for spatial autocorrelation (Moran's I)
python NASI_v3.py --input data.xlsx --output NASI_output --x-column lon --y-column lat

# Use RaoQ instead of FDiv, add an extra domain
python NASI_v3.py --input data.xlsx --output out \
  --functional-indicator RaoQ --functional-direction 1 --extra-domain EI:1
```

## Input data

An Excel (`.xlsx`) or CSV file with one row per sample. Column names are matched case- and punctuation-insensitively.

| Column | Required | Notes |
|---|---|---|
| `MI 2_5` (or `MI`) | yes | Maturity indicator. Use one, never both in the same index. |
| `SI` | yes | Structure Index. |
| `FDiv` / `RaoQ` | for Extended | Functional indicator. |
| `Urbanization` | recommended | Natural, Peri urban, Residential, Urban Core. Defines reference sites. |
| `Transect` | recommended | Used to stratify bootstrap, LOTO and permutation tests. |
| `Imperv`, `NDVI` | optional | Post-construction checks only. |
| `BI`, `EI`, `CI`, `CWM_cp`, `NCR`, `PB`…`PP`, … | optional | Audits and sensitivity scenarios. |
| coordinates | optional | `--x-column`, `--y-column` for Moran's I. |

> **Check your formulas.** If `SI + BI = 100` exactly, BI is a mathematical complement of SI and must not be used as an independent indicator. NASI v3 flags this automatically.

## Command-line options

| Option | Default | Description |
|---|---|---|
| `--input`, `--output` | — | Input file and output folder. |
| `--sheet` | `0` | Excel sheet name or index. |
| `--id-column` | none | Sample ID column (otherwise row IDs are used). |
| `--mi-column` | `MI 2_5` | `MI 2_5` or `MI`. |
| `--functional-indicator` | `FDiv` | `FDiv`, `RaoQ` or `none`. |
| `--functional-direction` | `1` | A-priori direction (+1/−1) of the functional indicator. |
| `--extra-domain` | — | `COLUMN:+1` or `COLUMN:-1`; repeatable. Direction is a hypothesis. |
| `--method` | `reference_z` | `reference_z`, `percentile` or `bounded`. |
| `--z-scale` | `2.0` | `reference_z` only. |
| `--reference-column` | `Urbanization` | Column defining reference sites. |
| `--reference-values` | `Natural` | Comma-separated reference values. |
| `--min-reference-n` | `6` | Falls back to all samples (with a flag) if fewer reference rows. |
| `--core-weights` | `0.5,0.5` | Maturity, Structure weights. |
| `--bounds` | built-in | JSON overriding raw-indicator bounds, e.g. `'{"SI":[0,100]}'`. |
| `--class-breaks` | by method | Four increasing breaks on the 0–100 scale. |
| `--bootstrap` | `1000` | Reference-bootstrap replicates (0 disables). |
| `--permutations` | `4999` | Permutations for trend, within-transect and Moran tests. |
| `--contrast-low`, `--contrast-high` | `Natural`, `Urban Core` | Groups for AUC/ROC. |
| `--x-column`, `--y-column` | none | Coordinates for Moran's I. |
| `--calibration-in` | none | Apply a saved calibration JSON. |
| `--formats` | `png,pdf` | Figure formats (`png,pdf,svg`). |
| `--dpi` | `300` | Figure resolution. |
| `--sample-gauges` | off | One gauge PNG per sample. |
| `--config` | none | JSON file with any option. |
| `--seed` | `20261208` | Random seed. |
| `--demo`, `--selftest`, `--verbose` | — | Demo data, built-in tests, debug logging. |

## Outputs

```
<output>/
├── NASI_v3_Complete_Analysis.xlsx   # all tables as sheets (25+)
├── NASI_v3_Report.txt               # audit/results report with automatic flags
├── NASI_v3_calibration.json         # frozen, versioned calibration
├── NASI_v3_run_metadata.json        # input hash, versions, flags
├── NASI_v3_config_used.json         # all options used
├── Tables_CSV/                      # one CSV per table
├── Figures/                         # figures (png/pdf)
└── Gauges/                          # per-sample gauges (with --sample-gauges)
```

Main figures:

| File | Content |
|---|---|
| `01_NASI_by_urbanization` | Box plots with samples (marker = transect) |
| `02_Candidate_indicator_correlations` | Spearman heatmap |
| `03_Domain_scores_by_urbanization` | Domain scores per group |
| `04_Sensitivity_scenarios` | Scenario distributions and rank agreement |
| `05_*_linear_gauge_by_group` | **Linear gauge** by group (median, IQR, samples) |
| `06_*_linear_gauge_samples_pageN` | **Linear gauge** for all samples with bootstrap interval |
| `07_*_vs_environment` | NASI vs Imperv / NDVI |
| `08_ROC_curves` | ROC for the selected contrasts |
| `09_*_ranked_caterpillar` | Ranked samples with intervals and class bands |
| `10_*_class_composition` | Class composition per group |
| `11_Domain_plane` | Maturity vs structure domain scores |
| `12_AUC_NASI_vs_single_indicators` | Discrimination compared with single indicators |

Key sheets: `NASI_scores`, `Group_tests`, `Pairwise_tests`, `AUC_contrasts`, `AUC_vs_indicators`, `Env_associations`, `Direction_audit`, `Sensitivity_summary`, `Bootstrap_summary`, `LOTO_summary`, `Saturation`, `Domain_correlation`, `Formula_audit`, `Calibration_parameters`.

## Applying a saved calibration to new data

```bash
python NASI_v3.py --input new_samples.xlsx --output NASI_new \
  --calibration-in NASI_output/NASI_v3_calibration.json
```

The saved specification (indicators, directions, weights, method, class breaks) is used as-is. Bootstrap, LOTO and sensitivity analyses are skipped because the calibration is frozen. Scores from different datasets are comparable only under the same calibration file.

## Interpreting the results

- Scores are **relative to the reference sites**, not absolute soil-health thresholds. Class breaks are provisional conventions.
- Read the **flags** at the end of the console output and in the report (e.g. `SI + BI = 100`, weak AUC, saturation, spatial autocorrelation, unstable bootstrap).
- Bootstrap intervals describe uncertainty of the **reference parameters**, not prediction intervals for new sites.
- Environmental correlations are **same-sample consistency checks**, not independent validation.
- When AUC confidence intervals include 0.5, discrimination is not statistically supported; report this honestly rather than changing indicator directions.

## Testing

```bash
python NASI_v3.py --selftest
```

Runs unit checks of scoring, AUC, BH correction, the trend test and classification, plus an end-to-end demo run, including a check that a frozen calibration reproduces the scores of non-reference samples.

## Limitations

- Small samples (e.g. n = 32, 8 reference sites, 2 transects) make reference parameters and all inference uncertain; a random-effects model is not reliable with two transects.
- FDiv, RaoQ and any extra-domain directions are study-specific hypotheses.
- Raw taxon-level abundances and c-p/feeding-guild assignments are needed to recompute MI, SI, BI, EI and CI independently.
- Urbanization co-varies with moisture, temperature, vegetation and substrate; the index cannot establish causation.
- External validation in independent sites or cities is still required.

## Citation

If you use this code, please cite the repository and the associated paper:

```
<Author(s)>. <Year>. NASI v3: a reference-condition Nematode Anthropogenic Stress Index. GitHub repository. https://github.com/<your-user>/<your-repo>
```

## License

Add a license of your choice (e.g. MIT) in a `LICENSE` file.
