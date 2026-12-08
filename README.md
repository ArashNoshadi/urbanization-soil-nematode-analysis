# Urbanization and Soil Nematode Community Analysis

**Analysis code repository for:** *Urbanization acts as an environmental filter reshaping soil nematode traits, functional diversity, and food-web structure*

This repository is intended to provide the R and Python workflows used to analyse soil nematode communities along an urbanization gradient in Aligarh, Uttar Pradesh, India. The workflow covers community abundance and composition, trophic and colonizer–persister (c–p) structure, taxonomic and functional diversity, nematode-based ecological indices, soil-health assessment, multivariate community analyses, and the Nematode Anthropogenic Stress Index (NASI).

> **Repository status:** This README defines the project scope and a reproducible folder structure. Add the final analysis scripts, input-data templates, package lockfiles, and any shareable datasets before describing the repository as a fully executable reproduction package. The manuscript alone does not provide the raw data or every computational parameter required to reconstruct all indices exactly.

---

## Study overview

The study investigates how urbanization structures belowground nematode communities and soil food-web properties across four habitat categories in Aligarh, India:

1. **Natural** – sites with minimal human disturbance.
2. **Peri-urban** – mixed agricultural and urban land use.
3. **Residential** – moderately urbanized sites with fragmented green spaces.
4. **Urban Core** – highly developed sites dominated by buildings, roads, and other impervious surfaces.

Two independent transects were established within each habitat category. Soil was collected from the upper 0–10 cm layer. Five subsamples were combined into a composite sample at each sampling location. Nematodes were extracted from 100 g of fresh soil, identified to the lowest possible taxonomic level, and classified by feeding habit and colonizer–persister strategy.

Urbanization was characterized using vegetation cover, impervious surface cover, and the Normalized Difference Vegetation Index (NDVI). The measured soil and environmental variables described in the manuscript include soil moisture, pH, bulk density, soil temperature, soil organic carbon, and total nitrogen.

## Research objectives

The analysis addresses four main questions:

- Does increasing urbanization change nematode abundance, taxonomic diversity, and community composition?
- Does urbanization alter trophic structure, functional guilds, and c–p life-history composition?
- How do functional diversity and nematode-based ecological indices respond across the urbanization gradient?
- How are nematode communities and ecological indices associated with vegetation cover, NDVI, impervious surface cover, and soil properties?

## Analytical workflow

The analyses documented in the manuscript are grouped into the following modules.

### 1. Data preparation and community summaries

- Import and validate sample metadata, environmental variables, genus-level abundance data, and nematode trait assignments.
- Harmonize sample identifiers and habitat labels across input tables.
- Summarize total nematode abundance and relative abundance by taxonomic, trophic, family, and c–p groups.
- Retain the sample-to-transect and sample-to-urbanization metadata for all downstream analyses.

### 2. Trophic groups, c–p classes, and functional guilds

Nematodes are assigned to the feeding groups described in the manuscript: bacterivores, fungivores, plant parasites, omnivores, and predators. Taxa are also assigned to colonizer–persister classes (cp1–cp5). Feeding-habit and c–p assignments are combined to derive functional guilds.

### 3. Taxonomic and functional diversity

Taxonomic diversity metrics:

- Species/taxon richness
- Shannon diversity
- Pielou's evenness

Functional diversity metrics:

- Functional Richness (FRic)
- Functional Evenness (FEve)
- Functional Divergence (FDiv)
- Rao's quadratic entropy (RaoQ)

The taxonomic resolution, trait matrix, trait coding, distance measure, and any standardization used for functional diversity must be documented in the final scripts and input metadata. These implementation details are not fully specified in the manuscript text.

### 4. Nematode-based ecological indices

The manuscript describes calculation of the following indices:

- Maturity Index (MI)
- Plant-Parasitic Index (PPI)
- Enrichment Index (EI)
- Structure Index (SI)
- Basal Index (BI)
- Trophic Diversity Index (TDI)
- Community-weighted mean of c–p values (CWMcp), used in the NASI workflow

Index calculations should follow the cited nematode ecological frameworks and the exact taxon-to-feeding-group and taxon-to-c–p assignments used in the study. The final repository should include the relevant trait lookup tables and explicitly document any index-specific exclusions or weighting rules.

### 5. Nematode Soil Health index (NSH)

The Nematode Soil Health (NSH) index is described as a composite score based on six components: MI, PPI, EI, SI, BI, and total nematode abundance. Each component receives a score from 1 to 5. The six scores are summed (raw range: 6–30) and normalized to a 1–5 scale.

**Important:** The manuscript does not provide the complete numerical class boundaries or direction-specific scoring table for every component. The repository must include the actual scoring thresholds used in the analysis (for example, in `metadata/NSH_scoring_rules.csv`). Do not infer or invent these thresholds from the reported NSH results.

### 6. Nematode Anthropogenic Stress Index (NASI)

NASI is described as a PCA-derived composite index based on five directionally aligned biological indicators:

- MI – inverted before integration
- SI – inverted before integration
- RaoQ – inverted before integration
- CWMcp – inverted before integration
- BI – retained in its original direction

PCA is applied to the aligned indicators, and the first principal component (PC1) is used as the latent biological gradient. The PC1-based score is then rescaled to 0–100, with higher NASI values representing greater urban-induced stress.

The manuscript also describes a separate Random Forest regression analysis to structurally validate the biological gradient against impervious surface cover (`Imperv`). The model includes the biological indicators and NDVI as predictors, and permutation feature importance is used to assess the contribution of the predictors. Model performance/stability is assessed using adaptive five-fold cross-validation, out-of-bag (OOB) R², and leave-one-out (LOO) cross-validation.

**Interpretation note:** NASI construction (PCA/PC1 and rescaling) and Random Forest validation/feature-importance analysis are separate analytical steps in the Methods. The Random Forest should not be described as directly calculating the PCA-based NASI unless the final analysis code implements a different, explicitly documented procedure. PCA sign orientation and the precise 0–100 rescaling formula should be stated in the code because they are not fully specified in the manuscript text.

### 7. Univariate statistics

The statistical workflow described in the manuscript includes:

- Shapiro–Wilk tests on model residuals to assess normality.
- Residual diagnostics to assess homogeneity of variance.
- Two-way ANOVA with Urbanization, Transect, and their interaction as fixed factors.
- Partial eta-squared (ηp²) as the ANOVA effect-size measure.
- Duncan's Multiple Range Test for comparisons among urbanization categories (P < 0.05).
- Pairwise independent-samples t-tests for transect comparisons, with Holm-adjusted P-values.
- Descriptive summaries reported as mean ± standard error (SE).

### 8. Correlation analysis

Pairwise Pearson correlation coefficients (r) and corresponding P-values are calculated among ecological indices and environmental variables. The manuscript specifies that the correlation matrix is generated in Python using **SciPy** and **Matplotlib**, with a dual-panel presentation, color-scaled ellipses, and significance annotations (`***`, `**`, `*`, and `ns`).

### 9. Community composition and constrained ordination

Genus-level abundance data are used to calculate Bray–Curtis dissimilarities. The multivariate workflow includes:

- Principal Coordinates Analysis (PCoA).
- Non-metric Multidimensional Scaling (NMDS) using `vegan::metaMDS()` with `k = 3` and `trymax = 50`; the first two axes are displayed and 95% confidence ellipses are added using `ordiellipse()`.
- PERMANOVA using `vegan::adonis2()` with 999 permutations to test differences among urbanization categories.
- PERMDISP using `vegan::betadisper()` to assess homogeneity of multivariate dispersion.
- Canonical Correspondence Analysis (CCA) to relate nematode genera to environmental variables, with permutation tests (999 permutations) for constrained axes and environmental predictors.

The manuscript reports Wisconsin transformation for the NMDS visualization. The exact transformation and distance settings should be preserved in the executable script and recorded in its output.

### 10. Figures and tables

The repository is intended to generate the figures and supporting tables associated with the manuscript, including:

- Total nematode abundance across the four habitat categories.
- Correlation matrix of environmental variables and ecological indices.
- Family-level and c–p community composition.
- Taxonomic diversity metrics.
- Functional diversity metrics.
- Nematode-based ecological indices.
- PCoA and NMDS ordinations.
- NSH and NASI comparisons across the urbanization gradient.
- Supporting CCA and diagnostic outputs, where applicable.

---

## Recommended repository structure

The following is a recommended layout. File names can be adjusted to match the final scripts, but the order should remain explicit and reproducible.

```text
urbanization-soil-nematode-analysis/
├── README.md
├── LICENSE
├── .gitignore
├── renv.lock                       # R package versions, once generated
├── requirements.txt                # Python dependencies, once generated
├── data/
│   ├── raw/                        # Original data; do not commit restricted data
│   ├── processed/                  # Cleaned analysis-ready tables
│   └── example/                    # Optional synthetic/example data
├── metadata/
│   ├── data_dictionary.csv
│   ├── taxon_traits.csv            # Feeding group, c–p value, guild, family
│   ├── functional_traits.csv       # Trait matrix used for functional diversity
│   └── NSH_scoring_rules.csv       # Exact scoring thresholds used for NSH
├── R/
│   ├── 01_validate_and_prepare_data.R
│   ├── 02_abundance_and_community_structure.R
│   ├── 03_taxonomic_diversity.R
│   ├── 04_functional_diversity.R
│   ├── 05_nematode_ecological_indices.R
│   ├── 06_NSH_index.R
│   ├── 07_NASI_PCA_and_RF_validation.R
│   ├── 08_univariate_statistics.R
│   ├── 09_ordination_PERMANOVA_CCA.R
│   ├── 10_generate_figures_and_tables.R
│   └── run_all.R
├── python/
│   └── correlation_matrix.py
├── outputs/
│   ├── tables/
│   ├── figures/
│   ├── model_diagnostics/
│   └── ordination/
└── docs/
    ├── data_dictionary.md
    └── analysis_decisions.md
```

## Input data

No raw dataset is embedded in the manuscript file used to prepare this documentation. The following table formats are recommended for the repository. Adapt the names to the actual study spreadsheets and document all transformations.

| File | Recommended contents | Essential fields |
|---|---|---|
| `sample_metadata.csv` | One row per sampling unit | `SampleID`, `Urbanization`, `Transect` |
| `genus_abundance.csv` | Nematode abundance by sample and genus; long format is recommended | `SampleID`, `Genus`, `Abundance` |
| `environmental_data.csv` | Environmental and urbanization measurements | `SampleID`, `Veg`, `Imperv`, `NDVI`, `SoilMoisture`, `pH`, `BulkDensity`, `SoilTemperature`, `SOC`, `TN` |
| `taxon_traits.csv` | Taxonomic and ecological assignments | `Genus` or taxon ID, `Family`, `FeedingGroup`, `cp_value`, `FunctionalGuild` |
| `functional_traits.csv` | Trait matrix used for functional diversity | Taxon ID plus the exact trait columns used in the analysis |
| `NSH_scoring_rules.csv` | Scoring direction and class boundaries for NSH components | Index name, score, lower/upper boundary, direction |

Use one stable `SampleID` across every table. `Urbanization` should use the same four labels throughout: `Natural`, `Peri-urban`, `Residential`, and `Urban Core`. `Transect` labels should also be consistent. Missing values, zero abundance, and taxa that lack trait assignments must be handled explicitly rather than silently converted or removed.

## Software and packages

The manuscript specifies:

- **R 4.4** for the main statistical analyses and most figures.
- **vegan** for Bray–Curtis community analysis, NMDS, PERMANOVA, PERMDISP, and related ordination functions.
- **ggplot2** for R visualizations.
- **Python** for the correlation matrix, using **SciPy** and **Matplotlib**.

The complete package list and exact package versions should be recorded from the final scripts. Once the scripts are finalized, create an `renv.lock` file for R and a pinned `requirements.txt` for Python so that the computational environment can be reconstructed.

## Running the analyses

After the scripts and input files have been added, the recommended execution order is:

1. Place the approved input tables in `data/raw/` and complete the data dictionary.
2. Add the taxonomic, feeding-group, c–p, functional-trait, and NSH scoring lookup tables to `metadata/`.
3. Configure file paths and analysis options in the configuration section of the scripts (avoid hard-coded personal computer paths).
4. Run `R/01_validate_and_prepare_data.R` and inspect the validation report.
5. Run the R modules in numerical order, followed by `python/correlation_matrix.py` for the correlation figure.
6. Run `R/run_all.R` only after it has been configured to call the finalized modules in the correct order.
7. Review model diagnostics, permutation-test outputs, and generated figures before using the results in a manuscript.

Example commands (once the corresponding files are present):

```bash
Rscript R/01_validate_and_prepare_data.R
Rscript R/run_all.R
python python/correlation_matrix.py
```

Do not run the example commands until the script files and their input paths have been added to the repository.

## Reproducibility and quality control

To make the analysis auditable:

- Preserve the original raw data and write cleaned data to a separate directory.
- Never overwrite source data during preprocessing.
- Record exclusions, missing-data handling, taxonomic harmonization, and trait assignments.
- Set and document random seeds for NMDS, permutation tests, and machine-learning validation wherever applicable. The manuscript specifies the number of permutations and NMDS `trymax`, but does not state all random seeds.
- Save model diagnostics and validation metrics as machine-readable tables.
- Record the PCA centering/scaling choices, PC1 sign convention, and the exact 0–100 NASI transformation.
- Keep the PCA-based NASI calculation separate from the Random Forest validation workflow.
- Save package versions and session information with each full analysis run.
- Generate figures from analysis outputs rather than manually edited values.

## Details that must be confirmed before claiming exact reproduction

Several implementation details are not fully specified in the manuscript text and therefore must be recovered from the original analysis scripts, spreadsheets, or authors' records before the repository can guarantee exact numerical reproduction:

1. The complete sample-level dataset and the precise number of sampling units.
2. The complete nematode taxon list and the feeding-group, c–p, and functional-guild lookup tables.
3. The trait matrix and trait-distance/standardization settings used for FRic, FEve, FDiv, and RaoQ.
4. The exact formula and parameterization used for TDI and CWMcp.
5. The six-component NSH scoring thresholds, score direction, and normalization formula.
6. The PCA centering/scaling settings, PC1 sign convention, and exact 0–100 NASI rescaling formula.
7. Random Forest settings (including the number of trees, candidate predictors, tuning choices, and exact adaptive five-fold/LOO implementation).
8. Random seeds and the exact model formulas and contrasts used for all tests.
9. The complete Python and R package versions.

These details should be supplied in code or supplementary metadata rather than inferred from the reported results.

## Reported reference values

The following values are transcribed from the manuscript and may be used as high-level checks after the original input data and analysis settings are added. They are not substitutes for raw data or validation of the implementation.

- NASI mean values: Natural = 25.17; Peri-urban = 24.74; Residential = 36.58; Urban Core = 68.90.
- NSH values: Natural = 4.12; Peri-urban = 4.04; Residential = 3.90; Urban Core = 3.75.
- Random Forest OOB R² reported for NASI structural validation: 0.64.
- Reported permutation importance: RaoQ = 41.52%; CWMcp = 20.58%; MI = 14.96%; SI = 11.52%; BI = 11.42%.
- Reported external associations: NASI vs. impervious surface cover, Pearson r = 0.60; NASI vs. NDVI, Pearson r = −0.55.

Small differences can arise from software versions, random seeds, data cleaning, and model settings. Any discrepancy should be investigated and documented rather than adjusted manually to match these values.

## Citation

If you use the code or methods in this repository, cite the associated study using the final bibliographic information when it becomes available:

Afzal, S., Noshadi, A., Ghanem, M. F. S. A., Ahmad, W., & Ashraf, S. *Urbanization acts as an environmental filter reshaping soil nematode traits, functional diversity, and food-web structure*. [Add journal, year, volume, pages, and DOI when finalized.]

Please also cite the original methodological sources for nematode indices, functional diversity metrics, and statistical methods as appropriate.

## Data availability

Add a clear data-availability statement before public release. Only upload raw or processed data when all relevant data owners and co-authors have approved public sharing. If data cannot be shared, provide a contact or access procedure and retain a documented example dataset where possible.

## License

A license has not been specified in the manuscript. Add a `LICENSE` file only after the repository owner and co-authors have agreed on the license and confirmed the right to distribute the code. Data and manuscript text may require separate terms from the software code.

## Acknowledgment

This repository documents computational analyses associated with a study of soil nematode communities across an urbanization gradient in Aligarh, India.
