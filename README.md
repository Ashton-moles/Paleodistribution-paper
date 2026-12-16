# Did oxygen and temperature control marine life across the end-Permian mass extinction?

Species-distribution modelling and the **Metabolic Index** applied to ~73,000 fossil occurrences and Earth-system-model output (cGENIE), written in R.

![R](https://img.shields.io/badge/R-4.x-276DC3?logo=r&logoColor=white)
[![CI](https://github.com/Ashton-moles/Paleodistribution-paper/actions/workflows/ci.yml/badge.svg)](https://github.com/Ashton-moles/Paleodistribution-paper/actions/workflows/ci.yml)
![Python](https://img.shields.io/badge/Python-port%20%2B%20tests-3776AB?logo=python&logoColor=white)
![Methods](https://img.shields.io/badge/methods-MaxEnt%20%7C%20Metabolic%20Index-2a9d8f)
![Data](https://img.shields.io/badge/data-PBDB%20%2B%20cGENIE-e76f51)

![Variable importance, pre vs post extinction](Plots/importance_pre_vs_post.png)

## At a glance

| | |
|---|---|
| **Question** | Did dissolved oxygen and temperature constrain where marine ectotherms lived before and after the end-Permian mass extinction (EPME, ~252 Ma)? |
| **Data** | `72,961` cleaned marine fossil occurrences, `3,354` genera, `11` phyla (Paleobiology Database, Wordian to Anisian) paired with cGENIE ocean model output (O₂, temperature, pH, H₂S, SO₄, POC, salinity) |
| **Models** | `232` pre-extinction and `175` post-extinction per-genus MaxEnt models; `100` and `54` pass the quality filter (0.8 ≤ test AUC < 1) |
| **Model skill (kept models)** | mean test AUC `0.919` pre / `0.900` post; median test TSS `0.891` pre / `0.837` post (10-fold CV) |
| **Main result** | Temperature carries most of the predictive weight in pre-extinction niche models (median permutation importance `94.4%`) and far less afterwards (`9.2%`, Holm-adjusted Mann-Whitney p = `3.9e-08`). Temperature and O₂ are collinear in cGENIE, so this shows where the models *rely* on temperature, not that temperature alone caused the distributions |
| **Engineering** | Modular R pipeline with caching, R and Python unit tests, a Python port of the Metabolic Index validated against R on 96 reference cases (to 1e-9), CI, Makefile, Dockerfile |
| **Second approach** | Metabolic Index (Φ) from pO₂, temperature and phylum traits, as a physiological test independent of the statistical models |

All numbers above are recomputed on every push by continuous integration (badge above) using [`08_readme_summary.R`](R%20scripts/pipeline/08_readme_summary.R) from files committed in this repo ([`Results/`](Results)); rerun it to reproduce them in seconds.

## Key results

### 1. The fauna changed completely across the boundary
Brachiopod-dominated, sessile suspension-feeding faunas before the extinction give way to mollusc-dominated, more mobile faunas afterwards.

![Relative abundance by phylum, motility, vision, diet and life habit](Plots/line_plots_final.png)

### 2. The ocean the fauna lived in changed too
cGENIE output for the pre- and post-extinction worlds shows a warmer, lower-oxygen, lower-pH, more sulfidic ocean after the extinction.

![cGENIE environmental variables, pre vs post](Plots/final_comparison_env_maps.png)

### 3. What predicts distribution changed
Median permutation importance and tests (pre vs post, unpaired Mann-Whitney, Holm-adjusted across six variables):

| Variable | Median pre (%) | Median post (%) | Mean pre (%) | Mean post (%) | Holm p |
|---|---:|---:|---:|---:|---:|
| Temperature | 94.44 | 9.19 | 74.7 | 32.1 | 3.9e-08 |
| Dissolved O₂ | 0.00 | 0.00 | 17.8 | 8.5 | 0.019 |
| pH | 0.00 | 0.00 | 2.5 | 2.2 | 0.94 |
| Hydrogen sulfide | 0.00 | 0.00 | 0.1 | 10.1 | 0.0057 |
| Particulate organic carbon | 0.00 | 0.00 | 1.6 | 25.7 | 0.0012 |
| Sulfate | 0.00 | 1.87 | 3.2 | 19.6 | 0.019 |

Most medians are zero because many genera depend on one variable and the rest contribute nothing, so the means and the figure at the top show the spread better than the medians do. Full tables: [`Results/importance_summary.csv`](Results/importance_summary.csv) and [`Results/importance_tests.csv`](Results/importance_tests.csv).

### 4. Each genus depends on a different variable
Counting the single most important variable for each kept genus model: `80` of `100` pre-extinction models are led by temperature, against `20` of `54` post-extinction models, with particulate organic carbon (`15`), sulfate, hydrogen sulfide and oxygen (`6` each) making up much of the rest. (Counts from [`Results/dominant_variable_counts.csv`](Results/dominant_variable_counts.csv).)

![Dominant variable per genus](Plots/extra_dominant_variable.png)

The heatmap shows the same thing genus by genus: one dark cell per row.

![Per-genus importance heatmap](Plots/extra_importance_heatmap.png)

### 5. Where and how well the fossils are sampled
Occurrence maps on paleocoordinates, the paleolatitude distribution, and records per stage:

![Paleogeographic occurrence map](Plots/extra_paleo_map.png)

| | |
|---|---|
| ![Paleolatitude](Plots/extra_paleolatitude.png) | ![Sampling effort](Plots/extra_sampling_effort.png) |

### 6. Model skill diagnostics
Held-out AUC and TSS for all fitted genus models, and skill against the number of presence records per genus:

| | |
|---|---|
| ![Model skill](Plots/extra_model_skill.png) | ![AUC vs sample size](Plots/extra_auc_vs_sample_size.png) |

### 7. The result survives changing the quality filter
![Sensitivity analysis](Plots/extra_sensitivity.png)

### 8. Oxygen and temperature are collinear, so they were tested separately
Pearson |r| screening and dendrograms showed O₂ and temperature move together in cGENIE, so the models were repeated with each removed in turn (`Data/ENM_results_*_sans_*.csv`) rather than trusting a single model with both.

![Collinearity heatmaps](Statistics/Pre_and_post_extinction_collinearity_heatmaps.png)

## Method

```mermaid
flowchart LR
    A[PBDB occurrences] --> B[Clean, bin by stage<br/>dplyr / tidyr]
    B --> C[Paleorotate<br/>palaeoverse / PALEOMAP]
    D[cGENIE output<br/>O2, T, pH, H2S, SO4, POC] --> E[Extract environment<br/>at each occurrence<br/>terra / sf]
    C --> E
    E --> F[Collinearity screen<br/>virtualspecies]
    F --> G[Per-genus MaxEnt<br/>dismo, 10-fold CV]
    G --> H[Permutation importance<br/>Wilcoxon / Dunn tests]
    E --> I[Metabolic Index Φ<br/>pO2, T, phylum Ao and Eo]
    I --> J[NetCDF layers<br/>for Panoply]
    I --> K[Φ as predictor<br/>vs O2 and T]
```

The Metabolic Index (Deutsch et al.; Penn et al.) is

$$\Phi = A_{\circ} \frac{pO_2}{\exp\left[\frac{-E_{\circ}}{k_{\text{B}}}\left(\frac{1}{T} - \frac{1}{T_{\text{ref}}}\right)\right]}$$

with seawater pO₂ derived from O₂, potential temperature, salinity and a pressure correction. The unit chain (mol/kg to µmol/kg to µatm to matm to atm) is documented beside each conversion in the code, and a well-oxygenated surface should give a pO₂ near 200 matm.

## Repository map

| Path | Contents |
|---|---|
| [`R scripts/pipeline/`](R%20scripts/pipeline) | Modular pipeline: `00_setup` to `04_stats_niche` (data, models, plots, stats), `05_metabolic_index` (Φ and NetCDF export), `06_models_phi` and `07_phi_predictor_tests` (Φ as a predictor), `08_readme_summary` (numbers and headline figure), `09_extra_plots` (diagnostic and summary figures), `10_sensitivity` (robustness to the quality filter). See its own [README](R%20scripts/pipeline/README.md) for run order and caches |
| `R scripts/paleo_distribution_script.R`, `Metabolic index calculator.R` | The original single-file analysis scripts |
| `Data/` | Cleaned occurrences (`example_epme_cleaned_binned.RData`, `epme_data.csv`), model result tables (`ENM_results_*.csv`), Ao/Eo trait table |
| `python/` | Python port of the seawater pO₂ and Metabolic Index functions, with pytest tests that compare it to the R reference values in `tests/fixtures/golden_phi.csv` |
| `Makefile`, `Dockerfile`, `CHANGELOG.md`, `Data/README.md` | One-command reproduction, container, change history, data dictionary |
| `tests/testthat/` | Unit tests for the Metabolic Index functions: air-saturated water gives ~200 matm pO₂, linearity in O₂, and the Φ unit chain |
| `.github/workflows/ci.yml` | CI: runs the tests, `08`, `09` and `10` on every push |
| `Results/` | Summary tables produced by `08_readme_summary.R` |
| `Plots/`, `Statistics/`, `gifs/` | Figures, collinearity diagnostics and animated model outputs |
| `ENM_prediction_plots_*`, `response_curves_*` | Per-genus prediction maps and response curves |

## Reproduce

```r
# from the repository root
install.packages(c("dplyr", "tidyr", "ggplot2"))
make all                                           # tests + headline numbers + figures (needs R, Python, make)
# or step by step:
source("R scripts/pipeline/08_readme_summary.R")   # headline numbers + figure (seconds)
source("R scripts/pipeline/10_sensitivity.R")      # robustness to the quality filter
testthat::test_dir("tests/testthat")               # Metabolic Index unit tests
```

The full pipeline (`00`–`07`) additionally needs R packages `terra`, `sf`, `dismo`, `rJava` (with Java and `maxent.jar`), `virtualspecies`, `palaeoverse`, `PaleoClimR`, `AquaEnv` and `ncdf4`, plus the cGENIE output. Run order, caches and settings are in the [pipeline README](R%20scripts/pipeline/README.md). The Φ scripts expect the trait table at `Data/Ao_and_Eo.csv` (columns `phylum`, `Ao`, `Eo`); the committed copy is `Data/Ao and Eo.csv`.

## Skills demonstrated (with where to look)

| Skill | Evidence in this repo |
|---|---|
| Statistical judgement | Pre vs post tests with Holm correction and effect sizes (`08`); sensitivity of the result to the quality filter (`10`); collinearity screening; written limitations |
| Model evaluation | 10-fold CV, AUC/TSS; spatial-block CV and accessible-area background implemented in `07` (not yet run on the real data); sample-size diagnostic (`Plots/extra_auc_vs_sample_size.png`) |
| Scientific data handling | 73k messy PBDB records cleaned and deduplicated; NetCDF export with CF-style dimensions (`05`); geospatial extraction with `terra`/`sf` |
| Implementing published methods | Metabolic Index and seawater solubility equations with documented unit chain, in R and Python |
| Cross-language validation | Python port tested against R output on 96 cases; this caught a silent `mean()` bug in the R code (`CHANGELOG.md`) |
| Software practice | Modular scripts with caches, unit tests (`testthat`, `pytest`), CI, Makefile, Dockerfile, data dictionary, changelog |
| Data visualisation | `ggplot2`/`patchwork` figures throughout `Plots/` |

**How this relates to genomics work.** The data are fossils rather than sequences, but the problems are the ones that recur in bioinformatics: high-dimensional feature importance with correlated predictors, presence-only data with synthetic background (the same structure as positive-unlabelled learning), cross-validation that respects spatial structure the way genomic CV must respect families and chromosomes, many models and therefore multiple testing, and results that must be reproducible by someone else. This repository does not contain NGS, variant-calling or single-cell work.

## Limitations (read before citing a number)

- **Background points** come from the whole global raster, which inflates AUC. Read AUC as a relative score; a restricted accessible-area background is implemented in `07_phi_predictor_tests.R`.
- **Few presences per genus:** the kept models are fitted on a median of about 10 presence records (training + test, range 4 to 31), and across all models test AUC rises with presence count (Spearman 0.41). Treat individual genus results cautiously; the pre vs post pattern across ~150 models is the more reliable signal.
- **Quality filter:** only models with 0.8 ≤ test AUC < 1 are summarised (`100` of `232` pre, `54` of `175` post). The direction of the result does not depend on that choice, though its size does (median post-extinction temperature importance ranges from 0% to about 52% across settings): across 20 combinations of lower AUC cut-off (none to 0.9) and minimum presence count (any to 10), median temperature importance is lower post-extinction in all 20 and the Holm-adjusted p-value is below 0.05 in all 20 ([`10_sensitivity.R`](R%20scripts/pipeline/10_sensitivity.R), [`Results/sensitivity.csv`](Results/sensitivity.csv)).
- **Multiple testing:** Holm correction is applied to the pre/post importance tests above. The Dunn tests in `04_stats_niche.R` use the Holm-adjusted p-values that `FSA::dunnTest` reports by default; the pre vs post Wilcoxon tests in that script are uncorrected, which is why the table above is computed separately in `08`.
- **Pre and post model sets** contain different genera, so they are compared as independent samples.
- **Oxygen and temperature are collinear** in cGENIE; dropping one at a time answers a different question from keeping both.
- **Φ uses phylum-averaged** A₀ and E₀, which assumes taxa within a phylum behave alike, and Φ is a function of the same O₂, temperature and salinity inputs, so it is not independent evidence about the environment.
- **The Φ-as-predictor scripts (`06`, `07`) have been tested on stand-in data only and have not yet been run on the real dataset**, so no result from them is reported here.
- Environment grid is 10° (cGENIE), nearest-cell extraction uses planar distance in degrees, and results are for one cGENIE depth level.

## Next steps

1. Run the Metabolic Index predictor tests (`06`, `07`) on the full cGENIE output and report Φ against temperature and oxygen as predictors, using spatial-block cross-validation and an accessible-area background.
2. Add an `renv` lockfile and a Dockerfile so the full pipeline, not just the summary scripts, reproduces from a clean machine.
3. Resolve the POC / DOM naming so every script, table and figure uses one organic-carbon variable.
4. Port the Φ calculation to Python and fit a scikit-learn emulator against the R implementation.

## Data and acknowledgements

Fossil occurrences: [Paleobiology Database](https://paleobiodb.org). Paleorotation: PALEOMAP via [`palaeoverse`](https://palaeoverse.palaeoverse.org). Ocean model: cGENIE end-Permian runs (Hulse et al. 2020). Metabolic Index: Deutsch et al.; Penn et al.
