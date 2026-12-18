# Paleodistribution pipeline

The analysis is split into numbered scripts that share helpers from `00_setup.R` and pass results between each other through cached files.

| Script | Contents |
|---|---|
| `00_setup.R` | Shared helpers, constants and `install_project_packages()`. Sourced automatically by every other script. |
| `01_data_prep.R` | Sections 01 clean + paleorotate, 02 split pre/post, 03 load cGENIE (slow), 04 extract environment (slow) |
| `02_models.R` | Sections 05 collinearity, 06a MaxEnt pre (very slow), 06b MaxEnt post (very slow), 06c add categories, 07 MaxEnt without collinear variables (very slow) |
| `03_plots.R` | Sections 08 context maps and line charts, 09 importance box plots, 10 plots by category, 11 survivor migration |
| `04_stats_niche.R` | Section 12: overall pre vs post tests, niche density plots, summaries |
| `05_metabolic_index.R` | Sections 13 Metabolic Index functions, 14 pO2 and Phi per occurrence (pre and post), 15 NetCDF export for Panoply (per-epoch files, a combined file with an `epoch` dimension, change layers, habitable layers) |
| `06_models_phi.R` | Sections 16 Phi rasters on the 10 degree model grid, 17a/17b MaxEnt per genus with and without Phi (very slow), 18 paired comparison, 19 the four collinearity scenarios with Phi added (very slow), 20 importance box plots with Phi |
| `07_phi_predictor_tests.R` | Sections 22 one-layer models for Phi, each variable and latitude (spatial-block CV), 23 transfer from pre to post extinction, 24 Phi at occupied vs available cells (no MaxEnt) |
| `08_readme_summary.R` | Headline statistics, pre vs post importance tests (Holm-adjusted) and the README figure, computed from the committed result files. Needs only dplyr, tidyr and ggplot2; writes `Results/` and `Plots/importance_pre_vs_post.png` |
| `09_extra_plots.R` | Model-skill, dominant-variable, heatmap, sampling-effort, paleolatitude and paleo-map figures (`Plots/extra_*.png`). Needs dplyr, tidyr and ggplot2 |

Every script starts by moving to the project folder and sourcing `00_setup.R`, so each one runs in a fresh R session. Edit `project_dir` at the top of a script, or set the working directory to the project folder before running it.

## Running

Run a whole script, or a single **SECTION** (each is marked with a banner comment). Each section saves what later sections need to `Data/cache/*.rds` and loads its own inputs at the top, so it starts from a clean state. `list_caches()` shows what is saved and when.

| Section | Needs (cache) | Makes (cache) |
|---|---|---|
| 01 | | `01_clean` |
| 02 | 01 | `02_split` |
| 03 | | `03_climate` |
| 04 | 02, 03 | `04_extracted` |
| 05 | 04 | (PNGs) |
| 06a | 04 | `06a_enm_pre` |
| 06b | 04 | `06b_enm_post` |
| 06c | 04, 06a, 06b | `06c_enm_final` |
| 07 | 03, 04 | `07_enm_sans` |
| 08 | 02, 04 | (PNGs) |
| 09 | 06c, 07 | `09_importance` |
| 10 | 06c | |
| 11 | 02 | |
| 12 | 02, 04, 06c, 09 | |
| 13 | | (functions only; run first) |
| 14 | 02 (+ `Data/Ao_and_Eo.csv`) | `05_metabolic_index` |
| 15 | 03, 05_metabolic_index | `Data/phi_pre_extinction.nc`, `phi_post_extinction.nc`, `phi_pre_post_combined.nc` |
| 16 | 03, 04, 05_metabolic_index | `06_phi_rasters` (includes the phi_deficit stacks) |
| 17a | 04, 06_phi_rasters | `06_enm_phi_pre` |
| 17b | 04, 06_phi_rasters | `06_enm_phi_post` |
| 18 | 06_enm_phi_pre, 06_enm_phi_post | `Data/phi_model_comparison.csv`, plot |
| 19 | 03, 04, 06_phi_rasters | `06_enm_phi_scen` |
| 20 | 06_enm_phi_scen | `Plots/ENV_vars_boxplots_all_with_phi.png` |
| 22 | 04, 06_phi_rasters | `07_single_predictors` |
| 23 | 04, 06_phi_rasters | `07_transfer` |
| 24 | 04, 06_phi_rasters | `Data/phi_occupancy_*.csv`, plot |

Common tasks:
- **Remake a figure:** run only that section in `03_plots.R` or `04_stats_niche.R`.
- **Change plots but not models:** `02_models.R` does not need to be rerun.
- **Change the cleaning or occurrence data:** rerun `01_data_prep.R`, then `02_models.R`, then the plots.
- **Change only the post-extinction MaxEnt:** run sections 06b and 06c, then the plots needed.

## Packages

`00_setup.R` attaches nothing itself. Each script attaches its packages in a fixed order, so function masking (e.g. `dplyr::select` vs `raster::select`) is the same in every script. Run `install_project_packages()` once to install anything missing.

## Metabolic Index

`05_metabolic_index.R` supersedes `Metabolic index calculator.R`. It reads the trait table from `Data/Ao_and_Eo.csv` (columns `phylum`, `Ao`, `Eo`) or from a data frame called `Ao_and_Eo` in the session. Section 15 writes `Data/phi_pre_extinction.nc` and `Data/phi_post_extinction.nc` for Panoply.

Settings shared by `05_metabolic_index.R`, `06_models_phi.R` and `07_phi_predictor_tests.R` (keep them identical across the three):
- `phi_crit` (default 1): the critical Phi. Used for the habitable layers in the NetCDF files and for the `phi_deficit` / `phi_threshold` predictors. `NULL` switches them off.
- `maxent_feature_mode` (06 and 07; default `"original"`): `"hinge"` and `"product_hinge"` rerun the models with sharp steps (and interactions) allowed, as a sensitivity check. Their outputs get a suffix (for example `ENM_phi_pre_hinge.csv`) so the main results are never overwritten.
- Phi is calculated on the cGENIE model cells (`cgenie_pO2_df`, `cgenie_phi_df` in section 13 of `05_metabolic_index.R`) and then mapped onto a grid.

## Differences from the original single-file script

Restructured:
- Constants and helper functions (`exp1-3`, `tolerate_dist`, `template_rast`, `nearest_ocean_extractor`, `cGENIE_df_to_raster`, `mask_negative_O2`, `process_env_set`) live in `00_setup.R`.
- The correlation grids sit at the end of section 05.
- `niche_test_results` is in section 12, where `combined_niche` is built.
- The commented-out Metabolic Index block was removed; `05_metabolic_index.R` replaces it.

Disabled because they could not run:
- `next` outside a loop (section 09) now gives a warning.
- `terra::writeRaster(exp1$ocn_O2, ...)` (section 08): `exp1` is a folder path, so `$` fails.
- `wilcox.test(stationary$Variable)` (section 10): it tests a text column.
- The `niche_data_not_scaled` plot (section 12): the object is never created.

## Known issues

- **`POC` vs `DOM`.** The ENM variable sets use `POC` (`bio_fparttot_POC`), but several later lines refer to `DOM` (`DOM.permutation.importance`, `pivot_longer(... DOM ...)`, the correlation grids). Those lines error or test empty data until one name is used throughout. Affects sections 05, 10 and 12.
- **`post_sans_o2` / `post_sans_ph`** in section 07 use `epme_data_post` instead of the matching `epme_data_post_sans_*` sets.
- **`select(21:25, 119:122)`** in section 06c selects columns by position and breaks if the layout of `epme_data` changes.
- **No `set.seed()`** before `kfold()` and `randomPoints()` in `02_models.R`, so MaxEnt results vary slightly between runs.
- **Some `ggsave` calls** in section 09 write to `C:/Dissertation/...`, which only exists on the original machine.
