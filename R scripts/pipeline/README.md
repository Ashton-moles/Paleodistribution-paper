# Paleodistribution pipeline (5 scripts)

Put this folder at `Paleodistribution paper/R scripts/pipeline/`.

| Script | What is in it |
|---|---|
| `00_setup.R` | Shared helpers, constants and `install_project_packages()`. Sourced automatically; never run it yourself. |
| `01_data_prep.R` | Sections 01 clean + paleorotate, 02 split pre/post, 03 load cGENIE (slow), 04 extract environment (slow) |
| `02_models.R` | Sections 05 collinearity, 06a MaxEnt pre (very slow), 06b MaxEnt post (very slow), 06c add categories, 07 MaxEnt without collinear variables (very slow) |
| `03_plots.R` | Sections 08 context maps and line charts, 09 importance box plots, 10 plots by category, 11 survivor migration |
| `04_stats_niche.R` | Section 12: overall pre vs post tests, niche density plots, summaries |
| `05_metabolic_index.R` | Sections 13 MI functions, 14 pO2 and Phi per occurrence (pre and post), 15 NetCDF export for Panoply (per-epoch files, a combined file with an `epoch` dimension, change layers, habitable layers) |
| `06_models_phi.R` | Sections 16 Phi rasters on the 10 degree model grid, 17a/17b MaxEnt per genus with and without Phi (very slow), 18 paired comparison, 19 the four collinearity scenarios with Phi added (very slow), 20 importance box plots with Phi |
| `07_phi_predictor_tests.R` | Sections 22 one-layer models for Phi, each variable and latitude (spatial-block CV), 23 transfer from pre to post extinction, 24 Phi at occupied vs available cells (no MaxEnt) |
| `08_readme_summary.R` | Headline statistics, pre vs post importance tests (Holm-adjusted) and the README figure, computed from the committed result files. Needs only dplyr, tidyr, ggplot2; writes `Results/` and `Plots/importance_pre_vs_post.png` |
| `09_extra_plots.R` | Model-skill, dominant-variable, heatmap, sampling-effort, paleolatitude and paleo-map figures (`Plots/extra_*.png`). Needs dplyr, tidyr, ggplot2 |
| `10_sensitivity.R` | Repeats the pre vs post temperature comparison over 20 combinations of AUC cut-off and minimum presence count (`Results/sensitivity.csv`, `Plots/extra_sensitivity.png`) |

Every script begins by moving to the project folder and sourcing `00_setup.R`, so each runs in a fresh R session. If the `project_dir` path at the top is wrong on your computer, either edit it, or set the working directory to your `Paleodistribution paper` folder yourself first (RStudio: Session > Set Working Directory > Choose Directory); the scripts then use that.

## How to use it

Run a whole script, or select one **SECTION** (they are labelled with banner comments) and run just that. Each section saves what later sections need to `Data/cache/*.rds` and loads what it needs at its top, so it starts from a clean state. `list_caches()` shows what is saved and when.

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
| 16 | 03, 04, 05_metabolic_index | `06_phi_rasters` (rerun after updating: now also holds the phi_deficit stacks) |
| 17a | 04, 06_phi_rasters | `06_enm_phi_pre` |
| 17b | 04, 06_phi_rasters | `06_enm_phi_post` |
| 18 | 06_enm_phi_pre, 06_enm_phi_post | `Data/phi_model_comparison.csv`, plot |
| 19 | 03, 04, 06_phi_rasters | `06_enm_phi_scen` |
| 20 | 06_enm_phi_scen | `Plots/ENV_vars_boxplots_all_with_phi.png` |
| 22 | 04, 06_phi_rasters | `07_single_predictors` |
| 23 | 04, 06_phi_rasters | `07_transfer` |
| 24 | 04, 06_phi_rasters | `Data/phi_occupancy_*.csv`, plot |

Typical uses:
- **Remake a figure:** run only that section in `03_plots.R` (or `04_stats_niche.R`).
- **Change plots, not models:** never touch `02_models.R`.
- **Change the cleaning or occurrences:** rerun `01_data_prep.R`, then `02_models.R`, then the plots.
- **Change only the post-extinction MaxEnt:** run sections 06b and 06c, then the plots you want.

## Packages

`00_setup.R` attaches nothing itself. Each script attaches the packages it needs in the same order as your original `library()` calls, so function masking (e.g. `dplyr::select` vs `raster::select`) matches the original. Packages no code in the original used (rayshader, installr, disdat, SDMtune, ggridges, ggpubr, ggtext, gridGraphics, cowplot, magick, Cairo, RNetCDF, stars) are no longer loaded. Run `install_project_packages()` once to install what is missing.

## Metabolic index script

`05_metabolic_index.R` replaces `Metabolic index calculator.R`. It needs your trait table as `Data/Ao_and_Eo.csv` (columns `phylum`, `Ao`, `Eo`) or a data frame called `Ao_and_Eo` in the session. Section 15 writes `Data/phi_pre_extinction.nc` and `Data/phi_post_extinction.nc` for Panoply.

## Settings shared by the Metabolic Index scripts

Set these the same way in `05_metabolic_index.R`, `06_models_phi.R` and `07_phi_predictor_tests.R`:
- `phi_crit` (default 1): the critical Phi. Used for the habitable layers in the NetCDF files and the `phi_deficit` / `phi_threshold` predictors. `NULL` switches them off. Replace 1 with the value from your source.
- `maxent_feature_mode` (06 and 07; default `"original"`): `"hinge"` and `"product_hinge"` rerun the models with sharp steps (and interactions) allowed. Their outputs get a suffix (for example `ENM_phi_pre_hinge.csv`) so the original results are never overwritten.
- Phi is calculated on the cGENIE model cells (`cgenie_pO2_df`, `cgenie_phi_df` in section 13 of `05_metabolic_index.R`) and then painted onto a grid.

## What changed from the original

Everything else is your code, copied unchanged.

Moved:
- Constants and helper functions defined mid-script (`exp1-3`, `tolerate_dist`, `template_rast`, `nearest_ocean_extractor`, `cGENIE_df_to_raster`, `mask_negative_O2`, `process_env_set`) are in `00_setup.R`.
- The correlation grids (old lines 1863-1873) are at the end of section 05.
- `niche_test_results` moved into section 12, because it needs `combined_niche`, which is built there.
- The long commented-out Metabolic Index block (old lines 311-465) was dropped; it duplicates `Metabolic index calculator.R`.

Fixed or disabled (these lines could never run in the original):
- `next` outside a loop (section 09) now only gives a warning.
- `terra::writeRaster(exp1$ocn_O2, ...)` (section 08) is disabled: `exp1` is a folder path, so `$` fails. A working alternative is in the comments.
- `wilcox.test(stationary$Variable)` (section 10) is disabled: it tests a text column.
- The `niche_data_not_scaled` plot (section 12) is disabled: that object is never created.

## Existing problems left alone (need your decision)

- **`POC` vs `DOM`.** The ENM variable sets use `POC` (`bio_fparttot_POC`), but many later lines use `DOM` (`DOM.permutation.importance`, `pivot_longer(... DOM ...)`, the correlation grids). Those lines error or test empty data until you choose one. Affected: sections 05 (correlation grids), 10 and 12.
- **`post_sans_o2` / `post_sans_ph` scenarios** in section 07 use `epme_data_post` instead of the matching `epme_data_post_sans_*` sets.
- **`select(21:25, 119:122)`** in section 06c picks columns by position; select by name if the layout of `epme_data` changes.
- **No `set.seed()`** before `kfold()` and `randomPoints()`, so MaxEnt results differ slightly each run.
- **ggsave paths** to `C:/Dissertation/...` (section 09) fail if that folder does not exist.
