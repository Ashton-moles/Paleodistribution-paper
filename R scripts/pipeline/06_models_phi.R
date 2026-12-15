############################################################################################################
# 06_models_phi.R: is the Metabolic Index (Phi) a better predictor of distribution than the environment?
############################################################################################################
# Needs: 01_data_prep.R (caches 03_climate, 04_extracted) and 05_metabolic_index.R section 14 (cache 05_metabolic_index,
# which holds the phylum-averaged Ao/Eo). Needs rJava working, as in 02_models.R. Slow: four MaxEnt fits per genus.
# Run the whole file, or select just one SECTION and run it: every section loads the caches it needs
# at its top, so it works in a fresh R session. See README.md for the run order.
#
# DESIGN. For every genus (at least 10 occurrences, phylum has Ao/Eo values) four MaxEnt models are fitted with
# the SAME train/test split and the SAME background points, so any difference comes from the predictors alone:
#   env_all      : the six environmental layers used in 02_models.R (pH, O2, temp, H2S, POC, SO4)   [baseline]
#   env_plus_phi : env_all + a Phi layer for the genus's phylum
#   phi_only     : the phylum's Phi layer alone
#   o2_temp_sal  : O2 + temperature + salinity, the three inputs Phi is built from
#   phi_threshold: (NEW, only if phi_crit is set) the shortfall below the critical Phi, max(phi_crit - Phi, 0), alone
# Phi is a function of O2, temperature and salinity, so it adds no new information; the question is whether the
# physiological combination predicts distribution better than the separate variables. The cleanest test is
# phi_only vs o2_temp_sal (same inputs). Section 18 compares them with paired tests, Holm-corrected.
#
# CHANGES in this version, and why (each is also commented where it is made):
#  1. Phi is calculated on the cGENIE model cells and then painted onto the 10 degree grid (section 16), instead of
#     being calculated from already-painted rasters. WHY: each cell's own latitude is used for the pressure term and
#     Phi is built the same way as every other variable. Section 16 prints how much the numbers differ.
#  2. phi_crit setting + a "shortfall" layer and a phi_threshold model set. WHY: see change 3.
#  3. MaxEnt feature classes. The original settings (noproduct, nothreshold, nohinge) mean the model can only fit
#     smooth curves, but the physiological idea behind Phi is a LIMIT: below some Phi an animal cannot live there.
#     MaxEnt cannot switch hinge features on for one variable only, so there are two routes: (a) the phi_threshold
#     predictor builds the limit into the layer itself, leaving every other predictor untouched (fair comparison);
#     (b) maxent_feature_mode lets you rerun EVERYTHING with hinge (or hinge + product) features as a sensitivity
#     check. Results from a non-default mode are saved with a suffix (e.g. ENM_phi_pre_hinge.csv) so they never
#     overwrite the original-settings results. If "original" and "hinge" agree on which predictor wins, the finding
#     does not depend on the feature settings.

# Project folder. If this path is wrong on this computer, either edit it here, or set the working directory
# yourself first (RStudio: Session > Set Working Directory > Choose Directory) and leave this line as is.
project_dir <- "C:/Users/moles/OneDrive - University of Southampton/Paleodistribution paper"
if (dir.exists(project_dir)) setwd(project_dir)
if (!file.exists("R scripts/pipeline/00_setup.R")) {
  stop("Can't find 'R scripts/pipeline/00_setup.R' from the working directory (", getwd(), "). ",
       "Set the working directory to your 'Paleodistribution paper' folder, or edit project_dir above.")
}
source("R scripts/pipeline/00_setup.R")
use_pkgs(c("tidyr", "sf", "dismo", "raster", "rJava", "ggplot2", "dplyr", "tidyverse", "PaleoClimR", "sp",
           "terra", "patchwork", "AquaEnv"))

# Settings
t_ref        <- 15      # degC reference temperature for Phi (as in 05_metabolic_index.R)
seed         <- 2024    # set.seed(seed + genus number) before every split and background draw
quick_test   <- FALSE   # TRUE = only the first `n_test_genera` genera per period, to check everything runs
n_test_genera <- 5

# CHANGE 2 (new setting): critical Phi. Phi = 1 is where oxygen supply just meets RESTING demand, but only if your Ao
# values are on the Deutsch/Penn scale; most animals need a higher critical Phi to stay active. Replace 1 with the
# value from your source for your taxa. NULL switches the threshold predictor off (as in 05_metabolic_index.R, keep
# the same value in both files).
phi_crit <- 1

# CHANGE 3 (new setting): MaxEnt feature classes.
#   "original"      : exactly the settings of 02_models.R (linear + quadratic only). Use this for the main result.
#   "hinge"         : hinge features allowed, so a response can have a sharp step. Sensitivity check.
#   "product_hinge" : hinge and product features allowed (product lets O2 x temperature interact, which Phi builds in).
# For the two non-default modes "noautofeature" is added so the feature classes are exactly those listed, not chosen
# by MaxEnt from the sample size. Untested against real MaxEnt: check the first few fits run.
maxent_feature_mode <- "original"
maxent_args <- switch(maxent_feature_mode,
  original      = c("noproduct", "nothreshold", "nohinge", "betamultiplier=2.0", "jackknife=TRUE"),
  hinge         = c("noautofeature", "linear", "quadratic", "noproduct", "nothreshold", "hinge",
                    "betamultiplier=2.0", "jackknife=TRUE"),
  product_hinge = c("noautofeature", "linear", "quadratic", "product", "nothreshold", "hinge",
                    "betamultiplier=2.0", "jackknife=TRUE"),
  stop("maxent_feature_mode must be \"original\", \"hinge\" or \"product_hinge\"")
)
# Appended to every cache, csv and plot name below, so a non-default mode never overwrites the original results
run_tag <- if (maxent_feature_mode == "original") "" else paste0("_", maxent_feature_mode)

# The Phi functions (pO2, metabolic_index, ...) live in section 13 of 05_metabolic_index.R. Load them from there
# if they are not in this session, so there is only one copy of them.
if (!exists("pO2") || !exists("metabolic_index") || !exists("cgenie_phi_df")) {   # cgenie_phi_df is new (change 1)
  src_mi <- readLines("R scripts/pipeline/05_metabolic_index.R")
  a <- grep("^# SECTION 13", src_mi)[1]
  b <- grep("^# SECTION 14", src_mi)[1]
  if (is.na(a) || is.na(b)) stop("Couldn't find sections 13 and 14 in 05_metabolic_index.R.")
  eval(parse(text = src_mi[a:(b - 2)]), envir = .GlobalEnv)
  rm(src_mi, a, b)
}

############################################################################################################
# SECTION 16: Phi rasters on the same grid as the environmental layers
############################################################################################################
# Reads cache : 03_climate (O2, temperature and salinity grids), 04_extracted (environmental rasters),
#               05_metabolic_index (Ao/Eo averages, depth)
# Writes cache: 06_phi_rasters: phi_stack_pre, phi_stack_post (one layer per phylum), phi_deficit_stack_pre/post
#               (shortfall below phi_crit; NULL if phi_crit is NULL), o2ts_stack_pre, o2ts_stack_post
# CHANGE 1: Phi is calculated on the cGENIE cells (cgenie_pO2_df / cgenie_phi_df in section 13 of 05_metabolic_index.R)
# and then painted onto the 10 degree grid. Before, pO2 and Phi were calculated from rasters that had already been
# painted onto the grid, using the grid cell's centre latitude. The O2/temperature/salinity stack (o2ts) is still made
# the old way because it is only an input layer for the o2_temp_sal model, not a calculated one.
# CHANGE 2: also makes the "shortfall" layers used by the phi_threshold model.
# The cache must be remade (run this section again) after this change: older caches lack the deficit stacks.
# The environmental rasters in 04_extracted are on the 10 degree grid, so Phi is rebuilt on that grid (the grid in
# 05_metabolic_index.R is 1 degree, which cannot be stacked with them). Salinity is not in the environmental
# set, so it is taken from the cGENIE output here.

load_cache("03_climate")
load_cache("04_extracted")
mi_env <- new.env()
load_cache("05_metabolic_index", envir = mi_env)
Ao_and_Eo_averages <- mi_env$Ao_and_Eo_averages
depth_m <- mi_env$depth_m
rm(mi_env)

traits <- Ao_and_Eo_averages %>% filter(!is.na(mean_Ao), !is.na(mean_Eo))
if (nrow(traits) == 0) stop("No phylum has both Ao and Eo values.")

build_phi_stack <- function(O2_df, temp_df, sal_df, env_stack, label) {
  to_rast <- function(df) cGENIE_df_to_raster(df = df, value_col = "var", template_rast = template_rast)
  o2ts <- c(to_rast(O2_df), to_rast(temp_df), to_rast(sal_df))
  names(o2ts) <- c("O2", "temp", "sal")
  o2ts <- mask(o2ts, sum(o2ts))
  o2ts <- mask_negative_O2(o2ts, O2_df, template_rast)
  # Same valid cells as the environmental layers, so every model set is fitted on the same cells
  o2ts <- mask(o2ts, env_stack[[1]])

  # CHANGE 1: pO2 and Phi on the model cells, then painted onto the grid
  cells <- cgenie_pO2_df(O2_df, temp_df, sal_df, depth_m)
  message(label, ": pO2 range (matm) ", paste(round(range(cells$pO2, na.rm = TRUE), 1), collapse = " to "),
          "  (near 200 in well-oxygenated water)")
  phi_list <- lapply(seq_len(nrow(traits)), function(i) {
    r <- cGENIE_df_to_raster(df = cgenie_phi_df(cells, traits$mean_Ao[i], traits$mean_Eo[i], t_ref),
                             value_col = "var", template_rast = template_rast)
    terra::mask(r, env_stack[[1]])     # same valid cells as the environmental layers
  })
  phi_stack <- terra::rast(phi_list)
  names(phi_stack) <- traits$phylum

  # CHECK (first phylum only): the old way, Phi from the already-painted rasters, against the new way, so the size of
  # the change is visible. Expect a small difference; a large one means something is wrong.
  lat_r <- terra::init(o2ts[["O2"]], "y")
  v  <- terra::values(c(o2ts, lat_r)); colnames(v) <- c("O2", "temp", "sal", "lat")
  ok <- complete.cases(v)
  old_pO2 <- rep(NA_real_, nrow(v))
  old_pO2[ok] <- as.numeric(pO2(O2 = v[ok, "O2"], S = v[ok, "sal"], t = v[ok, "temp"], d = depth_m, lat = v[ok, "lat"]))
  old_phi <- metabolic_index(Ao = traits$mean_Ao[1], pO2 = old_pO2, Eo = traits$mean_Eo[1], t = v[, "temp"], t_ref = t_ref)
  new_phi <- terra::values(phi_stack[[1]])[, 1]
  both <- !is.na(old_phi) & !is.na(new_phi)
  rel  <- abs(new_phi[both] - old_phi[both]) / abs(old_phi[both]); rel <- rel[is.finite(rel)]
  message(label, ": Phi on model cells vs from painted rasters (", traits$phylum[1], "): ", sum(both),
          " cells, median relative difference ", signif(median(rel), 2), ", maximum ", signif(max(rel), 2))

  # CHANGE 2: shortfall below the critical Phi (0 where Phi >= phi_crit). A linear response to this layer is a
  # threshold response to Phi, which the original MaxEnt settings could not fit.
  phi_deficit_stack <- NULL
  if (!is.null(phi_crit)) {
    d <- phi_crit - phi_stack
    phi_deficit_stack <- terra::ifel(d < 0, 0, d)
    names(phi_deficit_stack) <- traits$phylum
  }
  list(phi = phi_stack, phi_deficit = phi_deficit_stack, o2ts = o2ts)
}

pre_phi  <- build_phi_stack(lvl2_O2_1, lvl2_temp_1, lvl2_sal_1, Env_rasters_all_pre,  "pre")
post_phi <- build_phi_stack(lvl2_O2_3, lvl2_temp_3, lvl2_sal_3, Env_rasters_all_post, "post")
phi_stack_pre  <- pre_phi$phi;   phi_deficit_stack_pre  <- pre_phi$phi_deficit;   o2ts_stack_pre  <- pre_phi$o2ts
phi_stack_post <- post_phi$phi;  phi_deficit_stack_post <- post_phi$phi_deficit;  o2ts_stack_post <- post_phi$o2ts

save_cache("06_phi_rasters", c("phi_stack_pre", "phi_stack_post", "phi_deficit_stack_pre", "phi_deficit_stack_post",
                               "o2ts_stack_pre", "o2ts_stack_post"))

############################################################################################################
# SECTION 17: MaxEnt per genus with and without Phi (slow)
############################################################################################################
# Reads cache : 04_extracted, 06_phi_rasters
# Writes cache: 06_enm_phi_pre: ENM_phi_pre, ENM_phi_pre_failures
#               06_enm_phi_post: ENM_phi_post, ENM_phi_post_failures
# Needs the section 13 functions only through the loading block at the top of this file.
# Differences from 02_models.R: set.seed() before every split and background draw; a model that fails is logged
# in *_failures (genus, model, message) instead of being silently dropped; no per-genus prediction maps or
# response curves are drawn. The other maxent settings are the same.

run_phi_enm <- function(period, occ, env_stack, phi_stack, o2ts_stack, phi_deficit_stack = NULL) {
  to_legacy <- function(x) { s <- raster::stack(lapply(as.list(x), raster::raster)); names(s) <- names(x); s }

  genera <- unique(occ$genus)
  if (quick_test) genera <- head(genera, n_test_genera)
  results  <- list()
  failures <- list()
  log_fail <- function(g, model, msg) {
    failures[[length(failures) + 1]] <<- data.frame(genus = g, period = period, model = model, message = msg)
  }

  for (i in seq_along(genera)) {
    g <- genera[i]
    var_data <- occ %>% filter(genus == g)
    if (nrow(var_data) < 10) next
    ph <- names(sort(table(var_data$phylum), decreasing = TRUE))[1]
    if (is.na(ph) || !(ph %in% names(phi_stack))) {
      log_fail(g, "all", paste0("phylum '", ph, "' has no Ao/Eo values"))
      next
    }
    message(period, ": ", g, " (", ph, ", ", nrow(var_data), " occurrences) [", i, "/", length(genera), "]")

    # One Phi layer for this genus's phylum, and the four predictor sets
    phi_layer <- phi_stack[[ph]]; names(phi_layer) <- "phi"
    sets <- list(
      env_all      = to_legacy(env_stack),
      env_plus_phi = to_legacy(c(env_stack, phi_layer)),
      phi_only     = to_legacy(phi_layer),
      o2_temp_sal  = to_legacy(o2ts_stack)
    )
    # CHANGE 2/3: the threshold predictor. The shortfall layer is 0 wherever Phi >= phi_crit and grows as Phi drops
    # below it, so the model can learn "suitability falls off once oxygen supply is too low" with the same linear and
    # quadratic features as every other predictor (see the header, change 3, for why this is done in the layer).
    if (!is.null(phi_deficit_stack)) {
      def_layer <- terra::mask(phi_deficit_stack[[ph]], env_stack[[1]]); names(def_layer) <- "phi_deficit"
      sets$phi_threshold <- to_legacy(def_layer)
    }

    set.seed(seed + i)
    varpoints  <- as.matrix(var_data[, c("paleolng", "paleolat")])
    group      <- kfold(var_data, 10)
    pres_train <- varpoints[group != 1, ]
    pres_test  <- varpoints[group == 1, ]

    backg <- tryCatch({
      b <- randomPoints(sets$env_plus_phi, n = 10000)
      colnames(b) <- c("lon", "lat")
      b
    }, error = function(e) { log_fail(g, "background", conditionMessage(e)); NULL })
    if (is.null(backg)) next
    group_b    <- kfold(backg, 10)
    backg_test <- backg[group_b == 1, ]

    for (m in names(sets)) {
      tryCatch({
        st <- sets[[m]]
        xm <- maxent(st, pres_train, args = maxent_args)
        ev <- evaluate(pres_test, backg_test, xm, st)
        thr <- threshold(ev)$spec_sens
        idx <- which(ev@t == thr)
        tss <- ev@TPR[idx] + ev@TNR[idx] - 1
        res <- xm@results[, 1]
        results[[paste(g, m)]] <- data.frame(
          genus = g, phylum = ph, period = period, model = m, n_occ = nrow(var_data),
          test_AUC = ev@auc, test_TSS = mean(tss), test_cor = ev@cor, np = ev@np, na = ev@na,
          t(res)
        )
      }, error = function(e) log_fail(g, m, conditionMessage(e)))
    }
  }
  list(results  = bind_rows(results),
       failures = if (length(failures)) bind_rows(failures) else data.frame(genus = character(), period = character(),
                                                                          model = character(), message = character()))
}

############################################################################################################
# SECTION 17a: pre-extinction
############################################################################################################
load_cache("04_extracted")
load_cache("06_phi_rasters")
if (!is.null(phi_crit) && !exists("phi_deficit_stack_pre")) {
  stop("The cache 06_phi_rasters was made before phi_crit was added. Run section 16 again.")
}
out <- run_phi_enm("pre", epme_data_pre, Env_rasters_all_pre, phi_stack_pre, o2ts_stack_pre, phi_deficit_stack_pre)
ENM_phi_pre <- out$results;  ENM_phi_pre_failures <- out$failures
write.csv(ENM_phi_pre, paste0("Data/ENM_phi_pre", run_tag, ".csv"), row.names = FALSE)
if (nrow(ENM_phi_pre_failures)) {
  write.csv(ENM_phi_pre_failures, paste0("Data/ENM_phi_pre_failures", run_tag, ".csv"), row.names = FALSE)
  warning(nrow(ENM_phi_pre_failures), " model(s) failed or were skipped; see Data/ENM_phi_pre_failures", run_tag, ".csv")
}
save_cache(paste0("06_enm_phi_pre", run_tag), c("ENM_phi_pre", "ENM_phi_pre_failures"))

############################################################################################################
# SECTION 17b: post-extinction
############################################################################################################
load_cache("04_extracted")
load_cache("06_phi_rasters")
out <- run_phi_enm("post", epme_data_post, Env_rasters_all_post, phi_stack_post, o2ts_stack_post, phi_deficit_stack_post)
ENM_phi_post <- out$results;  ENM_phi_post_failures <- out$failures
write.csv(ENM_phi_post, paste0("Data/ENM_phi_post", run_tag, ".csv"), row.names = FALSE)
if (nrow(ENM_phi_post_failures)) {
  write.csv(ENM_phi_post_failures, paste0("Data/ENM_phi_post_failures", run_tag, ".csv"), row.names = FALSE)
  warning(nrow(ENM_phi_post_failures), " model(s) failed or were skipped; see Data/ENM_phi_post_failures", run_tag, ".csv")
}
save_cache(paste0("06_enm_phi_post", run_tag), c("ENM_phi_post", "ENM_phi_post_failures"))

############################################################################################################
# SECTION 18: Compare the model sets (paired by genus)
############################################################################################################
# Reads cache : 06_enm_phi_pre, 06_enm_phi_post
# Writes      : Data/phi_model_comparison.csv, Data/phi_importance_summary.csv, Plots/phi_vs_env_AUC_TSS.png
# Each comparison uses only genera that have BOTH models, a paired Wilcoxon signed-rank test, and Holm correction
# across all tests in the table. "diff" is the first model minus the second, so positive = the first model is better.
#   env_plus_phi vs env_all     : does adding Phi to the environment help?
#   phi_only     vs o2_temp_sal : Phi vs the raw variables it is built from (the cleanest test)
#   phi_only     vs env_all     : one Phi layer vs the whole environmental set
#   phi_threshold vs phi_only   : (NEW) the threshold form of Phi vs plain Phi
#   phi_threshold vs o2_temp_sal: (NEW) the threshold form of Phi vs the raw variables it is built from
# Caveats to state with the result: background points come from the whole grid (inflates AUC for every model, but
# equally across sets here); AUC/TSS come from one 10-fold split (the same split for every set); genera in the same
# phylum share one Phi layer and are not independent.

load_cache(paste0("06_enm_phi_pre", run_tag))
load_cache(paste0("06_enm_phi_post", run_tag))
phi_enm <- bind_rows(ENM_phi_pre, ENM_phi_post)
if (nrow(phi_enm) == 0) stop("No model results. Run sections 17a and 17b first.")

comparisons <- list(
  c("env_plus_phi", "env_all"),
  c("phi_only",     "o2_temp_sal"),
  c("phi_only",     "env_all"),
  # CHANGE 2/3 (new): does building the limit into the layer help? These rows are NA if phi_crit is NULL.
  c("phi_threshold", "phi_only"),       # threshold form of Phi vs plain Phi
  c("phi_threshold", "o2_temp_sal")     # threshold form of Phi vs the raw variables it is built from
)

compare_models <- function(df, a, b, metric, period) {
  # CHANGE (new): if a model set was not run at all (e.g. phi_threshold when phi_crit is NULL) return an NA row
  # instead of failing, so the table keeps the same shape.
  if (!all(c(a, b) %in% df$model)) {
    return(data.frame(period = period, metric = metric, model_a = a, model_b = b, n_genera = 0L,
                      mean_a = NA_real_, mean_b = NA_real_, median_diff = NA_real_, p_value = NA_real_))
  }
  w <- df %>% filter(period == !!period, model %in% c(a, b)) %>%
    dplyr::select(genus, model, value = all_of(metric)) %>%
    pivot_wider(names_from = model, values_from = value) %>%
    filter(!is.na(.data[[a]]), !is.na(.data[[b]]))
  if (nrow(w) < 5) {
    return(data.frame(period = period, metric = metric, model_a = a, model_b = b, n_genera = nrow(w),
                      mean_a = NA_real_, mean_b = NA_real_, median_diff = NA_real_, p_value = NA_real_))
  }
  d <- w[[a]] - w[[b]]
  data.frame(period = period, metric = metric, model_a = a, model_b = b, n_genera = nrow(w),
             mean_a = mean(w[[a]]), mean_b = mean(w[[b]]), median_diff = median(d),
             p_value = suppressWarnings(wilcox.test(w[[a]], w[[b]], paired = TRUE, exact = FALSE)$p.value))
}

comparison_table <- bind_rows(lapply(c("pre", "post"), function(per) {
  bind_rows(lapply(c("test_AUC", "test_TSS"), function(met) {
    bind_rows(lapply(comparisons, function(cc) compare_models(phi_enm, cc[1], cc[2], met, per)))
  }))
}))
comparison_table$p_holm <- p.adjust(comparison_table$p_value, method = "holm")
comparison_table <- comparison_table %>% mutate(across(where(is.numeric), ~ signif(.x, 3)))
write.csv(comparison_table, paste0("Data/phi_model_comparison", run_tag, ".csv"), row.names = FALSE)
print(as.data.frame(comparison_table))

# Mean AUC and TSS by model and period
print(phi_enm %>% group_by(period, model) %>%
        summarise(n = n(), mean_AUC = mean(test_AUC), mean_TSS = mean(test_TSS), .groups = "drop") %>%
        as.data.frame())

# Plot: per-genus AUC and TSS by model
plot_df <- phi_enm %>%
  dplyr::select(genus, period, model, test_AUC, test_TSS) %>%
  pivot_longer(c(test_AUC, test_TSS), names_to = "metric", values_to = "value") %>%
  mutate(model = factor(model, levels = c("env_all", "env_plus_phi", "o2_temp_sal", "phi_only", "phi_threshold")),
         period = factor(period, levels = c("pre", "post")))
p <- ggplot(plot_df, aes(model, value, fill = model)) +
  geom_boxplot(outlier.size = 0.8) +
  facet_grid(metric ~ period, scales = "free_y") +
  labs(x = NULL, y = NULL, title = "MaxEnt performance with and without the Metabolic Index") +
  theme_bw() + theme(legend.position = "none", axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(paste0("Plots/phi_vs_env_AUC_TSS", run_tag, ".png"), p, width = 9, height = 6, dpi = 300)

# How much does the model use Phi? Mean permutation importance of each layer in the env_plus_phi models
imp <- phi_enm %>%
  filter(model == "env_plus_phi") %>%
  dplyr::select(genus, period, ends_with(".permutation.importance")) %>%
  pivot_longer(ends_with(".permutation.importance"), names_to = "variable", values_to = "importance") %>%
  filter(!is.na(importance)) %>%
  mutate(variable = sub("\\.permutation\\.importance$", "", variable)) %>%
  group_by(period, variable) %>%
  summarise(n_genera = sum(!is.na(importance)), mean_importance = mean(importance, na.rm = TRUE), .groups = "drop") %>%
  arrange(period, desc(mean_importance))
write.csv(imp, paste0("Data/phi_importance_summary", run_tag, ".csv"), row.names = FALSE)
print(as.data.frame(imp))

############################################################################################################
# SECTION 19: The four collinearity scenarios from 02_models.R section 07, with Phi added (slow)
############################################################################################################
# Reads cache : 03_climate, 04_extracted, 06_phi_rasters
# Writes cache: 06_enm_phi_scen: ENM_phi_scen, ENM_phi_scen_failures
# Same four predictor sets as section 07 of 02_models.R (pre without temp, pre without O2, post without pH,
# post without O2), each with one extra layer: Phi for the genus's phylum. One MaxEnt model per genus per scenario.
# CHANGE vs section 07: each scenario uses its own matching occurrence set (07 used the unfiltered post data for
# the two post scenarios). Phylum without Ao/Eo values are skipped and logged, as in section 17.
# CAUTION: Phi is built from O2 and temperature, so in the "without O2" and "without temp" scenarios Phi carries
# back some of what was removed, and Phi is correlated with the O2/temperature layer that is still in. Share of
# importance between correlated layers is not reliable; read the results with that in mind.

run_phi_scenario <- function(scen, occ, env_stack, phi_stack) {
  to_legacy <- function(x) { s <- raster::stack(lapply(as.list(x), raster::raster)); names(s) <- names(x); s }
  genera <- unique(occ$genus)
  if (quick_test) genera <- head(genera, n_test_genera)
  results  <- list()
  failures <- list()
  log_fail <- function(g, msg) {
    failures[[length(failures) + 1]] <<- data.frame(genus = g, scenario = scen, message = msg)
  }
  for (i in seq_along(genera)) {
    g <- genera[i]
    var_data <- occ %>% filter(genus == g)
    if (nrow(var_data) < 10) next
    ph <- names(sort(table(var_data$phylum), decreasing = TRUE))[1]
    if (is.na(ph) || !(ph %in% names(phi_stack))) {
      log_fail(g, paste0("phylum '", ph, "' has no Ao/Eo values"))
      next
    }
    message(scen, ": ", g, " (", ph, ") [", i, "/", length(genera), "]")
    
    phi_layer <- terra::mask(phi_stack[[ph]], env_stack[[1]]); names(phi_layer) <- "phi"
    st <- to_legacy(c(env_stack, phi_layer))
    
    tryCatch({
      set.seed(seed + i)
      varpoints  <- as.matrix(var_data[, c("paleolng", "paleolat")])
      group      <- kfold(var_data, 10)
      pres_train <- varpoints[group != 1, ]
      pres_test  <- varpoints[group == 1, ]
      backg <- randomPoints(st, n = 10000)
      colnames(backg) <- c("lon", "lat")
      group_b    <- kfold(backg, 10)
      backg_test <- backg[group_b == 1, ]
      
      xm  <- maxent(st, pres_train, args = maxent_args)
      ev  <- evaluate(pres_test, backg_test, xm, st)
      thr <- threshold(ev)$spec_sens
      idx <- which(ev@t == thr)
      tss <- ev@TPR[idx] + ev@TNR[idx] - 1
      results[[g]] <- data.frame(genus = g, phylum = ph, scenario = scen,
                                 test_AUC = ev@auc, test_TSS = mean(tss), test_cor = ev@cor,
                                 t(xm@results[, 1]))
    }, error = function(e) log_fail(g, conditionMessage(e)))
  }
  list(results  = bind_rows(results),
       failures = if (length(failures)) bind_rows(failures) else data.frame(genus = character(), scenario = character(),
                                                                          message = character()))
}

load_cache("03_climate")
load_cache("04_extracted")
load_cache("06_phi_rasters")

scenario_defs <- list(
  pre_sans_temp = list(env = env_datasets_sans_temp,    occ = epme_data_pre,  O2 = lvl2_O2_1, phi = phi_stack_pre),
  pre_sans_o2   = list(env = env_datasets_sans_o2,      occ = epme_data_pre,  O2 = lvl2_O2_1, phi = phi_stack_pre),
  post_sans_ph  = list(env = env_datasets_sans_pH_post, occ = epme_data_post, O2 = lvl2_O2_3, phi = phi_stack_post),
  post_sans_o2  = list(env = env_datasets_sans_o2_post, occ = epme_data_post, O2 = lvl2_O2_3, phi = phi_stack_post)
)

scen_results  <- list()
scen_failures <- list()
for (scen in names(scenario_defs)) {
  d <- scenario_defs[[scen]]
  prepared  <- process_env_set(d$env, d$occ, template_rast)
  env_stack <- mask_negative_O2(prepared$stack, d$O2, template_rast)
  out <- run_phi_scenario(scen, prepared$occ, env_stack, d$phi)
  scen_results[[scen]]  <- out$results
  scen_failures[[scen]] <- out$failures
}
ENM_phi_scen <- bind_rows(scen_results)
ENM_phi_scen_failures <- bind_rows(scen_failures)
write.csv(ENM_phi_scen, paste0("Data/ENM_phi_scenarios", run_tag, ".csv"), row.names = FALSE)
if (nrow(ENM_phi_scen_failures)) {
  write.csv(ENM_phi_scen_failures, paste0("Data/ENM_phi_scenarios_failures", run_tag, ".csv"), row.names = FALSE)
  warning(nrow(ENM_phi_scen_failures), " model(s) failed or were skipped; see Data/ENM_phi_scenarios_failures", run_tag, ".csv")
}
save_cache(paste0("06_enm_phi_scen", run_tag), c("ENM_phi_scen", "ENM_phi_scen_failures"))

############################################################################################################
# SECTION 20: Importance box plots with Phi (same layout as ENV_vars_boxplots_all in 03_plots.R)
############################################################################################################
# Reads cache : 06_enm_phi_scen
# Writes      : Plots/ENV_vars_boxplots_all_with_phi.png, Data/phi_scenario_importance_summary.csv
# Panels: a = pre without temp, b = pre without O2, c = post without pH, d = post without O2 (the original tagged
# both bottom panels "c"). Models are kept only if AUC is in auc_range, as in 03_plots.R. That cut-off is a
# filtering choice: change auc_range to test how much the result depends on it.

auc_range <- c(0.8, 1)    # keep models with  auc_range[1] <= AUC < auc_range[2]

load_cache(paste0("06_enm_phi_scen", run_tag))
if (nrow(ENM_phi_scen) == 0) stop("No scenario results. Run section 19 first.")

importance_long <- ENM_phi_scen %>%
  filter(test_AUC >= auc_range[1], test_AUC < auc_range[2]) %>%
  dplyr::select(genus, scenario, ends_with(".permutation.importance")) %>%
  pivot_longer(ends_with(".permutation.importance"), names_to = "Variable", values_to = "Importance") %>%
  mutate(Variable = sub("\\.permutation\\.importance$", "", Variable)) %>%
  filter(!is.na(Importance))

organic <- intersect(c("DOM", "POC"), unique(importance_long$Variable))   # whichever your data contain
row_order <- c("pH", "H2S", "SO4", organic, "O2", "temp", "phi")          # bottom to top after coord_flip
var_labels <- c(temp = "Temperature", O2 = "Diss. oxygen", pH = "pH", H2S = "Hydrogen sulphide", SO4 = "Sulphate",
                DOM = "Diss. organic matter", POC = "Particulate organic carbon", phi = "Metabolic index")
var_colors <- c(temp = "#F5D94B", O2 = "cadetblue", pH = "#CC1A37", H2S = "#FF7E00", DOM = "green4",
                POC = "green4", SO4 = "#5F006E", phi = "#E7298A")

phi_panel <- function(scen, show_x, show_y) {
  df <- importance_long %>% filter(scenario == scen)
  ggplot(df, aes(x = Variable, y = Importance, fill = Variable)) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA, position = position_dodge(0.8)) +
    geom_jitter(alpha = 0.3, size = 1, position = position_jitterdodge(dodge.width = 0.8, seed = 1)) +
    scale_fill_manual(values = var_colors) +
    scale_x_discrete(limits = row_order, labels = var_labels) +      # one call, so limits and labels both apply
    scale_y_continuous(trans = "pseudo_log", breaks = c(0, 1, 10, 50, 100),
                       labels = function(x) paste0(x, "%")) +
    coord_flip() +
    labs(title = NULL, subtitle = NULL,
         x = if (show_x) "Environmental Variable" else NULL,
         y = if (show_y) "Importance (%)" else NULL) +
    theme_bw() +
    theme(legend.position = "none", panel.grid.minor = element_blank(),
          strip.background = element_rect(fill = "white"),
          axis.text = element_text(color = "black", size = 10),
          axis.title = element_text(face = "bold"))
}

top_row <- (phi_panel("pre_sans_temp", TRUE, FALSE) + labs(tag = "a")) +
           (phi_panel("pre_sans_o2",   FALSE, FALSE) + labs(tag = "b")) + plot_layout(ncol = 2)
bot_row <- (phi_panel("post_sans_ph",  TRUE, TRUE) + labs(tag = "c")) +
           (phi_panel("post_sans_o2",  FALSE, TRUE) + labs(tag = "d")) + plot_layout(ncol = 2)

ENV_vars_boxplots_all_with_phi <- (
  wrap_elements(full = top_row + plot_annotation(title = "Pre-extinction",
                  theme = theme(plot.title = element_text(hjust = 0.52, face = "bold")))) /
  wrap_elements(full = bot_row + plot_annotation(title = "Post-extinction",
                  theme = theme(plot.title = element_text(hjust = 0.52, face = "bold"))))
)
print(ENV_vars_boxplots_all_with_phi)
ggsave(paste0("Plots/ENV_vars_boxplots_all_with_phi", run_tag, ".png"), ENV_vars_boxplots_all_with_phi, width = 14, height = 9, dpi = 300)

# Numbers behind the plot: median importance of each variable per scenario, and where Phi ranks
importance_summary <- importance_long %>%
  group_by(scenario, Variable) %>%
  summarise(n_genera = n(), median_importance = median(Importance), mean_importance = mean(Importance), .groups = "drop") %>%
  group_by(scenario) %>%
  mutate(rank_by_median = rank(-median_importance, ties.method = "min")) %>%
  ungroup() %>%
  arrange(scenario, rank_by_median)
write.csv(importance_summary, paste0("Data/phi_scenario_importance_summary", run_tag, ".csv"), row.names = FALSE)
print(as.data.frame(importance_summary))
