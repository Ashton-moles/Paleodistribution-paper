############################################################################################################
# 07_phi_predictor_tests.R: is the Metabolic Index (Phi) the best predictor of distribution?
############################################################################################################
# Needs: 01_data_prep.R (cache 04_extracted) and section 16 of 06_models_phi.R (cache 06_phi_rasters).
# Needs rJava working, as in 02_models.R. Sections 22 and 23 are slow (MaxEnt). Does NOT need the other scripts.
# Run the whole file, or select just one SECTION and run it: every section loads the caches it needs
# at its top, so it works in a fresh R session. See README.md for the run order.
#
# THREE TESTS (they ask the same question in different ways; the case is strongest if they agree):
#   22  Every predictor on equal terms: one-layer MaxEnt models for Phi, each environmental layer, salinity and
#       latitude, scored by spatial-block cross-validation. Is Phi the best single predictor, and does it beat latitude?
#   23  Transfer across the extinction: fit on pre-extinction occurrences, score on the post-extinction occurrences
#       of the same genera using post-extinction climate. A predictor that really constrains physiology should
#       transfer better than one that only describes the pre-extinction pattern.
#   24  Direct check, no MaxEnt: Phi at occupied cells vs Phi across the available habitat, per phylum and period.
#
# IMPROVEMENTS vs 02_models.R / 06_models_phi.R: spatial-block folds (not random folds), and background points taken
# from an accessible area (cells within `bg_buffer_km` of the genus's occurrences) instead of the whole globe.
# Neither fixes everything; see the caveats at the end of this header.
#
# CHANGES in this version, and why (each is also commented where it is made):
#  1. Phi comes from 06_models_phi.R section 16, which now calculates it on the cGENIE model cells before painting it
#     onto the grid (no change needed here, but re-run section 16 so the cache is current).
#  2. NEW predictor "phi_deficit": the shortfall below the critical Phi, max(phi_crit - Phi, 0). It is added to the
#     single-predictor test (22) and the transfer test (23). WHY: the physiological idea is a limit, and plain Phi
#     with the original MaxEnt settings can only be fitted as a smooth curve, so Phi may look worse than it is.
#  3. maxent_feature_mode: rerun everything with hinge (or hinge + product) features as a sensitivity check. WHY: if
#     Phi's ranking changes when sharp steps are allowed, the first result depended on the feature settings. Results
#     from a non-default mode are saved with a suffix, so they never overwrite the originals.
#
# CAVEATS to state with the results: Phi is built from O2, temperature and salinity, so it is not independent
# evidence; a win means a better summary of the same variables, not proof of physiological causation. Phi uses
# phylum-average Ao/Eo, so genera in one phylum share a layer and are not independent (the tests also report results
# aggregated by phylum). Cells are 10 degrees wide, so blocks and buffers are coarse. Distances are great-circle.

# Project folder. If this path is wrong on this computer, either edit it here, or set the working directory
# yourself first (RStudio: Session > Set Working Directory > Choose Directory) and leave this line as is.
project_dir <- "C:/Users/moles/OneDrive - University of Southampton/Paleodistribution paper"
if (dir.exists(project_dir)) setwd(project_dir)
if (!file.exists("R scripts/pipeline/00_setup.R")) {
  stop("Can't find 'R scripts/pipeline/00_setup.R' from the working directory (", getwd(), "). ",
       "Set the working directory to your 'Paleodistribution paper' folder, or edit project_dir above.")
}
source("R scripts/pipeline/00_setup.R")
use_pkgs(c("tidyr", "dismo", "raster", "rJava", "ggplot2", "dplyr", "tidyverse", "sp", "terra"))

# Settings
seed          <- 2024     # set.seed(seed + genus number) before every fold assignment
quick_test    <- FALSE    # TRUE = only the first `n_test_genera` genera per period, to check everything runs
n_test_genera <- 5
n_folds       <- 4        # spatial-block folds (more folds = slower). 4 models x 9 predictors x genera = a lot of fits
block_deg     <- 40       # block size in degrees for the spatial folds
bg_buffer_km  <- 3000     # accessible area: cells within this distance of the genus's occurrences
min_occ       <- 10       # minimum occurrences per genus (sections 22) / pre-extinction (section 23)
min_occ_post  <- 5        # minimum post-extinction occurrences for the transfer test (section 23)

# CHANGE 2 (new default): critical Phi. It now also builds the phi_deficit predictor (sections 22 and 23), and is
# still used for the threshold columns in section 24. Phi = 1 is where oxygen supply just meets RESTING demand, but
# only if your Ao values are on the Deutsch/Penn scale; most animals need a higher critical Phi to stay active.
# Replace 1 with the value from your source, and keep it the same as in 05_metabolic_index.R and 06_models_phi.R.
# NULL switches phi_deficit off.
phi_crit      <- 1

# CHANGE 3 (new setting): MaxEnt feature classes; same meaning as in 06_models_phi.R.
#   "original" = settings of 02_models.R (linear + quadratic only); "hinge" = sharp steps allowed;
#   "product_hinge" = hinge and product (interaction) features allowed. Non-default modes add a suffix to every
#   output name so they never overwrite the original results. Untested against real MaxEnt.
maxent_feature_mode <- "original"
maxent_args <- switch(maxent_feature_mode,
  original      = c("noproduct", "nothreshold", "nohinge", "betamultiplier=2.0", "jackknife=TRUE"),
  hinge         = c("noautofeature", "linear", "quadratic", "noproduct", "nothreshold", "hinge",
                    "betamultiplier=2.0", "jackknife=TRUE"),
  product_hinge = c("noautofeature", "linear", "quadratic", "product", "nothreshold", "hinge",
                    "betamultiplier=2.0", "jackknife=TRUE"),
  stop("maxent_feature_mode must be \"original\", \"hinge\" or \"product_hinge\"")
)
run_tag <- if (maxent_feature_mode == "original") "" else paste0("_", maxent_feature_mode)

############################################################################################################
# Shared helpers (run these first in a new session; sections 22 to 24 use them)
############################################################################################################

to_legacy <- function(x) {          # terra SpatRaster -> raster RasterStack (dismo needs the old class)
  s <- raster::stack(lapply(as.list(x), raster::raster)); names(s) <- names(x); s
}

hav_km <- function(lon1, lat1, lon2, lat2) {   # great-circle distance, km
  r <- pi / 180
  a <- sin((lat2 - lat1) * r / 2)^2 + cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2
  2 * 6371 * asin(pmin(1, sqrt(a)))
}

# Centres of all non-NA cells of a layer, as a lon/lat matrix
valid_cell_xy <- function(layer) {
  cells <- which(!is.na(terra::values(layer)))
  xy <- terra::xyFromCell(layer, cells); colnames(xy) <- c("lon", "lat"); xy
}

# The accessible area: valid cell centres within `km` of any presence
accessible_xy <- function(valid_xy, pres_xy, km = bg_buffer_km) {
  d <- vapply(seq_len(nrow(valid_xy)), function(j) {
    min(hav_km(valid_xy[j, 1], valid_xy[j, 2], pres_xy[, 1], pres_xy[, 2]))
  }, numeric(1))
  valid_xy[d <= km, , drop = FALSE]
}

block_id <- function(xy) floor((xy[, 1] + 180) / block_deg) + 1000 * floor((xy[, 2] + 90) / block_deg)

# Assign each presence and each accessible cell to a fold by spatial block. Returns NULL if too few blocks.
make_folds <- function(pres_xy, acc_xy, k = n_folds) {
  bp <- block_id(pres_xy); ba <- block_id(acc_xy)
  blocks_p <- unique(bp)
  k_eff <- min(k, length(blocks_p))
  if (k_eff < 2) return(NULL)
  fold_of <- setNames(sample(rep(seq_len(k_eff), length.out = length(blocks_p))), blocks_p)
  extra <- setdiff(unique(ba), blocks_p)
  if (length(extra)) fold_of <- c(fold_of, setNames(sample(seq_len(k_eff), length(extra), replace = TRUE), extra))
  list(fold_p = unname(fold_of[as.character(bp)]), fold_a = unname(fold_of[as.character(ba)]), k = k_eff)
}

# Fit MaxEnt on (st_train, pres_tr, bg_tr) and score on (pres_te, bg_te) using st_test; returns AUC and TSS
fit_eval <- function(st_train, pres_tr, bg_tr, pres_te, bg_te, st_test = st_train) {
  xm  <- maxent(st_train, pres_tr, a = bg_tr, args = maxent_args)
  ev  <- evaluate(pres_te, bg_te, xm, st_test)
  thr <- threshold(ev)$spec_sens
  idx <- which(ev@t == thr)
  c(auc = ev@auc, tss = mean(ev@TPR[idx] + ev@TNR[idx] - 1))
}

# Presences on valid (non-NA) cells only, as a lon/lat matrix with genus and phylum kept alongside
valid_occ <- function(occ, layer) {
  v <- terra::extract(layer, as.matrix(occ[, c("paleolng", "paleolat")]))[, 1]
  occ[!is.na(v), ]
}

# Compare predictors across genera: Friedman test, mean rank, how often each is best, Phi vs each other predictor
# (paired Wilcoxon, Holm-corrected), and the same ranking aggregated by phylum.
rank_analysis <- function(df, metric, label) {
  w <- df %>% dplyr::select(genus, phylum, predictor, value = all_of(metric)) %>%
    pivot_wider(names_from = predictor, values_from = value) %>% drop_na()
  preds <- setdiff(names(w), c("genus", "phylum"))
  if (nrow(w) < 5 || length(preds) < 3 || !("phi" %in% preds)) {
    message(label, " (", metric, "): too few complete genera to compare (", nrow(w), ")."); return(invisible(NULL))
  }
  m <- as.matrix(w[preds])
  rk <- t(apply(-m, 1, rank, ties.method = "average")); colnames(rk) <- preds
  summ <- data.frame(predictor = preds, mean_value = colMeans(m), mean_rank = colMeans(rk),
                     share_best = vapply(preds, function(p) mean(rk[, p] == 1), numeric(1)), row.names = NULL) %>%
    arrange(mean_rank)
  others <- setdiff(preds, "phi")
  pw <- bind_rows(lapply(others, function(o) {
    data.frame(predictor = o, median_diff_phi_minus = median(w$phi - w[[o]]),
               p = suppressWarnings(wilcox.test(w$phi, w[[o]], paired = TRUE, exact = FALSE)$p.value))
  }))
  pw$p_holm <- p.adjust(pw$p, method = "holm")
  by_ph <- w %>% group_by(phylum) %>% summarise(across(all_of(preds), mean), n_genera = n(), .groups = "drop")
  best_by_phylum <- table(preds[apply(as.matrix(by_ph[preds]), 1, which.max)])
  cat("\n==", label, "|", metric, "| genera with all predictors:", nrow(w), "| phyla:", nrow(by_ph), "\n")
  cat("Friedman test p =", signif(friedman.test(m)$p.value, 3), "\n")
  print(summ, digits = 3, row.names = FALSE)
  cat("Phi vs each other predictor (positive = Phi better):\n"); print(pw, digits = 3, row.names = FALSE)
  cat("Best predictor by phylum mean (count of phyla):\n"); print(best_by_phylum)
  invisible(list(summary = summ, pairwise = pw, n = nrow(w), best_by_phylum = best_by_phylum))
}

predictor_plot <- function(df, metric, title, file) {
  d <- df %>% rename(value = all_of(metric)) %>%
    mutate(predictor = reorder(predictor, value, FUN = median), is_phi = predictor %in% c("phi", "phi_deficit"))
  p <- ggplot(d, aes(predictor, value, fill = is_phi)) +
    geom_boxplot(outlier.size = 0.8, alpha = 0.8) +
    scale_fill_manual(values = c(`TRUE` = "#E7298A", `FALSE` = "grey70"), guide = "none") +
    facet_wrap(~ period, nrow = 1, scales = "free_x") +
    labs(x = NULL, y = metric, title = title) + theme_bw() +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
  ggsave(file, p, width = 11, height = 5, dpi = 300)
  invisible(p)
}

# The pool of one-layer predictors for a period: the environmental layers, salinity and latitude, all on the
# same valid cells. Phi (phylum-specific) is added per genus.
build_pool <- function(env_stack, o2ts_stack) {
  lat_layer <- terra::mask(terra::init(env_stack[[1]], "y"), env_stack[[1]]); names(lat_layer) <- "lat"
  sal <- terra::mask(o2ts_stack[["sal"]], env_stack[[1]])
  c(env_stack, sal, lat_layer)
}

phi_layer_for <- function(phi_stack, phylum, env_stack) {
  l <- terra::mask(phi_stack[[phylum]], env_stack[[1]]); names(l) <- "phi"; l
}

# CHANGE 2 (new): the shortfall-below-phi_crit layer for one phylum (made in section 16 of 06_models_phi.R)
deficit_layer_for <- function(deficit_stack, phylum, env_stack) {
  l <- terra::mask(deficit_stack[[phylum]], env_stack[[1]]); names(l) <- "phi_deficit"; l
}

# The deficit stacks come from the 06_phi_rasters cache. Stop with a clear message if the cache is out of date.
check_deficit_cache <- function() {
  if (!is.null(phi_crit) && !exists("phi_deficit_stack_pre", envir = .GlobalEnv)) {
    stop("The cache 06_phi_rasters was made before phi_crit was added. Run section 16 of 06_models_phi.R again.")
  }
}

############################################################################################################
# SECTION 22: Every predictor on equal terms (one-layer models, spatial-block cross-validation) (slow)
############################################################################################################
# Reads cache : 04_extracted, 06_phi_rasters
# Writes cache: 07_single_predictors: single_pred_results, single_pred_failures
# Also writes : Data/single_predictor_results.csv, Plots/single_predictor_AUC.png

load_cache("04_extracted")
load_cache("06_phi_rasters")
check_deficit_cache()

run_single_predictors <- function(period, occ, env_stack, o2ts_stack, phi_stack, phi_deficit_stack = NULL) {
  pool        <- build_pool(env_stack, o2ts_stack)
  pool_legacy <- lapply(setNames(names(pool), names(pool)), function(n) to_legacy(pool[[n]]))
  valid_xy    <- valid_cell_xy(env_stack[[1]])
  occ         <- valid_occ(occ, env_stack[[1]])
  genera <- unique(occ$genus)
  if (quick_test) genera <- head(genera, n_test_genera)
  results <- list(); failures <- list()
  log_fail <- function(g, msg) failures[[length(failures) + 1]] <<- data.frame(genus = g, period = period, message = msg)

  for (i in seq_along(genera)) {
    g <- genera[i]
    d <- occ %>% filter(genus == g)
    if (nrow(d) < min_occ) next
    ph <- names(sort(table(d$phylum), decreasing = TRUE))[1]
    if (is.na(ph) || !(ph %in% names(phi_stack))) { log_fail(g, paste0("phylum '", ph, "' has no Ao/Eo values")); next }
    message(period, ": ", g, " (", ph, ", ", nrow(d), " occurrences) [", i, "/", length(genera), "]")

    pres <- as.matrix(d[, c("paleolng", "paleolat")]); colnames(pres) <- c("lon", "lat")
    acc  <- accessible_xy(valid_xy, pres)
    set.seed(seed + i)
    f <- make_folds(pres, acc)
    if (is.null(f)) { log_fail(g, "fewer than 2 spatial blocks with occurrences"); next }

    sets <- c(pool_legacy, list(phi = to_legacy(phi_layer_for(phi_stack, ph, env_stack))))
    # CHANGE 2: the threshold form of Phi, scored on exactly the same folds and background as every other predictor
    if (!is.null(phi_deficit_stack)) sets$phi_deficit <- to_legacy(deficit_layer_for(phi_deficit_stack, ph, env_stack))
    for (pn in names(sets)) {
      tryCatch({
        sc <- lapply(seq_len(f$k), function(k) {
          te_p <- pres[f$fold_p == k, , drop = FALSE]; te_a <- acc[f$fold_a == k, , drop = FALSE]
          if (nrow(te_p) < 2 || nrow(te_a) < 5) return(NULL)
          fit_eval(sets[[pn]], pres[f$fold_p != k, , drop = FALSE], acc[f$fold_a != k, , drop = FALSE], te_p, te_a)
        })
        sc <- do.call(rbind, sc)
        if (is.null(sc)) stop("no usable fold")
        results[[paste(g, pn)]] <- data.frame(genus = g, phylum = ph, period = period, predictor = pn,
                                              auc = mean(sc[, "auc"]), tss = mean(sc[, "tss"]), n_folds = nrow(sc))
      }, error = function(e) log_fail(g, paste(pn, ":", conditionMessage(e))))
    }
  }
  list(results  = bind_rows(results),
       failures = if (length(failures)) bind_rows(failures) else data.frame(genus = character(), period = character(), message = character()))
}

out_pre  <- run_single_predictors("pre",  epme_data_pre,  Env_rasters_all_pre,  o2ts_stack_pre,  phi_stack_pre,  phi_deficit_stack_pre)
out_post <- run_single_predictors("post", epme_data_post, Env_rasters_all_post, o2ts_stack_post, phi_stack_post, phi_deficit_stack_post)
single_pred_results  <- bind_rows(out_pre$results, out_post$results)
single_pred_failures <- bind_rows(out_pre$failures, out_post$failures)
write.csv(single_pred_results, paste0("Data/single_predictor_results", run_tag, ".csv"), row.names = FALSE)
if (nrow(single_pred_failures)) {
  write.csv(single_pred_failures, paste0("Data/single_predictor_failures", run_tag, ".csv"), row.names = FALSE)
  warning(nrow(single_pred_failures), " genus/predictor fit(s) failed or were skipped; see Data/single_predictor_failures", run_tag, ".csv")
}
save_cache(paste0("07_single_predictors", run_tag), c("single_pred_results", "single_pred_failures"))

############################################################################################################
# SECTION 22b: Rank the predictors
############################################################################################################
# Reads cache : 07_single_predictors
# Looks at: is Phi the best single predictor? Does it beat latitude ("lat")? Reported for pre and post, AUC and TSS.
# Read it like this: Phi is a strong single predictor only if its mean rank is lowest, it beats "lat" and the
# other predictors with small p_holm, and the by-phylum count agrees with the by-genus result.

load_cache(paste0("07_single_predictors", run_tag))
for (per in c("pre", "post")) {
  for (met in c("auc", "tss")) {
    rank_analysis(single_pred_results %>% filter(period == per), met, paste("Single predictors,", per))
  }
}
predictor_plot(single_pred_results, "auc", "One-layer models: block-CV AUC by predictor", paste0("Plots/single_predictor_AUC", run_tag, ".png"))

############################################################################################################
# SECTION 23: Transfer across the extinction (fit pre, score post)
############################################################################################################
# Reads cache : 04_extracted, 06_phi_rasters
# Writes cache: 07_transfer: transfer_results, transfer_failures
# Also writes : Data/transfer_results.csv, Plots/transfer_AUC.png
# Genera with >= min_occ pre-extinction and >= min_occ_post post-extinction occurrences. Each predictor is fitted on the
# pre-extinction occurrences (background: accessible area around them) and scored on the post-extinction occurrences
# against the post-extinction accessible area, using the POST climate layers. Also includes "o2_temp_sal" and
# "env_all" (all layers, no Phi) for reference. Post-extinction conditions can lie outside the pre-extinction range;
# MaxEnt then clamps to the training range, which is part of what is being tested.

load_cache("04_extracted")
load_cache("06_phi_rasters")
check_deficit_cache()

pool_pre  <- build_pool(Env_rasters_all_pre,  o2ts_stack_pre)
pool_post <- build_pool(Env_rasters_all_post, o2ts_stack_post)
valid_pre  <- valid_cell_xy(Env_rasters_all_pre[[1]])
valid_post <- valid_cell_xy(Env_rasters_all_post[[1]])
pre_occ  <- valid_occ(epme_data_pre,  Env_rasters_all_pre[[1]])
post_occ <- valid_occ(epme_data_post, Env_rasters_all_post[[1]])

n_pre  <- table(pre_occ$genus);  n_post <- table(post_occ$genus)
survivors <- intersect(names(n_pre)[n_pre >= min_occ], names(n_post)[n_post >= min_occ_post])
if (quick_test) survivors <- head(survivors, n_test_genera)
message("Transfer test: ", length(survivors), " genera with enough occurrences in both periods.")

transfer_results <- list(); transfer_failures <- list()
log_fail_t <- function(g, msg) transfer_failures[[length(transfer_failures) + 1]] <<- data.frame(genus = g, message = msg)

for (i in seq_along(survivors)) {
  g <- survivors[i]
  d_pre  <- pre_occ  %>% filter(genus == g)
  d_post <- post_occ %>% filter(genus == g)
  ph <- names(sort(table(c(d_pre$phylum, d_post$phylum)), decreasing = TRUE))[1]
  if (is.na(ph) || !(ph %in% names(phi_stack_pre)) || !(ph %in% names(phi_stack_post))) {
    log_fail_t(g, paste0("phylum '", ph, "' has no Ao/Eo values")); next
  }
  message("transfer: ", g, " (", ph, ") [", i, "/", length(survivors), "]")

  p_pre  <- as.matrix(d_pre[,  c("paleolng", "paleolat")]); colnames(p_pre)  <- c("lon", "lat")
  p_post <- as.matrix(d_post[, c("paleolng", "paleolat")]); colnames(p_post) <- c("lon", "lat")
  a_pre  <- accessible_xy(valid_pre,  p_pre)
  a_post <- accessible_xy(valid_post, p_post)

  phi_pre_l  <- phi_layer_for(phi_stack_pre,  ph, Env_rasters_all_pre)
  phi_post_l <- phi_layer_for(phi_stack_post, ph, Env_rasters_all_post)

  # predictor sets as (pre stack, post stack) pairs with identical layer names
  pick <- function(names_) list(pre = to_legacy(pool_pre[[names_]]), post = to_legacy(pool_post[[names_]]))
  sets <- c(lapply(setNames(names(pool_pre), names(pool_pre)), function(n) pick(n)),
            list(phi = list(pre = to_legacy(phi_pre_l), post = to_legacy(phi_post_l)),
                 o2_temp_sal = pick(c("O2", "temp", "sal")),
                 env_all = pick(names(Env_rasters_all_pre))))
  # CHANGE 2: the threshold form of Phi (pre layer to fit, post layer to score)
  if (!is.null(phi_crit)) {
    sets$phi_deficit <- list(pre  = to_legacy(deficit_layer_for(phi_deficit_stack_pre,  ph, Env_rasters_all_pre)),
                             post = to_legacy(deficit_layer_for(phi_deficit_stack_post, ph, Env_rasters_all_post)))
  }
  set.seed(seed + i)
  for (pn in names(sets)) {
    tryCatch({
      sc <- fit_eval(sets[[pn]]$pre, p_pre, a_pre, p_post, a_post, st_test = sets[[pn]]$post)
      transfer_results[[paste(g, pn)]] <- data.frame(genus = g, phylum = ph, period = "pre_to_post", predictor = pn,
                                                     auc = sc[["auc"]], tss = sc[["tss"]],
                                                     n_pre = nrow(p_pre), n_post = nrow(p_post))
    }, error = function(e) log_fail_t(g, paste(pn, ":", conditionMessage(e))))
  }
}
transfer_results  <- bind_rows(transfer_results)
transfer_failures <- if (length(transfer_failures)) bind_rows(transfer_failures) else
  data.frame(genus = character(), message = character())
write.csv(transfer_results, paste0("Data/transfer_results", run_tag, ".csv"), row.names = FALSE)
if (nrow(transfer_failures)) {
  write.csv(transfer_failures, paste0("Data/transfer_failures", run_tag, ".csv"), row.names = FALSE)
  warning(nrow(transfer_failures), " transfer fit(s) failed or were skipped; see Data/transfer_failures", run_tag, ".csv")
}
save_cache(paste0("07_transfer", run_tag), c("transfer_results", "transfer_failures"))

############################################################################################################
# SECTION 23b: Rank the predictors for transfer
############################################################################################################
# Reads cache : 07_transfer
# "o2_temp_sal" and "env_all" are in this table as reference points; they make the ranking tougher for Phi, which is
# the point. Use the comparison of "phi" with the single layers, with "lat", and with "o2_temp_sal".

load_cache(paste0("07_transfer", run_tag))
for (met in c("auc", "tss")) {
  rank_analysis(transfer_results, met, "Transfer pre -> post")
}
predictor_plot(transfer_results, "auc", "Transfer to post-extinction: AUC by predictor", paste0("Plots/transfer_AUC", run_tag, ".png"))

############################################################################################################
# SECTION 24: Phi at occupied cells vs available habitat (no MaxEnt)
############################################################################################################
# Reads cache : 04_extracted, 06_phi_rasters
# Writes      : Data/phi_occupancy_test.csv, Data/phi_occupancy_separation.csv, Plots/phi_occupied_vs_available.png
# For each phylum with Ao/Eo values and each period: Phi at the cells where it has occurrences (each cell once) vs Phi
# across every valid cell. Reported per phylum and period:
#   auc_phi            : probability that an occupied cell has higher Phi than an available cell (0.5 = no signal)
#   phi_p05_occupied   : the 5th percentile of Phi at occupied cells (a practical lower limit)
#   frac_avail_below   : share of available cells with Phi below that limit (habitat Phi would exclude)
#   frac_occ_above_crit, frac_avail_above_crit: use the phi_crit set at the top of the file (not written if NULL)
# and, for comparison, the same "separation" (AUC folded to 0.5-1) for temperature, O2 and the other layers.
# Available = all valid cells in the whole model grid, so this is not restricted to places the phylum could reach.

load_cache("04_extracted")
load_cache("06_phi_rasters")

auc_mw <- function(x_occ, x_all) {      # Mann-Whitney AUC of occupied vs available
  x_occ <- x_occ[!is.na(x_occ)]; x_all <- x_all[!is.na(x_all)]
  n1 <- length(x_occ); n2 <- length(x_all)
  if (n1 < 3 || n2 < 3) return(NA_real_)
  r <- rank(c(x_occ, x_all))
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

occupancy_for_period <- function(period, occ, env_stack, o2ts_stack, phi_stack) {
  pool <- build_pool(env_stack, o2ts_stack)
  occ  <- valid_occ(occ, env_stack[[1]])
  rows <- list(); sep_rows <- list(); dens <- list()
  for (ph in names(phi_stack)) {
    d <- occ %>% filter(phylum == ph)
    if (nrow(d) == 0) next
    phi_l <- phi_layer_for(phi_stack, ph, env_stack)
    cells <- unique(terra::cellFromXY(phi_l, as.matrix(d[, c("paleolng", "paleolat")])))
    phi_all <- terra::values(phi_l)[, 1]
    phi_occ <- phi_all[cells]; phi_occ <- phi_occ[!is.na(phi_occ)]
    if (length(phi_occ) < 5) next
    p05 <- quantile(phi_occ, 0.05, names = FALSE)
    avail <- phi_all[!is.na(phi_all)]
    row <- data.frame(phylum = ph, period = period, n_occupied_cells = length(phi_occ), n_available_cells = length(avail),
                      auc_phi = auc_mw(phi_occ, avail), phi_p05_occupied = p05,
                      frac_avail_below = mean(avail < p05))
    if (!is.null(phi_crit)) {
      row$frac_occ_above_crit   <- mean(phi_occ >= phi_crit)
      row$frac_avail_above_crit <- mean(avail >= phi_crit)
    }
    rows[[ph]] <- row

    # Same separation measure for every other layer, for comparison
    for (v in names(pool)) {
      vals <- terra::values(pool[[v]])[, 1]
      a <- auc_mw(vals[cells], vals)
      sep_rows[[paste(ph, v)]] <- data.frame(phylum = ph, period = period, variable = v, auc = a, separation = max(a, 1 - a))
    }
    sep_rows[[paste(ph, "phi")]] <- data.frame(phylum = ph, period = period, variable = "phi",
                                               auc = rows[[ph]]$auc_phi, separation = max(rows[[ph]]$auc_phi, 1 - rows[[ph]]$auc_phi))
    dens[[ph]] <- bind_rows(data.frame(phylum = ph, period = period, group = "available", phi = avail),
                            data.frame(phylum = ph, period = period, group = "occupied",  phi = phi_occ))
  }
  list(table = bind_rows(rows), sep = bind_rows(sep_rows), dens = bind_rows(dens))
}

occ_pre  <- occupancy_for_period("pre",  epme_data_pre,  Env_rasters_all_pre,  o2ts_stack_pre,  phi_stack_pre)
occ_post <- occupancy_for_period("post", epme_data_post, Env_rasters_all_post, o2ts_stack_post, phi_stack_post)
phi_occupancy <- bind_rows(occ_pre$table, occ_post$table) %>% mutate(across(where(is.numeric), ~ signif(.x, 3)))
phi_separation <- bind_rows(occ_pre$sep, occ_post$sep)
write.csv(phi_occupancy,  "Data/phi_occupancy_test.csv", row.names = FALSE)
write.csv(phi_separation, "Data/phi_occupancy_separation.csv", row.names = FALSE)
print(as.data.frame(phi_occupancy))

# Does Phi separate occupied from available cells better than the other variables? Mean separation across phyla
sep_summary <- phi_separation %>% group_by(period, variable) %>%
  summarise(n_phyla = n(), mean_separation = mean(separation, na.rm = TRUE), .groups = "drop") %>%
  arrange(period, desc(mean_separation))
print(as.data.frame(sep_summary))

dens_df <- bind_rows(occ_pre$dens, occ_post$dens) %>% mutate(period = factor(period, levels = c("pre", "post")))
if (nrow(dens_df)) {
  p <- ggplot(dens_df, aes(phi, fill = group, colour = group)) +
    geom_density(alpha = 0.35, adjust = 1.2) +
    scale_fill_manual(values = c(available = "grey60", occupied = "#E7298A")) +
    scale_colour_manual(values = c(available = "grey40", occupied = "#E7298A")) +
    facet_grid(phylum ~ period, scales = "free") +
    labs(x = "Metabolic index (Phi)", y = "Density", fill = NULL, colour = NULL,
         title = "Phi at occupied cells vs all available cells") +
    theme_bw() + theme(legend.position = "bottom")
  if (!is.null(phi_crit)) p <- p + geom_vline(xintercept = phi_crit, linetype = "dashed")
  ggsave("Plots/phi_occupied_vs_available.png", p, width = 8, height = max(4, 2 * length(unique(dens_df$phylum))), dpi = 300)
}
