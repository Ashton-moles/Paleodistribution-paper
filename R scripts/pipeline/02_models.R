############################################################################################################
# 02_models.R: collinearity tests and all the MaxEnt models
############################################################################################################
# Sections: 05 collinearity | 06a MaxEnt pre (very slow) | 06b MaxEnt post (very slow) | 06c add categories | 07 MaxEnt sans collinear (very slow)
# Needs: 01_data_prep.R run once (caches 02, 03, 04).
# Run the whole file, or select just one SECTION and run it: every section loads the caches it needs
# at its top, so it works in a fresh R session. See README.md for the run order.

# Project folder. If this path is wrong on this computer, either edit it here, or set the working directory
# yourself first (RStudio: Session > Set Working Directory > Choose Directory) and leave this line as is.
project_dir <- "C:/Users/moles/OneDrive - University of Southampton/Paleodistribution paper"
if (dir.exists(project_dir)) setwd(project_dir)
if (!file.exists("R scripts/pipeline/00_setup.R")) {
  stop("Can't find 'R scripts/pipeline/00_setup.R' from the working directory (", getwd(), "). ",
       "Set the working directory to your 'Paleodistribution paper' folder, or edit project_dir above.")
}
source("R scripts/pipeline/00_setup.R")
use_pkgs(c("dplyr", "raster", "terra", "virtualspecies", "corrplot", "sp", "dismo", "rJava", "sf"))

############################################################################################################
# SECTION 05: Collinearity tests, dendrograms, heatmaps and correlation grids
############################################################################################################
# Reads cache : 04_extracted
# Writes cache: (none; writes PNGs to Statistics/)
# NOTE: The correlation-grid block at the end selects a `DOM` column, but the colintest lists contain `POC` (bio_fparttot_POC). That block will error until you decide which variable is intended.

load_cache("04_extracted")

##########################################
# Run collinearity tests
##########################################

# (*pre*)
raster_legacy_list_colintest <- lapply(as.list(Env_rasters_colintest), raster)
worldclim_stack_colintest <- stack(raster_legacy_list_colintest)

png(filename = "Statistics/Pre-extinction Collinearity dendrogram.png", width = 8, height = 6, units = "in", res = 300)
cor_matrix_pre <- removeCollinearity(worldclim_stack_colintest, plot = TRUE, multicollinearity.cutoff = 0.7, method = "pearson")
dev.off()

stack_cor <- layerStats(worldclim_stack_colintest, 'pearson', na.rm=TRUE)
cor_mat <- stack_cor$`pearson correlation coefficient`
p_mat <- cor_mat
cross_out_mat <- ifelse(abs(cor_mat) > 0.7, 1, 0)
diag(cross_out_mat) <- 0
no_cross_lower <- matrix(0, nrow = nrow(cor_mat), ncol = ncol(cor_mat))

# (*post*)
raster_legacy_list_colintest_post <- lapply(as.list(Env_rasters_colintest_post), raster)
worldclim_stack_colintest_post <- stack(raster_legacy_list_colintest_post)

png(filename = "Statistics/Post-extinction Collinearity dendrogram.png", width = 8, height = 6, units = "in", res = 300)
cor_matrix_post <- removeCollinearity(worldclim_stack_colintest_post, plot = TRUE, multicollinearity.cutoff = 0.7, method = "pearson")
dev.off()

stack_cor_post <- layerStats(worldclim_stack_colintest_post, 'pearson', na.rm=TRUE)
cor_matrix_post <- stack_cor_post$`pearson correlation coefficient`

cross_out_matrix_post <- ifelse(abs(cor_matrix_post) > 0.7, 1, 0)

png(filename = "statistics/Pre and post extinction collinearity heatmaps.png",  width = 8, height = 6, units = "in", res = 300)
par(mfrow = c(1, 2))

cor_plot_pre <- corrplot.mixed(cor_mat, 
                               upper = "circle",
                               lower = "number",
                               p.mat = cross_out_mat, 
                               sig.level = 0.5,
                               insig = "pch",       
                               pch = "X",
                               pch.col = "black",
                               pch.cex = 1.5,
                               lower.p.mat = no_cross_lower, 
                               tl.pos = "lt",      
                               tl.col = "black",
                               lower.col = "black",
                               number.cex = 0.7,
                               cl.lim = c(-1, 1),
                               mar = c(0, 0, 2, 0)) 

mtext("Pre-Extinction", side = 3, line = 1, adj = 0.5, cex = 1.2, font = 2) 
  
  corrplot(cor_mat, 
          add = TRUE,             
          type = "lower", 
          method = "number", 
          col = "black",          
          diag = FALSE, 
          tl.pos = "n",           
          cl.pos = "n",           
          number.cex = 0.8)

# (*post*)

cor_plot_post <- corrplot.mixed(cor_matrix_post, 
               upper = "circle",
               lower = "number",
               p.mat = cross_out_matrix_post, 
               sig.level = 0.5,
               insig = "pch",       
               pch = "X",
               pch.col = "black",
               pch.cex = 1.5,
               tl.pos = "lt",      
               tl.col = "black",
               lower.col = "black",
               number.cex = 0.7,
               cl.lim = c(-1, 1),mar = c(0, 0, 2, 0)) 

  mtext("Post-Extinction", side = 3, line = 1, adj = 0.5, cex = 1.2, font = 2) 

corrplot(cor_matrix_post, 
         add = TRUE,             
         type = "lower", 
         method = "number", 
         col = "black",          
         diag = FALSE, 
         tl.pos = "n",           
         cl.pos = "n",           
         number.cex = 0.8)

cor_plot_combined <- recordPlot()
dev.off()

#########################
# Correlation grids
#########################

cor_pre <- epme_data_pre_colintest %>% select(temp, O2, pH, H2S, DOM, SO4, sal, ca, ALK, DIC, Fe, Mg, L, FeL)
cor1 = cor(cor_pre, method = "spearman")
corrplot.mixed(cor1, lower.col = "black", number.cex = .7)

cor_post <- epme_data_post_colintest_post %>% select(temp, O2, pH, H2S, DOM, SO4, sal, ca, ALK, DIC, Fe, Mg, L, FeL)
cor2 = cor(cor_post, method = "spearman")
corrplot.mixed(cor2, lower.col = "black", number.cex = .7)

############################################################################################################
# SECTION 06a: MaxEnt per genus, pre-extinction (slow)
############################################################################################################
# Reads cache : 04_extracted
# Writes cache: 06a_enm_pre: ENM_results_pre (raw MaxEnt results)

load_cache("04_extracted")

#################################################################################################
# Plot EMNs and save maxent results
#################################################################################################

# Run maxent (*pre*)
genera_pre <- unique(epme_data_pre$genus)
results_list_pre <- list()

# Convert the terra SpatRaster into a list of old 'Raster' objects
raster_legacy_list2 <- lapply(as.list(Env_rasters_all_pre), raster)

# Stack them into a RasterStack
worldclim_stack <- stack(raster_legacy_list2)
env_vars <- names(worldclim_stack)
names(worldclim_stack) <- names(Env_rasters_all_pre)

cor_matrix <- removeCollinearity(worldclim_stack, plot = TRUE, multicollinearity.cutoff = 0.7)

# Loop over all genera 
for (i in 1:length(genera_pre)) {  
  genus_name <- genera_pre[i]
  var_data <- epme_data_pre %>% filter(genus == genus_name)
  
  if (nrow(var_data) < 10) next
  
  varpoints <- as.matrix(var_data[, c('paleolng', 'paleolat')])
  group <- kfold(var_data, 10)
  pres_train <- varpoints[group != 1, ]
  pres_test <- varpoints[group == 1, ]  
  
  tryCatch({
    # Generate background points
    backg2 <- randomPoints(worldclim_stack, n=10000)
    colnames(backg2) <- c("lon","lat")
    group_backg2 <- kfold(backg2, 10)  
    backg_train2 <- backg2[group_backg2 != 1, ]
    backg_test2 <- backg2[group_backg2 == 1, ]
    
    # Run maxent
    xm <- maxent(worldclim_stack, pres_train, args = c("noproduct", "nothreshold", "nohinge", "betamultiplier=2.0", "jackknife=TRUE"))
    
    png(filename = paste0("response_curves_pre/", genus_name, "_response_curves.png"),
        width = 10, height = 8, units = "in", res = 300)
    response(xm)
    dev.off()
    
    eval_result <- evaluate(pres_test, backg_test2, xm, worldclim_stack)

    # Tss
    thr_table <- threshold(eval_result)
    best_thr <- thr_table$spec_sens
    idx <- which(eval_result@t == best_thr)
    current_tss <- eval_result@TPR[idx] + eval_result@TNR[idx] - 1
    
    #Plot prediction
    p <- predict(worldclim_stack, xm, progress='')

    png(filename = paste0("ENM_prediction_plots_pre/", genus_name, "_distribution_pre.png"),
        width = 12, height = 5, units = "in", res = 300)

    plot(p, main = paste(genus_name, "Pre-Extinction Habitat- Pre-Extinction\nAUC:",
                         round(eval_result@auc, 3)))
    points(pres_train, pch = 20, cex = 0.5, col = "black")

    dev.off()
    
    # Extract all maxent results
    all_results_pre <- xm@results[, 1]
    names(all_results_pre) <- rownames(xm@results)
    
    # Extract evaluation metrics
    eval_metrics <- c(
      test_AUC = eval_result@auc,
      test_TSS = current_tss,
      test_cor = eval_result@cor,
      test_pcor = eval_result@pcor,
      np = eval_result@np,  
      na = eval_result@na   
    )
    
    # Combine everything into one data frame row
    results_list_pre[[genus_name]] <- data.frame(
      genus = genus_name,
      t(all_results_pre),
      t(eval_metrics)
    )
  }, error = function(e) NULL)
}

# Save as data frame and csv
ENM_results_pre <- bind_rows(results_list_pre)
write.csv(ENM_results_pre,"Data/ENM_results_pre_all.csv", row.names = FALSE)

save_cache("06a_enm_pre", "ENM_results_pre")

############################################################################################################
# SECTION 06b: MaxEnt per genus, post-extinction (slow)
############################################################################################################
# Reads cache : 04_extracted
# Writes cache: 06b_enm_post: ENM_results_post (raw MaxEnt results)

load_cache("04_extracted")

#####################
# Run maxent (*post*)
#####################

genera_post <- unique(epme_data_post$genus)
results_list_post <- list()

# Convert the terra SpatRaster into a list of old 'Raster' objects
raster_legacy_list3 <- lapply(as.list(Env_rasters_all_post), raster)

# Stack them into a RasterStack
worldclim_stack3 <- stack(raster_legacy_list3)
names(worldclim_stack3) <- names(Env_rasters_all_post)

cor_matrix <- removeCollinearity(worldclim_stack3, plot = TRUE, multicollinearity.cutoff = 0.7) 


for (i in 1:length(genera_post)) { 
  genus_name <- genera_post[i]
  var_data <- epme_data_post %>% filter(genus == genus_name)
  
  if (nrow(var_data) < 10) next
  
  varpoints <- as.matrix(var_data[, c('paleolng', 'paleolat')])
  group <- kfold(var_data, 10)
  pres_train <- varpoints[group != 1, ]
  pres_test <- varpoints[group == 1, ]  
  
  tryCatch({
    # Generate background points
    backg3 <- randomPoints(worldclim_stack3, n=10000)
    colnames(backg3) <- c("lon","lat")
    group_backg3 <- kfold(backg3, 10)  
    backg_train3 <- backg3[group_backg3 != 1, ]
    backg_test3 <- backg3[group_backg3 == 1, ]
    
    # Run maxent
    xm <- maxent(worldclim_stack3, pres_train, args = c("noproduct", "nothreshold", "nohinge", "betamultiplier=2.0", "jackknife=TRUE"))
    
    png(filename = paste0("response_curves_post/", genus_name, "_response_curves.png"),
        width = 10, height = 8, units = "in", res = 300)
    response(xm)
    dev.off()
    
    
    # Evaluate model
    eval_result <- evaluate(pres_test, backg_test3, xm, worldclim_stack3)

    # Tss
    thr_table <- threshold(eval_result)
    best_thr <- thr_table$spec_sens
    idx <- which(eval_result@t == best_thr)
    current_tss <- eval_result@TPR[idx] + eval_result@TNR[idx] - 1
    
    # Plot prediction
    p <- predict(worldclim_stack3, xm, progress='')
    png(filename = paste0("ENM_prediction_plots_post/", genus_name, "_distribution_post.png"),
        width = 12, height = 5, units = "in", res = 300)

    plot(p, main = paste(genus_name, "Post-Extinction Habitat- Post-Extinction\nAUC:",
                         round(eval_result@auc, 3)))
    points(pres_train, pch = 20, cex = 0.5, col = "black")

    dev.off()

    # Extract all maxent results
    all_results_post <- xm@results[, 1]
    names(all_results_post) <- rownames(xm@results)
    
    # Extract evaluation metrics
    eval_metrics <- c(
      test_AUC = eval_result@auc,
      test_TSS = current_tss,
      test_cor = eval_result@cor,
      test_pcor = eval_result@pcor,
      np = eval_result@np,
      na = eval_result@na
    )
    
    # Combine everything into one data frame row
    results_list_post[[genus_name]] <- data.frame(
      genus = genus_name,
      t(all_results_post),
      t(eval_metrics)
      )
    
  }, error = function(e) NULL)
}

# Save as data frame and csv
ENM_results_post <- bind_rows(results_list_post)
write.csv(ENM_results_post,"Data/ENM_results_post.csv", row.names = FALSE)

save_cache("06b_enm_post", "ENM_results_post")

############################################################################################################
# SECTION 06c: Attach phylum/diet/motility/vision/life-habit columns to the MaxEnt results
############################################################################################################
# Reads cache : 04_extracted, 06a_enm_pre, 06b_enm_post
# Writes cache: 06c_enm_final: ENM_results_pre, ENM_results_post
# NOTE: select(21:25, 119:122) picks columns by position. It is unchanged, but breaks if the column layout of epme_data changes; selecting by name would be safer.

load_cache("04_extracted")
load_cache("06a_enm_pre")
load_cache("06b_enm_post")

########################
# Add columns to results
########################

# Add catagories to enm results and filter out NAs
genus_and_life_history_pre <- epme_data_pre %>% select(21:25, 119:122)
genus_and_life_history_pre <- unique(genus_and_life_history_pre)
genus_and_life_history_post<- epme_data_post %>% select(21:25, 119:122)
genus_and_life_history_post <- unique(genus_and_life_history_post)


ENM_results_pre <- ENM_results_pre %>% left_join(genus_and_life_history_pre, by = "genus")
ENM_results_post <- ENM_results_post %>% left_join(genus_and_life_history_post, by = "genus")

ENM_results_pre <- ENM_results_pre %>% filter(!is.na(test_cor.cor))
ENM_results_post <- ENM_results_post %>% filter(!is.na(test_cor.cor))

save_cache("06c_enm_final", c("ENM_results_pre", "ENM_results_post"))

############################################################################################################
# SECTION 07: MaxEnt with collinear variables removed (slow)
############################################################################################################
# Reads cache : 03_climate, 04_extracted
# Writes cache: 07_enm_sans: ENM_results_pre_sans_o2, ENM_results_pre_sans_temp, ENM_results_post_sans_o2, ENM_results_post_sans_ph

load_cache("03_climate")
load_cache("04_extracted")

############################################################################################################
# EMN with collinear vars removed
############################################################################################################

pre_sans_o2_results <- process_env_set(env_datasets_sans_o2, epme_data_pre, template_rast)
epme_data_pre_sans_o2 <- pre_sans_o2_results$occ
Env_rasters_pre_sans_o2 <- mask_negative_O2(pre_sans_o2_results$stack, lvl2_O2_1, template_rast)

pre_sans_temp_results <- process_env_set(env_datasets_sans_temp, epme_data_pre, template_rast)
epme_data_pre_sans_temp <- pre_sans_temp_results$occ
Env_rasters_pre_sans_temp <- mask_negative_O2(pre_sans_temp_results$stack, lvl2_O2_1, template_rast)

post_sans_o2_results <- process_env_set(env_datasets_sans_o2_post, epme_data_post, template_rast)
epme_data_post_sans_o2 <- post_sans_o2_results$occ
Env_rasters_post_sans_o2 <- mask_negative_O2(post_sans_o2_results$stack, lvl2_O2_3, template_rast)

post_sans_pH_results <- process_env_set(env_datasets_sans_pH_post, epme_data_post, template_rast)
epme_data_post_sans_pH <- post_sans_pH_results$occ
Env_rasters_post_sans_pH <- mask_negative_O2(post_sans_pH_results$stack, lvl2_O2_3, template_rast)


# NOTE: post_sans_o2 and post_sans_ph use occ = epme_data_post (not the matching *_sans_* occurrence sets).
# Kept exactly as in the original; change only if that was not intended.
# Run the ENM
scenarios <- list(
  "pre_sans_o2"   = list(stack = Env_rasters_pre_sans_o2,   occ = epme_data_pre_sans_o2),
  "pre_sans_temp" = list(stack = Env_rasters_pre_sans_temp, occ = epme_data_pre_sans_temp),
  "post_sans_o2"  = list(stack = Env_rasters_post_sans_o2, occ = epme_data_post),
  "post_sans_ph"  = list(stack = Env_rasters_post_sans_pH, occ = epme_data_post)
)

for (scen_name in names(scenarios)) {
  
  message(paste("--- Running Scenario:", scen_name, "---"))
  
  current_stack_raw <- scenarios[[scen_name]]$stack
  current_occ_data  <- scenarios[[scen_name]]$occ
  
  raster_legacy_list <- lapply(as.list(current_stack_raw), raster)
  worldclim_stack    <- stack(raster_legacy_list)
  
  genera_list <- unique(current_occ_data$genus)
  results_list <- list()
  
  for (i in 1:length(genera_list)) {
    genus_name <- genera_list[i]
    var_data <- current_occ_data %>% filter(genus == genus_name)
    
    if (nrow(var_data) < 10) next
    
    varpoints <- as.matrix(var_data[, c('paleolng', 'paleolat')])
    group <- kfold(var_data, 10)
    pres_train <- varpoints[group != 1, ]
    pres_test  <- varpoints[group == 1, ]  
    
    tryCatch({
      backg_points <- randomPoints(worldclim_stack, n=10000)
      colnames(backg_points) <- c("lon","lat")
      group_backg <- kfold(backg_points, 10)  
      backg_test  <- backg_points[group_backg == 1, ]
      
      xm <- maxent(worldclim_stack, pres_train, 
                   args = c("noproduct", "nothreshold", "nohinge", "betamultiplier=2.0", "jackknife=TRUE"))
      
      eval_result <- evaluate(pres_test, backg_test, xm, worldclim_stack)
      
      thr_table <- threshold(eval_result)
      best_thr  <- thr_table$spec_sens 
      idx       <- which(eval_result@t == best_thr)
      current_tss <- eval_result@TPR[idx] + eval_result@TNR[idx] - 1
      
      all_results <- xm@results[, 1]
      
      results_list[[genus_name]] <- data.frame(
        genus = genus_name,
        scenario = scen_name,
        t(all_results),
        test_AUC = eval_result@auc,
        test_TSS = current_tss,
        test_cor = eval_result@cor
      )
      
    }, error = function(e) NULL)
  }
  
  final_df_name <- paste0("ENM_results_", scen_name)
  assign(final_df_name, bind_rows(results_list), envir = .GlobalEnv)
  
  write.csv(get(final_df_name), paste0("Data/",final_df_name, ".csv"), row.names = FALSE)
}

save_cache("07_enm_sans", c("ENM_results_pre_sans_o2", "ENM_results_pre_sans_temp",
                            "ENM_results_post_sans_o2", "ENM_results_post_sans_ph"))
