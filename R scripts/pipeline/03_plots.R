############################################################################################################
# 03_plots.R: all figures
############################################################################################################
# Sections: 08 context maps and line charts | 09 importance box plots | 10 plots by category (+ tests) | 11 survivor migration
# Needs: 01_data_prep.R and 02_models.R run once.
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
use_pkgs(c("sf", "ggplot2", "paletteer", "dplyr", "tidyverse", "PaleoClimR", "patchwork", "tidyr", "ggpattern", "FSA", "exactRankTests"))

############################################################################################################
# SECTION 08: Context plots: occurrence maps, climate maps, category line charts
############################################################################################################
# Reads cache : 02_split, 04_extracted
# Writes cache: (none; writes PNGs to Plots/)
# NOTE: The sanity plot uses the un-extracted occurrences (as in the original), so 02_split is loaded first and 04_extracted afterwards for the maps.

load_cache("02_split")

# Plot occurrences, sanity check #
# Use var with no data to act as blank map 
lvl2_blank_1 <- cGENIE.data(var = "bio_fparttot_CaCO3", experiment = exp1, depth.level = 2)
lvl2_blank_map <- cGENIE.map(var = "bio_fparttot_CaCO3", experiment = exp1, depth.level = 2, dims = 3, min.value = 6, max.value = 8, intervals = .2, unit.factor = 1, scale.label = NA)

# Make as a sf object
sf <- st_as_sf(epme_data_pre, coords = c("paleolng", "paleolat"), crs = 4326)

# Plot
lvl2_blank_map <- lvl2_blank_map + geom_sf(data = sf, col = "black", size = 4, alpha = 1, pch = 20) +
  labs(title = "pre-extinction occurences")

ggsave(
  filename = "Plots/pre-extinction occurences plot.png",
  plot = lvl2_blank_map,
  width = 8,
  height = 6,
  dpi = 300
)

load_cache("04_extracted")

##################################################################################################################
# Generate plots - context plots
#################################################################################################################

#################
# Occurrence maps
#################

# Use var with no data to act as blank map 
lvl2_blank_1 <- cGENIE.data(var = "bio_fparttot_CaCO3", experiment = exp1, depth.level = 2)
lvl2_blank_map <- cGENIE.map(var = "bio_fparttot_CaCO3", experiment = exp1, depth.level = 2, dims = 3, min.value = 6, max.value = 8, intervals = .2, unit.factor = 1, scale.label = NA)

# Make as a sf object
sf_pre <- st_as_sf(epme_data_pre, coords = c("paleolng", "paleolat"), crs = 4326)
sf_post <- st_as_sf(epme_data_post, coords = c("paleolng", "paleolat"), crs = 4326)

# Plot
lvl2_blank_map_pre <- lvl2_blank_map + geom_sf(data = sf_pre, col = "red", size = 4, alpha = 1, pch = 20)
lvl2_blank_map_post <- lvl2_blank_map + geom_sf(data = sf_post, col = "red", size = 5, alpha = 0.3, pch = 20)

# Stitch together
occurrence_maps <- (lvl2_blank_map_pre | lvl2_blank_map_post) + 
                    plot_annotation(
                      title = "occurrencees of end-Permian ectotherms",
                      subtitle = "Pre-extinction(left) vs Post-extinction(right)"
                      )
ggsave("Plots/occurrence_maps.png", width = 15, height = 19, dpi = 600)



####################
# Climate model maps
####################

lvl2_O2_map <- cGENIE.map(var = "ocn_O2", experiment = exp1, depth.level = 2, dims = 3, min.value = 0, max.value = 300, intervals = 30, unit.factor = 1e6, scale.label = "Oxygen (\u00B5mol/kg)", palette_name = paletteer::paletteer_c("grDevices::PuBuGn", 4, direction = 1)) + labs(title = "Pre-extinction")
lvl2_temp_map <- cGENIE.map(var = "ocn_temp", experiment = exp1, depth.level = 2, dims = 3, min.value = 0, max.value = 32, intervals = 2, unit.factor = 1, scale.label = "Temp (°C)", palette_name = paletteer::paletteer_c("viridis::inferno", 30, direction = 1))
lvl2_pH_map <- cGENIE.map(var = "misc_pH", experiment = exp1, depth.level = 2, dims = 3, min.value = 6.4, max.value = 7.6, intervals = 0.1, unit.factor = 1, scale.label = "pH", palette_name = paletteer::paletteer_c("grDevices::Reds", 30, direction = 1))
lvl2_DOM_map <- cGENIE.map(var = "ocn_DOM_C", experiment = exp1, depth.level = 2, dims = 3, min.value = 0, max.value = 45, intervals = 5, unit.factor = 1e6, scale.label = "DOM: carbon (mol kg-1)", palette_name = paletteer::paletteer_c("grDevices::Greens", 30, direction = -1))
lvl2_H2S_map <- cGENIE.map(var = "ocn_H2S", experiment = exp1, depth.level = 2, dims = 3, min.value = 0, max.value = 500, intervals = 50, unit.factor = 1e6, scale.label = "H2S (mol kg-1)", palette_name = paletteer::paletteer_d("ggsci::amber_material", 10, direction = 1))
lvl2_SO4_map <- cGENIE.map(var = "ocn_SO4", experiment = exp1, depth.level = 2, dims = 3, min.value = 0.027, max.value = 0.035, intervals = 0.002, unit.factor = 1, scale.label = "SO4 (mol kg-1)", palette_name = paletteer::paletteer_c("grDevices::RdPu", 30, direction = -1))

final_comparison <- lvl2_O2_map + lvl2_temp_map + lvl2_pH_map + lvl2_DOM_map + lvl2_H2S_map + lvl2_SO4_map

# DISABLED: exp1 is a folder path (a character string), so exp1$ocn_O2 always errors.
# terra::writeRaster(exp1$ocn_O2, "Oxygen_Map.tif")
# To export the O2 map as a raster, use e.g.:
# terra::writeRaster(cGENIE_df_to_raster(lvl2_O2_1, template_rast = template_rast), "Oxygen_Map.tif")  # needs 03_climate

# post
lvl2_O2_map_3 <- cGENIE.map(var = "ocn_O2", experiment = exp3, depth.level = 2, dims = 3, min.value = 0, max.value = 300, intervals = 30, unit.factor = 1e6, scale.label = "Oxygen (\u00B5mol/kg)", palette_name = paletteer::paletteer_c("grDevices::PuBuGn", 4, direction = 1)) + labs(title = "Post-extinction")
lvl2_temp_map_3 <- cGENIE.map(var = "ocn_temp", experiment = exp3, depth.level = 2, dims = 3, min.value = 0, max.value = 32, intervals = 2, unit.factor = 1, scale.label = "Temp (°C)", palette_name = paletteer::paletteer_c("viridis::inferno", 30, direction = 1))
lvl2_pH_map_3 <- cGENIE.map(var = "misc_pH", experiment = exp3, depth.level = 2, dims = 3, min.value = 6.4, max.value = 7.6, intervals = 0.1, unit.factor = 1, scale.label = "pH", palette_name = paletteer::paletteer_c("grDevices::Reds", 30, direction = 1))
lvl2_DOM_map_3 <- cGENIE.map(var = "ocn_DOM_C", experiment = exp3, depth.level = 2, dims = 3, min.value = 0, max.value = 45, intervals = 5, unit.factor = 1e6, scale.label = "DOM: carbon (mol kg-1)", palette_name = paletteer::paletteer_c("grDevices::Greens", 30, direction = -1))
lvl2_H2S_map_3 <- cGENIE.map(var = "ocn_H2S", experiment = exp3, depth.level = 2, dims = 3, min.value = 0, max.value = 500, intervals = 50, unit.factor = 1e6, scale.label = "H2S (mol kg-1)", palette_name = paletteer::paletteer_d("ggsci::amber_material", 10, direction = 1))
lvl2_SO4_map_3 <- cGENIE.map(var = "ocn_SO4", experiment = exp3, depth.level = 2, dims = 3, min.value = 0.027, max.value = 0.035, intervals = 0.002, unit.factor = 1, scale.label = "SO4 (mol kg-1)", palette_name = paletteer::paletteer_c("grDevices::RdPu", 30, direction = -1))

final_comparison_3 <- lvl2_O2_map_3 + lvl2_temp_map_3 + lvl2_pH_map_3 + lvl2_DOM_map_3 + lvl2_H2S_map_3 + lvl2_SO4_map_3

# Stitch together
o2_maps <- lvl2_O2_map + lvl2_O2_map_3
temp_maps <- lvl2_temp_map + lvl2_temp_map_3
pH_maps <- lvl2_pH_map + lvl2_pH_map_3
DOM_maps <- lvl2_DOM_map + lvl2_DOM_map_3
H2S_maps <- lvl2_H2S_map + lvl2_H2S_map_3
SO4_maps <- lvl2_SO4_map + lvl2_SO4_map_3

final_comparison_both <- o2_maps / temp_maps / pH_maps / DOM_maps / H2S_maps / SO4_maps
final_comparison_both 

ggsave("Plots/final_comparison_env_maps.png", width = 15, height = 19, dpi = 600)

######################
# Category line charts
######################

epme_data_pre$stg <- factor(epme_data_pre$stg, levels = c("48", "49", "50", "51", "52", "53", "54"))
epme_data_post$stg <- factor(epme_data_post$stg, levels = c("48", "49", "50", "51", "52", "53", "54"))

stage_order <- c("Wordian", "Capitanian", "Wuchiapingian", "Changhsingian", "Induan", "Olenekian", "Anisian")

# Phylum 
percentage_data <- epme_data %>%
  group_by(stage, phylum) %>% 
  summarise(count = n(), .groups = 'drop') %>%
  group_by(stage) %>%
  mutate(percent = (count / sum(count)) * 100) %>%
  ungroup()

percentage_data$stage <- factor(percentage_data$stage, levels = stage_order)

phylum_line_plot <- ggplot(percentage_data, aes(x = stage, 
                                                y = percent, 
                                                color = phylum, 
                                                group = phylum)) +
  geom_line(size = 1.8, alpha = 0.8) +
  geom_point(size = 3) +
  geom_vline(xintercept = 4.5, linetype = "dashed", color = "red", alpha = 0.6) +
  annotate("text", x = 4.6, y = 90, label = "PT Boundary", color = "red", hjust = 0, alpha = 0.6) +
  scale_color_viridis_d(option = "turbo") + 
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "right",
    legend.text = element_text(size = 18),
    legend.title = element_text(size = 18),
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 18),
    axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)
    
  ) +
  labs(
    title = "A)",
    x = "Geological Stage",
    y = "Relative Abundance (%)",
    color = "Phylum"
  )

# Motility
percentage_data <- epme_data %>%
  group_by(stage, motility) %>% 
  summarise(count = n(), .groups = 'drop') %>%
  group_by(stage) %>%
  mutate(percent = (count / sum(count)) * 100) %>%
  ungroup()

percentage_data$stage <- factor(percentage_data$stage, levels = stage_order)


motility_line_plot <- ggplot(percentage_data, aes(x = stage, 
                                                  y = percent, 
                                                  color = motility, 
                                                  group = motility)) +
  geom_line(size = 1.8, alpha = 0.8) +
  geom_point(size = 3) +
  geom_vline(xintercept = 4.5, linetype = "dashed", color = "red", alpha = 0.6) +
  annotate("text", x = 4.7, y = 90, label = "PT Boundary", color = "red", hjust = 0, alpha = 0.6) +
  scale_color_viridis_d(option = "turbo") + 
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "right",
    legend.text = element_text(size = 18),
    legend.title = element_text(size = 18),
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 18),
    axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)
    
  ) +
  labs(
    title = "B)",
    y = "Relative Abundance (%)",
    x = "Geological Stage",
    color = "Motility"
  )

# life habit
percentage_data <- epme_data %>%
  group_by(stage, life_habit) %>% 
  summarise(count = n(), .groups = 'drop') %>%
  group_by(stage) %>%
  mutate(percent = (count / sum(count)) * 100) %>%
  ungroup()

percentage_data$stage <- factor(percentage_data$stage, levels = stage_order)


life_habit_line_plot <- ggplot(percentage_data, aes(x = stage, 
                                                    y = percent, 
                                                    color = life_habit, 
                                                    group = life_habit)) +
  geom_line(size = 1.8, alpha = 0.8) +
  geom_point(size = 3) +
  geom_vline(xintercept = 4.5, linetype = "dashed", color = "red", alpha = 0.6) +
  annotate("text", x = 4.7, y = 90, label = "PT Boundary", color = "red", hjust = 0, alpha = 0.6) +
  scale_color_viridis_d(option = "turbo") + 
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "right",
    legend.text = element_text(size = 18),
    legend.title = element_text(size = 18),
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 18),
    axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)
    
  ) +
  labs(
    title = "E)",
    y = "Relative Abundance (%)",
    x = "Geological Stage",
    color = "Life habit"
  )

# Vision
percentage_data <- epme_data %>%
  filter(vision != "unknown") %>%
  group_by(stage, vision) %>% 
  summarise(count = n(), .groups = 'drop') %>%
  group_by(stage) %>%
  mutate(percent = (count / sum(count)) * 100) %>%
  ungroup()

percentage_data$stage <- factor(percentage_data$stage, levels = stage_order)


vision_line_plot <- ggplot(percentage_data, aes(x = stage, 
                                                y = percent, 
                                                color = vision, 
                                                group = vision)) +
  geom_line(size = 1.8, alpha = 0.8) +
  geom_point(size = 3) +
  geom_vline(xintercept = 4.5, linetype = "dashed", color = "red", alpha = 0.6) +
  annotate("text", x = 4.7, y = 90, label = "PT Boundary", color = "red", hjust = 0, alpha = 0.6) +
  scale_color_viridis_d(option = "turbo") + 
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "right",
    legend.text = element_text(size = 18),
    axis.title = element_text(size = 18),
    legend.title = element_text(size = 18),
    axis.text = element_text(size = 18),
    axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)
    
  ) +
  labs(
    title = "C)",
    y = "Relative Abundance (%)",
    x = "Geological Stage",
    color = "Vision"
  )

# diet
percentage_data <- epme_data %>%
  group_by(stage, diet) %>% 
  summarise(count = n(), .groups = 'drop') %>%
  group_by(stage) %>%
  mutate(percent = (count / sum(count)) * 100) %>%
  ungroup()

percentage_data$stage <- factor(percentage_data$stage, levels = stage_order)

diet_line_plot <- ggplot(percentage_data, aes(x = stage, 
                                              y = percent, 
                                              color = diet, 
                                              group = diet)) +
  geom_line(size = 1.8, alpha = 0.8) +
  geom_point(size = 3) +
  geom_vline(xintercept = 4.5, linetype = "dashed", color = "red", alpha = 0.6) +
  annotate("text", x = 4.7, y = 90, label = "PT Boundary", color = "red", hjust = 0, alpha = 0.6) +
  scale_color_viridis_d(option = "turbo") + 
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "right",
    legend.text = element_text(size = 18),
    legend.title = element_text(size = 18),
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 18),
    axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)
    
  ) +
  labs(
    title = "D)",
    y = "Relative Abundance (%)",
    x = "Geological Stage",
    color = "Diet"
  )

design <- "
  AA
  BC
  DE
"

# Assemble plots
line_plots_final <- phylum_line_plot + 
  motility_line_plot + vision_line_plot + 
  diet_line_plot + life_habit_line_plot + 
  plot_layout(design = design)

ggsave("Plots/line_plots_final.png", width = 16, height = 20, dpi = 600)

############################################################################################################
# SECTION 09: Importance box plots: pre vs post, and without collinear variables
############################################################################################################
# Reads cache : 06c_enm_final, 07_enm_sans
# Writes cache: 09_importance: pre_data, post_data, combined_importance, importance_long_*, *_filtered_auc

load_cache("06c_enm_final")
load_cache("07_enm_sans")

#########################################################################################################
# Plots - results
#########################################################################################################


##########################
# Box plot - pre vs post 
##########################

my_colors <- c(
  "temp" = "gold",
  "O2"   = "cadetblue",
  "pH"   = "red3",
  "H2S"  = "darkorange1",
  "POC"  = "green4",
  "SO4"  = "purple"
)
# Prep Data
pre_data <- ENM_results_pre %>% filter(test_AUC >= 0.8 & test_AUC < 1) %>%
  mutate(Epoch = "Pre-Extinction") %>% dplyr::select(genus, Epoch, ends_with(".permutation.importance"))

post_data <- ENM_results_post %>% filter(test_AUC >= 0.8 & test_AUC < 1) %>%
  mutate(Epoch = "Post-Extinction") %>% dplyr::select(genus, Epoch, ends_with(".permutation.importance"))

############ Seperate plots
##Pre

pre_data_long <- pre_data %>% pivot_longer(
  cols = starts_with("temp"):ends_with(".importance"), 
  names_to = "Variable",
  values_to = "Importance"
) %>%
  mutate(Variable = gsub(".permutation.importance", "", Variable))

ggplot(pre_data_long, aes(x = reorder(Variable, Importance, FUN = median), y = Importance, fill = Variable)) +
  geom_boxplot(
    alpha = 0.7, 
    outlier.shape = NA
  ) +
  scale_x_discrete(labels = c(
    "temp" = "Temperature",
    "POC"  = "Particulate Organic Carbon",
    "SO4"  = "Sulfate",
    "pH"   = "pH",
    "O2"   = "Diss. Oxygen",
    "H2S"  = "Hydrogen Sulfide"
  )) +
  scale_fill_manual(values = my_colors) +
  scale_color_manual(values = my_colors) +
  scale_y_continuous(trans = "pseudo_log", breaks = c(0, 1, 10, 50, 100)) +
  coord_flip() +
  labs(
    title = "ENM results pre",
    subtitle = NULL,
    x = "Environmental Variable",
    y = "Permutation Importance (%)"
  ) +
  theme_bw()

############ Seperate plots
##Post

post_data_long <- post_data %>% pivot_longer(
  cols = starts_with("temp"):ends_with(".importance"), 
  names_to = "Variable",
  values_to = "Importance"
) %>%
  mutate(Variable = gsub(".permutation.importance", "", Variable))

ggplot(post_data_long, aes(x = reorder(Variable, Importance, FUN = median), y = Importance, fill = Variable)) +
  geom_boxplot(
    alpha = 0.7, 
    outlier.shape = NA
  ) +
  scale_x_discrete(labels = c(
    "temp" = "Temperature",
    "POC"  = "Particulate Organic Carbon",
    "SO4"  = "Sulfate",
    "pH"   = "pH",
    "O2"   = "Diss. Oxygen",
    "H2S"  = "Hydrogen Sulfide"
  )) +
  scale_fill_manual(values = my_colors) +
  scale_color_manual(values = my_colors) +
  scale_y_continuous(trans = "pseudo_log", breaks = c(0, 1, 10, 50, 100)) +
  coord_flip() +
  labs(
    title = "ENM results post",
    subtitle = NULL,
    x = "Environmental Variable",
    y = "Permutation Importance (%)"
  ) +
  theme_bw()


# Combine
combined_importance <- bind_rows(pre_data, post_data) %>%
  pivot_longer(
    cols = starts_with("temp"):ends_with(".importance"), 
    names_to = "Variable",
    values_to = "Importance"
  ) %>%
  mutate(Variable = gsub(".permutation.importance", "", Variable))

combined_importance$Epoch <- factor(combined_importance$Epoch, levels = c("Post-Extinction", "Pre-Extinction"))

ggplot(combined_importance, aes(x = reorder(Variable, Importance, FUN = median), y = Importance, fill = Variable)) +
  geom_boxplot_pattern(
    aes(pattern = Epoch),
    pattern_color = "black",     
    pattern_fill = "black",
    pattern_angle = 45,          
    pattern_density = 0.2,       
    pattern_spacing = 0.03,      
    alpha = 0.7, 
    outlier.shape = NA
  ) +
  scale_pattern_manual(values = c("Pre-Extinction" = "none", "Post-Extinction" = "stripe")) +
  scale_x_discrete(labels = c(
    "temp" = "Temperature",
    "DOM"  = "Diss. Organic Matter",
    "SO4"  = "Sulfate",
    "pH"   = "pH",
    "O2"   = "Diss. Oxygen",
    "H2S"  = "Hydrogen Sulfide"
  )) +
    scale_fill_manual(values = my_colors) +
  scale_color_manual(values = my_colors) +
  guides(
    fill = "none", 
    pattern = guide_legend(
      title = "Age",
      override.aes = list(
        fill = "white",      
        pattern = c("stripe", "none"),
        alpha = 1           
      )
    )
  ) +
  scale_y_continuous(trans = "pseudo_log", breaks = c(0, 1, 10, 50, 100)) +
  coord_flip() +
  labs(
    title = NULL,
    subtitle = NULL,
    x = "Environmental Variable",
    y = "Permutation Importance (%)"
  ) +
  theme_bw() +
  theme(legend.position = "bottom",
        legend.box = "horizontal",
          panel.grid.minor = element_blank(),
          strip.background = element_rect(fill = "white"),
          axis.text = element_text(color = "black", size = 10),
          axis.title = element_text(face = "bold")
        )

ggsave(filename = "Environmental drivers of distribution Pre vs Post Extinction.png",path =  "C:/Dissertation/Dissertation/Actual final plots", width = 10, height = 8)

#########################
# Without colinearity 
#########################

# No temp (*pre*)
ENM_results_pre_sans_temp_filtered_auc <- ENM_results_pre_sans_temp %>%
  filter(test_AUC >= 0.8 & test_AUC < 1)

# Combine them back together
importance_long_pre_sans_temp <- ENM_results_pre_sans_temp_filtered_auc %>%
  dplyr::select(genus, ends_with(".permutation.importance")) %>%
  pivot_longer(
    cols = -c(genus),
    names_to = "Variable",
    values_to = "Importance"
  ) %>%
  mutate(Variable = gsub(".permutation.importance", "",Variable)) 

# Skip if no data
# (was `next`, which errors outside a loop; now just warns)
if (nrow(importance_long_pre_sans_temp) == 0) {
  warning("importance_long_pre_sans_temp is empty; the plot below will be empty.")
}

comparisons_o2 <- list(
  c("O2", "H2S"),
  c("O2", "pH"), 
  c("O2", "SO4"),
  c("O2", "DOM")
)

my_colors <- c(
  "temp" = "#F5D94B",
  "O2"   = "cadetblue",
  "pH"   = "#CC1A37",
  "H2S"  = "#FF7E00",
  "DOM"  = "green4",
  "SO4"  = "#5F006E"
)

pre_sans_temp_plot <- ggplot(importance_long_pre_sans_temp, aes(x = reorder(Variable, Importance, FUN = median),
                                          y = Importance, 
                                          fill = Variable)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, position = position_dodge(0.8)) +
  geom_jitter(
    alpha = 0.3, 
    size = 1,
    position = position_jitterdodge(dodge.width = 0.8)) +
  scale_fill_manual(values = my_colors) +
  scale_color_manual(values = my_colors) +
  scale_x_discrete(limits = c("pH", "H2S", "SO4", "DOM", "O2", "temp")) +
  scale_x_discrete(labels = c("O2" = "Diss. oxygen",
                              "DOM" = "Diss. organic matter",
                              "H2S" = "Hydrogen sulphide",
                              "SO4" = "Sulphate")) +
  scale_y_continuous(
    trans = "pseudo_log", 
    breaks = c(0, 1, 10, 50, 100),
    labels = function(x) paste0(x, "%")) +
  coord_flip() +
  labs(
    title = NULL,
    subtitle = NULL,
    x = "Environmental Variable",
    y = NULL
  ) +
  theme_bw() +
  theme(legend.position = "none", 
        panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "white"),
        axis.text = element_text(color = "black", size = 10),
        axis.title = element_text(face = "bold"))


ggsave("Environmental drivers pre sans temp.png", path =  "C:/Dissertation/Dissertation")

niche_summary_sans_temp <- importance_long_pre_sans_temp %>%
  group_by(Variable) %>%
  summarise(
    Mean = mean(Importance, na.rm = TRUE),
    Median = median(Importance, na.rm = TRUE),
    SD = sd(Importance, na.rm = TRUE),
    Min = min(Importance, na.rm = TRUE),
    Max = max(Importance, na.rm = TRUE),
    Breadth_IQR = IQR(Importance, na.rm = TRUE), 
    Sample_Size = n()
  ) %>%
  ungroup()


# No o2 (*pre*)

comparisons_temp <- list(
  c("temp", "H2S"),
  c("temp", "pH"), 
  c("temp", "SO4"),
  c("temp", "DOM")
)

ENM_results_pre_sans_o2_filtered_auc <- ENM_results_pre_sans_o2 %>%
  filter(test_AUC >= 0.8 & test_AUC < 1)

# Combine them 
importance_long_pre_sans_o2 <- ENM_results_pre_sans_o2_filtered_auc %>%
  dplyr::select(genus, ends_with(".permutation.importance")) %>%
  pivot_longer(
    cols = -c(genus),
    names_to = "Variable",
    values_to = "Importance"
  ) %>%
  mutate(Variable = gsub(".permutation.importance", "",Variable)) 


pre_sans_o2_plot <- ggplot(importance_long_pre_sans_o2, aes(x = reorder(Variable, Importance, FUN = median),
                                        y = Importance, 
                                        fill = Variable)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, position = position_dodge(0.8)) +
  geom_jitter(
    alpha = 0.3, 
    size = 1,
    position = position_jitterdodge(dodge.width = 0.8)) +
  scale_fill_manual(values = my_colors) +
  scale_color_manual(values = my_colors) +
  scale_x_discrete(limits = c("pH", "H2S", "SO4", "DOM", "O2", "temp")) +
  scale_x_discrete(labels = c("temp" = "Temperature",
                              "DOM" = "Diss. organic matter",
                              "H2S" = "Hydrogen sulphide",
                              "SO4" = "Sulphate")) +
  scale_y_continuous(
    trans = "pseudo_log", 
    breaks = c(0, 1, 10, 50, 100),
    labels = function(x) paste0(x, "%")) +
  coord_flip() +
  labs(
    title = NULL,
    subtitle = NULL,
    x = NULL,
    y = NULL
  ) +
  theme_bw() +
  theme(legend.position = "none", 
        panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "white"),
        axis.text = element_text(color = "black", size = 10),
        axis.title = element_text(face = "bold"))

ggsave("Environmental drivers pre sans o2.png", path =  "C:/Dissertation/Dissertation")

# Without o2 (*post*)

comparisons_temp2 <- list(
  c("temp", "H2S"),
  c("temp", "pH"), 
  c("temp", "SO4"),
  c("temp", "DOM")
)

ENM_results_post_sans_o2_filtered_auc <- ENM_results_post_sans_o2 %>%
  filter(test_AUC >= 0.8 & test_AUC < 1)

# Combine them
importance_long_post_sans_o2 <- ENM_results_post_sans_o2_filtered_auc %>%
  dplyr::select(genus, ends_with(".permutation.importance")) %>%
  pivot_longer(
    cols = -c(genus),
    names_to = "Variable",
    values_to = "Importance"
  ) %>%
  mutate(Variable = gsub(".permutation.importance", "",Variable)) 


post_sans_o2_plot <- ggplot(importance_long_post_sans_o2, aes(x = reorder(Variable, Importance, FUN = median),
                                        y = Importance, 
                                        fill = Variable)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, position = position_dodge(0.8)) +
  geom_jitter(
    alpha = 0.3, 
    size = 1,
    position = position_jitterdodge(dodge.width = 0.8)) +
  scale_fill_manual(values = my_colors) +
  scale_color_manual(values = my_colors) +
  scale_x_discrete(limits = c("pH", "H2S", "SO4", "DOM", "O2", "temp")) +
  scale_x_discrete(labels = c("temp" = "Temperature",
                              "DOM" = "Diss. organic matter",
                              "H2S" = "Hydrogen sulphide",
                              "SO4" = "Sulphate")) +
  scale_y_continuous(
    trans = "pseudo_log", 
    breaks = c(0, 1, 10, 50, 100),
    labels = function(x) paste0(x, "%")) +
  coord_flip() +
  labs(
    title = NULL,
    subtitle = NULL,
    x = NULL,
    y = "Importance (%)"
  ) +
  theme_bw() +
  theme(legend.position = "none", 
        panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "white"),
        axis.text = element_text(color = "black", size = 10),
        axis.title = element_text(face = "bold"))

ggsave("Drivers post extinction without o2.png", width = 14, height = 8)


# Without pH (*post*)

comparisons_temp <- list(
  c("temp", "H2S"),
  c("temp", "O2"), 
  c("temp", "SO4"),
  c("temp", "DOM")
)

ENM_results_post_sans_ph_filtered_auc <- ENM_results_post_sans_ph %>%
  filter(test_AUC >= 0.8 & test_AUC < 1)

# Combine them
importance_long_post_sans_ph <- ENM_results_post_sans_ph_filtered_auc %>%
  dplyr::select(genus, ends_with(".permutation.importance")) %>%
  pivot_longer(
    cols = -c(genus),
    names_to = "Variable",
    values_to = "Importance"
  ) %>%
  mutate(Variable = gsub(".permutation.importance", "",Variable)) 


post_sans_ph_plot <- ggplot(importance_long_post_sans_ph, aes(x = reorder(Variable, Importance, FUN = median),
                                         y = Importance, 
                                         fill = Variable)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, position = position_dodge(0.8)) +
  geom_jitter(
    alpha = 0.3, 
    size = 1,
    position = position_jitterdodge(dodge.width = 0.8)) +
  scale_fill_manual(values = my_colors) +
  scale_color_manual(values = my_colors) +
  scale_x_discrete(limits = c("pH", "H2S", "SO4", "DOM", "O2", "temp")) +
  scale_x_discrete(labels = c("temp" = "Temperature",
                              "DOM" = "Diss. organic matter",
                              "H2S" = "Hydrogen sulphide",
                              "SO4" = "Sulphate")) +
  scale_y_continuous(
    trans = "pseudo_log", 
    breaks = c(0, 1, 10, 50, 100),
    labels = function(x) paste0(x, "%")) +
  coord_flip() +
  labs(
    title = NULL,
    subtitle = NULL,
    x = "Environmental Variable",
    y = "Importance (%)"
  ) +
  theme_bw() +
  theme(legend.position = "none", 
        panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "white"),
        axis.text = element_text(color = "black", size = 10),
        axis.title = element_text(face = "bold"))

ggsave("Drivers post extinction without pH.png", width = 14, height = 8)

top_row <- (pre_sans_temp_plot + labs(tag = "a")) + (pre_sans_o2_plot + labs(tag = "b")) + plot_layout(ncol = 2)
bot_row <- (post_sans_ph_plot + labs(tag = "c")) + (post_sans_o2_plot + labs(tag = "c")) + plot_layout(ncol = 2)

ENV_vars_boxplots_all <- (
  wrap_elements(full = top_row + plot_annotation(title = "Pre-extinction", theme = theme(plot.title = element_text(hjust = 0.52, face = "bold")))) /
    wrap_elements(full = bot_row + plot_annotation(title = "Post-extinction", theme = theme(plot.title = element_text(hjust = 0.52, face = "bold")))) 
  )


ENV_vars_boxplots_all
ggsave("ENV_vars_boxplots_all.png", width = 14, height = 8)

save_cache("09_importance", c(
  "pre_data", "post_data", "combined_importance",
  "importance_long_pre_sans_temp", "importance_long_pre_sans_o2",
  "importance_long_post_sans_o2", "importance_long_post_sans_ph",
  "ENM_results_pre_sans_temp_filtered_auc", "ENM_results_pre_sans_o2_filtered_auc",
  "ENM_results_post_sans_o2_filtered_auc", "ENM_results_post_sans_ph_filtered_auc"
))

############################################################################################################
# SECTION 10: Importance by phylum, motility, vision, diet and life habit, with stats tests
############################################################################################################
# Reads cache : 06c_enm_final
# Writes cache: (none)
# NOTE: Many tests below use `DOM.permutation.importance`, but the ENM variable sets use `POC`, so those columns do not exist. Those lines will error (or test NULL) until you decide which variable is intended.
# NOTE: The niche_test_results block that used to sit here needs `combined_niche`, which is built in script 12; it moved there.

load_cache("06c_enm_final")

#######################################
# Plots separated by categories
#######################################

phylum_high_auc <- ENM_results_pre %>%
  filter(test_AUC >= 0.8) %>%
  filter(phylum %in% c("Chordata", "Brachiopoda", "Porifera", "Mollusca", 
                       "Annelida", "Foraminifera", "Cnidaria", 
                       "Echinodermata", "Bryozoa", "Arthropoda"))



plot_data <- phylum_high_auc %>%
  dplyr::select(phylum, ends_with(".permutation.importance")) %>%
  pivot_longer(
    cols = -c(phylum),
    names_to = "Variable",
    values_to = "Importance"
  ) %>%
  mutate(Variable = gsub(".permutation.importance", "",Variable))

phylum_comparison_plot <- ggplot(plot_data, aes(x = Importance, y = Variable, fill = phylum)) +
  geom_vline(xintercept = c(0, 1, 10, 50, 100), color = "grey90") +
  geom_boxplot(position = position_dodge(width = 0.8), outlier.shape = NA, alpha = 0.8) +
  scale_y_discrete(labels = c("temp" = "Temperature",
                              "O2" = "Diss. oxygen",
                              "DOM" = "Diss. organic matter",
                              "H2S" = "Hydrogen sulphide",
                              "SO4" = "Sulphate")) +
  scale_x_continuous(trans = "log1p", breaks = c(0, 1, 10, 50, 100)) +
  theme_bw() +
  labs(
    title = "Pre-extinction",
    subtitle = NULL,
    x = "Permutation Importance (%)",
    y = "Environmental Variable",
    fill = "Phylum"
  ) +
  theme(
    legend.position = "right",
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(face = "bold")
  )


phylum_high_auc_post <- ENM_results_post %>%
  filter(test_AUC >= 0.8) %>%
  filter(phylum %in% c("Chordata", "Brachiopoda", "Porifera", "Mollusca", 
                       "Annelida", "Foraminifera", "Cnidaria", 
                       "Echinodermata", "Bryozoa", "Arthropoda"))



plot_data_post <- phylum_high_auc_post %>%
  dplyr::select(phylum, ends_with(".permutation.importance")) %>%
  pivot_longer(
    cols = -c(phylum),
    names_to = "Variable",
    values_to = "Importance"
  ) %>%
  mutate(Variable = gsub(".permutation.importance", "",Variable))

phylum_comparison_plot_post <- ggplot(plot_data_post, aes(x = Importance, y = Variable, fill = phylum)) +
  geom_vline(xintercept = c(0, 1, 10, 50, 100), color = "grey90") +
  geom_boxplot(position = position_dodge(width = 0.8), outlier.shape = NA, alpha = 0.8) +
  scale_y_discrete(labels = c("temp" = "Temperature",
                              "O2" = "Diss. oxygen",
                              "DOM" = "Diss. organic matter",
                              "H2S" = "Hydrogen sulphide",
                              "SO4" = "Sulphate")) +
  scale_x_continuous(trans = "log1p", breaks = c(0, 1, 10, 50, 100)) +
  theme_bw() +
  labs(
    title = "Post-extinction",
    subtitle = NULL,
    x = "Permutation Importance (%)",
    y = NULL,
    fill = "Phylum"
  ) +
  theme(
    legend.position = "right",
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(face = "bold")
  )

phylum_plots <- phylum_comparison_plot + phylum_comparison_plot_post


# Motility
motility_high_auc <- ENM_results_pre %>%
  filter(test_AUC >= 0.8) %>%
  filter(motility %in% c("stationary, attached", "stationary", 
                         "facultatively mobile", "slow-moving", 
                         "stationary, attached, epibiont", "fast-moving", 
                         "actively mobile"))

plot_data_pre <- motility_high_auc %>%
  dplyr::select(motility, ends_with(".permutation.importance")) %>%
  pivot_longer(
    cols = -c(motility),
    names_to = "Variable",
    values_to = "Importance"
  ) %>%
  mutate(Variable = gsub(".permutation.importance", "",Variable))

motility_comparison_plot <- ggplot(plot_data_pre, aes(x = Importance, y = Variable, fill = motility)) +
  geom_vline(xintercept = c(0, 1, 10, 50, 100), color = "grey90") +
  geom_boxplot(position = position_dodge(width = 0.8), outlier.shape = NA, alpha = 0.8) +
  scale_y_discrete(labels = c("temp" = "Temperature",
                              "O2" = "Diss. oxygen",
                              "DOM" = "Diss. organic matter",
                              "H2S" = "Hydrogen sulphide",
                              "SO4" = "Sulphate")) +
  scale_x_continuous(trans = "log1p", breaks = c(0, 1, 10, 50, 100)) +
  theme_bw() +
  labs(
    title = "Pre-extinction",
    subtitle = NULL,
    x = "Permutation Importance (%)",
    y = "Environmental Variable",
    fill = "motility"
  ) +
  theme(
    legend.position = "none",
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(face = "bold")
  )

motility_high_auc_post <- ENM_results_post %>%
  filter(test_AUC >= 0.8) %>%
  filter(motility %in% c("stationary, attached", "stationary", 
                         "facultatively mobile", "slow-moving", 
                         "stationary, attached, epibiont", "fast-moving", 
                         "actively mobile"))

plot_data_post <- motility_high_auc_post %>%
  dplyr::select(motility, ends_with(".permutation.importance")) %>%
  pivot_longer(
    cols = -c(motility),
    names_to = "Variable",
    values_to = "Importance"
  ) %>%
  mutate(Variable = gsub(".permutation.importance", "",Variable))

motility_comparison_plot_post <- ggplot(plot_data_post, aes(x = Importance, y = Variable, fill = motility)) +
  geom_vline(xintercept = c(0, 1, 10, 50, 100), color = "grey90") +
  geom_boxplot(position = position_dodge(width = 0.8), outlier.shape = NA, alpha = 0.8) +
  scale_y_discrete(labels = c("temp" = "Temperature",
                              "O2" = "Diss. oxygen",
                              "DOM" = "Diss. organic matter",
                              "H2S" = "Hydrogen sulphide",
                              "SO4" = "Sulphate")) +
  scale_x_continuous(trans = "log1p", breaks = c(0, 1, 10, 50, 100)) +
  theme_bw() +
  labs(
    title = "Post-extinction",
    subtitle = NULL,
    x = "Permutation Importance (%)",
    y = NULL,
    fill = "motility"
  ) +
  theme(
    legend.position = "right",
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(face = "bold")
  )

motility_plots <- motility_comparison_plot + motility_comparison_plot_post

####################
# some stats tests
####################

actively_mobile <- plot_data_pre %>% filter(motility == "actively mobile")
facultatively_mobile <- plot_data_pre %>% filter(motility == "facultatively mobile")
stationary <-  plot_data_pre %>% filter(motility == "stationary")


temp_data_pre <- plot_data_pre %>% filter(Variable == "temp")

wilcox.test(Importance ~ motility, 
            data = temp_data_pre %>% filter(motility %in% c("actively mobile", "facultatively mobile")))

# DISABLED: Variable is text, so wilcox.test() on it always errors.
# wilcox.test(stationary$Variable)

act_dunn<-dunnTest(Importance ~ Variable, data = actively_mobile)
facul_dunn<-dunnTest(Importance ~ Variable, data = facultatively_mobile)
stat_dunn<-dunnTest(Importance ~ Variable, data = stationary)


# (niche_test_results moved to 12_niche_plots_and_stats.R, after combined_niche is created)


active_post <- plot_data_post %>% filter(motility == "actively mobile")
facul_post <- plot_data_post %>% filter(motility == "facultatively mobile")
stationary_post <- plot_data_post %>% filter(motility == "stationary")

act_dunn_post<-dunnTest(Importance ~ Variable, data = active_post)
facul_dunn_post<-dunnTest(Importance ~ Variable, data = facul_post)
stat_dunn_post<-dunnTest(Importance ~ Variable, data = stationary_post)

# Vision
vision_high_auc <- ENM_results_pre %>%
  filter(test_AUC >= 0.8) %>%
  filter(vision %in% c("blind", "limited", "well-developed"))

plot_data <- vision_high_auc %>%
  dplyr::select(vision, ends_with(".permutation.importance")) %>%
  pivot_longer(
    cols = -c(vision),
    names_to = "Variable",
    values_to = "Importance"
  ) %>%
  mutate(Variable = gsub(".permutation.importance", "",Variable))

vision_comparison_plot <- ggplot(plot_data, aes(x = Importance, y = Variable, fill = vision)) +
  geom_vline(xintercept = c(0, 1, 10, 50, 100), color = "grey90") +
  geom_boxplot(position = position_dodge(width = 0.8), outlier.shape = NA, alpha = 0.8) +
  scale_y_discrete(labels = c("temp" = "Temperature",
                              "O2" = "Diss. oxygen",
                              "DOM" = "Diss. organic matter",
                              "H2S" = "Hydrogen sulphide",
                              "SO4" = "Sulphate")) +
  scale_x_continuous(trans = "log1p", breaks = c(0, 1, 10, 50, 100)) +
  theme_bw() +
  labs(
    title = "Pre-extinction",
    subtitle = NULL,
    x = "Permutation Importance (%)",
    y = "Environmental Variable",
    fill = "vision"
  ) +
  theme(
    legend.position = "none",
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(face = "bold")
  )

vision_high_auc_post <- ENM_results_post %>%
  filter(test_AUC >= 0.8) %>%
  filter(vision %in% c("blind", "limited", "well-developed"))

plot_data_post <- vision_high_auc_post %>%
  dplyr::select(vision, ends_with(".permutation.importance")) %>%
  pivot_longer(
    cols = -c(vision),
    names_to = "Variable",
    values_to = "Importance"
  ) %>%
  mutate(Variable = gsub(".permutation.importance", "",Variable))

vision_comparison_plot_post <- ggplot(plot_data_post, aes(x = Importance, y = Variable, fill = vision)) +
  geom_vline(xintercept = c(0, 1, 10, 50, 100), color = "grey90") +
  geom_boxplot(position = position_dodge(width = 0.8), outlier.shape = NA, alpha = 0.8) +
  scale_y_discrete(labels = c("temp" = "Temperature",
                              "O2" = "Diss. oxygen",
                              "DOM" = "Diss. organic matter",
                              "H2S" = "Hydrogen sulphide",
                              "SO4" = "Sulphate")) +
  scale_x_continuous(trans = "log1p", breaks = c(0, 1, 10, 50, 100)) +
  theme_bw() +
  labs(
    title = "Post-extinction",
    subtitle = NULL,
    x = "Permutation Importance (%)",
    y = NULL,
    fill = "vision"
  ) +
  theme(
    legend.position = "right",
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(face = "bold")
  )

vision_plots <- vision_comparison_plot + vision_comparison_plot_post

blind <- plot_data %>% filter(vision == "blind")
limited <- plot_data %>% filter(vision == "limited")
well_developed <- plot_data %>% filter(vision == "well-developed")
unknown <- plot_data %>% filter(vision == "unknown")

#############
# Stats tests
#############

blind_dunn<-dunnTest(Importance ~ Variable, data = blind)
limited_dunn<-dunnTest(Importance ~ Variable, data = limited)
well_developed_dunn<-dunnTest(Importance ~ Variable, data = well_developed)
unknown_dunn<-dunnTest(Importance ~ Variable, data = unknown)

blind_post <- plot_data_post %>% filter(vision == "blind")
limited_post <- plot_data_post %>% filter(vision == "limited")
well_developed_post <- plot_data_post %>% filter(vision == "well-developed")
unknown_post <- plot_data_post %>% filter(vision == "unknown")

blind_dunn_post<-dunnTest(Importance ~ Variable, data = blind_post)
limited_dunn_post<-dunnTest(Importance ~ Variable, data = limited_post)
well_developed_dunn_post<-dunnTest(Importance ~ Variable, data = well_developed_post)
unknown_dunn_post<-dunnTest(Importance ~ Variable, data = unknown_post)

blind_enm <- vision_high_auc %>% filter(vision == "blind")
blind_enm_post <- vision_high_auc_post %>% filter(vision == "blind")
limited_enm <- vision_high_auc %>% filter(vision == "limited")
limited_enm_post <- vision_high_auc_post %>% filter(vision == "limited")
well_developed_enm <- vision_high_auc %>% filter(vision == "well-developed")
well_developed_enm_post <- vision_high_auc_post %>% filter(vision == "well-developed")
unknown_enm <- vision_high_auc %>% filter(vision == "unknown")
unknown_enm_post <- vision_high_auc_post %>% filter(vision == "unknown")


wilcox.test(blind_enm$temp.permutation.importance, blind_enm_post$temp.permutation.importance)
wilcox.test(blind_enm$O2.permutation.importance, blind_enm_post$O2.permutation.importance)
wilcox.test(blind_enm$DOM.permutation.importance, blind_enm_post$DOM.permutation.importance)
wilcox.test(blind_enm$pH.permutation.importance, blind_enm_post$pH.permutation.importance)
wilcox.test(blind_enm$SO4.permutation.importance, blind_enm_post$SO4.permutation.importance)
wilcox.test(blind_enm$H2S.permutation.importance, blind_enm_post$H2S.permutation.importance)

wilcox.exact(limited_enm$temp.permutation.importance, limited_enm_post$temp.permutation.importance)
wilcox.exact(limited_enm$O2.permutation.importance, limited_enm_post$O2.permutation.importance)
wilcox.exact(limited_enm$DOM.permutation.importance, limited_enm_post$DOM.permutation.importance)
wilcox.exact(limited_enm$pH.permutation.importance, limited_enm_post$pH.permutation.importance)
wilcox.exact(limited_enm$SO4.permutation.importance, limited_enm_post$SO4.permutation.importance)
wilcox.exact(limited_enm$H2S.permutation.importance, limited_enm_post$H2S.permutation.importance)

wilcox.test(well_developed_enm$temp.permutation.importance, well_developed_enm_post$temp.permutation.importance)
wilcox.test(well_developed_enm$O2.permutation.importance, well_developed_enm_post$O2.permutation.importance)
wilcox.test(well_developed_enm$DOM.permutation.importance, well_developed_enm_post$DOM.permutation.importance)
wilcox.test(well_developed_enm$SO4.permutation.importance, well_developed_enm_post$SO4.permutation.importance)
wilcox.test(well_developed_enm$H2S.permutation.importance, well_developed_enm_post$H2S.permutation.importance)
wilcox.test(well_developed_enm$pH.permutation.importance, well_developed_enm_post$pH.permutation.importance)

wilcox.exact(unknown_enm$temp.permutation.importance, unknown_enm_post$temp.permutation.importance)
wilcox.exact(unknown_enm$O2.permutation.importance, unknown_enm_post$O2.permutation.importance)
wilcox.exact(unknown_enm$DOM.permutation.importance, unknown_enm_post$DOM.permutation.importance)
wilcox.exact(unknown_enm$pH.permutation.importance, unknown_enm_post$pH.permutation.importance)
wilcox.exact(unknown_enm$SO4.permutation.importance, unknown_enm_post$SO4.permutation.importance)
wilcox.exact(unknown_enm$H2S.permutation.importance, unknown_enm_post$H2S.permutation.importance)


# Diet
diet_high_auc <- ENM_results_pre %>%
  filter(test_AUC >= 0.8) %>%
  filter(diet %in% c("suspension feeder", "other", "carnivore", "omnivore", "grazer" ))

plot_data_pre <- diet_high_auc %>%
  dplyr::select(diet, ends_with(".permutation.importance")) %>%
  pivot_longer(
    cols = -c(diet),
    names_to = "Variable",
    values_to = "Importance"
  ) %>%
  mutate(Variable = gsub(".permutation.importance", "",Variable))

diet_comparison_plot <- ggplot(plot_data_pre, aes(x = Importance, y = Variable, fill = diet)) +
  geom_vline(xintercept = c(0, 1, 10, 50, 100), color = "grey90") +
  geom_boxplot(position = position_dodge(width = 0.8), outlier.shape = NA, alpha = 0.8) +
  scale_y_discrete(labels = c("temp" = "Temperature",
                              "O2" = "Diss. oxygen",
                              "DOM" = "Diss. organic matter",
                              "H2S" = "Hydrogen sulphide",
                              "SO4" = "Sulphate")) +
  scale_x_continuous(trans = "log1p", breaks = c(0, 1, 10, 50, 100)) +
  theme_bw() +
  labs(
    title = "Pre-extinction",
    subtitle = NULL,
    x = "Permutation Importance (%)",
    y = "Environmental Variable",
    fill = "diet"
  ) +
  theme(
    legend.position = "right",
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(face = "bold")
  )

diet_high_auc_post <- ENM_results_post %>%
  filter(test_AUC >= 0.8) %>%
  filter(diet %in% c("suspension feeder", "other", "carnivore", "omnivore", "grazer"))

plot_data_post <- diet_high_auc_post %>%
  dplyr::select(diet, ends_with(".permutation.importance")) %>%
  pivot_longer(
    cols = -c(diet),
    names_to = "Variable",
    values_to = "Importance"
  ) %>%
  mutate(Variable = gsub(".permutation.importance", "",Variable))

diet_comparison_plot_post <- ggplot(plot_data_post, aes(x = Importance, y = Variable, fill = diet)) +
  geom_vline(xintercept = c(0, 1, 10, 50, 100), color = "grey90") +
  geom_boxplot(position = position_dodge(width = 0.8), outlier.shape = NA, alpha = 0.8) +
  scale_y_discrete(labels = c("temp" = "Temperature",
                              "O2" = "Diss. oxygen",
                              "DOM" = "Diss. organic matter",
                              "H2S" = "Hydrogen sulphide",
                              "SO4" = "Sulphate")) +
  scale_x_continuous(trans = "log1p", breaks = c(0, 1, 10, 50, 100)) +
  theme_bw() +
  labs(
    title = "Post-extinction",
    subtitle = NULL,
    x = "Permutation Importance (%)",
    y = NULL,
    fill = "diet"
  ) +
  theme(
    legend.position = "right",
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(face = "bold")
  )

diet_plots <- diet_comparison_plot + diet_comparison_plot_post

carnivore <- plot_data_pre %>% filter(diet == "carnivore")
omnivore <- plot_data_pre %>% filter(diet == "omnivore")
suspension_feeder <- plot_data_pre %>% filter(diet == "suspension feeder")
other <- plot_data_pre %>% filter(diet == "other")

#############
# Stats tests
#############

carnivore_dunn<-dunnTest(Importance ~ Variable, data = carnivore)
omnivore_dunn<-dunnTest(Importance ~ Variable, data = omnivore)
suspension_feeder_dunn<-dunnTest(Importance ~ Variable, data = suspension_feeder)
other_dunn<-dunnTest(Importance ~ Variable, data = other)

carnivore_post <- plot_data_post %>% filter(diet == "carnivore")
omnivore_post <- plot_data_post %>% filter(diet == "omnivore")
suspension_feeder_post <- plot_data_post %>% filter(diet == "suspension feeder")
other_post <- plot_data_post %>% filter(diet == "other")

carnivore_dunn_post<-dunnTest(Importance ~ Variable, data = carnivore_post)
omnivore_dunn_post<-dunnTest(Importance ~ Variable, data = omnivore_post)
suspension_feeder_dunn_post<-dunnTest(Importance ~ Variable, data = suspension_feeder_post)
other_dunn_post<-dunnTest(Importance ~ Variable, data = other_post)

wilcox.test(blind$Importance, blind_post$Importance)
wilcox.test(limited$Importance, limited_post$Importance)
wilcox.test(well_developed$Importance, well_developed_post$Importance)


carnivore_enm <- diet_high_auc %>% filter(diet == "carnivore")
carnivore_enm_post <- diet_high_auc_post %>% filter(diet == "carnivore")
omnivore_enm <- diet_high_auc %>% filter(diet == "omnivore")
omnivore_enm_post <- diet_high_auc_post %>% filter(diet == "omnivore")
suspension_feeder_enm <- diet_high_auc %>% filter(diet == "suspension feeder")
suspension_feeder_enm_post <- diet_high_auc_post %>% filter(diet == "suspension feeder")
other_enm <- diet_high_auc %>% filter(diet == "other")
other_enm_post <- diet_high_auc_post %>% filter(diet == "other")


wilcox.test(carnivore_enm$temp.permutation.importance, carnivore_enm_post$temp.permutation.importance)
wilcox.test(carnivore_enm$O2.permutation.importance, carnivore_enm_post$O2.permutation.importance)
wilcox.test(carnivore_enm$DOM.permutation.importance, carnivore_enm_post$DOM.permutation.importance)
wilcox.test(carnivore_enm$pH.permutation.importance, carnivore_enm_post$pH.permutation.importance)
wilcox.test(carnivore_enm$SO4.permutation.importance, carnivore_enm_post$SO4.permutation.importance)
wilcox.test(carnivore_enm$H2S.permutation.importance, carnivore_enm_post$H2S.permutation.importance)

wilcox.exact(omnivore_enm$temp.permutation.importance, omnivore_enm_post$temp.permutation.importance)
wilcox.exact(omnivore_enm$O2.permutation.importance, omnivore_enm_post$O2.permutation.importance)
wilcox.exact(omnivore_enm$DOM.permutation.importance, omnivore_enm_post$DOM.permutation.importance)
wilcox.exact(omnivore_enm$pH.permutation.importance, omnivore_enm_post$pH.permutation.importance)
wilcox.exact(omnivore_enm$SO4.permutation.importance, omnivore_enm_post$SO4.permutation.importance)
wilcox.exact(omnivore_enm$H2S.permutation.importance, omnivore_enm_post$H2S.permutation.importance)

wilcox.test(suspension_feeder_enm$temp.permutation.importance, suspension_feeder_enm_post$temp.permutation.importance)
wilcox.test(suspension_feeder_enm$O2.permutation.importance, suspension_feeder_enm_post$O2.permutation.importance)
wilcox.test(suspension_feeder_enm$DOM.permutation.importance, suspension_feeder_enm_post$DOM.permutation.importance)
wilcox.test(suspension_feeder_enm$SO4.permutation.importance, suspension_feeder_enm_post$SO4.permutation.importance)
wilcox.test(suspension_feeder_enm$H2S.permutation.importance, suspension_feeder_enm_post$H2S.permutation.importance)
wilcox.test(suspension_feeder_enm$pH.permutation.importance, suspension_feeder_enm_post$pH.permutation.importance)

wilcox.exact(other_enm$temp.permutation.importance, other_enm_post$temp.permutation.importance)
wilcox.exact(other_enm$O2.permutation.importance, other_enm_post$O2.permutation.importance)
wilcox.exact(other_enm$DOM.permutation.importance, other_enm_post$DOM.permutation.importance)
wilcox.exact(other_enm$pH.permutation.importance, other_enm_post$pH.permutation.importance)
wilcox.exact(other_enm$SO4.permutation.importance, other_enm_post$SO4.permutation.importance)
wilcox.exact(other_enm$H2S.permutation.importance, other_enm_post$H2S.permutation.importance)



# Life habit
life_habit_high_auc <- ENM_results_pre %>%
  filter(test_AUC >= 0.8) %>%
  filter(life_habit %in% c("epifaunal", "unknown", "infaunal", "nektonic", "nektobenthic"))

plot_data_pre <- life_habit_high_auc %>%
  dplyr::select(life_habit, ends_with(".permutation.importance")) %>%
  pivot_longer(
    cols = -c(life_habit),
    names_to = "Variable",
    values_to = "Importance"
  ) %>%
  mutate(Variable = gsub(".permutation.importance", "",Variable))

life_habit_comparison_plot <- ggplot(plot_data_pre, aes(x = Importance, y = Variable, fill = life_habit)) +
  geom_vline(xintercept = c(0, 1, 10, 50, 100), color = "grey90") +
  geom_boxplot(position = position_dodge(width = 0.8), outlier.shape = NA, alpha = 0.8) +
  scale_y_discrete(labels = c("temp" = "Temperature",
                              "O2" = "Diss. oxygen",
                              "DOM" = "Diss. organic matter",
                              "H2S" = "Hydrogen sulphide",
                              "SO4" = "Sulphate")) +
  scale_x_continuous(trans = "log1p", breaks = c(0, 1, 10, 50, 100)) +
  theme_bw() +
  labs(
    title = "Pre-extinction",
    subtitle = NULL,
    x = "Permutation Importance (%)",
    y = "Environmental Variable",
    fill = "life_habit"
  ) +
  theme(
    legend.position = "none",
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(face = "bold")
  )

life_habit_high_auc_post <- ENM_results_post %>%
  filter(test_AUC >= 0.8) %>%
  filter(life_habit %in% c("epifaunal", "unknown", "infaunal", "nektonic", "nektobenthic"))

plot_data_post <- life_habit_high_auc_post %>%
  dplyr::select(life_habit, ends_with(".permutation.importance")) %>%
  pivot_longer(
    cols = -c(life_habit),
    names_to = "Variable",
    values_to = "Importance"
  ) %>%
  mutate(Variable = gsub(".permutation.importance", "",Variable))

life_habit_comparison_plot_post <- ggplot(plot_data_post, aes(x = Importance, y = Variable, fill = life_habit)) +
  geom_vline(xintercept = c(0, 1, 10, 50, 100), color = "grey90") +
  geom_boxplot(position = position_dodge(width = 0.8), outlier.shape = NA, alpha = 0.8) +
  scale_y_discrete(labels = c("temp" = "Temperature",
                              "O2" = "Diss. oxygen",
                              "DOM" = "Diss. organic matter",
                              "H2S" = "Hydrogen sulphide",
                              "SO4" = "Sulphate")) +
  scale_x_continuous(trans = "log1p", breaks = c(0, 1, 10, 50, 100)) +
  theme_bw() +
  labs(
    title = "Post-extinction",
    subtitle = NULL,
    x = "Permutation Importance (%)",
    y = NULL,
    fill = "life habit"
  ) +
  theme(
    legend.position = "right",
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(face = "bold")
  )

life_habit_plots <- life_habit_comparison_plot + life_habit_comparison_plot_post

#############
# Stats tests
#############

epifaunal <- plot_data_pre %>% filter(life_habit == "epifaunal")
infaunal <- plot_data_pre %>% filter(life_habit == "infaunal")
nektobenthic <- plot_data_pre %>% filter(life_habit == "nektobenthic")
nektonic <- plot_data_pre %>% filter(life_habit == "nektonic")
unknown <- plot_data_pre %>% filter(life_habit == "unknown")

epifaunal_dunn<-dunnTest(Importance ~ Variable, data = epifaunal)
infaunal_dunn<-dunnTest(Importance ~ Variable, data = infaunal)
nektobenthic_dunn<-dunnTest(Importance ~ Variable, data = nektobenthic)
nektonic_dunn<-dunnTest(Importance ~ Variable, data = nektonic)
unknown_dunn<-dunnTest(Importance ~ Variable, data = unknown)

epifaunal_post <- plot_data_post %>% filter(life_habit == "epifaunal")
infaunal_post <- plot_data_post %>% filter(life_habit == "infaunal")
nektobenthic_post <- plot_data_post %>% filter(life_habit == "nektobenthic")
nektonic_post <- plot_data_post %>% filter(life_habit == "nektonic")
unknown_post <- plot_data_post %>% filter(life_habit == "unknown")

epifaunal_dunn_post<-dunnTest(Importance ~ Variable, data = epifaunal_post)
infaunal_dunn_post<-dunnTest(Importance ~ Variable, data = infaunal_post)
nektobenthic_dunn_post<-dunnTest(Importance ~ Variable, data = nektobenthic_post)
nektonic_dunn_post<-dunnTest(Importance ~ Variable, data = nektonic_post)
unknown_dunn_post<-dunnTest(Importance ~ Variable, data = unknown_post)


epifaunal_enm <- life_habit_high_auc %>% filter(life_habit == "epifaunal")
epifaunal_enm_post <- life_habit_high_auc_post %>% filter(life_habit == "epifaunal")
infaunal_enm <- life_habit_high_auc %>% filter(life_habit == "infaunal")
infaunal_enm_post <- life_habit_high_auc_post %>% filter(life_habit == "infaunal")
nektobenthic_enm <- life_habit_high_auc %>% filter(life_habit == "nektobenthic")
nektobenthic_enm_post <- life_habit_high_auc_post %>% filter(life_habit == "nektobenthic")
nektonic_enm <- life_habit_high_auc %>% filter(life_habit == "nektonic")
nektonic_enm_post <- life_habit_high_auc_post %>% filter(life_habit == "nektonic")
unknown_enm <- life_habit_high_auc %>% filter(life_habit == "unknown")
unknown_enm_post <- life_habit_high_auc_post %>% filter(life_habit == "unknown")



wilcox.test(epifaunal_enm$temp.permutation.importance, epifaunal_enm_post$temp.permutation.importance)
wilcox.test(epifaunal_enm$O2.permutation.importance, epifaunal_enm_post$O2.permutation.importance)
wilcox.test(epifaunal_enm$DOM.permutation.importance, epifaunal_enm_post$DOM.permutation.importance)
wilcox.test(epifaunal_enm$pH.permutation.importance, epifaunal_enm_post$pH.permutation.importance)
wilcox.test(epifaunal_enm$SO4.permutation.importance, epifaunal_enm_post$SO4.permutation.importance)
wilcox.test(epifaunal_enm$H2S.permutation.importance, epifaunal_enm_post$H2S.permutation.importance)

wilcox.exact(infaunal_enm$temp.permutation.importance, infaunal_enm_post$temp.permutation.importance)
wilcox.exact(infaunal_enm$O2.permutation.importance, infaunal_enm_post$O2.permutation.importance)
wilcox.exact(infaunal_enm$DOM.permutation.importance, infaunal_enm_post$DOM.permutation.importance)
wilcox.exact(infaunal_enm$pH.permutation.importance, infaunal_enm_post$pH.permutation.importance)
wilcox.exact(infaunal_enm$SO4.permutation.importance, infaunal_enm_post$SO4.permutation.importance)
wilcox.exact(infaunal_enm$H2S.permutation.importance, infaunal_enm_post$H2S.permutation.importance)

wilcox.exact(nektobenthic_enm$temp.permutation.importance, nektobenthic_enm_post$temp.permutation.importance)
wilcox.exact(nektobenthic_enm$O2.permutation.importance, nektobenthic_enm_post$O2.permutation.importance)
wilcox.exact(nektobenthic_enm$DOM.permutation.importance, nektobenthic_enm_post$DOM.permutation.importance)
wilcox.exact(nektobenthic_enm$SO4.permutation.importance, nektobenthic_enm_post$SO4.permutation.importance)
wilcox.exact(nektobenthic_enm$H2S.permutation.importance, nektobenthic_enm_post$H2S.permutation.importance)
wilcox.exact(nektobenthic_enm$pH.permutation.importance, nektobenthic_enm_post$pH.permutation.importance)

wilcox.test(nektonic_enm$temp.permutation.importance, nektonic_enm_post$temp.permutation.importance)
wilcox.test(nektonic_enm$O2.permutation.importance, nektonic_enm_post$O2.permutation.importance)
wilcox.test(nektonic_enm$DOM.permutation.importance, nektonic_enm_post$DOM.permutation.importance)
wilcox.test(nektonic_enm$pH.permutation.importance, nektonic_enm_post$pH.permutation.importance)
wilcox.test(nektonic_enm$SO4.permutation.importance, nektonic_enm_post$SO4.permutation.importance)
wilcox.test(nektonic_enm$H2S.permutation.importance, nektonic_enm_post$H2S.permutation.importance)

wilcox.exact(unknown_enm$temp.permutation.importance, unknown_enm_post$temp.permutation.importance)
wilcox.exact(unknown_enm$O2.permutation.importance, unknown_enm_post$O2.permutation.importance)
wilcox.exact(unknown_enm$DOM.permutation.importance, unknown_enm_post$DOM.permutation.importance)
wilcox.exact(unknown_enm$pH.permutation.importance, unknown_enm_post$pH.permutation.importance)
wilcox.exact(unknown_enm$SO4.permutation.importance, unknown_enm_post$SO4.permutation.importance)
wilcox.exact(unknown_enm$H2S.permutation.importance, unknown_enm_post$H2S.permutation.importance)

############################################################################################################
# SECTION 11: Latitudinal and longitudinal shifts of survivors, per phylum
############################################################################################################
# Reads cache : 02_split
# Writes cache: (none; writes one PNG per phylum to the project folder)

load_cache("02_split")

##############################################
# paleolat graph
###############################################
# Ensure you have your full list of numeric stages for consistent axes
all_stages <- as.numeric(as.character(unique(global_survivor_epme_data$stg)))
phyla_list <- unique(global_survivor_epme_data$phylum)

for (p in phyla_list) {
  
  current_data <- global_survivor_epme_data %>% 
    filter(phylum == p) %>%
    mutate(stg_num = as.numeric(as.character(stg)))
  
  if(nrow(current_data) == 0) next
  
  # Lat plot
  lat_migration_plot <- ggplot(current_data, aes(x = stg_num, y = paleolat)) +
    geom_vline(xintercept = 51.5, linetype = "dashed", color = "red", linewidth = 1, alpha = 0.4) +
    geom_hline(yintercept = 0, linetype = "dotted", color = "grey50") +
    geom_violin(aes(group = stg_num), alpha = 0.5, fill = "grey80", color = NA, scale = "width", bw = 2) +
    geom_jitter(alpha = 0.5, size = 1.5, color = "steelblue", width = 0.2) +
    annotate("text", x = 52.2, y = 87, label = "PT Boundary", 
             color = "red", alpha = 0.4, fontface = "bold", vjust = -0.5) +
    theme_minimal() +
    labs(
      title = paste("Latitudinal Distribution of", p, "Survivors"),
      subtitle = "Tracking migration away from the equator during the EPME ",
      x = "Geological Stage",
      y = "Paleolatitude (Degrees N/S)"
    ) +
    
    scale_x_continuous(
      breaks = all_stages, 
      limits = c(min(all_stages) - 0.5, max(all_stages) + 0.5)
    ) +
    
    scale_y_continuous(breaks = seq(-90, 90, 30), limits = c(-90, 90))
  
  # Lng plot
  lng_migration_plot <- ggplot(current_data, aes(x = stg_num, y = paleolng)) +
    geom_vline(xintercept = 51.5, linetype = "dashed", color = "red", linewidth = 1, alpha = 0.4) +
    geom_violin(aes(group = stg_num), alpha = 0.7, fill = "grey80", color = NA, scale = "width", bw = 2) +
    geom_jitter(alpha = 0.5, size = 1.5, color = "steelblue", width = 0.2) +
    coord_flip() +
    
    annotate("text", x = 51.5, y = 160, label = "PT Boundary", 
             color = "red", alpha = 0.4, fontface = "bold", vjust = -0.5) +
    
    theme_minimal() +
    labs(
      title = paste("Longitudinal Distribution of", p, "Survivors"),
      subtitle = "Tracking migration during the PTB crisis",
      x = "Geological Stage",
      y = "Paleolongitude (Degrees)"
    ) +
    
    scale_x_continuous(
      breaks = all_stages, 
      limits = c(min(all_stages) - 0.5, max(all_stages) + 0.5)
    ) +
    scale_y_continuous(breaks = seq(-180, 180, 60), limits = c(-180, 180))
  
  
  
  combined_plot <- lat_migration_plot + lng_migration_plot + 
    plot_annotation(
      title = paste("Spatial Distribution of", p, "Survivors"),
      subtitle = "Tracking migration across the Permian Triassic boundary",
      theme = theme(plot.title = element_text(size = 16, face = "bold"))
    )
  
  file_name <- paste0("Combined_Spatial_Shift_", p, ".png")
  ggsave(file_name, combined_plot, width = 14, height = 7)
  
  message(paste("Successfully created plot for:", p))
}
