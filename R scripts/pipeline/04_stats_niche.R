############################################################################################################
# 04_stats_niche.R: overall pre vs post tests, niche density plots and summaries
############################################################################################################
# Needs: 01_data_prep.R, 02_models.R and the importance section (09) of 03_plots.R run once (cache 09_importance).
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
use_pkgs(c("tidyr", "broom", "FSA", "exactRankTests", "ggplot2", "dplyr", "tidyverse", "patchwork"))

############################################################################################################
# SECTION 12: Overall pre vs post tests, niche density plots and summaries
############################################################################################################
# Reads cache : 02_split, 04_extracted, 06c_enm_final, 09_importance
# Writes cache: (none)
# NOTE: Several lines use `DOM` (columns, pivot_longer, make_var_plot) but the data contain `POC`; they will error until you decide which variable is intended.
# NOTE: niche_data_not_scaled was never defined in the original; that plot is disabled.

load_cache("02_split")
load_cache("04_extracted")
load_cache("06c_enm_final")
load_cache("09_importance")

# Colour map used from this point in the original script (the second my_colors definition, with DOM)
my_colors <- c(
  "temp" = "#F5D94B",
  "O2"   = "cadetblue",
  "pH"   = "#CC1A37",
  "H2S"  = "#FF7E00",
  "DOM"  = "green4",
  "SO4"  = "#5F006E"
)

################################
# Statistical tests
###############################
combined_importance_pre <- combined_importance %>% filter(Epoch == "Pre-Extinction")
combined_importance_post <- combined_importance %>% filter(Epoch == "Post-Extinction")

  dunn_output_pre <- dunnTest(Importance ~ Variable, data = combined_importance_pre)
  dunn_output_post <- dunnTest(Importance ~ Variable, data = combined_importance_post)
  
  aggregate(rank(combined_importance_pre$Importance) ~ Variable, 
            data = combined_importance_pre, 
            FUN = mean)
  
  wilcox.test(pre_data$temp.permutation.importance, post_data$temp.permutation.importance)
  wilcox.test(pre_data$DOM.permutation.importance, post_data$DOM.permutation.importance)
  wilcox.test(pre_data$SO4.permutation.importance, post_data$SO4.permutation.importance)
  wilcox.test(pre_data$pH.permutation.importance, post_data$pH.permutation.importance)
  wilcox.test(pre_data$O2.permutation.importance, post_data$O2.permutation.importance)
  wilcox.test(pre_data$H2S.permutation.importance, post_data$H2S.permutation.importance)
  
  
  ############
  dunn_output_pre_sans_temp <- dunnTest(Importance ~ Variable, data = importance_long_pre_sans_temp )
  dunn_output_pre_sans_o2 <- dunnTest(Importance ~ Variable, data = importance_long_pre_sans_o2 )
  dunn_output_post_sans_o2 <- dunnTest(Importance ~ Variable, data = importance_long_post_sans_o2 )
  dunn_output_post_sans_ph <- dunnTest(Importance ~ Variable, data = importance_long_post_sans_ph )
  
  ##################
  # Run the Wilcoxon Rank-Sum Test
  wilcox.test(ENM_results_pre_sans_o2_filtered_auc$temp.permutation.importance, ENM_results_post_sans_o2_filtered_auc$temp.permutation.importance)
  wilcox.test(ENM_results_pre_sans_o2_filtered_auc$DOM.permutation.importance, ENM_results_post_sans_o2_filtered_auc$DOM.permutation.importance)
  wilcox.test(ENM_results_pre_sans_o2_filtered_auc$SO4.permutation.importance, ENM_results_post_sans_o2_filtered_auc$SO4.permutation.importance)
  wilcox.test(ENM_results_pre_sans_o2_filtered_auc$H2S.permutation.importance, ENM_results_post_sans_o2_filtered_auc$H2S.permutation.importance)
  wilcox.test(ENM_results_pre_sans_o2_filtered_auc$pH.permutation.importance, ENM_results_post_sans_o2_filtered_auc$pH.permutation.importance)
  
  
  wilcox.test(ENM_results_pre_sans_temp_filtered_auc$O2.permutation.importance, ENM_results_post_sans_ph_filtered_auc$O2.permutation.importance)
  wilcox.test(ENM_results_pre_sans_temp_filtered_auc$DOM.permutation.importance, ENM_results_post_sans_ph_filtered_auc$DOM.permutation.importance)
  wilcox.test(ENM_results_pre_sans_temp_filtered_auc$SO4.permutation.importance, ENM_results_post_sans_ph_filtered_auc$SO4.permutation.importance)
  wilcox.test(ENM_results_pre_sans_temp_filtered_auc$H2S.permutation.importance, ENM_results_post_sans_ph_filtered_auc$H2S.permutation.importance)
  
  
  ##############################
  # Avg var data
  ##############################

  
  niche_data <- epme_data_pre %>%
    pivot_longer(cols = c(temp, O2, pH, DOM, SO4, H2S), 
                 names_to = "Variable", 
                 values_to = "Value")
  
  niche_data_post <- epme_data_post %>%
    pivot_longer(cols = c(temp, O2, pH, DOM, SO4, H2S), 
                 names_to = "Variable", 
                 values_to = "Value")

  
  phyla_list <- unique(niche_data$phylum)
  
  plot_list <- list()
  
  for (p in phyla_list) {
    
    temp_data <- niche_data %>% filter(phylum == p)
    
    p_plot <- ggplot(temp_data, aes(x = Value, fill = Variable)) +
      geom_histogram(aes(y = after_stat(density)), 
                     bins = 30,           
                     alpha = 0.8,         
                     position = "identity", 
                     color = "white") +
      geom_density(alpha = 0.5, colour = "black") +
      facet_wrap(~Variable, scales = "free", ncol = 1, strip.position = "left", axes = "all") +
      scale_fill_manual(values = my_colors) +
      labs(title = p, 
           x = NULL, 
           y = NULL) +
      theme_bw() +
      theme(
        legend.position = "none",
        plot.title = element_text(hjust = 0.5, face = "bold"),
        panel.grid.minor = element_blank(),
        strip.background = element_blank(),
        strip.placement = "outside",
        axis.text.x = element_text(size = 8)
      )
    
    if (p == phyla_list[1]) {
      p_plot <- p_plot + theme(
      strip.text.y = element_text(angle = 0, face = "bold", size = 10)
      )
    } else {
      p_plot <- p_plot + theme(
        strip.text.y = element_blank() 
      )
    }
    
    plot_list[[p]] <- p_plot
  }
  final_stitch <- plot_list[["Brachiopoda"]]|plot_list[["Mollusca"]]|plot_list[["Chordata"]]|plot_list[["Arthropoda"]]|plot_list[["Porifera"]]|plot_list[["Bryozoa"]]|plot_list[["Cnidaria"]]|plot_list[["Echinodermata"]]|plot_list[["Foraminifera"]]|plot_list[["Annelida"]]|plot_list[["Hyolitha"]]
  final_stitch
  
  #######################################################  
  # Some plots and stats
  ######################################################
  
  qq_vars <- c("temp", "H2S", "O2", "SO4", "pH", "DOM")
  
  qq_plot_list <- list()
  
  for (v in qq_vars) {
    
    p <- ggplot(epme_data_pre, aes(sample = .data[[v]])) +
      stat_qq(color = "blue", alpha = 0.5) + 
      stat_qq_line(color = "red") +
      labs(title = paste("Q-Q Plot:", v),
           x = "Theoretical",
           y = "Sample") +
      theme_bw() +
      theme(plot.title = element_text(size = 10, face = "bold"))
    
    qq_plot_list[[v]] <- p
  }
  
  combined_qq_plots <- wrap_plots(qq_plot_list, ncol = 3) + 
    plot_annotation(title = "Normality Assessment (Pre-extinction)",
                    subtitle = "Linear points = Normal; Curved points = Non-normal",
                    theme = theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5)))
  

  pres <- ggplot(niche_data, aes(x = Value, fill = Variable)) +
    geom_histogram(aes(y = after_stat(density)), 
                   bins = 30,           
                   alpha = 0.8,         
                   position = "identity", 
                   color = "white") +
    geom_density(alpha = 0.5, colour = "black") +
    facet_wrap(~Variable, scales = "free", nrow = 1) +
    labs(title = "Pre-extinction",
         x = NULL,
         y = "Occurrence Density") +
    theme_bw() +
    theme (legend.position = "none",
             plot.title = element_text(hjust = 0.5, face = "bold"),
             panel.grid.minor = element_blank()
             ) 
  
  posts <- ggplot(niche_data_post, aes(x = Value, fill = Variable)) +
    geom_density(alpha = 0.5) +
    facet_wrap(~Variable, scales = "free", nrow = 1) +
    labs(title = "Post-extinction",
         x = "Environmental Gradient (Scaled 0-100)",
         y = "Occurrence Density") +
    theme_bw() +
    theme (legend.position = "none",
           plot.title = element_text(hjust = 0.5, face = "bold"),
           panel.grid.minor = element_blank()
    )
  
  densitys <- pres / posts
  densitys 
  
# DISABLED: niche_data_not_scaled is never created anywhere in the original script.
# ggplot(niche_data_not_scaled, aes(x = value, fill = name)) +
#     geom_density(alpha = 0.5, cut = 0) +
#     facet_wrap(~name, scales = "free", nrow = 1) +
#     labs(title = "Pre-extinction",
#          x = NULL,
#          y = "Occurrence Density") +
#     theme_bw() +
#     theme (legend.position = "none",
#            plot.title = element_text(hjust = 0.5, face = "bold")
#     ) 

combined_niche <- bind_rows(
  niche_data %>% mutate(Period = "Pre-extinction"),
  niche_data_post %>% mutate(Period = "Post-extinction")
) %>%
  mutate(Period = factor(Period, levels = c("Pre-extinction", "Post-extinction")))

# Moved here from script 10: it needs combined_niche, which is created just above.
niche_test_results <- combined_niche %>%
  group_by(Variable) %>%
   do(tidy(wilcox.test(Value ~ Period, data = .)))

make_var_plot <- function(var_name, color_hex) {
  df_sub <- combined_niche %>% filter(Variable == var_name)
  
  display_names <- c("DOM" = "DOM", "H2S" = expression(H[2]*S), 
                     "O2" = expression(O[2]), "pH" = "pH", 
                     "SO4" = expression(SO[4]), "temp" = "Temperature (°C)")
  
  p <- ggplot(df_sub, aes(x = Value, fill = Period)) +
    geom_histogram(aes(y = after_stat(density)), bins = 20, alpha = 0.6, position = "identity", color = "white", size = 0.1) +
    geom_density(size = 0.8, alpha = 0.2) +
    facet_grid(Period ~ .) + 
    scale_fill_manual(values = c("Pre-extinction" = color_hex, "Post-extinction" = color_hex)) +
    labs(title = display_names[[var_name]], x = NULL, y = NULL) +
    theme_bw(base_size = 14) + 
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, size = 16),
      axis.text = element_text(size = 10, color = "black"),
      panel.grid.minor = element_blank(),
      strip.text.y = element_text(size = 11, face = "bold") 
    )
  
  if(var_name != "temp") {
    p <- p + theme(strip.text.y = element_blank(), 
                   strip.background = element_blank())
  }
  
  return(p)
}
p_dom  <- make_var_plot("DOM", "#F8766D")
p_h2s  <- make_var_plot("H2S", "#B79F00")
p_o2   <- make_var_plot("O2",  "#00BA38")
p_ph   <- make_var_plot("pH",  "#00BFC4")
p_so4  <- make_var_plot("SO4", "#619CFF")
p_temp <- make_var_plot("temp", "#F564E3")

final_layout <- (p_dom | p_h2s | p_o2 | p_ph | p_so4 | p_temp) + 
  theme(
    plot.subtitle = element_text(size = 12, hjust = 0.5, face = "italic"),
    plot.margin = margin(10, 10, 10, 10)
  )

final_layout

niche_summary <- combined_niche %>%
  group_by(Variable, Period) %>%
  summarise(
    Mean = mean(Value, na.rm = TRUE),
    Median = median(Value, na.rm = TRUE),
    SD = sd(Value, na.rm = TRUE),
    Min = min(Value, na.rm = TRUE),
    Max = max(Value, na.rm = TRUE),
    Breadth_IQR = IQR(Value, na.rm = TRUE), 
    Sample_Size = n()
  ) %>%
  ungroup()

################
genus_counts <- epme_data %>%
  group_by(genus) %>%
  summarise(n_points = n(), .groups = "drop")

max_val <- max(genus_counts$n_points)
breaks_seq <- seq(0, max_val + 10, by = 10)

genera_stats <- genus_counts %>%
  mutate(bin = cut(n_points, 
                   breaks = breaks_seq, 
                   include.lowest = TRUE,
                   dig.lab = 5)) %>% # Ensures large numbers aren't in scientific notation
  group_by(bin) %>%
  summarise(count = n(), .groups = "drop_last") %>%
  mutate(percentage = (count / sum(count)) * 100) %>%
  ungroup()

######################## Motility density
motility_list <- unique(niche_data$motility)
plot_list <- list()

for (i in 1:length(motility_list)) {
  p <- motility_list[i]
  temp_data <- niche_data %>% filter(motility == p)
  
  p_plot <- ggplot(temp_data, aes(x = Value, fill = Variable)) +
    geom_histogram(aes(y = after_stat(density)), 
                   bins = 30, alpha = 0.8, position = "identity") +
    geom_density(alpha = 0.4, colour = "black") +
    # CHANGE 1: Use ncol = 1 and strip.position = "left" to stack variables vertically
    facet_wrap(~Variable, scales = "free", ncol = 1, strip.position = "left") +
    scale_fill_manual(values = my_colors) +
    labs(title = p, x = NULL, y = NULL) +
    theme_bw() +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      panel.grid.minor = element_blank(),
      strip.background = element_blank(),
      strip.placement = "outside", # Puts labels outside the axis
      axis.text.y = element_text(size = 7),
      axis.text.x = element_text(size = 8)
    )
  
  if (i == 1) {
    p_plot <- p_plot + theme(
      strip.text.y = element_text(angle = 0, face = "bold", size = 10)
    )
  } else {
    p_plot <- p_plot + theme(
      strip.text.y = element_blank()
    )
  }
  
  plot_list[[i]] <- p_plot
}

final_stitch <- plot_list[[1]] | plot_list[[2]] | plot_list[[3]]

final_stitch

############################
auc_over_7_pre <- ENM_results_pre %>% filter(test_AUC >= 0.7 & test_AUC < 1)
auc_over_7_post <- ENM_results_post %>% filter(test_AUC >= 0.7 & test_AUC < 1)

auc_over_7_both <- intersect(auc_over_7_pre$genus, auc_over_7_post$genus)

niche_summary <- combined_importance %>%
  group_by(Variable, Epoch) %>%
  summarise(
    Mean = mean(Importance, na.rm = TRUE),
    Median = median(Importance, na.rm = TRUE),
    SD = sd(Importance, na.rm = TRUE),
    Min = min(Importance, na.rm = TRUE),
    Max = max(Importance, na.rm = TRUE),
    # Niche Breadth (Interquartile Range) is great for reporting
    Breadth_IQR = IQR(Importance, na.rm = TRUE), 
    Sample_Size = n()
  ) %>%
  ungroup()
