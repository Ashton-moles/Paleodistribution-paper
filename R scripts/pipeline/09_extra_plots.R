############################################################################################################
# 09_extra_plots.R - extra diagnostic and summary figures for the README
############################################################################################################
# Uses only committed files (Data/example_epme_cleaned_binned.RData, Data/ENM_results_*.csv).
# Needs dplyr, tidyr, ggplot2. Run from the repository root. Writes Plots/extra_*.png.
#
# Epoch rule: Wordian-Changhsingian = pre-extinction, Induan-Anisian = post-extinction.
# Occurrences without paleocoordinates are dropped from the map and latitude plots only.
############################################################################################################
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ggplot2)})

epoch_cols <- c("Pre-extinction" = "#2a9d8f", "Post-extinction" = "#e76f51")
stage_order <- c("Wordian","Capitanian","Wuchiapingian","Changhsingian","Induan","Olenekian","Anisian")
pre_stages <- stage_order[1:4]
th <- theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(size = 9.5, colour = "grey30"), legend.position = "bottom")
save <- function(p, f, w, h) ggsave(file.path("Plots", f), p, width = w, height = h, dpi = 200, bg = "white")

env <- new.env(); suppressWarnings(load("Data/example_epme_cleaned_binned.RData", envir = env))
occ <- env$epme_data %>%
  mutate(stage = factor(stage, stage_order),
         Epoch = factor(ifelse(stage %in% pre_stages, "Pre-extinction", "Post-extinction"), names(epoch_cols)))

pre  <- read.csv("Data/ENM_results_pre_all.csv"); post <- read.csv("Data/ENM_results_post.csv")
models <- bind_rows(mutate(pre, Epoch = "Pre-extinction"), mutate(post, Epoch = "Post-extinction")) %>%
  mutate(Epoch = factor(Epoch, names(epoch_cols)), n_occ = X.Training.samples + np,
         kept = test_AUC >= 0.8 & test_AUC < 1)

# ---- A. Model quality: AUC and TSS ----------------------------------------------------------------------
q <- models %>% select(Epoch, genus, AUC = test_AUC, TSS = test_TSS) %>% pivot_longer(c(AUC, TSS))
pA <- ggplot(q, aes(Epoch, value, fill = Epoch)) +
  geom_violin(alpha = .5, colour = NA) + geom_boxplot(width = .15, outlier.shape = NA, fill = "white") +
  geom_hline(data = data.frame(name = "AUC", y = c(.8)), aes(yintercept = y), linetype = 2, colour = "grey40") +
  facet_wrap(~name) + scale_fill_manual(values = epoch_cols, guide = "none") +
  labs(title = "Held-out model skill", subtitle = sprintf("All fitted genus models (pre n = %d, post n = %d); dashed line = 0.8 AUC filter", nrow(pre), nrow(post)),
       x = NULL, y = NULL) + th
save(pA, "extra_model_skill.png", 8, 4.5)

# ---- B. Test AUC vs number of occurrences (diagnostic) --------------------------------------------------
pB <- ggplot(models, aes(n_occ, test_AUC, colour = Epoch)) +
  geom_point(alpha = .6, size = 1.8) + geom_hline(yintercept = .8, linetype = 2, colour = "grey40") +
  scale_x_log10() + scale_colour_manual(values = epoch_cols, name = NULL) +
  labs(title = "Model skill vs number of presences per genus",
       subtitle = "Each point is one genus model; occurrences = training + test presences",
       x = "Presence records per genus (log scale)", y = "Test AUC") + th
save(pB, "extra_auc_vs_sample_size.png", 8, 4.8)

# ---- C. Dominant variable per genus ---------------------------------------------------------------------
lab <- c(temp = "Temperature", O2 = "Dissolved oxygen", pH = "pH", H2S = "Hydrogen sulfide",
         POC = "Particulate organic carbon", SO4 = "Sulfate")
imp <- models %>% filter(kept) %>%
  select(Epoch, genus, ends_with(".permutation.importance")) %>%
  pivot_longer(ends_with(".permutation.importance"), names_to = "var", values_to = "imp") %>%
  mutate(var = sub(".permutation.importance", "", var, fixed = TRUE))
dom <- imp %>% group_by(Epoch, genus) %>% slice_max(imp, n = 1, with_ties = FALSE) %>% ungroup() %>%
  count(Epoch, var) %>% group_by(Epoch) %>% mutate(share = n / sum(n)) %>% ungroup() %>%
  mutate(var = factor(lab[var], lab))
write.csv(dom, "Results/dominant_variable_counts.csv", row.names = FALSE)
pC <- ggplot(dom, aes(share, Epoch, fill = var)) + geom_col(width = .6) +
  geom_text(aes(label = n), position = position_stack(vjust = .5), size = 3.2, colour = "white") +
  scale_x_continuous(labels = scales::percent) +
  scale_fill_manual(values = c("#f2b705","#3d7ea6","#c1121f","#f77f00","#2d6a4f","#7b2cbf"), name = NULL) +
  labs(title = "Which variable matters most for each genus?",
       subtitle = "Highest permutation importance per kept model; labels are numbers of genera",
       x = "Share of kept genus models", y = NULL) + th + guides(fill = guide_legend(nrow = 2))
save(pC, "extra_dominant_variable.png", 9, 3.8)

# ---- D. Per-genus importance heatmap --------------------------------------------------------------------
hm <- imp %>% mutate(var = factor(lab[var], lab))
ord <- hm %>% group_by(Epoch, genus) %>% summarise(dom = as.integer(var[which.max(imp)]), top = max(imp), .groups = "drop") %>%
  arrange(Epoch, dom, desc(top)) %>% group_by(Epoch) %>% mutate(row = row_number()) %>% ungroup()
hm <- left_join(hm, ord, by = c("Epoch", "genus"))
pD <- ggplot(hm, aes(var, row, fill = imp)) + geom_tile() +
  facet_wrap(~Epoch, scales = "free_y") + scale_y_reverse() +
  scale_fill_viridis_c(name = "Importance (%)", option = "mako", direction = -1) +
  labs(title = "Per-genus permutation importance", subtitle = "One row per kept genus model, ordered by dominant variable",
       x = NULL, y = "Genus models") +
  th + theme(axis.text.x = element_text(angle = 40, hjust = 1), axis.text.y = element_blank(), panel.grid = element_blank())
save(pD, "extra_importance_heatmap.png", 9, 6)

# ---- E. Sampling effort per stage and phylum ------------------------------------------------------------
top_phyla <- names(sort(table(occ$phylum), decreasing = TRUE))[1:6]
eff <- occ %>% mutate(phylum = ifelse(phylum %in% top_phyla, phylum, "Other")) %>% count(stage, phylum)
pE <- ggplot(eff, aes(stage, n, fill = phylum)) + geom_col() +
  geom_vline(xintercept = 4.5, linetype = 2, colour = "grey30") +
  scale_fill_viridis_d(option = "turbo", name = NULL) +
  labs(title = "Sampling effort by stage", subtitle = "Occurrence records per stage; dashed line = end-Permian boundary",
       x = NULL, y = "Occurrences") + th + theme(axis.text.x = element_text(angle = 35, hjust = 1))
save(pE, "extra_sampling_effort.png", 9, 4.8)

# ---- F. Paleolatitude distribution ----------------------------------------------------------------------
lat <- occ %>% filter(!is.na(paleolat))
pF <- ggplot(lat, aes(paleolat, fill = Epoch, colour = Epoch)) +
  geom_density(alpha = .35, adjust = 1.2) + coord_flip() +
  scale_fill_manual(values = epoch_cols, name = NULL) + scale_colour_manual(values = epoch_cols, name = NULL) +
  scale_x_continuous(breaks = seq(-90, 90, 30)) +
  labs(title = "Paleolatitude of fossil occurrences",
       subtitle = sprintf("%s occurrences with paleocoordinates", format(nrow(lat), big.mark = ",")),
       x = "Paleolatitude (degrees)", y = "Density") + th
save(pF, "extra_paleolatitude.png", 6, 5.5)

# ---- G. Paleogeographic occurrence map by phylum --------------------------------------------------------
mp <- lat %>% filter(!is.na(paleolng)) %>% mutate(phylum = ifelse(phylum %in% top_phyla[1:4], phylum, "Other"))
pG <- ggplot(mp, aes(paleolng, paleolat, colour = phylum)) +
  geom_point(size = .5, alpha = .35) + facet_wrap(~Epoch, ncol = 1) +
  scale_colour_manual(values = c("#3d7ea6","#e76f51","#2a9d8f","#f2b705","grey55"), name = NULL) +
  coord_fixed(xlim = c(-180, 180), ylim = c(-90, 90), expand = FALSE) +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  labs(title = "Where the fossils are", subtitle = "Paleocoordinates (PALEOMAP); each point is one occurrence", x = "Paleolongitude", y = "Paleolatitude") + th
save(pG, "extra_paleo_map.png", 9, 8)
message("Wrote Plots/extra_*.png")
