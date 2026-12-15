############################################################################################################
# 08_readme_summary.R  -  headline statistics and the headline figure used in the README
############################################################################################################
# Everything printed or plotted here is computed directly from files that are committed in this repo:
#   Data/example_epme_cleaned_binned.RData   (cleaned occurrences, object `epme_data`)
#   Data/ENM_results_pre_all.csv, Data/ENM_results_post.csv   (one row per genus MaxEnt model)
#
# Run from the repository root:  source("R scripts/pipeline/08_readme_summary.R")
# Needs only dplyr, tidyr, ggplot2 (no MaxEnt / Java / cGENIE). Runs in a few seconds.
#
# Outputs:
#   Results/headline_statistics.csv      key numbers quoted in the README
#   Results/importance_summary.csv       median / IQR permutation importance per variable and epoch
#   Results/importance_tests.csv         Mann-Whitney (pre vs post) per variable, Holm-adjusted
#   Plots/importance_pre_vs_post.png     headline figure
#
# Choices made explicit (so a reviewer can disagree with them):
#   * Models are kept if 0.8 <= test AUC < 1 (same rule as 03_plots.R section 09).
#   * Pre and post model sets are treated as independent samples (different genera, different grids),
#     so an unpaired Mann-Whitney test is used; p-values are Holm-adjusted across the 6 variables.
#   * AUC here is from a global background, which inflates AUC; read it as a relative, not absolute, score.
############################################################################################################

suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ggplot2)})

dir.create("Results", showWarnings = FALSE)
vars <- c(temp = "Temperature", O2 = "Dissolved oxygen", pH = "pH",
          H2S = "Hydrogen sulfide", POC = "Particulate organic carbon", SO4 = "Sulfate")
auc_range <- c(0.8, 1)

# ---- 1. Occurrence data ---------------------------------------------------------------------------------
env <- new.env(); load("Data/example_epme_cleaned_binned.RData", envir = env)
occ <- env$epme_data
stage_order <- c("Wordian","Capitanian","Wuchiapingian","Changhsingian","Induan","Olenekian","Anisian")
occ_stage <- occ %>% filter(stage %in% stage_order)

# ---- 2. Model results -----------------------------------------------------------------------------------
pre  <- read.csv("Data/ENM_results_pre_all.csv")
post <- read.csv("Data/ENM_results_post.csv")
keep <- function(d) d %>% filter(test_AUC >= auc_range[1], test_AUC < auc_range[2])
pre_k <- keep(pre); post_k <- keep(post)

headline <- tibble::tribble(
  ~metric, ~value,
  "occurrence records in cleaned dataset (all stages)", nrow(occ),
  "occurrence records, Wordian-Anisian",               nrow(occ_stage),
  "genera in cleaned dataset",                         n_distinct(occ$genus),
  "phyla in cleaned dataset",                          n_distinct(occ$phylum),
  "genus-level models fitted, pre-extinction",         nrow(pre),
  "genus-level models fitted, post-extinction",        nrow(post),
  "models kept (0.8 <= test AUC < 1), pre",            nrow(pre_k),
  "models kept (0.8 <= test AUC < 1), post",           nrow(post_k),
  "mean test AUC of kept models, pre",                 round(mean(pre_k$test_AUC), 3),
  "mean test AUC of kept models, post",                round(mean(post_k$test_AUC), 3),
  "median test TSS of kept models, pre",               round(median(pre_k$test_TSS), 3),
  "median test TSS of kept models, post",              round(median(post_k$test_TSS), 3)
)
write.csv(headline, "Results/headline_statistics.csv", row.names = FALSE)
print(as.data.frame(headline), right = FALSE)

# ---- 3. Permutation importance, pre vs post -------------------------------------------------------------
long <- bind_rows(mutate(pre_k, Epoch = "Pre-extinction"), mutate(post_k, Epoch = "Post-extinction")) %>%
  select(genus, Epoch, ends_with(".permutation.importance")) %>%
  pivot_longer(ends_with(".permutation.importance"), names_to = "Variable", values_to = "Importance") %>%
  mutate(Variable = sub(".permutation.importance", "", Variable, fixed = TRUE),
         Epoch = factor(Epoch, c("Pre-extinction", "Post-extinction")))

imp_summary <- long %>% group_by(Epoch, Variable) %>%
  summarise(n_models = n(), median = median(Importance), q25 = quantile(Importance, .25),
            q75 = quantile(Importance, .75), mean = mean(Importance), .groups = "drop") %>%
  mutate(across(c(median, q25, q75, mean), ~ round(.x, 2)))
write.csv(imp_summary, "Results/importance_summary.csv", row.names = FALSE)
print(as.data.frame(imp_summary))

tests <- lapply(names(vars), function(v) {
  a <- long$Importance[long$Variable == v & long$Epoch == "Pre-extinction"]
  b <- long$Importance[long$Variable == v & long$Epoch == "Post-extinction"]
  w <- suppressWarnings(wilcox.test(a, b, exact = FALSE))
  # "common language" effect size: P(pre > post) + 0.5 P(tie)
  cl <- mean(outer(a, b, ">")) + 0.5 * mean(outer(a, b, "=="))
  data.frame(variable = v, median_pre = round(median(a), 2), median_post = round(median(b), 2),
             p_raw = w$p.value, prob_pre_greater = round(cl, 3))
}) %>% bind_rows() %>% mutate(p_holm = p.adjust(p_raw, "holm"))
write.csv(tests, "Results/importance_tests.csv", row.names = FALSE)
print(tests)

# ---- 4. Headline figure ---------------------------------------------------------------------------------
cols <- c("Pre-extinction" = "#2a9d8f", "Post-extinction" = "#e76f51")
order_vars <- imp_summary %>% filter(Epoch == "Pre-extinction") %>% arrange(median, mean) %>% pull(Variable)
plot_df <- long %>% mutate(Variable = factor(Variable, order_vars, labels = vars[order_vars]))

p <- ggplot(plot_df, aes(Importance, Variable, fill = Epoch)) +
  geom_boxplot(outlier.shape = NA, alpha = .85, width = .65, linewidth = .35,
               position = position_dodge(.75)) +
  scale_fill_manual(values = cols, name = NULL) +
  scale_x_continuous(trans = "pseudo_log", breaks = c(0, 1, 10, 50, 100)) +
  labs(title = "Which variables drive genus-level niche models?",
       subtitle = sprintf("Permutation importance in per-genus MaxEnt models (pre n = %d, post n = %d; 0.8 <= test AUC < 1)",
                          nrow(pre_k), nrow(post_k)),
       x = "Permutation importance (%), pseudo-log axis", y = NULL) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold"), plot.subtitle = element_text(size = 9.5, colour = "grey30"))
ggsave("Plots/importance_pre_vs_post.png", p, width = 9, height = 5, dpi = 200, bg = "white")
message("Wrote Results/*.csv and Plots/importance_pre_vs_post.png")
