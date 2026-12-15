############################################################################################################
# 10_sensitivity.R - does the headline result depend on the model-quality filter?
############################################################################################################
# The main analysis keeps genus models with 0.8 <= test AUC < 1. That is a filtering choice, so this script
# repeats the pre vs post temperature comparison under other choices:
#   * lower AUC cut-off: none, 0.6, 0.7, 0.8, 0.9 (upper bound AUC < 1 always applied)
#   * minimum presence records per genus (training + test): any, >= 6, >= 8, >= 10
# For each combination it reports model counts, median temperature importance pre and post, the share of
# genera led by temperature, and an unpaired Mann-Whitney p-value (Holm-adjusted across all combinations).
# Needs dplyr, tidyr, ggplot2. Run from the repository root. Writes Results/sensitivity.csv and
# Plots/extra_sensitivity.png.
############################################################################################################
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ggplot2)})
dir.create("Results", showWarnings = FALSE)

pre  <- read.csv("Data/ENM_results_pre_all.csv"); post <- read.csv("Data/ENM_results_post.csv")
prep <- function(d) d %>% mutate(n_occ = X.Training.samples + np)
pre <- prep(pre); post <- prep(post)
imp_cols <- grep("\\.permutation\\.importance$", names(pre), value = TRUE)

lead_temp <- function(d) mean(max.col(as.matrix(d[, imp_cols]), ties.method = "first") ==
                               match("temp.permutation.importance", imp_cols))

grid <- expand.grid(auc_min = c(0, 0.6, 0.7, 0.8, 0.9), min_n = c(0, 6, 8, 10))
res <- lapply(seq_len(nrow(grid)), function(i) {
  a <- grid$auc_min[i]; m <- grid$min_n[i]
  f <- function(d) d %>% filter(test_AUC >= a, test_AUC < 1, n_occ >= m)
  p1 <- f(pre); p2 <- f(post)
  if (nrow(p1) < 5 || nrow(p2) < 5) return(NULL)
  data.frame(auc_min = a, min_presences = m, n_pre = nrow(p1), n_post = nrow(p2),
             median_temp_pre = median(p1$temp.permutation.importance),
             median_temp_post = median(p2$temp.permutation.importance),
             temp_led_share_pre = round(lead_temp(p1), 3), temp_led_share_post = round(lead_temp(p2), 3),
             p_raw = suppressWarnings(wilcox.test(p1$temp.permutation.importance, p2$temp.permutation.importance, exact = FALSE)$p.value))
}) %>% bind_rows() %>% mutate(p_holm = p.adjust(p_raw, "holm"),
                              median_temp_pre = round(median_temp_pre, 2), median_temp_post = round(median_temp_post, 2))
write.csv(res, "Results/sensitivity.csv", row.names = FALSE)
print(res)
cat(sprintf("\nTemperature importance lower post than pre in %d of %d settings; Holm p < 0.05 in %d.\n",
            sum(res$median_temp_pre > res$median_temp_post), nrow(res), sum(res$p_holm < 0.05)))

plot_df <- res %>% select(auc_min, min_presences, pre = median_temp_pre, post = median_temp_post) %>%
  pivot_longer(c(pre, post), names_to = "Epoch", values_to = "median") %>%
  mutate(Epoch = factor(ifelse(Epoch == "pre", "Pre-extinction", "Post-extinction"), c("Pre-extinction", "Post-extinction")),
         min_presences = factor(min_presences, labels = paste0(">= ", sort(unique(min_presences)), " presences")),
         min_presences = factor(min_presences))
p <- ggplot(plot_df, aes(factor(auc_min), median, colour = Epoch, group = Epoch)) +
  geom_line() + geom_point(size = 2) + facet_wrap(~min_presences, nrow = 1) +
  scale_colour_manual(values = c("Pre-extinction" = "#2a9d8f", "Post-extinction" = "#e76f51"), name = NULL) +
  labs(title = "Sensitivity of the headline result to the quality filter",
       subtitle = "Median temperature permutation importance across lower AUC cut-offs and minimum presence counts",
       x = "Lower test-AUC cut-off", y = "Median importance (%)") +
  theme_minimal(base_size = 12) + theme(legend.position = "bottom", plot.title = element_text(face = "bold"),
                                       plot.subtitle = element_text(size = 9.5, colour = "grey30"))
ggsave("Plots/extra_sensitivity.png", p, width = 10, height = 4.2, dpi = 200, bg = "white")
