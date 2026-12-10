# Figure 3: performance of the integration methods.
# A: score of each pipeline (mean over the 9 datasets); B: median score of each method in each dataset, with its
# 95% bootstrap interval; C: paired difference with the onlyDNAm pipelines of same DNAm side; D: rank of the median.
# Run from scripts/:  Rscript fig3.R   ->  output/fig3_*.csv, output/fig3.pdf
source("common.R")

# A: one point per pipeline, its score averaged over the 9 datasets
A = res %>% mutate(pipeline = pipeline_key(.)) %>%
  group_by(method, pipeline) %>% summarise(score = mean(score), .groups = "drop")

# B: median per dataset and method, 95% bootstrap interval (2,000 resamplings of the pipelines)
# The groups are processed in the order of the original analysis (alphabetical order of the block names of the
# framework), so that the random draws, hence the intervals, are those of the article.
boot_order = c("MKL", "onlyDNAm", "onlyRNA", "PriorMean", "Concat", "ConcatStd", "Mean", "wMean", "MCIA", "uniPort")
set.seed(1)
boot_ci = function(x) quantile(replicate(2000, median(sample(x, replace = TRUE))), c(0.025, 0.975), names = FALSE)
B = res %>% mutate(method = factor(method, levels = boot_order)) %>%
  group_by(dataset, method) %>%
  summarise(median_score = median(score), ci = list(boot_ci(score)), .groups = "drop") %>%
  mutate(ci_lower = sapply(ci, `[`, 1), ci_upper = sapply(ci, `[`, 2), method = as.character(method)) %>% select(-ci)

# C: for each DNAm configuration (pre-processing x feature selection), median score of the method (over its other
# modules) vs. median score of onlyDNAm; Hodges-Lehmann estimate and exact Wilcoxon signed-rank test over the
# configurations, Bonferroni-adjusted over the 8 integration methods of each dataset
config = res %>% mutate(config = paste(DNAm_preprocessing, DNAm_feature_selection)) %>%
  group_by(dataset, method, config) %>% summarise(score = median(score), .groups = "drop")
C = config %>% filter(method %in% c(early_methods, late_methods)) %>%
  inner_join(config %>% filter(method == "onlyDNAm") %>% select(dataset, config, ref = score), by = c("dataset", "config")) %>%
  group_by(dataset, method) %>%
  summarise(n_pairs = n(),
            estimate = unname(suppressWarnings(wilcox.test(score, ref, paired = TRUE, exact = FALSE, conf.int = TRUE))$estimate),
            ci_lower = suppressWarnings(wilcox.test(score, ref, paired = TRUE, exact = FALSE, conf.int = TRUE))$conf.int[1],
            ci_upper = suppressWarnings(wilcox.test(score, ref, paired = TRUE, exact = FALSE, conf.int = TRUE))$conf.int[2],
            p_value = exact_signrank_p(score - ref), .groups = "drop") %>%
  group_by(dataset) %>% mutate(p_adj_bonf = p.adjust(p_value, method = "bonferroni")) %>% ungroup()

# D: rank of the median score in each dataset (1 = best)
D = B %>% group_by(dataset) %>% mutate(rank = rank(-median_score, ties.method = "average")) %>% ungroup() %>%
  select(dataset, method, median_score, rank)

write.csv(A, "output/fig3_A_pipeline_scores.csv", row.names = FALSE)
write.csv(B, "output/fig3_B_median_by_dataset.csv", row.names = FALSE)
write.csv(C, "output/fig3_C_paired_difference_vs_onlyDNAm.csv", row.names = FALSE)
write.csv(D, "output/fig3_D_rank_of_median.csv", row.names = FALSE)

pdf("output/fig3.pdf", width = 10, height = 6)
print(ggplot(A, aes(factor(method, levels = methods), score)) + geom_violin(scale = "width") + geom_boxplot(width = 0.15) +
        labs(title = "A. Score of the pipelines (mean over the datasets)", x = NULL, y = "Aggregated score") + theme_bw())
print(ggplot(B, aes(dataset, median_score, fill = factor(method, levels = methods))) +
        geom_col(position = position_dodge(0.9)) +
        geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper), position = position_dodge(0.9), width = 0.3) +
        labs(title = "B. Median score by dataset (95% bootstrap interval)", x = NULL, y = "Median score", fill = NULL) + theme_bw())
print(ggplot(C, aes(estimate, factor(method, levels = rev(methods)), colour = p_adj_bonf < 0.05)) +
        geom_vline(xintercept = 0, linetype = 2) + geom_errorbarh(aes(xmin = ci_lower, xmax = ci_upper), height = 0.2) +
        geom_point() + facet_wrap(~ dataset) +
        labs(title = "C. Paired difference integration - onlyDNAm", x = NULL, y = NULL, colour = "adjusted p < 0.05") + theme_bw())
print(ggplot(D, aes(dataset, rank, colour = method, group = method)) + geom_line() + geom_point() + scale_y_reverse() +
        labs(title = "D. Rank of the median score", x = NULL, y = "Rank (1 = best)") + theme_bw())
dev.off()
