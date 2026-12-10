# Supplementary Figure 5: ranking of the methods under three scorings (8 datasets, VIVO excluded: different score
# formula): the aggregated score (5 cell types, 12 metrics), the cell-type correlation only (5 cell types), and the
# cell-type correlation restricted to basal and classic (not available in SDE5).
# A: median score of each method in each dataset and scoring, and its rank among the methods; B: difference with the
#    median of onlyDNAm, summarised over the datasets (median, min, max).
# Run from scripts/:  Rscript supp_fig5.R   ->  output/supp_fig5_*.csv, output/supp_fig5.pdf
source("common.R")

d8 = res %>% filter(dataset != "VIVO") %>% droplevels() %>%
  mutate(score_celltype_corr = sqrt(pearson_row_norm * spearman_row_norm)) # cell-type correlation family on the 5 cell types
scorings = c("Full aggregate (5 CT, 12 metrics)" = "score", "Cell-type corr. only (5 CT)" = "score_celltype_corr",
             "Cell-type corr. only (2 CT: basal + classic)" = "score_basal_classic")

# A: median of each method in each dataset and scoring; rank among the methods (1 = best); difference with onlyDNAm
A = bind_rows(lapply(names(scorings), function(s) d8 %>% group_by(dataset, method) %>%
                       summarise(median_score = median(.data[[scorings[[s]]]]), .groups = "drop") %>% mutate(scoring = s))) %>%
  filter(!is.na(median_score)) %>% # no score restricted to 2 cell types in SDE5
  group_by(dataset, scoring) %>%
  mutate(rank = rank(-median_score, ties.method = "average"), diff_onlyDNAm = median_score - median_score[method == "onlyDNAm"]) %>%
  ungroup() %>% mutate(scoring = factor(scoring, levels = names(scorings)))

# B: difference with onlyDNAm over the datasets
B = A %>% filter(method != "onlyDNAm") %>% group_by(scoring, method) %>%
  summarise(n_datasets = n(), median_diff = median(diff_onlyDNAm), min_diff = min(diff_onlyDNAm), max_diff = max(diff_onlyDNAm),
            .groups = "drop")

write.csv(A, "output/supp_fig5_A_median_rank_by_scoring.csv", row.names = FALSE)
write.csv(B, "output/supp_fig5_B_difference_vs_onlyDNAm.csv", row.names = FALSE)

pdf("output/supp_fig5.pdf", width = 10, height = 7)
print(ggplot(A, aes(scoring, rank, colour = factor(method, levels = methods), group = method)) + geom_line() + geom_point() +
        scale_y_reverse(breaks = seq_along(methods)) + scale_x_discrete(labels = function(x) gsub(" \\(", "\n(", x)) +
        facet_wrap(~ dataset, ncol = 4) +
        labs(title = "A. Rank of the median score under three scorings", x = NULL, y = "Rank (1 = best)", colour = NULL) +
        theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6)))
print(ggplot(B, aes(y = factor(method, levels = rev(methods)))) + geom_vline(xintercept = 0, linetype = 2) +
        geom_errorbarh(aes(xmin = min_diff, xmax = max_diff), height = 0.2) + geom_point(aes(x = median_diff)) +
        facet_wrap(~ scoring, nrow = 1, labeller = label_wrap_gen(25)) +
        labs(title = "B. Median score - median score of onlyDNAm (point: median over the datasets, bar: range)", x = NULL, y = NULL) +
        theme_bw())
dev.off()
