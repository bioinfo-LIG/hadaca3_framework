# Supplementary Figure 3: ranking of the methods in each family of metrics (8 datasets, VIVO excluded: different score
# formula).
# A: median score of each method in each dataset, for each family of metrics and for the aggregated score, and its rank
#    among the methods; B: difference with the median of onlyDNAm, summarised over the datasets (median, min, max).
# Run from scripts/:  Rscript supp_fig3.R   ->  output/supp_fig3_*.csv, output/supp_fig3.pdf
source("common.R")

d8 = res %>% filter(dataset != "VIVO") %>% droplevels()
for (f in names(families)) d8[[f]] = geo_mean(d8, families[[f]]) # family score: geometric mean of its metrics
scorings = c(setNames(names(families), names(families)), "Aggregated score" = "score") # name in the figure = column

# A: median of each method in each dataset and scoring; rank among the methods (1 = best); difference with onlyDNAm
A = bind_rows(lapply(names(scorings), function(s) d8 %>% group_by(dataset, method) %>%
                       summarise(median_score = median(.data[[scorings[[s]]]], na.rm = TRUE), .groups = "drop") %>%
                       mutate(scoring = s))) %>%
  group_by(dataset, scoring) %>%
  mutate(rank = rank(-median_score, ties.method = "average"), diff_onlyDNAm = median_score - median_score[method == "onlyDNAm"]) %>%
  ungroup() %>% mutate(scoring = factor(scoring, levels = names(scorings)))

# B: difference with onlyDNAm over the 8 datasets
B = A %>% filter(method != "onlyDNAm") %>% group_by(scoring, method) %>%
  summarise(median_diff = median(diff_onlyDNAm), min_diff = min(diff_onlyDNAm), max_diff = max(diff_onlyDNAm), .groups = "drop")

write.csv(A, "output/supp_fig3_A_median_rank_by_family.csv", row.names = FALSE)
write.csv(B, "output/supp_fig3_B_difference_vs_onlyDNAm.csv", row.names = FALSE)

pdf("output/supp_fig3.pdf", width = 10, height = 7)
print(ggplot(A, aes(scoring, rank, colour = factor(method, levels = methods), group = method)) + geom_line() + geom_point() +
        scale_y_reverse(breaks = seq_along(methods)) + facet_wrap(~ dataset, ncol = 4) +
        labs(title = "A. Rank of the median score by family of metrics", x = NULL, y = "Rank (1 = best)", colour = NULL) +
        theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1)))
print(ggplot(B, aes(y = factor(method, levels = rev(methods)))) + geom_vline(xintercept = 0, linetype = 2) +
        geom_errorbarh(aes(xmin = min_diff, xmax = max_diff), height = 0.2) + geom_point(aes(x = median_diff)) +
        facet_wrap(~ scoring, nrow = 1) +
        labs(title = "B. Median score - median score of onlyDNAm (point: median over the datasets, bar: range)", x = NULL, y = NULL) +
        theme_bw())
dev.off()
