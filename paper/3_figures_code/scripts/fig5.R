# Figure 5: top-performing pipelines.
# A: top score of each method in each dataset and its rank among the methods; B: gain of the integrated pipelines over
# the onlyDNAm pipeline with the same DNAm side (median over all the pipelines of the method, and over its top 10%).
# Run from scripts/:  Rscript fig5.R   ->  output/fig5_*.csv, output/fig5.pdf
source("common.R")

# A: best pipeline of each method in each dataset, ranked among the methods (1 = best)
A = res %>% group_by(dataset, method) %>% summarise(top_score = max(score), .groups = "drop") %>%
  group_by(dataset) %>% mutate(rank = rank(-top_score, ties.method = "min")) %>% ungroup()

# B: each integrated pipeline vs. the onlyDNAm pipeline with the same DNAm side (pre-processing, feature selection,
# deconvolution of the DNAm); median difference over all the pipelines of the method (delta_all) and over its 10% best
# pipelines (delta_top)
onlydnam = res %>% filter(method == "onlyDNAm") %>% transmute(dataset, side = dnam_side(.), score_onlyDNAm = score)
B = res %>% filter(method %in% c(early_methods, late_methods)) %>% mutate(side = dnam_side(.)) %>%
  inner_join(onlydnam, by = c("dataset", "side")) %>%
  mutate(delta = score - score_onlyDNAm) %>%
  group_by(dataset, method) %>% arrange(desc(score), .by_group = TRUE) %>%
  summarise(n_pipelines = n(), n_top = ceiling(0.1 * n()), delta_all = median(delta),
            delta_top = median(delta[seq_len(first(n_top))]), .groups = "drop")

write.csv(A, "output/fig5_A_top_score_rank.csv", row.names = FALSE)
write.csv(B, "output/fig5_B_gain_vs_onlyDNAm_same_DNAm_side.csv", row.names = FALSE)

pdf("output/fig5.pdf", width = 10, height = 6)
print(ggplot(A, aes(dataset, rank, colour = factor(method, levels = methods), group = method)) + geom_line() + geom_point() +
        scale_y_reverse(breaks = 1:10) + labs(title = "A. Rank of the top score", x = NULL, y = "Rank (1 = best)", colour = NULL) + theme_bw())
print(ggplot(B, aes(y = factor(method, levels = rev(methods)))) + geom_vline(xintercept = 0, linetype = 2) +
        geom_segment(aes(x = delta_all, xend = delta_top, yend = factor(method, levels = rev(methods))), colour = "grey70") +
        geom_point(aes(x = delta_all), shape = 21, fill = "white") + geom_point(aes(x = delta_top)) + facet_wrap(~ dataset) +
        labs(title = "B. Integrated - onlyDNAm with the same DNAm side (white: all pipelines; black: top 10%)", x = NULL, y = NULL) + theme_bw())
dev.off()
