# Supplementary Figure 9: leaderboard-decay curves: score of the 100 best pipelines of each method in each dataset,
# against their rank.
# Run from scripts/:  Rscript supp_fig9.R   ->  output/supp_fig9_*.csv, output/supp_fig9.pdf
source("common.R")

leaderboard = res %>% select(dataset, method, score) %>%
  group_by(dataset, method) %>% arrange(desc(score), .by_group = TRUE) %>%
  mutate(rank = row_number(), n_pipelines = n()) %>% ungroup() %>%
  filter(rank <= 100)

write.csv(leaderboard, "output/supp_fig9_leaderboard_top100.csv", row.names = FALSE)

pdf("output/supp_fig9.pdf", width = 10, height = 8)
print(ggplot(leaderboard, aes(rank, score, colour = factor(method, levels = methods))) + geom_line() +
        facet_wrap(~ dataset, scales = "free_y", ncol = 3) +
        labs(title = "Leaderboard decay (top 100)", x = "Rank among the evaluated pipelines", y = "Aggregated score", colour = NULL) +
        theme_bw() + theme(legend.position = "bottom"))
dev.off()
