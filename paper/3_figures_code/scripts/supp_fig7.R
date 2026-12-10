# Supplementary Figure 7: peak score of each integration method compared with the best onlyDNAm pipeline.
# For each dataset: best score of the integration method - best score of onlyDNAm; the median over the 8 datasets
# without VIVO (different score formula) is added as a column.
# Run from scripts/:  Rscript supp_fig7.R   ->  output/supp_fig7_*.csv, output/supp_fig7.pdf
source("common.R")

best_onlyDNAm = res %>% filter(method == "onlyDNAm") %>% group_by(dataset) %>% summarise(best_onlyDNAm = max(score), .groups = "drop")
peak = res %>% filter(method %in% c(early_methods, late_methods)) %>%
  group_by(dataset, method) %>% summarise(n_pipelines = n(), top_score = max(score), .groups = "drop") %>%
  left_join(best_onlyDNAm, by = "dataset") %>%
  mutate(difference = top_score - best_onlyDNAm) %>%
  group_by(dataset) %>% mutate(best_of_dataset = difference == max(difference)) %>% ungroup()
peak_median = peak %>% filter(dataset != "VIVO") %>% group_by(method) %>%
  summarise(median_difference = median(difference), .groups = "drop")

write.csv(peak, "output/supp_fig7_peak_vs_best_onlyDNAm.csv", row.names = FALSE)
write.csv(peak_median, "output/supp_fig7_peak_vs_best_onlyDNAm_median.csv", row.names = FALSE)

cells = bind_rows(peak %>% transmute(column = as.character(dataset), method, difference, best_of_dataset),
                  peak_median %>% transmute(column = "median", method, difference = median_difference, best_of_dataset = FALSE)) %>%
  mutate(column = factor(column, levels = c(setdiff(datasets, "VIVO"), "median", "VIVO")))
pdf("output/supp_fig7.pdf", width = 9, height = 4.5)
print(ggplot(cells, aes(column, factor(method, levels = rev(methods)), fill = difference)) + geom_tile(colour = "white") +
        geom_tile(data = filter(cells, best_of_dataset), fill = NA, colour = "black", linewidth = 0.6) +
        geom_text(aes(label = sprintf("%+.3f", difference)), size = 2.5) +
        scale_fill_gradient2(low = "#762A83", mid = "white", high = "#1B7837", limits = c(-0.04, 0.04), oob = scales::squish) +
        labs(title = "Peak: best integrated - best onlyDNAm (framed: best method of the dataset)", x = NULL, y = NULL,
             fill = "Score difference") + theme_minimal())
dev.off()
