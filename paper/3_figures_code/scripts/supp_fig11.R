# Supplementary Figure 11: generalist pipeline of each method compared with the generalist onlyDNAm pipeline.
# The generalist pipeline of a method is its combination of modules with the best mean relative gain over the best
# uni-omic pipeline of each dataset (8 datasets, VIVO excluded), as in figure 6A, here for all the methods. For each
# dataset: score of the generalist pipeline - score of the generalist onlyDNAm pipeline; the median over the 8 datasets
# without VIVO is added as a column.
# Run from scripts/:  Rscript supp_fig11.R   ->  output/supp_fig11_*.csv, output/supp_fig11.pdf
source("common.R")

bench = setdiff(datasets, "VIVO")
best_uniomic = res %>% filter(method %in% uniomic_methods) %>% group_by(dataset) %>% summarise(best = max(score), .groups = "drop")
generalist = res %>% filter(dataset %in% bench) %>% mutate(pipeline = pipeline_key(.)) %>%
  inner_join(best_uniomic, by = "dataset") %>%
  group_by(method, pipeline) %>%
  summarise(n_datasets = n(), mean_relative_gain = mean((score - best) / best), .groups = "drop") %>%
  filter(n_datasets == length(bench)) %>%
  group_by(method) %>% slice_max(mean_relative_gain, n = 1, with_ties = FALSE) %>% ungroup()

scores = res %>% mutate(pipeline = pipeline_key(.)) %>% semi_join(generalist, by = c("method", "pipeline"))
diff = scores %>% group_by(dataset) %>% mutate(onlyDNAm_score = score[method == "onlyDNAm"]) %>% ungroup() %>%
  filter(method != "onlyDNAm") %>% mutate(difference = score - onlyDNAm_score) %>%
  group_by(dataset) %>% mutate(best_of_dataset = method %in% c(early_methods, late_methods) &
                                 difference == max(difference[method %in% c(early_methods, late_methods)])) %>% ungroup() %>%
  select(dataset, method, score, onlyDNAm_score, difference, best_of_dataset)
diff_median = diff %>% filter(dataset != "VIVO") %>% group_by(method) %>% summarise(median_difference = median(difference), .groups = "drop")

write.csv(scores %>% distinct(method, .keep_all = TRUE) %>% select(method, RNA_preprocessing:DNAm_deconvolution) %>%
            left_join(generalist %>% select(method, mean_relative_gain), by = "method"),
          "output/supp_fig11_generalist_pipelines.csv", row.names = FALSE, na = "")
write.csv(diff, "output/supp_fig11_generalist_vs_onlyDNAm.csv", row.names = FALSE)
write.csv(diff_median, "output/supp_fig11_generalist_vs_onlyDNAm_median.csv", row.names = FALSE)

cells = bind_rows(diff %>% transmute(column = as.character(dataset), method, difference, best_of_dataset),
                  diff_median %>% transmute(column = "median", method, difference = median_difference, best_of_dataset = FALSE)) %>%
  mutate(column = factor(column, levels = c(bench, "median", "VIVO")))
pdf("output/supp_fig11.pdf", width = 9, height = 5)
print(ggplot(cells, aes(column, factor(method, levels = rev(methods)), fill = difference)) + geom_tile(colour = "white") +
        geom_tile(data = filter(cells, best_of_dataset), fill = NA, colour = "black", linewidth = 0.6) +
        geom_text(aes(label = sprintf("%+.3f", difference)), size = 2.5) +
        scale_fill_gradient2(low = "#762A83", mid = "white", high = "#1B7837", limits = c(-0.04, 0.04), oob = scales::squish) +
        labs(title = "Generalist pipeline - generalist onlyDNAm pipeline (framed: best integration method of the dataset)",
             x = NULL, y = NULL, fill = "Score difference") + theme_minimal())
dev.off()
