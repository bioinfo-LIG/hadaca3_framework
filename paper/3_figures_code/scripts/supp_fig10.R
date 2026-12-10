# Supplementary Figure 10: best pipeline of each method re-optimised in each dataset.
# For each method and dataset: modules and score of its best pipeline; the best pipeline of the dataset over all the
# methods (early, late and uni-omic) is flagged (hatched in the article).
# A: early integration; B: late integration and uni-omic pipelines.
# Run from scripts/:  Rscript supp_fig10.R   ->  output/supp_fig10_*.csv, output/supp_fig10.pdf
source("common.R")

modules = c("PP RNA" = "RNA_preprocessing", "FS RNA" = "RNA_feature_selection", "PP DNAm" = "DNAm_preprocessing",
            "FS DNAm" = "DNAm_feature_selection", "Deconv" = "deconvolution", "Deconv RNA" = "RNA_deconvolution",
            "Deconv DNAm" = "DNAm_deconvolution")

best = res %>% group_by(dataset, method) %>% slice_max(score, n = 1, with_ties = FALSE) %>% ungroup() %>%
  group_by(dataset) %>% mutate(best_of_dataset = score == max(score)) %>% ungroup() %>%
  mutate(panel = ifelse(method %in% early_methods, "A. Early integration", "B. Late integration and uni-omic")) %>%
  select(panel, method, dataset, all_of(unname(modules)), score, best_of_dataset) %>%
  arrange(panel, factor(method, levels = methods), dataset)

write.csv(best, "output/supp_fig10_best_pipeline_by_dataset.csv", row.names = FALSE, na = "")

# one column per option selected at least once; empty module (not applicable): no cell
long = best %>% mutate(row = sprintf("%s | %s | %.3f", method, dataset, score)) %>% # the score is written in the row name
  pivot_longer(all_of(unname(modules)), names_to = "module", values_to = "option") %>% filter(!is.na(option)) %>%
  mutate(module = factor(names(modules)[match(module, modules)], levels = names(modules)))
pdf("output/supp_fig10.pdf", width = 11, height = 11)
for (p in unique(best$panel)) {
  d = long %>% filter(panel == p) %>% mutate(row = factor(row, levels = rev(unique(row))))
  print(ggplot(d, aes(option, row)) + geom_tile(aes(fill = best_of_dataset), colour = "grey60") +
          scale_fill_manual(values = c(`FALSE` = "black", `TRUE` = "#D95F02"), labels = c(`FALSE` = "option selected",
                                                                                         `TRUE` = "option selected, best pipeline of the dataset")) +
          facet_grid(factor(method, levels = methods) ~ module, scales = "free", space = "free") +
          labs(title = paste0(p, ": best pipeline of each method in each dataset"), x = NULL, y = NULL, fill = NULL) +
          theme_minimal(base_size = 8) + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
                                               strip.text.y = element_blank(), legend.position = "bottom",
                                               plot.background = element_rect(fill = "white", colour = NA)))
}
dev.off()
