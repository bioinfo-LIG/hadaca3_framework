# Supplementary Figure 6: combinations of RNA and DNAm options within each integration method (8 datasets, VIVO
# excluded: different score formula).
# For each method and each pair of RNA / DNAm modules (pre-processing, feature selection and, for late integration,
# deconvolution): median score of the pipelines with each combination of options (pipeline score averaged over the 8
# datasets) - median score of the method (colour); interaction contrast of the combination in each dataset (mean-based
# two-way decomposition: cell - RNA option - DNAm option + method), exact Wilcoxon signed-rank test over the datasets,
# BH-adjusted within each method and pair of modules (dots).
# Run from scripts/:  Rscript supp_fig6.R   ->  output/supp_fig6_*.csv, output/supp_fig6.pdf
source("common.R")

pairs = list(early = list("Pre-processing" = c("RNA_preprocessing", "DNAm_preprocessing"),
                          "Feature selection" = c("RNA_feature_selection", "DNAm_feature_selection")),
             late = list("Pre-processing" = c("RNA_preprocessing", "DNAm_preprocessing"),
                         "Feature selection" = c("RNA_feature_selection", "DNAm_feature_selection"),
                         "Deconvolution" = c("RNA_deconvolution", "DNAm_deconvolution")))
regime_methods = list(early = early_methods, late = late_methods)
w_test = function(x) if (length(x) >= 5 && any(x != 0)) exact_signrank_p(x) else 1

d8 = res %>% filter(dataset != "VIVO") %>% droplevels()
pipelines = d8 %>% mutate(pipeline = pipeline_key(.)) %>% group_by(pipeline) %>%
  mutate(mean_score = mean(score)) %>% ungroup() %>% distinct(pipeline, .keep_all = TRUE) # score averaged over the 8 datasets

combination = function(rg, m, pn) {
  rc = pairs[[rg]][[pn]][1]; mc = pairs[[rg]][[pn]][2]
  # colour: median of the combination - median of the method (pipeline scores averaged over the datasets)
  pm = pipelines %>% filter(method == m)
  value = pm %>% group_by(rna = .data[[rc]], dnam = .data[[mc]]) %>%
    summarise(median_score = median(mean_score), .groups = "drop") %>% mutate(value = median_score - median(pm$mean_score))
  # interaction contrast in each dataset, tested over the datasets
  inter = d8 %>% filter(method == m) %>% mutate(rna = .data[[rc]], dnam = .data[[mc]]) %>%
    group_by(dataset) %>% mutate(g = mean(score)) %>%
    group_by(dataset, rna) %>% mutate(r = mean(score)) %>% group_by(dataset, dnam) %>% mutate(c = mean(score)) %>%
    group_by(dataset, rna, dnam) %>% summarise(contrast = mean(score) - first(r) - first(c) + first(g), .groups = "drop") %>%
    group_by(rna, dnam) %>% summarise(interaction = median(contrast), p = w_test(contrast), .groups = "drop") %>%
    mutate(p_BH = p.adjust(p, method = "BH"), significant = p_BH < 0.05)
  value %>% left_join(inter, by = c("rna", "dnam")) %>% mutate(regime = rg, method = m, pair = pn, .before = 1)
}
tab = bind_rows(lapply(names(pairs), function(rg) bind_rows(lapply(regime_methods[[rg]], function(m)
  bind_rows(lapply(names(pairs[[rg]]), function(pn) combination(rg, m, pn)))))))

write.csv(tab, "output/supp_fig6_RNA_x_DNAm_combinations.csv", row.names = FALSE)

# one page per regime and pair of modules (A: early integration, B: late integration)
pdf("output/supp_fig6.pdf", width = 10, height = 4.2)
for (rg in names(pairs)) for (pn in names(pairs[[rg]])) {
  d = tab %>% filter(regime == rg, pair == pn)
  print(ggplot(d, aes(dnam, rna, fill = value)) + geom_tile(colour = "white") +
          geom_point(data = filter(d, significant), aes(shape = interaction > 0, size = abs(interaction))) +
          scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), labels = c(`TRUE` = "positive", `FALSE` = "negative")) +
          scale_size_area(max_size = 4) +
          scale_fill_gradient2(low = "#762A83", mid = "white", high = "#1B7837", limits = c(-0.1, 0.1), oob = scales::squish) +
          facet_grid(~ factor(method, levels = methods)) +
          labs(title = paste0(if (rg == "early") "A. Early" else "B. Late", " integration, ", tolower(pn), ": RNA x DNAm options"),
               subtitle = "colour: combination - median of the method; dots: interaction contrast, BH-adjusted p < 0.05",
               x = "DNAm option", y = "RNA option", fill = "Score difference", shape = "Interaction", size = "|interaction|") +
          theme_bw() + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)))
}
dev.off()
