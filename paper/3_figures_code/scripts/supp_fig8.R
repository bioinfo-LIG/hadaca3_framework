# Supplementary Figure 8: best pipeline of each integration method compared with its uni-omic counterparts.
# For each dataset and method: score of its best pipeline, of the onlyDNAm pipeline with the same DNAm side
# (pre-processing, feature selection, deconvolution of the DNAm), of the onlyRNA pipeline with the same RNA side, and
# of the best onlyDNAm and onlyRNA pipelines of the dataset.
# Run from scripts/:  Rscript supp_fig8.R   ->  output/supp_fig8_*.csv, output/supp_fig8.pdf
source("common.R")

# RNA side of a pipeline (pre-processing, feature selection, RNA deconvolution: the joint deconvolution for early
# integration), as dnam_side() in common.R
rna_side = function(d) paste(d$RNA_preprocessing, d$RNA_feature_selection, coalesce(d$deconvolution, d$RNA_deconvolution), sep = "|")

onlydnam = res %>% filter(method == "onlyDNAm") %>% transmute(dataset, dnam = dnam_side(.), score_same_DNAm_side = score)
onlyrna = res %>% filter(method == "onlyRNA") %>% transmute(dataset, rna = rna_side(.), score_same_RNA_side = score)
best_uniomic = res %>% filter(method %in% uniomic_methods) %>% group_by(dataset) %>%
  summarise(best_onlyDNAm = max(score[method == "onlyDNAm"]), best_onlyRNA = max(score[method == "onlyRNA"]), .groups = "drop")

top = res %>% filter(method %in% c(early_methods, late_methods)) %>%
  group_by(dataset, method) %>% slice_max(score, n = 1, with_ties = FALSE) %>% ungroup() %>%
  mutate(dnam = dnam_side(.), rna = rna_side(.)) %>%
  left_join(onlydnam, by = c("dataset", "dnam")) %>% left_join(onlyrna, by = c("dataset", "rna")) %>%
  left_join(best_uniomic, by = "dataset") %>%
  transmute(dataset, method, RNA_preprocessing, RNA_feature_selection, DNAm_preprocessing, DNAm_feature_selection,
            deconvolution, RNA_deconvolution, DNAm_deconvolution, score, score_same_DNAm_side, score_same_RNA_side,
            best_onlyDNAm, best_onlyRNA, gain_vs_same_DNAm_side = score - score_same_DNAm_side,
            gain_vs_best_onlyDNAm = score - best_onlyDNAm, gain_vs_best_onlyRNA = score - best_onlyRNA) %>%
  arrange(dataset, factor(method, levels = methods))

write.csv(top, "output/supp_fig8_best_pipeline_vs_uniomic.csv", row.names = FALSE, na = "")

long = top %>% select(dataset, method, `integrated top pipeline` = score, `onlyDNAm, same DNAm side` = score_same_DNAm_side,
                      `onlyRNA, same RNA side` = score_same_RNA_side) %>%
  pivot_longer(-c(dataset, method), names_to = "pipeline", values_to = "score")
pdf("output/supp_fig8.pdf", width = 10, height = 9)
print(ggplot(long, aes(score, factor(method, levels = rev(methods)))) +
        geom_vline(data = best_uniomic, aes(xintercept = best_onlyDNAm), colour = "grey40") +
        geom_vline(data = best_uniomic, aes(xintercept = best_onlyRNA), colour = "grey40", linetype = 2) +
        geom_line(aes(group = method), colour = "grey70") + geom_point(aes(shape = pipeline, colour = pipeline), size = 2) +
        facet_wrap(~ dataset, ncol = 3) +
        labs(title = "Best pipeline vs. its uni-omic counterparts (lines: best onlyDNAm, dashed: best onlyRNA of the dataset)",
             x = "Aggregated score", y = NULL, shape = NULL, colour = NULL) +
        theme_bw() + theme(legend.position = "bottom"))
dev.off()
