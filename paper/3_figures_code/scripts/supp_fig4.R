# Supplementary Figure 4: the 12 metrics of the best pipeline of each method (radar plots).
# The best pipeline of a method is the one with the best mean score over the 9 datasets (among the pipelines evaluated
# in the 9 datasets); its metrics are shown in the 8 datasets without VIVO (different score formula).
# Run from scripts/:  Rscript supp_fig4.R   ->  output/supp_fig4_*.csv, output/supp_fig4.pdf
source("common.R")

metrics = c(aid_norm = "aid", sdid_norm = "sdid", pearson_tot_norm = "pr_t", spearman_tot_norm = "sp_t",
            pearson_col_norm = "pr_c", spearman_col_norm = "sp_c", pearson_row_norm = "pr_r", spearman_row_norm = "sp_r",
            rmse_norm = "rmse", mae_norm = "mae", aitchison_norm = "aitch.", jsd_norm = "jsd") # order around the radar

best = res %>% mutate(pipeline = pipeline_key(.)) %>%
  group_by(method, pipeline) %>% filter(n_distinct(dataset) == length(datasets)) %>%
  summarise(mean_score = mean(score), .groups = "drop") %>%
  group_by(method) %>% slice_max(mean_score, n = 1, with_ties = FALSE) %>% ungroup()

radar = res %>% filter(dataset != "VIVO") %>% droplevels() %>% mutate(pipeline = pipeline_key(.)) %>%
  semi_join(best, by = c("method", "pipeline")) %>%
  select(method, dataset, RNA_preprocessing:DNAm_deconvolution, score, all_of(names(metrics)))
long = radar %>% pivot_longer(all_of(names(metrics)), names_to = "metric", values_to = "value") %>%
  mutate(metric = factor(metrics[metric], levels = metrics), method = factor(method, levels = methods)) %>%
  filter(!is.na(value)) # the JSD is missing in VITR and SDN4

write.csv(best, "output/supp_fig4_best_pipelines.csv", row.names = FALSE)
write.csv(radar, "output/supp_fig4_metrics_of_best_pipelines.csv", row.names = FALSE, na = "")

pdf("output/supp_fig4.pdf", width = 12, height = 9)
print(ggplot(long, aes(metric, value, colour = dataset, group = dataset)) + geom_polygon(fill = NA) + geom_point(size = 0.8) +
        coord_polar() + scale_y_continuous(limits = c(0, 1)) + facet_wrap(~ method, ncol = 4) +
        labs(title = "Metrics of the best pipeline of each method", x = NULL, y = NULL, colour = NULL) + theme_bw())
dev.off()
