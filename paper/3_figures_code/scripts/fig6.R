# Figure 6: validation of the generalist pipelines.
# A: generalist pipeline of each strategy: the combination of modules with the best mean relative gain over the best
#    uni-omic pipeline of each dataset (8 datasets, VIVO excluded); B, D: relative gain of each generalist pipeline over
#    the onlyDNAm generalist pipeline, on the benchmark (B) and on the unseen mixtures (D); C, E: score by family of
#    metrics, and one-sided paired Wilcoxon tests strategy > onlyDNAm (8 datasets, BH over the 3 strategies).
# Run from scripts/:  Rscript fig6.R   ->  output/fig6_*.csv, output/fig6.pdf
source("common.R")

strategies = c("Concat", "wMean", "PriorMean") # the best strategy of each family (early, late generic, late with prior knowledge)
shown = c("onlyDNAm", "onlyRNA", strategies)
bench = setdiff(datasets, "VIVO")

# ---- A: generalist pipelines ----
best_uniomic = res %>% filter(method %in% uniomic_methods) %>% group_by(dataset) %>% summarise(best = max(score), .groups = "drop")
generalist = res %>% filter(method %in% shown, dataset %in% bench) %>% mutate(pipeline = pipeline_key(.)) %>%
  inner_join(best_uniomic, by = "dataset") %>%
  group_by(method, pipeline) %>%
  summarise(n_datasets = n(), mean_relative_gain = mean((score - best) / best), .groups = "drop") %>%
  filter(n_datasets == length(bench)) %>%
  group_by(method) %>% slice_max(mean_relative_gain, n = 1, with_ties = FALSE) %>% ungroup()
A = res %>% mutate(pipeline = pipeline_key(.)) %>% semi_join(generalist, by = c("method", "pipeline")) %>%
  distinct(method, pipeline, .keep_all = TRUE) %>%
  select(method, RNA_preprocessing:DNAm_deconvolution) %>%
  left_join(generalist %>% select(method, mean_relative_gain), by = "method")

# ---- scores of the generalist pipelines: benchmark (this table) and unseen mixtures (re-run) ----
unseen = read.csv("../00_results/hadaca3_generalist_unseen.csv", stringsAsFactors = FALSE, na.strings = c("", "NA")) %>% mutate(dataset = factor(dataset, levels = datasets))
scores = bind_rows(
  res %>% mutate(pipeline = pipeline_key(.)) %>% semi_join(generalist, by = c("method", "pipeline")) %>% mutate(condition = "benchmark"),
  unseen %>% mutate(condition = "unseen")) %>%
  select(condition, dataset, method, score, all_of(unname(unlist(families))))

# ---- B, D: relative gain over the onlyDNAm generalist pipeline ----
gain = scores %>% group_by(condition, dataset) %>% mutate(onlyDNAm_score = score[method == "onlyDNAm"]) %>% ungroup() %>%
  filter(method %in% strategies) %>% mutate(relative_gain = (score - onlyDNAm_score) / onlyDNAm_score) %>%
  select(condition, dataset, method, score, onlyDNAm_score, relative_gain)
gain_mean = gain %>% filter(dataset != "VIVO") %>% group_by(condition, method) %>%
  summarise(mean_relative_gain = mean(relative_gain), .groups = "drop") # VIVO: different score formula, not in the mean

# ---- C, E: score by family of metrics, and tests vs. onlyDNAm ----
fam = bind_rows(lapply(names(families), function(f) scores %>% mutate(family = f, value = geo_mean(scores, families[[f]]))),
                scores %>% filter(dataset != "VIVO") %>% mutate(family = "Aggregated score", value = score)) %>%
  filter(method %in% c("onlyDNAm", strategies), !is.na(value)) %>% select(condition, dataset, method, family, value)
tests = fam %>% filter(dataset != "VIVO") %>%
  inner_join(fam %>% filter(method == "onlyDNAm") %>% select(condition, dataset, family, ref = value), by = c("condition", "dataset", "family")) %>%
  filter(method != "onlyDNAm") %>%
  group_by(condition, family, method) %>%
  summarise(n = n(), n_better = sum(value > ref), median_diff = median(value - ref),
            p = wilcox.test(value, ref, paired = TRUE, exact = TRUE, alternative = "greater")$p.value, .groups = "drop") %>%
  group_by(condition, family) %>% mutate(p_BH = p.adjust(p, method = "BH")) %>% ungroup()

write.csv(A, "output/fig6_A_generalist_pipelines.csv", row.names = FALSE, na = "")
write.csv(gain, "output/fig6_BD_relative_gain.csv", row.names = FALSE)
write.csv(gain_mean, "output/fig6_BD_mean_relative_gain.csv", row.names = FALSE)
write.csv(fam, "output/fig6_CE_family_scores.csv", row.names = FALSE)
write.csv(tests, "output/fig6_CE_tests.csv", row.names = FALSE)

pdf("output/fig6.pdf", width = 10, height = 6)
print(ggplot(gain, aes(relative_gain, factor(dataset, levels = rev(datasets)), colour = relative_gain >= 0)) +
        geom_vline(xintercept = 0) + geom_segment(aes(x = 0, xend = relative_gain, yend = factor(dataset, levels = rev(datasets)))) +
        geom_point() + facet_grid(condition ~ factor(method, levels = strategies)) + scale_x_continuous(labels = scales::percent) +
        scale_colour_manual(values = c(`TRUE` = "#1B7837", `FALSE` = "#762A83"), guide = "none") +
        labs(title = "B, D. Relative gain over the onlyDNAm generalist pipeline", x = NULL, y = NULL) + theme_bw())
print(ggplot(fam, aes(factor(method, levels = c("onlyDNAm", strategies)), value)) + geom_line(aes(group = dataset), colour = "grey80") +
        geom_point() + stat_summary(fun = median, geom = "crossbar", width = 0.5) + facet_grid(condition ~ family) +
        labs(title = "C, E. Score by family of metrics (bar: median)", x = NULL, y = "Score") +
        theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1)))
dev.off()
