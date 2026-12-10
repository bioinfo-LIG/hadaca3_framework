# Figure 4: effect of the modules of the pipelines (8 datasets, VIVO excluded: different score formula).
# A: share of the variance of the score explained by each module and pairwise interaction, with a bootstrap interval
#    over the datasets (about 20 minutes); B, C: for each method and module option, median score of the pipelines
#    with this option - median score of the method, and the per-dataset test of this deviation.
# Run from scripts/:  Rscript fig4.R   ->  output/fig4_*.csv, output/fig4.pdf
source("common.R")

modules = list(early = c("PP RNA" = "RNA_preprocessing", "PP DNAm" = "DNAm_preprocessing", "FS RNA" = "RNA_feature_selection",
                         "FS DNAm" = "DNAm_feature_selection", "Deconv" = "deconvolution"),
               late = c("PP RNA" = "RNA_preprocessing", "PP DNAm" = "DNAm_preprocessing", "FS RNA" = "RNA_feature_selection",
                        "FS DNAm" = "DNAm_feature_selection", "Deconv RNA" = "RNA_deconvolution", "Deconv DNAm" = "DNAm_deconvolution"))
regime_methods = list(early = early_methods, late = late_methods)
regime_label = c(early = "Early integration", late = "Late integration")
d8 = lapply(regime_methods, function(m) res %>% filter(method %in% m, dataset != "VIVO") %>% droplevels())

# ---- A: variance decomposition ----
# ANOVA score ~ dataset + (method + modules)^2 (sequential sums of squares); eta2 = sum of squares of a term / total.
# Interval: 2.5% and 97.5% quantiles over 100 bootstrap samples of the datasets.
var_decomp = function(rg, B = 100) {
  d = d8[[rg]]
  terms = c("method", unname(modules[[rg]]))
  f = as.formula(paste("score ~ dataset + (", paste(terms, collapse = " + "), ")^2"))
  eta = function(dd) { a = anova(lm(f, data = dd)); ss = setNames(a[["Sum Sq"]], rownames(a))
                       ss[setdiff(names(ss), c("dataset", "Residuals"))] / sum(ss) }
  est = eta(d)
  set.seed(1)
  boot = sapply(seq_len(B), function(b) {
    pick = sample(levels(d$dataset), replace = TRUE)
    dd = bind_rows(lapply(seq_along(pick), function(i) d %>% filter(dataset == pick[i]) %>% mutate(dataset = paste0(pick[i], "_", i))))
    eta(dd %>% mutate(dataset = factor(dataset)))[names(est)]
  })
  short = c(method = "integration strategy", setNames(names(modules[[rg]]), modules[[rg]]))
  data.frame(regime = regime_label[[rg]], term = names(est), eta2 = unname(est),
             low = apply(boot, 1, quantile, 0.025, na.rm = TRUE), high = apply(boot, 1, quantile, 0.975, na.rm = TRUE)) %>%
    mutate(label = sapply(strsplit(term, ":"), function(x) paste(short[x], collapse = " x ")),
           type = ifelse(grepl(":", term), "interaction", "main effect"))
}
A = bind_rows(var_decomp("early"), var_decomp("late"))
A8 = A %>% group_by(regime) %>% slice_max(eta2, n = 8) %>% ungroup() # the 8 largest terms of each regime are drawn

# ---- B, C: deviation of each option from the median of its method ----
w_test = function(x) if (length(x) >= 5 && any(x != 0)) exact_signrank_p(x) else 1
module_effects = function(rg) {
  pipelines = d8[[rg]] %>% mutate(pipeline = pipeline_key(.)) %>% group_by(pipeline) %>%
    mutate(mean_score = mean(score)) %>% ungroup() %>% distinct(pipeline, .keep_all = TRUE) # score averaged over the 8 datasets
  out = list()
  for (m in regime_methods[[rg]]) for (mod in names(modules[[rg]])) {
    col = modules[[rg]][[mod]]
    pm = pipelines %>% filter(method == m)
    # median of the pipelines with each option (pipeline scores averaged over the datasets) - median of the method
    eff = pm %>% group_by(option = .data[[col]]) %>% summarise(median_score = median(mean_score), .groups = "drop") %>%
      mutate(method_median = median(pm$mean_score), difference = median_score - method_median)
    # per dataset: median of the option - median of the method; Wilcoxon test over the datasets, Friedman test
    per = d8[[rg]] %>% filter(method == m) %>% group_by(dataset) %>% mutate(ref = median(score)) %>%
      group_by(dataset, option = .data[[col]]) %>% summarise(dev = median(score) - first(ref), .groups = "drop")
    wide = per %>% pivot_wider(names_from = option, values_from = dev)
    fr = friedman.test(as.matrix(wide[, -1]))
    tst = per %>% group_by(option) %>% summarise(median_deviation_per_dataset = median(dev), p = w_test(dev), .groups = "drop") %>%
      mutate(friedman_p = fr$p.value, kendall_W = unname(fr$statistic) / (nrow(wide) * (ncol(wide) - 2)))
    out[[length(out) + 1]] = eff %>% left_join(tst, by = "option") %>% mutate(method = m, module = mod, .before = 1)
  }
  bind_rows(out) %>% mutate(p_BH = p.adjust(p, method = "BH"), significant = p_BH < 0.05)
}
B = module_effects("early")
C = module_effects("late")

write.csv(A, "output/fig4_A_variance_decomposition_all_terms.csv", row.names = FALSE)
write.csv(A8, "output/fig4_A_variance_decomposition.csv", row.names = FALSE)
write.csv(B, "output/fig4_B_module_effects_early.csv", row.names = FALSE)
write.csv(C, "output/fig4_C_module_effects_late.csv", row.names = FALSE)

pdf("output/fig4.pdf", width = 10, height = 6)
print(ggplot(A8, aes(eta2, reorder(paste(label, regime), eta2), fill = type)) + geom_col() +
        geom_errorbarh(aes(xmin = low, xmax = high), height = 0.3) + facet_wrap(~ regime, scales = "free_y") +
        scale_y_discrete(labels = function(x) sub(" (Early|Late) integration$", "", x)) +
        labs(title = "A. Share of the variance of the score", x = "Proportion of variance explained", y = NULL) + theme_bw())
for (x in list(list(B, "B. Early integration"), list(C, "C. Late integration")))
  print(ggplot(x[[1]], aes(option, factor(method, levels = rev(methods)), fill = difference)) + geom_tile() +
          geom_text(aes(label = ifelse(significant, "*", "")), size = 5) + facet_grid(~ module, scales = "free_x", space = "free_x") +
          scale_fill_gradient2(low = "#762A83", mid = "white", high = "#1B7837") +
          labs(title = paste0(x[[2]], ": option - median of the method (* BH-adjusted p < 0.05)"), x = NULL, y = NULL) +
          theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1)))
dev.off()
