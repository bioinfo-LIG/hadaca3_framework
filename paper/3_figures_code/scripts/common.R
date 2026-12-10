# Common settings of the figure scripts: reading the table, order of the datasets and methods, statistical helpers.
# Run the scripts from the folder scripts/ (the tables are in the parent folder); outputs go to output/.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})
dir.create("output", showWarnings = FALSE)

datasets = c("VITR", "SBN5", "SDN5", "SDN4", "SDN6", "SDE5", "SDEL", "SDC5", "VIVO") # VIVO last: different score formula
early_methods = c("Concat", "ConcatStd", "MKL", "MCIA", "uniPort")
late_methods = c("Mean", "wMean", "PriorMean")
uniomic_methods = c("onlyDNAm", "onlyRNA")
methods = c(early_methods, late_methods, uniomic_methods)

res = read.csv("../00_results/hadaca3_results.csv.gz", stringsAsFactors = FALSE, na.strings = c("", "NA")) %>% # empty = not applicable
  mutate(dataset = factor(dataset, levels = datasets))

# the 4 families of metrics; the aggregated score is the geometric mean of the 4 family scores (each family: geometric
# mean of its metrics)
families = list("Cohort correlation" = c("pearson_tot_norm", "spearman_tot_norm", "pearson_col_norm", "spearman_col_norm"),
                "Cell-type correlation" = c("pearson_row_norm", "spearman_row_norm"),
                "Error metrics" = c("rmse_norm", "mae_norm", "aitchison_norm", "jsd_norm"),
                "Geometric metrics" = c("aid_norm", "sdid_norm"))
geo_mean = function(d, cols) { # geometric mean of the available metrics (the JSD is missing in VITR and SDN4)
  g = exp(rowMeans(log(as.matrix(d[, cols])), na.rm = TRUE))
  g[is.nan(g)] = NA
  g
}

# exact two-sided Wilcoxon signed-rank p-value (enumeration of the 2^n sign permutations; zeros dropped, mid-ranks for
# ties; wilcox.test(exact = TRUE) falls back to the normal approximation when there are ties or zeros)
exact_signrank_p = function(x) {
  x = x[x != 0]; n = length(x)
  if (n == 0) return(1)
  r = rank(abs(x)); t_obs = sum(r[x > 0]); e = sum(r) / 2
  signs = as.matrix(expand.grid(rep(list(c(0, 1)), n)))
  mean(abs(drop(signs %*% r) - e) >= abs(t_obs - e) - 1e-9)
}

# key of a pipeline (its modules) and of its DNAm side (pre-processing, feature selection, DNAm deconvolution:
# the joint deconvolution for early integration)
pipeline_key = function(d) paste(d$method, d$RNA_preprocessing, d$RNA_feature_selection, d$DNAm_preprocessing,
                                 d$DNAm_feature_selection, d$deconvolution, d$RNA_deconvolution, d$DNAm_deconvolution, sep = "|")
dnam_side = function(d) paste(d$DNAm_preprocessing, d$DNAm_feature_selection, coalesce(d$deconvolution, d$DNAm_deconvolution), sep = "|")
