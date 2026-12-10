# Known issues

This page lists the defects found in some blocks during the analyses of the article, and their effect on the
published results. The blocks are kept as they were run in the benchmark, so that the results can be reproduced;
each of them has a note at its top.

## Blocks left out of the article

| block | defect | consequence |
|---|---|---|
| `function_blocks/feature_selection/sc_pseudobulk.R` | On a bulk matrix (RNA mixture or bulk reference), the rows are selected by the *positions* of the markers in the marker list, not by their names: the block keeps the first ~190 rows of the matrix, of which about 2 are markers. Fix: `data[rownames(data) %in% rownames(res), ]`. | left out |
| `function_blocks/feature_selection/sc_cluster.R` | The cell-type identities set by `preprocessing/sc_cluster.R` are lost when the Seurat object is written to and read from the `.h5` file. `FindAllMarkers` therefore separates the scRNA-seq samples, not the cell types, and markers shared by several identities are duplicated. Fix: set `Idents(...)` to the cell types before `FindAllMarkers`, and apply `unique()` to the markers. | left out |
| `function_blocks/feature_selection/TOAST_nbfs.R` (`Toastnbfs`) | `nmarker` is set to the number of probes of the reference: the block keeps every probe and only reorders them, i.e. it is `fsID`. | left out |
| `function_blocks/deconvolution/nnls_largeref.R` (`nnlslargeref`) | The cell type to leave out is chosen from the mean of the estimated proportions, which equals 1 / (k − 1) for every candidate: the first cell type of the reference (endothelial cells) is always left out. | left out |
| `function_blocks/early_integration/OT.py` (`OT`) | uniPort runs in mode `'v'` and the block returns `adata.X`, the normalised RNA data: the latent space is never read, the DNAm does not enter the prediction (the 15 DNAm configurations of a pipeline have the same score), and mode `'v'` has no optimal transport term. | **deprecated**, replaced by `uniport.py` (block `uniPort`) |

## Blocks used in the article, with a known defect

| block | defect | effect on the published results |
|---|---|---|
| `function_blocks/deconvolution/RLR.R` (`RLR`, EpiDISH RPC) | The robust linear model has an intercept, which has no counterpart in the mixing model; when all the coefficients are ≤ 0, the estimate is 0/0 (NaN). | Non-finite estimates for most mixtures in the latent spaces of MCIA and uniPort. As in the benchmark, they are scored as they are, and get low or zero scores. |
| `function_blocks/late_integration/mean_rmse.R` (`limeanRMSE`, wMean) | `x / colSums(x)` recycles the vector along the rows instead of dividing each sample by its sum. Fix: `sweep(x, 2, colSums(x), "/")`. | none notable: the weights are identical to 0.001 |
| `function_blocks/deconvolution/RLR_poisson.R` (`RLRpoisson`, wRLR) | It loads `caret`, which is not declared as a dependency. | It fails if `caret` is not installed. |
| `function_blocks/feature_selection/TOAST_percent.R` | The row numbers of the cleaned reference are applied to the pre-processed data, which is correct only if both have the same probes in the same order. | none: same probes in the same order in all the data |
| `wrapper/06_scoring.R` | The Jensen–Shannon divergence does not truncate the ground truth: zero true proportions give 0 × log 0 = NaN, and the weighted geometric mean then ignores the metric. | The JSD is missing for every pipeline of VITR and SDN4 (score on 11 metrics instead of 12). |
| `wrapper/06_scoring.R` | In `correlationP_row`, the standard-deviation test uses `A_pred[, i]` (a column) instead of `A_pred[i, ]`. | negligible |
| `function_blocks/preprocessing/sc_cluster.R` | Each cluster is labelled by the cell type of its first cell, not by its majority cell type. | none (not used in the article) |

## Reproducibility of uniPort

With the same seed, the result of uniPort depends on the number of torch threads, and may depend on the platform
and on the versions of torch and BLAS. On three configurations, 1 thread instead of 2 changed the aggregated scores by
−0.11 to +0.03. The block `uniport.py` therefore fixes the number of threads to 2. Results are reproducible for a
given platform and software versions; across platforms, expect variation of this order.
