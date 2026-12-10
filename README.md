# HADACA3

This repository holds the HADACA3 benchmark of multi-omic deconvolution. The benchmark estimates the cell-type
proportions of pancreatic tumour samples from bulk RNA-seq and DNA methylation (DNAm), and compares
pre-processing, feature selection, deconvolution and integration methods.

![HADACA3 benchmark](img/figure_benchmark.png)

## What this repository is for

| I want to… | go to |
|---|---|
| **run the framework**: run and score deconvolution pipelines, add a method | [FRAMEWORK.md](FRAMEWORK.md) |
| **reproduce the article**: its datasets, results and figures | [paper/README.md](paper/README.md) |

- **The framework.** A Nextflow workflow builds every compatible pipeline from interchangeable blocks (one file per
  method in `function_blocks/`), runs them on the datasets and scores them with 12 metrics.
- **The article.** It analyses a subset of these pipelines. `paper/` holds the simulation of the datasets and the
  links to the results and figure code archived on Zenodo.

## Article

> [Hugo Barbot, Elise Amblard, Nicolas Homberg, Lucie Lamothe, Morgane Térézol, Hadaca Consortium, Mira Ayadi, Aurélia Baurès, Lucile Armenoult, Yasmina Kermezli, Audrey Cassard, Jérome Cros, Carl Herrmann, Sebastien Dejean, Lionel Spinelli, David Causeur, Florent Chuffart, Anaïs Baudot, Yuna Blum, Magali Richard]. 

> On the Promises and Limits of Multimodal Integration for Deconvolution: The HADACA3 Benchmark.

> [ArXiv](https://doi.org/10.48550/arXiv.2606.05980)


## Data

| what | where |
|---|---|
| input datasets, groundtruth and references (`.h5`) | Zenodo record [10.5281](10.5281/zenodo.19677978.) |
| processed results, source data for figure scripts of the article (`.csv`) | Zenodo record [10.5281](10.5281/zenodo.19677978.) |
| raw results of the benchmark (all pipelines, all metrics) | available upon request |
