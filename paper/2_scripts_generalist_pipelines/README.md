# Generalist pipelines of the article

A generalist pipeline is one combination of modules applied to every dataset. The generalist pipeline of a method is
its combination of modules with the best mean relative gain over the best uni-omic pipeline of each dataset, over the 8
benchmark datasets (VIVO excluded). Figure 6 of the article validates those of onlyDNAm, onlyRNA, Concat, wMean and
PriorMean on unseen mixtures (the mixes 2); ConcatStd and Mean are given as well.

`../3_figures_code/scripts/fig6.R` (panel A) and `supp_fig11.R` select them from the result table of the article.

## The pipelines

`generalist_pipelines.csv` gives them with the block names of the framework (`method`: name in the article;
`integration`: block of the framework). In the article, `Scale` is called SumNorm and `RLRpoisson` wRLR.

| method | RNA: pre-processing, feature selection | DNAm: pre-processing, feature selection | deconvolution |
|---|---|---|---|
| onlyDNAm | – | ppID, maxdiscriminant | RLRpoisson |
| onlyRNA | ppID, Toastbulknbfs | – | RLRpoisson |
| Concat (`concatnoscale`) | Scale, Toastbulknbfs | ppID, maxdiscriminant | RLRpoisson (joint) |
| ConcatStd (`concatscale`) | Scale, Toastbulknbfs | ppID, Toastpercent | RLRnnls (joint) |
| Mean (`limean`) | ppID, Toastvst | ppID, mostmethylated | RNA: epic; DNAm: RLR |
| wMean (`limeanRMSE`) | ppID, Toastvst | ppID, maxdiscriminant | RNA: epic; DNAm: RLRpoisson |
| PriorMean (`TunedJ`) | LogNorm, fsID | ppID, maxdiscriminant | RNA: RLRpoisson; DNAm: RLRpoisson |

The mixture and the reference use the same pre-processing and feature selection. The scRNA reference is pre-processed
with LogNorm and Toastbulknbfs, but none of these pipelines uses it.

## Re-run them

`run_generalist_pipelines.R` runs the pipelines with the function blocks of the framework (`../../function_blocks/`),
on the mixes 1 (benchmark) and 2 (unseen mixtures) of the 9 datasets, and scores them. It needs the conda environment
of the framework and the datasets (`.h5`) in `../../data/` (see [../../FRAMEWORK.md](../../FRAMEWORK.md)).

```sh
cd paper/2_scripts_generalist_pipelines
Rscript run_generalist_pipelines.R                           # the 7 pipelines
ONLY=onlyDNAm,PriorMean Rscript run_generalist_pipelines.R   # some of them
DATA_DIR=/path/to/data CORES=8 Rscript run_generalist_pipelines.R
```

The results are written to `results/`: one folder per pipeline (predictions, `scores.csv`) and `scores_all.csv`. If the
tables of the article have been downloaded in `../3_figures_code/00_results/` (see [../README.md](../README.md)),
`results/comparison_with_article.csv` compares the scores with those of the article.

## Joker method

`Joker_method/` holds the method submitted by the winning team of the HADACA3 data challenge, in the Codabench format
of the challenge. It is called the joker method in memory of team J, which posted it.
