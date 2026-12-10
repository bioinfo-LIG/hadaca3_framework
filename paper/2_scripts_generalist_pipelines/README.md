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

## Run a generalist pipeline on your data

`run_generalist_pipelines.R` runs the generalist pipelines with the function blocks of the framework
(`function_blocks/` at the root of the repository), without Nextflow. It estimates the proportions of the 5 cell types
of the reference of the benchmark (pancreatic tumours: `endo`, `fibro`, `immune`, `classic`, `basal`) from bulk RNA-seq
and DNA methylation of the same samples, and scores the prediction if a ground truth is given.

### 1. Clone the repository

```sh
git clone https://github.com/bioinfo-LIG/hadaca3_framework.git
cd hadaca3_framework
```

### 2. Install R and the packages used by these pipelines

```sh
conda create -y -n hadaca3_generalist -c conda-forge -c bioconda \
    r-base r-matrix r-mass r-nnls r-dplyr r-assertr r-clue r-caret r-seurat r-epic \
    bioconductor-rhdf5 bioconductor-toast bioconductor-epidish
conda activate hadaca3_generalist
```

The full environment of the framework (`environment.yml` at the root) can be used instead.

### 3. Download the reference

The pipelines need the reference of the benchmark (`ref.h5`, 33 MB, Zenodo record
[24986319](https://zenodo.org/records/24986319)). From the root of the repository:

```sh
curl -L --create-dirs -o data/ref.h5 "https://zenodo.org/records/24986319/files/ref.h5?download=1"
```

### 4. Example: one dataset of the benchmark

Download the in vitro mixtures (VITR) and their ground truth, and run the PriorMean generalist pipeline:

```sh
url="https://zenodo.org/records/24986319/files"
curl -L -o data/mixes1_invitro_pdac.h5 "$url/mixes1_invitro_pdac.h5?download=1"
curl -L -o data/groundtruth1_invitro_pdac.h5 "$url/groundtruth1_invitro_pdac.h5?download=1"

cd paper/2_scripts_generalist_pipelines
ONLY=PriorMean DATASETS=invitro MIXES=1 Rscript run_generalist_pipelines.R
```

It takes about a minute, and writes the predicted proportions in `results/PriorMean/prediction_invitro1.csv` and the
scores in `results/PriorMean/scores.csv` (aggregated score 0.710, as in the article).

### 5. Your own data

Prepare two csv files with the same samples (columns), the first column giving the feature names:
- **RNA** (`MIX_RNA`): bulk RNA-seq, genes in rows (gene symbols, e.g. `A1BG`), expression values that are not
  log-transformed;
- **DNA methylation** (`MIX_MET`): beta values between 0 and 1, CpG sites in rows (Illumina identifiers, e.g.
  `cg00002426`).

Then, from `paper/2_scripts_generalist_pipelines/`:

```sh
ONLY=PriorMean MIX_RNA=/path/to/my_rna.csv MIX_MET=/path/to/my_met.csv NAME=my_dataset Rscript run_generalist_pipelines.R
```

- The predicted proportions (cell types in rows, samples in columns) are written to
  `results/PriorMean/prediction_my_dataset.csv`.
- With a known composition, add `GROUNDTRUTH=/path/to/my_groundtruth.csv` (the 5 cell types in rows, samples in
  columns): the prediction is then scored, in `results/PriorMean/scores_my_dataset.csv`.
- The mixtures and the reference are restricted to their common genes and CpG sites; the script prints how many are
  kept. The pipelines were benchmarked with all the features of the reference: keep as many as possible.
- `ONLY` chooses the pipelines (column `method` of `generalist_pipelines.csv`, comma-separated); without `ONLY`, the 7
  pipelines are run. PriorMean has the best mean gain over the uni-omic pipelines in the article (Figure 6).
- A mixture file in the h5 format of the framework can be given with `MIX=/path/to/mixes.h5` instead of the two csv.
- Other options: `REF` (another reference file), `CORES` (number of cores, default 4).

### 6. Re-run the article: all the datasets of the benchmark

To re-run the generalist pipelines on the mixes 1 (benchmark) and 2 (unseen mixtures) of the 9 datasets, download
all the datasets (37 files, 160 MB) and the result tables of the article, from the root of the repository:

```sh
url="https://zenodo.org/records/24986319/files"
for ds in invitro insilicopseudobulk insilicodirichletNoDep insilicodirichletNoDep4CTsource \
          insilicodirichletNoDep6CTsource insilicodirichletEMFA insilicodirichletEMFAImmuneLowProp \
          insilicodirichletCopule invivo; do
  for k in 1 2; do
    for type in mixes groundtruth; do
      f="${type}${k}_${ds}_pdac.h5"
      curl -L --create-dirs -o "data/$f" "$url/$f?download=1"
    done
  done
done
curl -L --create-dirs -o paper/3_figures_code/00_results/hadaca3_results.csv.gz "$url/hadaca3_results.csv.gz?download=1"
curl -L --create-dirs -o paper/3_figures_code/00_results/hadaca3_generalist_unseen.csv "$url/hadaca3_generalist_unseen.csv?download=1"

cd paper/2_scripts_generalist_pipelines
Rscript run_generalist_pipelines.R     # the 7 pipelines, 9 datasets, mixes 1 and 2: a few minutes with 4 cores
```

`DATASETS` (e.g. `invitro,invivo`) and `MIXES` (`1`, `2` or `1,2`) restrict the run; `DATA_DIR` gives another folder
for the datasets. `results/comparison_with_article.csv` compares each score with the score of the article (identical,
up to the rounding of the table).

### Outputs

Everything is written to `results/` (in this folder, not versioned):
- `results/<method>/`: the predicted proportions (`prediction_<dataset>.csv` and `.h5`), and when a ground truth is
  given their scores (`prediction_<dataset>_score.h5`, and `scores.csv` or `scores_<NAME>.csv`: aggregated score
  `score_aggreg` and the 12 metrics);
- `results/scores_all.csv` (or `scores_all_<NAME>.csv`): the scores of all the pipelines run;
- `results/inputs/`: your data converted to the h5 format of the framework, and the reference restricted to the
  common features;
- `results/cache/`: intermediate files, shared between the runs (can be deleted).

## Joker method

`Joker_method/` holds the method submitted by the winning team of the HADACA3 data challenge, in the Codabench format
of the challenge. It is called the joker method in memory of team J, which posted it.
