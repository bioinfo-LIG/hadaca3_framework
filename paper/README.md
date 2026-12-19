# Reproducing the article

> [Hugo Barbot, Elise Amblard, Nicolas Homberg, Lucie Lamothe, Morgane Térézol, Hadaca Consortium, Mira Ayadi, Aurélia Baurès, Lucile Armenoult, Yasmina Kermezli, Audrey Cassard, Jérome Cros, Carl Herrmann, Sebastien Dejean, Lionel Spinelli, David Causeur, Florent Chuffart, Anaïs Baudot, Yuna Blum, Magali Richard]. 

> On the Promises and Limits of Multimodal Integration for Deconvolution: The HADACA3 Benchmark.

> [ArXiv](https://doi.org/10.48550/arXiv.2606.05980)



This folder explains how the results of the article were produced, and where to find them. To run the framework
on your own data or add a method, see [../FRAMEWORK.md](../FRAMEWORK.md).

## Steps

| step | where |
|---|---|
| 1. Simulate the in silico datasets (SBN5, SDN5, SDN4, SDN6, SDE5, SDEL, SDC5) | [1_data_simulations/](1_data_simulations/) |
| 2. Run all the pipelines with the framework | [../FRAMEWORK.md](../FRAMEWORK.md#re-run-the-pipelines-of-the-article), setup `function_metadata_and_selection/template_paper_selection/` |
| 3. Processed results, source data for figure scripts of the article (`.csv`) | Zenodo record [10.5281](https://doi.org/10.5281/zenodo.19677978) |
| 4. Scripts of Figures 3–6 and Supplementary Figures 3–11 | [3_figures_code/scripts/](3_figures_code/scripts/) |

To check or reuse the results of the article, **start from step 3**:
- `hadaca3_results.csv.gz` gives one row per pipeline and dataset, with the names used in the article;
- `hadaca3_generalist_unseen.csv` gives the scores of the five generalist pipelines on the unseen mixtures 2
  (Figure 6), one row per pipeline and dataset;
- the scripts recompute the values of the figures from these tables.

Download them from Zenodo (version 2.0.0), from the `paper/` folder, with `curl`:

```sh
curl -L --create-dirs -o 3_figures_code/00_results/hadaca3_results.csv.gz \
    "https://zenodo.org/records/24986319/files/hadaca3_results.csv.gz?download=1"
curl -L --create-dirs -o 3_figures_code/00_results/hadaca3_generalist_unseen.csv \
    "https://zenodo.org/records/24986319/files/hadaca3_generalist_unseen.csv?download=1"
```

or with `wget`:

```sh
mkdir -p 3_figures_code/00_results
wget -O 3_figures_code/00_results/hadaca3_results.csv.gz \
    "https://zenodo.org/records/24986319/files/hadaca3_results.csv.gz?download=1"
wget -O 3_figures_code/00_results/hadaca3_generalist_unseen.csv \
    "https://zenodo.org/records/24986319/files/hadaca3_generalist_unseen.csv?download=1"
```

### Generate a figure

The scripts are in `3_figures_code/scripts/`: `fig3.R` to `fig6.R` for the main figures, `supp_fig3.R` to
`supp_fig11.R` for the supplementary figures. They need the R packages `dplyr`, `tidyr`, `ggplot2` and `scales`, and
must be run from the `scripts/` folder. Each script writes the values of its figure (`.csv`) and a pdf in
`scripts/output/`.

From a terminal, e.g. for Figure 3:

```sh
cd 3_figures_code/scripts
Rscript fig3.R          # -> output/fig3_*.csv, output/fig3.pdf
```

or from R:

```r
setwd("3_figures_code/scripts")
source("fig3.R")
```

All the figures: `for f in fig*.R supp_fig*.R; do Rscript $f; done` (`fig4.R` takes about 20 minutes, the others a
few seconds).


## What the article analyses

The article analyses **18,774 pipelines** (4,050 early, 14,724 late integration) **in 9 datasets**. 

## Names used in the article

The framework, its yml files and the raw results keep the block names; the article uses the names below.

| module | block (framework) | name in the article | what it does |
|---|---|---|---|
| pre-processing | `Scale` | **SumNorm** | each sample divided by its sum (no standardisation) |
| deconvolution | `RLRpoisson` | **wRLR** | robust linear regression with prior weights 1 / mean of the feature in the reference (not a Poisson regression) |
| early integration | `concatnoscale` | **Concat** | RNA and DNAm concatenated without transformation, one deconvolution |
| early integration | `concatscale` | **ConcatStd** | concatenation, then sample-wise z-score and Gaussian CDF |
| early integration | `Kernel` | **MKL** | one kernel per omic (mixKernel, STATIS-UMKL), combined, kernel PCA |
| early integration | `omicade4bulk` | **MCIA** | multiple co-inertia analysis (omicade4) |
| early integration | `OT` | **uniPort** | RNA and DNAm latent spaces aligned by unbalanced optimal transport (uniPort, mode `'d'`) |
| late integration | `limean` | **Mean** | mean of the RNA and DNAm predictions |
| late integration | `limeanRMSE` | **wMean** | mean weighted by the inverse reconstruction error of each omic |
| late integration | `TunedJ` | **PriorMean** | classic and basal from the DNAm only (prior knowledge), RNA–DNAm mean for the other cell types |
| uni-omic | `OnlyMet`, `OnlyRna` | **onlyDNAm**, **onlyRNA** | prediction from one omic only |

The other blocks keep their names.

## Datasets

| files (`mixes1_*_pdac.h5`) | `dataset` in the raw results | name in the article | type |
|---|---|---|---|
| `invitro` | `invitro1` | VITR | in vitro mixtures |
| `insilicopseudobulk` | `insilicopseudobulk1` | SBN5 | in silico pseudo-bulks, 5 cell types |
| `insilicodirichletNoDep` | `insilicodirichletNoDep1` | SDN5 | in silico Dirichlet mixtures, 5 cell types |
| `insilicodirichletNoDep4CTsource` | `insilicodirichletNoDep4CTsource1` | SDN4 | same, 4 cell types in the ground truth |
| `insilicodirichletNoDep6CTsource` | `insilicodirichletNoDep6CTsource1` | SDN6 | same, 6 cell types in the ground truth (one absent from the reference) |
| `insilicodirichletEMFA` | `insilicodirichletEMFA1` | SDE5 | in silico Dirichlet mixtures (EMFA), 5 cell types |
| `insilicodirichletEMFAImmuneLowProp` | `insilicodirichletEMFAImmuneLowProp1` | SDEL | same, low immune proportions |
| `insilicodirichletCopule` | `insilicodirichletCopule1` | SDC5 | in silico Dirichlet mixtures (copula) |
| `invivo` | `invivo1` | VIVO | in vivo tumours; ground truth for classic and basal only |

- **Benchmark mixtures.** The pipelines are benchmarked on the mixtures 1.
- **Unseen mixtures.** The mixtures 2 are used to validate the generalist pipelines (Figure 6).

## Contents of this folder

| folder | content |
|---|---|
| `1_data_simulations/` | simulation of the in silico datasets |
| `2_scripts_generalist_pipelines/` | the generalist pipelines of the article (Figure 6), a script to re-run them, and the method of the winning team of the data challenge |
| `3_figures_code/` | scripts to generate the paper figures |
