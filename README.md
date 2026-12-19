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
- **The article.** It analyses a subset of these pipelines. `paper/` holds the simulation of the datasets, the
  generalist pipelines of the article, and the scripts of the figures; the datasets and the result tables are
  archived on Zenodo.

## Article

> [Hugo Barbot, Elise Amblard, Nicolas Homberg, Lucie Lamothe, Morgane Térézol, Hadaca Consortium, Mira Ayadi, Aurélia Baurès, Lucile Armenoult, Yasmina Kermezli, Audrey Cassard, Jérome Cros, Carl Herrmann, Sebastien Dejean, Lionel Spinelli, David Causeur, Florent Chuffart, Anaïs Baudot, Yuna Blum, Magali Richard]. 

> On the Promises and Limits of Multimodal Integration for Deconvolution: The HADACA3 Benchmark.

> [ArXiv](https://doi.org/10.48550/arXiv.2606.05980)


## Data

| what | where |
|---|---|
| input datasets, groundtruth and references (`.h5`) | Zenodo record [10.5281](https://doi.org/10.5281/zenodo.19677978) |
| processed results, source data for figure scripts of the article (`.csv`) | Zenodo record [10.5281](https://doi.org/10.5281/zenodo.19677978) |
| raw results of the benchmark (all pipelines, all metrics) | available upon request |

## System requirements

**Software.** Linux or macOS, with conda (or mamba), Nextflow and R ≥ 4.3. The R and Python packages are listed in
[environment.yml](environment.yml), for linux-64 and osx-64; on Apple Silicon, create it with
`CONDA_SUBDIR=osx-64` (see the header of the file). The framework was tested on Ubuntu and on macOS 14.5 with R 4.3.1. The main
package versions were rhdf5 2.46.1, TOAST 1.16.0, EpiDISH 2.18.0, EPIC 1.1.7, Seurat 5.0.1, caret 7.0.1,
nnls 1.5, MASS 7.3-60, Matrix 1.6.5 and dplyr 1.1.4.

**Hardware.** It depends on what you run:

| task | hardware | time |
|---|---|---|
| installation of the conda environment ([environment.yml](environment.yml)) | a laptop | ~5 min |
| figures of the article ([paper/3_figures_code](paper/3_figures_code/)) | a laptop | seconds per figure, ~20 min for Figure 4 |
| one generalist pipeline on one dataset ([paper/2_scripts_generalist_pipelines](paper/2_scripts_generalist_pipelines/)) | a laptop | ~1 min |
| demo of the framework ([FRAMEWORK.md](FRAMEWORK.md#demo)) | a laptop | ~4 min |
| full benchmark of the article | a computing cluster | ~51,000 core-hours |

**The full benchmark.** The benchmark ran on the Kraken cluster of GRICAD (Université Grenoble Alpes). Nextflow
splits the work into heterogeneous tasks. Some take almost no time, such as returning an identity matrix. Others
process large data frames and need a lot of CPU and memory.

The minimal run that reproduces the results of the article has 1,073,340 tasks. This is a lower bound: it assumes no
failures and no re-runs. The production runs processed about 6,000,000 tasks in three weeks on 3 nodes of
192 cores, which is about 2.9 CPU-minutes per task on average. At that rate, the minimal run needs about
51,000 core-hours. That is a week or more on a few hundred cores, and impractical on a single machine.

## License

The code of this repository is distributed under the GNU General Public License v3.0 (GPL-3.0), see [LICENSE](LICENSE).
The datasets and result tables archived on Zenodo are distributed under the Creative Commons Attribution 4.0 license (CC-BY 4.0).
