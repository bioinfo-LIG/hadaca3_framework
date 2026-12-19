# Running the HADACA3 framework

The framework runs and scores multi-omic deconvolution pipelines. A pipeline takes one block per module:
pre-processing, feature selection, deconvolution, and integration of RNA and DNA methylation (DNAm). The framework
builds every compatible pipeline, runs them on the datasets and scores the predictions with 12 metrics.

To reproduce the article instead, see [paper/README.md](paper/README.md).

## Quick start

1. **Clone the repository.**

   ```sh
   git clone https://github.com/bioinfo-LIG/hadaca3_framework.git
   cd hadaca3_framework
   ```

2. **Create the environment.**

   ```sh
   conda env create -f environment.yml
   conda activate hadaca3framework_env
   # coda.base (used by the scoring) has no conda build for R 4.3 on macOS: build it from CRAN, on all systems
   Rscript -e 'install.packages("https://cran.r-project.org/src/contrib/Archive/coda.base/coda.base_0.5.5.tar.gz", repos = NULL, type = "source")'
   ```

   The versions are pinned (see the header of [environment.yml](environment.yml)). The environment runs on Linux
   (linux-64) and macOS (osx-64). On Apple Silicon, create it with
   `CONDA_SUBDIR=osx-64 conda env create -f environment.yml`: it then runs through Rosetta (after `conda activate`, run
`conda config --env --set subdir osx-64` so that later `conda install` stay on osx-64). The installation takes
   about 5 min.

   *Optional.* The following blocks are not in the pipelines of the article and need packages that are not on
   conda (FARDEEP, presto, BayesPrism, InstaPrism, MuSiC):

   ```sh
   conda install -y -c conda-forge r-remotes
   Rscript -e 'install.packages("FARDEEP", repos = "http://cran.us.r-project.org", dependencies = TRUE, INSTALL_opts = "--no-lock")'
   Rscript -e 'remotes::install_github("immunogenomics/presto")'
   Rscript -e 'remotes::install_github("Danko-Lab/BayesPrism/BayesPrism")'
   Rscript -e 'remotes::install_github("humengying0907/InstaPrism")'
   Rscript -e 'remotes::install_github("xuranw/MuSiC", dependencies = TRUE, INSTALL_opts = "--no-lock")'
   ```

3. **Download the datasets** from Zenodo ([10.5281/zenodo.19677978](https://doi.org/10.5281/zenodo.19677978)) into
   `data/`: the reference `ref.h5`, and for each of the 9 datasets the mixtures `mixes{1,2}_<dataset>_pdac.h5` and the
   ground truth `groundtruth{1,2}_<dataset>_pdac.h5` (37 files, 160 MB). From the root of the repository:

   ```sh
   url="https://zenodo.org/records/24986319/files"
   curl -L --create-dirs -o data/ref.h5 "$url/ref.h5?download=1"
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
   ```

4. **Run the pipelines.**

   ```sh
   nextflow run 00_run_pipeline.nf                                                                          # default setup: CI_functions_selection/
   nextflow run 00_run_pipeline.nf -resume --setup_folder function_metadata_and_selection/Local_test_setup/  # small test, see Demo
   ```

   Useful options:
   - `-stub -resume`: dry run;
   - `-with-dag -with-report -with-trace -with-timeline`: reports.

5. **Analyse the results.**

   ```sh
   Rscript -e "rmarkdown::render('wrapper/08_metaanalysis.Rmd')"
   ```

## Demo

The setup `Local_test_setup/` is a small test: 64 pipelines (16 early integration, 48 late integration) built from
a few simple blocks, on the mixes 1 of 4 datasets (VITR, SDN4, SDN5, SDN6). After steps 1 and 2 of the quick start,
download only the 9 files it needs (61 MB), then run it, from the root of the repository:

```sh
url="https://zenodo.org/records/24986319/files"
for f in ref.h5 \
         {mixes1,groundtruth1}_invitro_pdac.h5 \
         {mixes1,groundtruth1}_insilicodirichletNoDep_pdac.h5 \
         {mixes1,groundtruth1}_insilicodirichletNoDep4CTsource_pdac.h5 \
         {mixes1,groundtruth1}_insilicodirichletNoDep6CTsource_pdac.h5; do
  curl -L --create-dirs -o "data/$f" "$url/$f?download=1"
done

nextflow run 00_run_pipeline.nf -resume --setup_folder function_metadata_and_selection/Local_test_setup/
```

**Run time.** About 4 min (198 Nextflow tasks, 0.3 CPU-hour) on a laptop (macOS 14.5, 10 cores), with the default
`nextflow.config` (4 tasks at a time).

**Expected output.** Nextflow ends with `Succeeded : 198`, and writes at the root of the repository:
- `results_ei_<datasets>.csv.gz` (16 rows) and `results_li_<datasets>.csv.gz` (48 rows): one row per pipeline and
  dataset, with its blocks, the 12 metrics and the aggregated score `score_aggreg`;
- the meta-analysis reports `07_prep_metaanalysis.html` and `08_metaanalysis.html`.

The pipelines of the demo that are also in the article (pre-processing `ppID`, feature selection `fsID`) give the
scores of the article (`hadaca3_results.csv.gz` on Zenodo). For example, on VITR (`invitro1`):

| pipeline (framework blocks) | article name | `score_aggreg` |
|---|---|---|
| late integration `OnlyMet`, DNAm `ppID` / `fsID` / `nnls` | onlyDNAm | 0.6605 |
| late integration `limean`, RNA and DNAm `ppID` / `fsID` / `nnls` | Mean | 0.5527 |
| early integration `concatscale`, `ppID` / `fsID`, deconvolution `nnls` | ConcatStd | 0.5493 |

## Re-run the pipelines of the article

After steps 1 to 3 of the quick start, from the root of the repository:

```sh
nextflow run 00_run_pipeline.nf -resume --setup_folder function_metadata_and_selection/template_paper_selection/
```

What this command does:
- it builds every compatible pipeline from the blocks selected in `template_paper_selection/` (the blocks analysed
  in the article): the **18,774 pipelines** of the article (4,050 early integration, 14,724 late integration);
- it runs each of them on the mixes 1 of the **9 datasets** (`datasets.yml`), and scores each prediction against the
  ground truth with the 12 metrics;
- it then renders the meta-analysis reports (`wrapper/07_prep_metaanalysis.Rmd`, `wrapper/08_metaanalysis.Rmd`).

What it writes:
- at the root of the repository: the result tables `results_ei*.csv.gz` (early integration) and `results_li*.csv.gz`
  (late integration), one row per pipeline and dataset, with the block names of the framework (`Scale` is SumNorm and
  `RLRpoisson` is wRLR in the article), and the reports `07_prep_metaanalysis*.html` and `08_metaanalysis.html`;
- in `work/`: the intermediate files of every step (pre-processing, feature selection, predictions, scores). They
  take a lot of disk space, and allow `-resume` to restart an interrupted run without recomputing the finished steps.

This is a heavy computation: at least 1,073,340 Nextflow tasks, about 51,000 core-hours (see
[System requirements](README.md#system-requirements)). With the default `nextflow.config`, the tasks run on the
local machine, at most 4 at a time with 4 cores each; edit `nextflow.config` to use more cores or a cluster scheduler.
Try the small test of step 4 first (`Local_test_setup/`). The scores of uniPort depend on the number of threads and
on the software versions (see [KNOWN_ISSUES.md](KNOWN_ISSUES.md)).

## How it works

**Pipelines.** A pipeline takes **one block per module**. The blocks of each module are declared in yml files in
`function_metadata_and_selection/<setup>/`: `preprocessing.yml`, `feature_selection.yml`, `early_integration.yml`,
`deconvolution.yml` and `late_integration.yml`. `template_complete_run/` declares all the blocks; the other setups
select a subset of them.

**Two kinds of pipelines:**
- **Late integration (pipeline A).** Each omic is pre-processed, reduced and deconvolved separately; the two
  predictions are then combined.
- **Early integration (pipeline B).** The two omics are combined at the feature level, then deconvolved once.

**Further documentation:**
- the blocks: [function_blocks/readme.md](function_blocks/readme.md);
- the known defects of some blocks and their effect on the published results: [KNOWN_ISSUES.md](KNOWN_ISSUES.md).

## Repository structure

| path | content |
|---|---|
| `00_run_pipeline.nf`, `nextflow.config` | the Nextflow workflow |
| `function_blocks/` | the blocks, one file per method |
| `function_metadata_and_selection/` | the yml files: blocks of each module, and the selections of pipelines to run |
| `wrapper/` | the steps of the workflow: pre-processing, feature selection, integration, deconvolution, scoring (`06_scoring.R`) |
| `utils/` | reading and writing of the `.h5` files (R and Python) |
| `scripts_bash/`, `.github/workflows/` | helper scripts and continuous integration |
| `paper/` | reproduction of the article (see [paper/README.md](paper/README.md)) |

## Data format

The data are exchanged as HDF5 files (`.h5`, gzip level 6 with shuffling).
- **Reading and writing:** `read_hdf5(path)` and `write_global_hdf5(path, data_list)`, in
  `utils/data_processing.R` and `utils/data_processing.py`.
- **Viewing:** [H5Web](https://h5web.panosc.eu), the H5Web extension of VS Code, or `h5dump`.

## Adding a method

See [CONTRIBUTING.md](CONTRIBUTING.md).
