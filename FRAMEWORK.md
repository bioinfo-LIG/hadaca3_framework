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

- OPTION 1

   ```sh
   conda env create -f environment.yml
   conda activate hadaca3framework_env
   ```

   Then install the R packages that are not on conda (commands in [environment.yml](environment.yml)).

- OPTION 2

   ```sh
   conda create -y -n hadaca3framework_env
   conda activate hadaca3framework_env

   conda install -y -c bioconda -c conda-forge -c r \
       snakemake python r-base r-rmarkdown r-nnls r-seurat \
       bioconductor-rhdf5 bioconductor-mixOmics bioconductor-edgeR \
       r-quadprog r-coda.base r-dt bioconductor-toast \
       psutil nextflow=24.10.5 r-lubridate r-remotes r-markdown \
       bioconductor-OmnipathR r-EPIC r-furrr \
       bioconda::r-mixkernel bioconda::bioconductor-mofa2 \
       bioconductor-omicade4 bioconda::mofapy2 \
       r-caret r-factominer scanpy=1.11 numpy=1.26.4
       # bioconda::bioconductor-qsmooth r-tidyverse

   pip install uniport
   Rscript -e 'install.packages("FARDEEP", repos = "http://cran.us.r-project.org", dependencies = TRUE, INSTALL_opts = "--no-lock")'
   Rscript -e 'remotes::install_github("immunogenomics/presto")'
   Rscript -e 'remotes::install_github("Danko-Lab/BayesPrism/BayesPrism")'
   Rscript -e 'remotes::install_github("humengying0907/InstaPrism")'
   Rscript -e 'remotes::install_github("xuranw/MuSiC", dependencies = TRUE,INSTALL_opts = "--no-lock")'

   # Rscript -e 'remotes::install_github("manqicai/EMixed")'
   ```

3. **Download the datasets** from Zenodo [https://doi.org/10.5281/zenodo.19677978] and put the `.h5` files in `data/`:
   - `ref.h5`;
   - `mixes{1,2}_<dataset>_pdac.h5`;
   - `groundtruth{1,2}_<dataset>_pdac.h5`.

```sh
mkdir -p ~/projects/hadaca3_framework/data
cd ~/projects/hadaca3_framework/data

# Download from Zenodo (URL available after review)

# wget <zenodo_url>/ref.h5
# wget <zenodo_url>/groundtruth1_<dataset>_pdac.h5
# wget <zenodo_url>/mixes1_<dataset>_pdac.h5
# ...
```

4. **Run the pipelines.**

   ```sh
   nextflow run 00_run_pipeline.nf                                                                          # all the pipelines
   nextflow run 00_run_pipeline.nf -resume --setup_folder function_metadata_and_selection/Local_test_setup/  # small test
   ```

   Useful options:
   - `-stub -resume`: dry run;
   - `-with-dag -with-report -with-trace -with-timeline`: reports.

5. **Analyse the results.**

   ```sh
   Rscript -e "rmarkdown::render('wrapper/08_metaanalysis.Rmd')"
   ```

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
