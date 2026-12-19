# Setups of the framework

A setup is a folder of yml files that select the datasets and the blocks of each module (`datasets.yml`,
`preprocessing.yml`, `feature_selection.yml`, `deconvolution.yml`, `early_integration.yml`, `late_integration.yml`,
`intermediate_integration.yml`). The workflow builds every compatible pipeline from them; choose a setup with
`--setup_folder` (see [FRAMEWORK.md](../FRAMEWORK.md)).

## Setups to use

| setup | what it is for |
|---|---|
| `template_paper_selection/` | the pipelines of the article: 18,774 pipelines on the mixes 1 of the 9 datasets ([FRAMEWORK.md](../FRAMEWORK.md#re-run-the-pipelines-of-the-article)) |
| `Local_test_setup/` | the demo: 64 pipelines on 4 datasets, about 4 min ([FRAMEWORK.md](../FRAMEWORK.md#demo)); also run by the nightly CI (`CI_full.yml`) |
| `CI_functions_selection/` | the default setup of the workflow, run by the CI at each push (`CI_partial.yml`) |

## Setups kept for the record

These setups were used during the development of the framework. They are not needed to reproduce the article or to
run the demo, and they may refer to blocks or options that are no longer maintained.

| setup | what it was for |
|---|---|
| `template_complete_run/` | all the blocks of the framework, including those not analysed in the article |
| `limited_EI/` | early integration on subsets of the datasets (the selections are links to `template_complete_run/`) |
| `only_EMFA/` | a run on the dataset SDE5 (EMFA) only |
| `only_ei_OT/` | the early integration `OT` (uniPort) on the 9 datasets |
| `setup/` | setups of increasing size, used to compare Snakemake and Nextflow (below) |
| `benchmark.py`, `analysis.Rmd` | the comparison of Snakemake and Nextflow (below) |

## Comparison of Snakemake and Nextflow (historical)

/!\ Change branch to `smk_nf_used_for_benchmark`

```
cd function_metadata_and_selection
conda activate hadaca3framework_env
python benchmark.py
```

### Run the analysis

```
cd function_metadata_and_selection
conda activate hadaca3framework_env
Rscript -e "rmarkdown::render('analysis.Rmd')"
```

### Details of the setups

#### setup1 
```
job                             count
----------------------------  -------
cleaning_mix                        1
cleaning_ref                        1
features_selection                  5
late_integration                    4
metaanalysis                        1
prediction_deconvolution_met        2
prediction_deconvolution_rna        2
preprocessing                       5
scoring                             4
total                              25
```


#### setup2 
```
job                             count
----------------------------  -------
cleaning_mix                        2
cleaning_ref                        1
features_selection                  7
late_integration                    8
metaanalysis                        1
prediction_deconvolution_met        4
prediction_deconvolution_rna        4
preprocessing                       7
scoring                             8
total                              42
```

#### setup3
```
job                             count
----------------------------  -------
cleaning_mix                        4
cleaning_ref                        1
features_selection                 11
late_integration                   16
metaanalysis                        1
prediction_deconvolution_met        8
prediction_deconvolution_rna        8
preprocessing                      11
scoring                            16
total                              76

```

#### setup4 
```
job                             count
----------------------------  -------
cleaning_mix                        2
cleaning_ref                        1
features_selection                 16
late_integration                  128
metaanalysis                        1
prediction_deconvolution_met       64
prediction_deconvolution_rna        4
preprocessing                      10
scoring                           128
total                             354

```

#### setup5 

```
job                             count
----------------------------  -------
cleaning_mix                        2
cleaning_ref                        1
features_selection                 16
late_integration                  384
metaanalysis                        1
prediction_deconvolution_met       64
prediction_deconvolution_rna        4
preprocessing                      10
scoring                           384
total                             866

```

#### setup6
```
job                             count
----------------------------  -------
cleaning_mix                        2
cleaning_ref                        1
features_selection                 16
late_integration                  512
metaanalysis                        1
prediction_deconvolution_met       64
prediction_deconvolution_rna        4
preprocessing                      10
scoring                           512
total                            1122
```



#### setup7
(4min45 dag creation dry run )
```
job                             count
----------------------------  -------
cleaning_mix                        2
cleaning_ref                        1
features_selection                 26
late_integration                 4608
metaanalysis                        1
prediction_deconvolution_met       96
prediction_deconvolution_rna       96
preprocessing                      13
scoring                          4608
total                            9451
```


#### setup8
(13min dag creation dry run)
```
job                             count
----------------------------  -------
cleaning_mix                        2
cleaning_ref                        1
features_selection                 33
late_integration                10368
metaanalysis                        1
prediction_deconvolution_met      216
prediction_deconvolution_rna       96
preprocessing                      13
scoring                         10368
total                           21098
```

#### setup9
(43min dag creation)
```
job                             count
----------------------------  -------
cleaning_mix                        2
cleaning_ref                        1
features_selection                 33
late_integration                31104
metaanalysis                        1
prediction_deconvolution_met      216
prediction_deconvolution_rna       96
preprocessing                      13
scoring                         31104
total                           62570
```


### setup 10 

2,5, 4,2 6 for the number datasets, pp, fs, de, li functions respectively. 

(85min dag creation)
```
job                             count
----------------------------  -------
cleaning_mix                        2
cleaning_ref                        1
features_selection                 33
late_integration                62208
metaanalysis                        1
prediction_deconvolution_met      216
prediction_deconvolution_rna       96
preprocessing                      13
scoring                         62208
total                          124778
```

#### setup 11 (not benchmarked)
Only one li fonction ! 

```
job                             count
----------------------------  -------
cleaning_mix                        2
cleaning_ref                        1
features_selection                 33
late_integration                10368
metaanalysis                        1
prediction_deconvolution_met      216
prediction_deconvolution_rna       96
preprocessing                      13
scoring                         10368
total                           21098
```

#### setup all_any 
nb de fonction : 
datasets 2 
pp : 3
fs  :2
dec : 2
li : 1

(125m37,285s)

```
job                             count
----------------------------  -------
cleaning_mix                        2
cleaning_ref                        1
features_selection                 42
late_integration               62 208
metaanalysis                        1
prediction_deconvolution_met      144
prediction_deconvolution_rna      864
preprocessing                      21
scoring                        62 208
total                         125 491
```
