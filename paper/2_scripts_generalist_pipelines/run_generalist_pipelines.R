# Run the generalist pipelines of the article (generalist_pipelines.csv) with the function blocks of the framework, on
# your own mixtures or on the datasets of the benchmark, and score the predictions when a ground truth is given.
#
# Every step reproduces a wrapper of the framework (../../wrapper/) and calls the function blocks (../../function_blocks/)
# unchanged:
#   01 global cleaning (01_global_preprocess_mix.R / _ref.R)    -> clean_matrix.R
#   02 pre-processing of each omic (02_preprocess.R)             -> program_block_PP()
#   03 feature selection of each omic (03_features_selection.R)  -> program_block_FS()
#   late integration:  04 deconvolution of the RNA and DNAm units (04_decovolution_*_unit_pipA.R) -> program_block_DE()
#                      05 late integration (05_late_integration_A.R)                             -> program_block_li()
#   early integration: 04 early integration (04_Early_integration_pipB.R)                        -> program_block_EI()
#                      05 deconvolution of the integrated unit (05_early_decovolution.R)         -> program_block_DE()
#   06 scoring against the ground truth (06_scoring.R, sourced unchanged)
# As in the Nextflow workflow (00_run_pipeline.nf), every intermediate result is written to an h5 file and read back;
# the intermediate files only depend on the blocks used, and are shared between the pipelines (results/cache/).
#
# Run from this folder (see README.md). Inputs, given as environment variables:
#   REF            reference (default: ../../data/ref.h5)
#   your mixtures: MIX_RNA and MIX_MET (csv: features in rows, samples in columns, first column = feature names), or
#                  MIX (h5 file in the format of the framework); GROUNDTRUTH (optional: csv with cell types in rows,
#                  samples in columns, or h5 file of the framework); NAME (name of the outputs, default my_dataset)
#   or datasets of the benchmark: DATASETS (e.g. invitro, or all) and MIXES (1, 2 or 1,2; default 1,2), read in DATA_DIR
#                  (default ../../data/)
#   ONLY           pipelines to run (column "method" of generalist_pipelines.csv; default: the 7 pipelines)
#   CORES          number of cores (default 4)
#   ONLY=PriorMean MIX_RNA=my_rna.csv MIX_MET=my_met.csv Rscript run_generalist_pipelines.R
#   ONLY=PriorMean DATASETS=invitro MIXES=1 Rscript run_generalist_pipelines.R
# Output: results/<method>/ (predicted proportions in csv and h5, scores.csv or scores_<NAME>.csv when a ground truth
# is given), results/scores_all.csv or scores_all_<NAME>.csv; for the datasets of the benchmark, if the tables of the article are in
# ../3_figures_code/00_results/, results/comparison_with_article.csv compares the scores with them.

Sys.setenv(LANGUAGE = "en") # with a translated R, a warning of the methods package fails in sprintf() and stops the run
suppressPackageStartupMessages({
  library(rhdf5)
  library(Matrix)
  library(parallel)
})

framework_dir = "../.."
data_dir = Sys.getenv("DATA_DIR", file.path(framework_dir, "data"))
results_dir = "results"
mc_cores = as.integer(Sys.getenv("CORES", "4"))

utils_script = file.path(framework_dir, "utils/data_processing.R")
source(utils_script)
source(file.path(framework_dir, "function_blocks/global_cleaning/clean_matrix.R"))
reference_file = Sys.getenv("REF", file.path(data_dir, "ref.h5"))
if (!file.exists(reference_file)) stop("file not found: ", reference_file)

# datasets of the benchmark: file name of the mixes and ground truth -> name in the article
datasets = c(invitro = "VITR", insilicopseudobulk = "SBN5", insilicodirichletNoDep = "SDN5",
             insilicodirichletNoDep4CTsource = "SDN4", insilicodirichletNoDep6CTsource = "SDN6",
             insilicodirichletEMFA = "SDE5", insilicodirichletEMFAImmuneLowProp = "SDEL",
             insilicodirichletCopule = "SDC5", invivo = "VIVO")

# ---- inputs: one row per mixture file (id: name of the intermediate files; label: name of the outputs) ------------
read_matrix_csv = function(f) as.matrix(read.csv(f, row.names = 1, check.names = FALSE))
getenv_na = function(v) { x = Sys.getenv(v); if (x == "") NA_character_ else x }
write_new = function(f, write_fun, x) { if (file.exists(f)) file.remove(f); write_fun(f, x); f }
user_mode = !is.na(getenv_na("MIX")) || !is.na(getenv_na("MIX_RNA"))
if (user_mode) {
  name = Sys.getenv("NAME", "my_dataset")
  input_dir = file.path(results_dir, "inputs")
  dir.create(input_dir, recursive = TRUE, showWarnings = FALSE)
  mix = if (!is.na(getenv_na("MIX"))) read_mix_hdf5(getenv_na("MIX")) else {
    if (is.na(getenv_na("MIX_MET"))) stop("MIX_RNA needs MIX_MET: the pipelines read both omics")
    list(mix_rna = read_matrix_csv(getenv_na("MIX_RNA")), mix_met = read_matrix_csv(getenv_na("MIX_MET")))
  }
  # the blocks select features on the reference and take them in the mixture: the mixture and the reference are
  # restricted to their common genes and CpG sites (nothing changes when they have the same features)
  ref = read_all_ref_hdf5(reference_file)
  rna = intersect(rownames(ref$ref_bulkRNA), rownames(mix$mix_rna))
  met = intersect(rownames(ref$ref_met), rownames(mix$mix_met))
  cat(sprintf("Common features with the reference: %d of %d genes (mixture: %d), %d of %d CpG sites (mixture: %d)\n",
              length(rna), nrow(ref$ref_bulkRNA), nrow(mix$mix_rna), length(met), nrow(ref$ref_met), nrow(mix$mix_met)))
  if (length(rna) == 0 || length(met) == 0) stop("no common feature with the reference: check the gene names and CpG identifiers")
  if (length(rna) < nrow(ref$ref_bulkRNA) || length(met) < nrow(ref$ref_met)) {
    ref$ref_bulkRNA = ref$ref_bulkRNA[rna, , drop = FALSE]
    ref$ref_met = ref$ref_met[met, , drop = FALSE]
    reference_file = write_new(file.path(input_dir, paste0(name, "-ref.h5")), write_all_ref_hdf5, ref)
  }
  rm(ref)
  mix_file = write_new(file.path(input_dir, paste0(name, "-mix.h5")), write_mix_hdf5,
                       list(mix_rna = mix$mix_rna[rna, , drop = FALSE], mix_met = mix$mix_met[met, , drop = FALSE]))
  gt_file = getenv_na("GROUNDTRUTH")
  if (!is.na(gt_file) && grepl("\\.csv$", gt_file))
    gt_file = write_new(file.path(input_dir, paste0(name, "-groundtruth.h5")), write_global_hdf5, list(groundtruth = read_matrix_csv(gt_file)))
  # the intermediate files are named after the mixtures: a new name for each run on user data, so that a former
  # run with the same NAME is never reused
  scores_tag = paste0("_", name) # results/<method>/scores_<NAME>.csv
  runs = data.frame(id = paste0(name, "-", format(Sys.time(), "%Y%m%d%H%M%S")), label = name, mix_file = mix_file,
                    gt_file = gt_file, dataset = name, mix = NA, stringsAsFactors = FALSE)
} else {
  scores_tag = "" # results/<method>/scores.csv
  ds = Sys.getenv("DATASETS", "all")
  ds = if (ds == "all") names(datasets) else strsplit(ds, ",")[[1]]
  if (!all(ds %in% names(datasets))) stop("unknown dataset; the datasets are: ", paste(names(datasets), collapse = ", "))
  mixes = as.integer(strsplit(Sys.getenv("MIXES", "1,2"), ",")[[1]])
  runs = expand.grid(ds = ds, mix = mixes, stringsAsFactors = FALSE)
  runs = data.frame(id = paste0(runs$ds, runs$mix), label = paste0(runs$ds, runs$mix),
                    mix_file = file.path(data_dir, sprintf("mixes%d_%s_pdac.h5", runs$mix, runs$ds)),
                    gt_file = file.path(data_dir, sprintf("groundtruth%d_%s_pdac.h5", runs$mix, runs$ds)),
                    dataset = unname(datasets[runs$ds]), mix = runs$mix, stringsAsFactors = FALSE)
}
missing = c(runs$mix_file, na.omit(runs$gt_file))[!file.exists(c(runs$mix_file, na.omit(runs$gt_file)))]
if (length(missing)) stop("file not found: ", paste(missing, collapse = ", "))

# intermediate files, shared between the pipelines; one folder per reference (the files of the reference side are
# named after the blocks only)
cache_dir = file.path(results_dir, "cache", substr(unname(tools::md5sum(reference_file)), 1, 8))
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

# block names of the framework -> files of the function blocks (function_metadata_and_selection/*/*.yml)
block_file = list(
  pp = c(ppID = "preprocessing/ID.R", LogNorm = "preprocessing/LogNorm.R", Scale = "preprocessing/scale.R",
         scConcat = "preprocessing/sc_concat.R", sccluster = "preprocessing/sc_cluster.R"),
  fs = c(fsID = "feature_selection/ID.R", scpseudobulk = "feature_selection/sc_pseudobulk.R",
         SCcluster = "feature_selection/sc_cluster.R", maxdiscriminant = "feature_selection/max_discriminant.R",
         mostmethylated = "feature_selection/most_methylated.R", Toastbulknbfs = "feature_selection/TOAST_bulk_nbfs.R",
         Toastvst = "feature_selection/TOAST_vst.R", Toastpercent = "feature_selection/TOAST_percent.R",
         SPLSDA = "feature_selection/SPLS-DA.R"),
  de = c(lm = "deconvolution/lm.R", RLRpoisson = "deconvolution/RLR_poisson.R", RLR = "deconvolution/RLR.R",
         RLRnnls = "deconvolution/RLR_nnls.R", nnls = "deconvolution/nnls.R", epic = "deconvolution/EPIC.R"),
  ei = c(concatnoscale = "early_integration/concat_noscale.R", concatscale = "early_integration/concat_scale.R"),
  li = c(limean = "late_integration/avg.R", limeanRMSE = "late_integration/mean_rmse.R", TunedJ = "late_integration/TunedJ.R",
         OnlyMet = "late_integration/only_met.R", OnlyRna = "late_integration/only_rna.R")
)
pp_create = c(scConcat = "ref_concat", sccluster = "ref_cluster") # "create" of preprocessing.yml
fs_need = c("scpseudobulk", "SCcluster")                         # feature selections with a "need" on the scRNA

# each block defines a function with the same name (program_block_PP, ...): it is loaded in its own environment
load_block = function(type, name) {
  e = new.env(parent = globalenv())
  sys.source(file.path(framework_dir, "function_blocks", block_file[[type]][[name]]), envir = e)
  e
}
h5_out = function(...) file.path(cache_dir, paste0(paste(..., sep = "_"), ".h5"))
done = function(f) file.exists(f) && file.size(f) > 0

# ---- 01 global cleaning --------------------------------------------------------------------------------------------
clean_ref = function() {
  out = file.path(cache_dir, "cleaning-ref-ref.h5")
  if (!done(out)) {
    ref = read_all_ref_hdf5(reference_file)
    ref$ref_bulkRNA <- preprocess_matrix(ref$ref_bulkRNA)
    ref$ref_met <- preprocess_matrix(ref$ref_met)
    ref$ref_scRNA <- lapply(ref$ref_scRNA, function(x) list(counts = as(preprocess_matrix(x$counts), "dgCMatrix"), metadata = x$metadata))
    write_all_ref_hdf5(out, ref)
  }
  out
}
clean_mix = function(dataset_id, mixes_file) {
  out = file.path(cache_dir, paste0("cleaning-mix-", dataset_id, ".h5"))
  if (!done(out)) {
    mix = read_mix_hdf5(mixes_file)
    mix$mix_met <- preprocess_matrix(mix$mix_met)
    mix$mix_rna <- preprocess_matrix(mix$mix_rna)
    write_mix_hdf5(out, mix)
  }
  out
}

# ---- 02 pre-processing ---------------------------------------------------------------------------------------------
# omic: mixRNA, mixMET (mix_file = cleaned mix of the dataset) or RNA, MET, scRNA (mix_file = "none")
run_pp = function(pp, omic, dataset_id, mix_file, ref_file) {
  out = h5_out("out-prepross", omic, dataset_id, "ref", pp)
  if (!done(out)) {
    omic_name = omic2list_name[[omic]]
    data = if (mix_file != "none") read_mix_hdf5(mix_file)[[omic_name]] else read_all_ref_hdf5(ref_file, to_read = omic_name)[[omic_name]]
    res = list()
    res[[omic_name]] = load_block("pp", pp)$program_block_PP(data, list(mix = mix_file, ref = ref_file), omic = omic_name)
    if (length(res[[omic_name]]) == 0) stop("result data in Preprocess is empty: ", pp)
    write_global_hdf5(out, res)
  }
  out
}

# ---- 03 feature selection ------------------------------------------------------------------------------------------
# og_ref: path given as the "original reference" (cleaned reference, or pre-processed scRNA for the RNA FS with a need)
run_fs = function(fs, omic, pp, pp_file, dataset_id, mix_file, og_ref, need_used = "none") {
  out = h5_out("out-fs", omic, dataset_id, "ref", pp, fs, need_used)
  if (!done(out)) {
    omic_name = omic2list_name[[omic]]
    data = read_hdf5(pp_file)[[omic_name]]
    res = list()
    res[[omic_name]] = load_block("fs", fs)$program_block_FS(data, list(mix = mix_file, ref = og_ref))
    if (length(res[[omic_name]]) == 0) stop("result data in Feature Selection is empty: ", fs)
    write_global_hdf5(out, res)
  }
  out
}

# ---- one side (RNA or DNAm): pre-processing and feature selection of the mixture and of the reference(s) ----------
# side: list(pp, fs[, pp_sc, fs_sc], de); the mixture and the reference use the same blocks
prepare_rna_ref = function(side, ref_clean) {
  sc_pp = run_pp(side$pp_sc, "scRNA", "none", "none", ref_clean)
  sc_fs = run_fs(side$fs_sc, "scRNA", side$pp_sc, sc_pp, "none", "none", ref_clean)
  need = side$fs %in% fs_need # the RNA FS that needs a scRNA pre-processing reads it as its "original reference"
  og_ref = if (need) sc_pp else ref_clean
  need_used = if (need) pp_create[[side$pp_sc]] else "none"
  ref_pp = run_pp(side$pp, "RNA", "none", "none", ref_clean)
  ref_fs = run_fs(side$fs, "RNA", side$pp, ref_pp, "none", "none", og_ref, need_used)
  list(ref = ref_fs, sc = sc_fs, og_ref = og_ref, need_used = need_used)
}
prepare_met_ref = function(side, ref_clean) {
  ref_pp = run_pp(side$pp, "MET", "none", "none", ref_clean)
  list(ref = run_fs(side$fs, "MET", side$pp, ref_pp, "none", "none", ref_clean))
}
prepare_mix = function(side, omic, dataset_id, mix_clean, ref_clean, og_ref, need_used = "none") {
  pp = run_pp(side$pp, omic, dataset_id, mix_clean, ref_clean)
  run_fs(side$fs, omic, side$pp, pp, dataset_id, mix_clean, og_ref, need_used)
}

# ---- 04 / 05 deconvolution and integration; 06 scoring -------------------------------------------------------------
run_de_unit = function(de, unit, path_og) {
  pred = load_block("de", de)$program_block_DE(unit, path_og)
  if (length(pred) == 0) stop("prediction is empty: ", de)
  pred
}
score_prediction = function(prediction_file, groundtruth_file) {
  score_file = sub("\\.h5$", "_score.h5", prediction_file)
  if (file.exists(score_file)) file.remove(score_file)
  env = new.env(parent = globalenv())
  assign("utils_script", utils_script, envir = env)
  assign("prediction_file", prediction_file, envir = env)
  assign("groundtruth_file", groundtruth_file, envir = env)
  assign("score_file", score_file, envir = env)
  invisible(capture.output(sys.source(file.path(framework_dir, "wrapper/06_scoring.R"), envir = env)))
  env$scores # named vector: score_aggreg, the 12 raw metrics and the 12 normalised metrics
}

# ---- one pipeline on every dataset and mix -------------------------------------------------------------------------
# p: one row of generalist_pipelines.csv
run_pipeline = function(p) {
  out_dir = file.path(results_dir, p$method)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  ref_clean = clean_ref()
  early = p$integration %in% names(block_file$ei)
  rna = if (!is.na(p$RNA_preprocessing)) list(pp = p$RNA_preprocessing, fs = p$RNA_feature_selection, pp_sc = p$scRNA_preprocessing,
                                               fs_sc = p$scRNA_feature_selection, de = p$RNA_deconvolution)
  met = if (!is.na(p$DNAm_preprocessing)) list(pp = p$DNAm_preprocessing, fs = p$DNAm_feature_selection, de = p$DNAm_deconvolution)
  # reference side (does not depend on the dataset): computed once, before the datasets are run in parallel
  rna_ref = if (!is.null(rna)) prepare_rna_ref(rna, ref_clean)
  met_ref = if (!is.null(met)) prepare_met_ref(met, ref_clean)

  res = mclapply(seq_len(nrow(runs)), function(r) {
    dataset_id = runs$id[r]
    mix_clean = clean_mix(dataset_id, runs$mix_file[r])
    path_og = list(mix = mix_clean, ref = ref_clean)
    rna_unit = NULL; met_unit = NULL
    if (!is.null(rna)) {
      mix_fs = prepare_mix(rna, "mixRNA", dataset_id, mix_clean, ref_clean, rna_ref$og_ref, rna_ref$need_used)
      rna_unit = list(mix = read_hdf5(mix_fs)$mix_rna, ref = read_hdf5(rna_ref$ref)$ref_bulkRNA, ref_scRNA = read_hdf5(rna_ref$sc)$ref_scRNA)
    }
    if (!is.null(met)) {
      mix_fs = prepare_mix(met, "mixMET", dataset_id, mix_clean, ref_clean, ref_clean)
      met_unit = list(mix = read_hdf5(mix_fs)$mix_met, ref = read_hdf5(met_ref$ref)$ref_met)
    }
    if (!early) {
      pred_rna = if (!is.null(rna_unit)) run_de_unit(rna$de, rna_unit, path_og)
      pred_met = if (!is.null(met_unit)) run_de_unit(met$de, met_unit, path_og)
      pred = load_block("li", p$integration)$program_block_li(prop1 = pred_rna, prop2 = pred_met, path_dataset = path_og)
    } else {
      integrated = load_block("ei", p$integration)$program_block_EI(rna_unit, met_unit, path_og)
      ei_file = h5_out("out-ei", p$method, dataset_id) # as in the workflow: written and read back before the deconvolution
      if (file.exists(ei_file)) file.remove(ei_file)
      write_global_hdf5(ei_file, integrated)
      pred = run_de_unit(p$deconvolution, read_hdf5(ei_file), "")
    }
    if (length(pred) == 0) stop("integration result is empty")
    # predicted proportions (cell types in rows, samples in columns), as the workflow writes them, and in csv
    prediction_file = file.path(out_dir, paste0("prediction_", runs$label[r], ".h5"))
    if (file.exists(prediction_file)) file.remove(prediction_file)
    write_global_hdf5(prediction_file, list(pred = pred))
    write.csv(pred, sub("\\.h5$", ".csv", prediction_file))
    if (is.na(runs$gt_file[r])) return(NULL) # no ground truth: no score
    scores = score_prediction(prediction_file, runs$gt_file[r])
    data.frame(method = p$method, mix = runs$mix[r], dataset = runs$dataset[r], as.list(scores), check.names = FALSE)
  }, mc.cores = mc_cores, mc.preschedule = FALSE)

  failed = vapply(res, inherits, logical(1), "try-error")
  if (any(failed)) {
    for (r in which(failed)) message("FAILED: ", runs$label[r], ": ", res[[r]])
    stop(sum(failed), " runs failed")
  }
  scores = do.call(rbind, res)
  if (!is.null(scores)) write.csv(scores, file.path(out_dir, paste0("scores", scores_tag, ".csv")), row.names = FALSE)
  scores
}

# ---- run ------------------------------------------------------------------------------------------------------------
pipelines = read.csv("generalist_pipelines.csv", stringsAsFactors = FALSE, na.strings = c("", "NA"))
only = Sys.getenv("ONLY")
if (only != "") pipelines = pipelines[pipelines$method %in% strsplit(only, ",")[[1]], ]
all_scores = do.call(rbind, lapply(seq_len(nrow(pipelines)), function(i) {
  cat("=====", pipelines$method[i], "=====\n")
  run_pipeline(pipelines[i, ])
}))
cat("\nPredicted proportions in", file.path(results_dir, "<method>", "prediction_*.csv"), "\n")
if (!is.null(all_scores)) {
  write.csv(all_scores, file.path(results_dir, paste0("scores_all", scores_tag, ".csv")), row.names = FALSE)
  print(all_scores[, c("method", "dataset", "mix", "score_aggreg")], row.names = FALSE)
}

# ---- comparison with the scores of the article (datasets of the benchmark) -----------------------------------------
# mixes 1: hadaca3_results.csv.gz (same modules, article names: Scale = SumNorm, RLRpoisson = wRLR);
# mixes 2: hadaca3_generalist_unseen.csv (the pipelines of figure 6)
article_dir = "../3_figures_code/00_results"
if (!user_mode && file.exists(file.path(article_dir, "hadaca3_results.csv.gz"))) {
  module_cols = c("RNA_preprocessing", "RNA_feature_selection", "DNAm_preprocessing", "DNAm_feature_selection",
                  "deconvolution", "RNA_deconvolution", "DNAm_deconvolution")
  to_article = function(d) { for (cl in module_cols) d[[cl]] = sub("^RLRpoisson$", "wRLR", sub("^Scale$", "SumNorm", d[[cl]])); d }
  key = function(d) do.call(paste, c(list(d$method), lapply(d[module_cols], function(x) ifelse(is.na(x), "", x)), sep = "|"))
  read_article = function(f) read.csv(file.path(article_dir, f), stringsAsFactors = FALSE, na.strings = c("", "NA"))
  bench = read_article("hadaca3_results.csv.gz")
  bench = bench[key(bench) %in% key(to_article(pipelines)), c("method", "dataset", "score")]
  bench$mix = 1
  unseen_file = file.path(article_dir, "hadaca3_generalist_unseen.csv")
  if (file.exists(unseen_file)) { u = read_article("hadaca3_generalist_unseen.csv")[, c("method", "dataset", "score")]; u$mix = 2; bench = rbind(bench, u) }
  names(bench)[names(bench) == "score"] = "score_article"
  cmp = merge(all_scores[, c("method", "mix", "dataset", "score_aggreg")], bench, by = c("method", "mix", "dataset"), all.x = TRUE)
  cmp$difference = cmp$score_aggreg - cmp$score_article
  write.csv(cmp, file.path(results_dir, "comparison_with_article.csv"), row.names = FALSE)
  cat(sprintf("\nComparison with the article: %d of %d scores found, max absolute difference %.2e\n",
              sum(!is.na(cmp$score_article)), nrow(cmp), max(abs(cmp$difference), na.rm = TRUE)))
}
