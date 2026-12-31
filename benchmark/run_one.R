#!/usr/bin/env Rscript
# One measured benchmark run: load a dataset, run standard Seurat
# preprocessing, then detect doublets with ONE tool. Run every case in a
# fresh process (run_case.sh does this), so one run's memory never leaks
# into another's numbers.
#
# Usage:
#   Rscript run_one.R <tool> <data.rds> <seed> <threads> <out_dir>
#
#   tool     doubletrs | DoubletFinder
#   data     .rds holding list(counts = genes x cells matrix, labels = NULL
#            or "singlet"/"doublet" per cell), as written by prepare_data.R
#            and validation/fetch_dataset.py
#
# Writes to out_dir, named <dataset>__<tool>__seed<seed>:
#   .csv     one result row, rewritten at the start of every stage, so a run
#            killed for memory still says which stage it died in
#   .scores.csv.gz   per-cell pANN, doublet call and known label
#   .pid     this process id, for the RSS sampler in run_case.sh
#
# Memory: peak resident set size (VmHWM in /proc/self/status) per stage.
# The kernel's high-water mark is reset between stages (/proc/self/clear_refs),
# so each stage's number is the true peak of the whole process during that
# stage, not a sample. peak_total_gib is the largest of them.

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
})

`%||%` <- function(a, b) if (is.null(a)) b else a

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5) {
  stop("usage: run_one.R <doubletrs|DoubletFinder> <data.rds> <seed> <threads> <out_dir>")
}
tool <- match.arg(args[1], c("doubletrs", "DoubletFinder"))
path <- args[2]
seed <- as.integer(args[3])
threads <- as.integer(args[4])
out_dir <- args[5]

# Fixed DoubletFinder parameters, as in validation/: the memory of both tools
# does not depend on pK, and fixing it keeps runs comparable.
pN <- 0.25
pK <- as.numeric(Sys.getenv("BENCH_PK", "0.09"))
PCs <- 1:10
expected_rate <- 0.075 # only sets how many cells are called; no effect on memory
# How the shared preprocessing runs (the same object either way):
#   seurat        Seurat's five standard calls (default)
#   lean          doubletrs::lean_preprocess(), the same object with less memory
#   lean-noscale  lean_preprocess(keep.scale.data = FALSE): neither doublet
#                 tool uses the scaled data, so it is dropped after the PCA
preprocess <- Sys.getenv("BENCH_PREPROCESS", "seurat")
if (!preprocess %in% c("seurat", "lean", "lean-noscale")) {
  stop("BENCH_PREPROCESS must be seurat, lean or lean-noscale", call. = FALSE)
}

dataset <- sub("\\.rds$", "", basename(path))
run_id <- sprintf("%s__%s__seed%d", dataset, tool, seed)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
writeLines(as.character(Sys.getpid()), file.path(out_dir, paste0(run_id, ".pid")))

# ---- Memory and time bookkeeping -------------------------------------------

proc_kib <- function(field) {
  if (!file.exists("/proc/self/status")) return(NA_real_)
  line <- grep(paste0("^", field, ":"), readLines("/proc/self/status"), value = TRUE)
  as.numeric(gsub("[^0-9]", "", line))
}
gib <- function(kib) round(kib / 1024^2, 3)

can_reset <- tryCatch({
  writeLines("5", "/proc/self/clear_refs")
  TRUE
}, error = function(e) FALSE, warning = function(w) FALSE)

row <- list(
  run_id = run_id, dataset = dataset, tool = tool, seed = seed, threads = threads,
  status = "running", stage = "start",
  cells = NA, genes = NA, nonzeros = NA, known_doublets = NA,
  artificial_doublets = NA, k = NA, pN = pN, pK = pK, n_pcs = length(PCs), nExp = NA,
  preprocess = preprocess,
  seconds_load = NA, seconds_preprocess = NA, seconds_detect = NA, seconds_total = NA,
  peak_load_gib = NA, peak_preprocess_gib = NA, peak_detect_gib = NA, peak_total_gib = NA,
  rss_before_detect_gib = NA, stage_peaks_exact = can_reset,
  auprc = NA, auroc = NA, precision_at_n = NA,
  tool_version = as.character(packageVersion(tool)),
  doubletfinder_commit = NA,
  seurat_version = as.character(packageVersion("Seurat")),
  r_version = R.version$version.string,
  blas = basename(extSoftVersion()[["BLAS"]]),
  started = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
)
if (tool == "DoubletFinder") {
  row$doubletfinder_commit <- packageDescription("DoubletFinder")$RemoteSha %||%
    Sys.getenv("DOUBLETFINDER_SHA", NA)
}

save_row <- function() {
  write.csv(as.data.frame(row, stringsAsFactors = FALSE),
            file.path(out_dir, paste0(run_id, ".csv")), row.names = FALSE)
}

# Runs `expr` as a stage: records wall time and the process's peak RSS.
stage <- function(name, expr) {
  row$stage <<- name
  save_row()
  invisible(gc(full = TRUE))
  if (can_reset) writeLines("5", "/proc/self/clear_refs")
  t0 <- proc.time()[["elapsed"]]
  force(expr)
  row[[paste0("seconds_", name)]] <<- round(proc.time()[["elapsed"]] - t0, 2)
  row[[paste0("peak_", name, "_gib")]] <<- gib(proc_kib("VmHWM"))
  cat(sprintf("[%s] %-10s %8.1f s  peak %6.2f GiB\n", format(Sys.time(), "%H:%M:%S"),
              name, row[[paste0("seconds_", name)]], row[[paste0("peak_", name, "_gib")]]))
  invisible(NULL)
}

cat(sprintf("%s: %s, seed %d, %d threads, pK %.3g\n", run_id, tool, seed, threads, pK))

# ---- 1. Load ---------------------------------------------------------------

stage("load", {
  data <- readRDS(path)
  counts <- as(as(as(data[[1]], "dMatrix"), "generalMatrix"), "CsparseMatrix")
  truth <- if (length(data) >= 2 && !is.null(data[[2]])) as.character(data[[2]]) == "doublet" else NULL
  rm(data)
  if (is.null(rownames(counts))) rownames(counts) <- paste0("gene", seq_len(nrow(counts)))
  colnames(counts) <- paste0("cell", seq_len(ncol(counts)))
})
row$cells <- ncol(counts)
row$genes <- nrow(counts)
row$nonzeros <- length(counts@x)
row$known_doublets <- if (is.null(truth)) NA else sum(truth)

# ---- 2. Seurat preprocessing (shared by both tools) ------------------------

# The standard Seurat steps. Each leaves several GiB of temporary copies
# behind that R would otherwise collect only well into the next step, so
# collect them between steps, as a script on a small machine would: at
# 125,000 brain-depth cells this lowers the stage's peak from 14.4 to 12.2 GiB.
stage("preprocess", {
  if (preprocess == "seurat") {
    seu <- CreateSeuratObject(counts)
    rm(counts)
    invisible(gc(full = TRUE))
    seu <- NormalizeData(seu, verbose = FALSE)
    invisible(gc(full = TRUE))
    seu <- FindVariableFeatures(seu, verbose = FALSE)
    invisible(gc(full = TRUE))
    seu <- ScaleData(seu, verbose = FALSE)
    invisible(gc(full = TRUE))
    seu <- RunPCA(seu, npcs = 30, verbose = FALSE)
  } else {
    seu <- doubletrs::lean_preprocess(counts,
      npcs = 30, keep.scale.data = preprocess == "lean", threads = threads
    )
    rm(counts)
  }
})

# ---- 3. Doublet detection: the only step that differs ----------------------

n_real <- ncol(seu)
row$artificial_doublets <- round(n_real / (1 - pN) - n_real)
row$k <- round((n_real + row$artificial_doublets) * pK)
row$nExp <- if (is.null(truth)) round(expected_rate * n_real) else sum(truth)
invisible(gc(full = TRUE))
row$rss_before_detect_gib <- gib(proc_kib("VmRSS"))

stage("detect", {
  set.seed(seed)
  seu <- if (tool == "DoubletFinder") {
    DoubletFinder::doubletFinder(seu, PCs = PCs, pN = pN, pK = pK, nExp = row$nExp)
  } else {
    doubletrs::doubletFinder(seu, PCs = PCs, pN = pN, pK = pK, nExp = row$nExp,
                             threads = threads)
  }
})

suffix <- paste(pN, pK, row$nExp, sep = "_")
pann <- seu@meta.data[[paste0("pANN_", suffix)]]
call <- seu@meta.data[[paste0("DF.classifications_", suffix)]] == "Doublet"

# ---- Results ---------------------------------------------------------------

if (!is.null(truth)) {
  pos <- pann[truth]
  neg <- pann[!truth]
  row$auprc <- PRROC::pr.curve(scores.class0 = pos, scores.class1 = neg)$auc.integral
  row$auroc <- PRROC::roc.curve(scores.class0 = pos, scores.class1 = neg)$auc
  row$precision_at_n <- sum(call & truth) / row$nExp
}

scores <- gzfile(file.path(out_dir, paste0(run_id, ".scores.csv.gz")), "w")
write.csv(data.frame(cell = seq_along(pann), pANN = pann, doublet = as.integer(call),
                     known_doublet = if (is.null(truth)) NA else as.integer(truth)),
          scores, row.names = FALSE)
close(scores)

row$seconds_total <- sum(unlist(row[c("seconds_load", "seconds_preprocess", "seconds_detect")]))
row$peak_total_gib <- max(unlist(row[c("peak_load_gib", "peak_preprocess_gib", "peak_detect_gib")]))
row$status <- "ok"
row$stage <- "done"
save_row()
cat(sprintf("done: %d cells, total %.1f s, peak %.2f GiB\n", row$cells, row$seconds_total,
            row$peak_total_gib))
