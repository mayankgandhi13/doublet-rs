# DoubletFinder-compatible interface.
#
# These functions keep DoubletFinder's names, arguments and outputs, so a
# workflow switches by replacing library(DoubletFinder) with
# library(doubletrs). Parent cells are drawn with the same R random number
# calls, so with the same seed the results are identical. The logic follows
# DoubletFinder by Chris McGinnis (CC0), with the distance-matrix and
# neighbour steps done in Rust.

#' Detect doublets in a Seurat object
#'
#' Drop-in replacement for `DoubletFinder::doubletFinder()`. Simulates
#' artificial doublets, preprocesses the merged real and artificial cells
#' with the parameters already used on `seu`, computes pANN (the proportion
#' of artificial nearest neighbours) for every cell, and calls the `nExp`
#' highest-scoring cells doublets. With the same seed, results are
#' identical to DoubletFinder's, but the dense cells x cells distance matrix
#' is never built.
#'
#' @param seu A Seurat object on which `NormalizeData()`,
#'   `FindVariableFeatures()`, `ScaleData()` and `RunPCA()` have been run
#'   (or `SCTransform()` and `RunPCA()` when `sct = TRUE`).
#' @param PCs Principal components to use, e.g. `1:10`.
#' @param pN Artificial doublets as a proportion of the merged real and
#'   artificial data.
#' @param pK Neighbourhood size as a proportion of the merged data. Choose
#'   it with [paramSweep()], [summarizeSweep()] and [find.pK()].
#' @param nExp Number of cells to call doublets, e.g. the expected doublet
#'   rate times the number of cells, adjusted with [modelHomotypic()].
#' @param reuse.pANN Name of an existing pANN metadata column. If given, no
#'   pANN is computed and only new calls for `nExp` are made.
#' @param sct Whether `seu` was preprocessed with `SCTransform()`.
#' @param annotations Not supported yet; must be `NULL`.
#' @inheritParams simulate_doublets
#'
#' @return `seu` with metadata columns `pANN_<pN>_<pK>_<nExp>` and
#'   `DF.classifications_<pN>_<pK>_<nExp>` (`"Singlet"` or `"Doublet"`),
#'   named as DoubletFinder names them.
#'
#' @section Large data:
#' Seurat's `RunPCA()` needs the scaled matrix of the variable features for
#' every real and artificial cell whole: 5 GiB for 2,000 features at
#' 250,000 cells with `pN = 0.25`. When it would take more than 2 GiB and
#' Seurat runs its Gram-matrix PCA (Seurat 5.6 and later), doubletrs writes
#' it to a temporary file and maps it into memory, so the operating system
#' keeps only the pages being read and can drop them whenever memory is
#' short. Seurat's PCA reads exactly the same values, so the results are
#' identical. It reads the file once with Seurat's default of one thread
#' (`options(Seurat.nthreads = 1)`), but more than once with more threads.
#' Options:
#' * `doubletrs.scaled_on_disk`: `TRUE` or `FALSE` to always or never use a
#'   file;
#' * `doubletrs.disk_bytes`: the matrix size above which a file is used
#'   (default `2^31`, 2 GiB);
#' * `doubletrs.tmpdir`: the directory for the file (default [tempdir()]).
#'   It needs the matrix size free while the file is written (on Linux;
#'   twice that elsewhere). The file is removed once the PCA is done.
#'
#' @export
#' @examplesIf requireNamespace("Seurat", quietly = TRUE)
#' seu <- SeuratObject::pbmc_small
#' set.seed(1)
#' seu <- doubletFinder(seu, PCs = 1:5, pN = 0.25, pK = 0.1, nExp = 5)
#' table(seu$DF.classifications_0.25_0.1_5)
doubletFinder <- function(seu, PCs, pN = 0.25, pK, nExp, reuse.pANN = NULL,
                          sct = FALSE, annotations = NULL,
                          threads = doubletrs_threads()) {
  check_seurat()
  if (!is.null(annotations)) {
    stop("`annotations` is not supported by doubletrs yet.", call. = FALSE)
  }
  nExp <- as_count(nExp, "nExp")
  calls_col <- paste("DF.classifications", pN, pK, nExp, sep = "_")

  if (!is.null(reuse.pANN)) {
    seu@meta.data[, calls_col] <- top_calls(seu@meta.data[, reuse.pANN], nExp)
    return(seu)
  }

  real.cells <- rownames(seu@meta.data)
  data <- seurat_counts(seu)
  if (!identical(colnames(data), real.cells)) {
    data <- data[, real.cells]
  }
  n_real <- length(real.cells)
  n_doublets <- round(n_real / (1 - pN) - n_real)
  pcs <- merged_pcs(seu, merged_source(data, n_doublets, threads), PCs, sct)
  k <- round(nrow(pcs) * pK)
  pann <- unname(compute_pann(pcs, n_real, k, threads = threads))

  seu@meta.data[, paste("pANN", pN, pK, nExp, sep = "_")] <- pann
  seu@meta.data[, calls_col] <- top_calls(pann, nExp)
  seu
}

#' pN-pK parameter sweep
#'
#' Drop-in replacement for `DoubletFinder::paramSweep()`. For each pN from
#' 0.05 to 0.3, simulates doublets once and computes pANN at every pK from
#' 0.0005 to 0.3. Each cell's neighbours are found once, up to the largest
#' pK, instead of sorting all distances. Datasets with more than 10,000
#' cells are down-sampled to 10,000, as in DoubletFinder.
#'
#' @inheritParams doubletFinder
#' @param num.cores Accepted for compatibility with DoubletFinder and
#'   ignored; use `threads`.
#'
#' @return A named list with one data frame (column `pANN`, one row per
#'   cell) per pN-pK pair, named `pN_<pN>_pK_<pK>`, for [summarizeSweep()].
#' @export
#' @examplesIf requireNamespace("Seurat", quietly = TRUE)
#' seu <- SeuratObject::pbmc_small
#' set.seed(1)
#' sweep <- paramSweep(seu, PCs = 1:5)
#' stats <- summarizeSweep(sweep)
#' bcmvn <- find.pK(stats)
paramSweep <- function(seu, PCs = 1:10, sct = FALSE, num.cores = 1,
                       threads = doubletrs_threads()) {
  check_seurat()
  pK <- c(0.0005, 0.001, 0.005, seq(0.01, 0.3, by = 0.01))
  pN <- seq(0.05, 0.3, by = 0.05)

  # Drop pK values giving fewer than one neighbour.
  n_cells <- nrow(seu@meta.data)
  min.cells <- round(n_cells / (1 - 0.05) - n_cells)
  pK <- pK[round(pK * min.cells) >= 1]

  counts <- seurat_counts(seu)
  if (n_cells > 10000) {
    real.cells <- rownames(seu@meta.data)[sample(1:n_cells, 10000, replace = FALSE)]
    data <- counts[, real.cells]
  } else {
    real.cells <- rownames(seu@meta.data)
    data <- counts
  }
  n_real <- ncol(data)

  sweep <- list()
  for (n in seq_along(pN)) {
    n_doublets <- round(n_real / (1 - pN[n]) - n_real)
    pcs <- merged_pcs(seu, merged_source(data, n_doublets, threads), PCs, sct)
    ks <- round(nrow(pcs) * pK)
    pann <- rs_pann_sweep(as_pcs(pcs), n_real, as.integer(ks), as_threads(threads))
    for (j in seq_along(pK)) {
      sweep[[paste("pN", pN[n], "pK", pK[j], sep = "_")]] <-
        data.frame(pANN = pann[, j], row.names = real.cells)
    }
  }
  sweep
}

#' Summarise a parameter sweep
#'
#' Drop-in replacement for `DoubletFinder::summarizeSweep()`: the bimodality
#' coefficient of each pANN distribution (from a Gaussian kernel density
#' estimate), and optionally the AUC against known doublets.
#'
#' @param sweep.list Output of [paramSweep()].
#' @param GT Whether ground-truth doublet calls are available.
#' @param GT.calls If `GT = TRUE`, a vector of `"Singlet"` / `"Doublet"`
#'   for each cell, in the order of the sweep.
#'
#' @return A data frame with columns `pN`, `pK` (factors), `BCreal`, and
#'   `AUC` when `GT = TRUE`, for [find.pK()].
#' @export
summarizeSweep <- function(sweep.list, GT = FALSE, GT.calls = NULL) {
  params <- do.call(rbind, strsplit(sub("^pN_", "", names(sweep.list)), "_pK_"))
  pN <- as.numeric(unique(params[, 1]))
  pK <- as.numeric(unique(params[, 2]))

  stats <- data.frame(
    pN = factor(rep(pN, each = length(pK))),
    pK = factor(rep(pK, length(pN)))
  )
  if (GT) {
    stats$AUC <- 0
  }
  stats$BCreal <- 0

  for (i in seq_along(sweep.list)) {
    pann <- sweep.list[[i]]$pANN
    gkde <- stats::approxfun(KernSmooth::bkde(pann, kernel = "normal"))
    x <- seq(from = min(pann), to = max(pann), length.out = length(pann))
    stats$BCreal[i] <- bimodality_coefficient(gkde(x))

    if (GT) {
      # As DoubletFinder: logistic regression on a random half of the
      # cells, AUC on the other half.
      meta <- data.frame(SinDub = factor(GT.calls, levels = c("Doublet", "Singlet")), pANN = pann)
      train <- sample(seq_len(nrow(meta)), round(nrow(meta) / 2), replace = FALSE)
      test <- seq_len(nrow(meta))[-train]
      model <- stats::glm(SinDub ~ pANN, family = stats::binomial(link = "logit"),
                          data = meta, subset = train)
      prob <- stats::predict(model, newdata = meta[test, ], type = "response")
      stats$AUC[i] <- auc(prob, meta$SinDub[test] == "Singlet")
    }
  }
  stats
}

#' Choose pK from a parameter sweep
#'
#' Drop-in replacement for `DoubletFinder::find.pK()`: the mean-variance
#' normalised bimodality coefficient (BCmvn) for each pK across all pN. The
#' pK with the highest `BCmetric` is DoubletFinder's recommended choice.
#'
#' @param sweep.stats Output of [summarizeSweep()].
#' @param plot Whether to plot BCmvn against pK, as DoubletFinder does.
#'
#' @return A data frame with columns `ParamID`, `pK`, `MeanBC`, `VarBC` and
#'   `BCmetric` (plus `MeanAUC` when the sweep was summarised with ground
#'   truth).
#' @export
find.pK <- function(sweep.stats, plot = TRUE) {
  has_auc <- "AUC" %in% colnames(sweep.stats)
  pks <- unique(sweep.stats$pK)
  bc <- lapply(pks, function(p) sweep.stats$BCreal[sweep.stats$pK == p])
  bc.mvn <- data.frame(ParamID = seq_along(pks), pK = pks)
  if (has_auc) {
    bc.mvn$MeanAUC <- vapply(pks, function(p) mean(sweep.stats$AUC[sweep.stats$pK == p]), 0)
  }
  bc.mvn$MeanBC <- vapply(bc, mean, 0)
  bc.mvn$VarBC <- vapply(bc, function(b) stats::sd(b)^2, 0)
  bc.mvn$BCmetric <- bc.mvn$MeanBC / bc.mvn$VarBC

  if (plot) {
    old <- graphics::par(mar = c(4, 4, 1, 1))
    on.exit(graphics::par(old))
    graphics::plot(bc.mvn$ParamID, bc.mvn$BCmetric, pch = 16, col = "#41b6c4", cex = 0.75,
                   xlab = "pK index", ylab = "BCmvn")
    graphics::lines(bc.mvn$ParamID, bc.mvn$BCmetric, col = "#41b6c4")
  }
  bc.mvn
}

#' Estimate the proportion of homotypic doublets
#'
#' Drop-in replacement for `DoubletFinder::modelHomotypic()`: the expected
#' fraction of doublets formed by two cells of the same type, given cell
#' type annotations. Homotypic doublets are hard to detect, so the expected
#' doublet count is often scaled by `1 - modelHomotypic(annotations)`.
#'
#' @param annotations Cell type or cluster label for each cell.
#' @return A number between 0 and 1: the sum of squared type frequencies.
#' @export
#' @examples
#' modelHomotypic(c("T", "T", "B", "B"))
modelHomotypic <- function(annotations) {
  freq <- table(annotations) / length(annotations)
  sum(freq^2)
}

# ---- Internal helpers --------------------------------------------------------

check_seurat <- function() {
  if (!requireNamespace("Seurat", quietly = TRUE) || !requireNamespace("SeuratObject", quietly = TRUE)) {
    stop("Packages 'Seurat' and 'SeuratObject' are needed for this function.", call. = FALSE)
  }
}

# LayerData() reads both Seurat v5 and older objects with SeuratObject >= 5.
# (DoubletFinder's GetAssayData(slot = ) branch for old objects is defunct.)
#
# LayerData() subsets the layer by features and cells, which copies all the
# counts even when it keeps them all (1.3 GiB for 50,000 cells at brain
# depth). When the counts layer is one sparse matrix of every feature and
# cell, return that matrix with their names instead: the same matrix, with
# its data shared with the Seurat object.
seurat_counts <- function(seu) {
  assay <- seu[["RNA"]]
  if (inherits(assay, "Assay5")) {
    counts <- methods::slot(assay, "layers")[["counts"]]
    features <- SeuratObject::Features(assay, layer = "counts")
    cells <- SeuratObject::Cells(assay, layer = "counts")
    if (inherits(counts, "dgCMatrix") &&
        identical(dim(counts), c(length(features), length(cells)))) {
      counts@Dimnames <- list(features, cells)
      return(counts)
    }
  }
  SeuratObject::LayerData(seu, assay = "RNA", layer = "counts")
}

# The real cells followed by `n_doublets` artificial doublets, drawn with the
# same R random number calls as DoubletFinder, kept as the counts and each
# doublet's two parents. merged_block() builds any block of the merged matrix
# from these on demand, so the merged matrix (larger than the counts) never
# has to exist whole: the lean path only ever needs blocks of it.
merged_source <- function(data, n_doublets, threads) {
  data <- as_dgc(data)
  cell_a <- sample.int(ncol(data), n_doublets, replace = TRUE)
  cell_b <- sample.int(ncol(data), n_doublets, replace = TRUE)
  list(
    counts = data,
    cell_a = as.integer(cell_a),
    cell_b = as.integer(cell_b),
    threads = threads,
    cells = c(colnames(data) %||% rep("", ncol(data)), paste0("X", seq_len(n_doublets)))
  )
}

# A merged matrix that is already built, as a source.
as_source <- function(merged, threads = 1L) {
  merged <- as_dgc(merged)
  list(
    counts = merged, cell_a = integer(0), cell_b = integer(0), threads = threads,
    cells = colnames(merged) %||% rep("", ncol(merged))
  )
}

merged_ncol <- function(src) ncol(src$counts) + length(src$cell_a)

# Contiguous blocks of the merged matrix's rows with about `max_nnz`
# non-zeros each (at least one row), so blocks of genes are of similar size
# however unevenly genes are expressed. 2^26 non-zeros take 768 MB.
row_blocks <- function(src, max_nnz) {
  counts <- src$counts
  nnz <- rs_merged_row_nnz(
    counts@i, counts@p, counts@x, nrow(counts), ncol(counts),
    src$cell_a, src$cell_b, as_threads(src$threads)
  )
  unname(split(seq_along(nnz), (cumsum(nnz) - nnz) %/% max_nnz))
}

# merged[rows, cols] of the merged matrix of `src`, as cbind(counts,
# doublets)[rows, cols] would give it (all rows or columns when NULL; rows in
# any order). Written by the core straight into the matrix's slots.
merged_block <- function(src, rows = NULL, cols = NULL) {
  merged_matrix(src, merged_parts(src, rows, cols), rows, cols)
}

# The i, p and x of merged_block(src, rows, cols).
merged_parts <- function(src, rows = NULL, cols = NULL) {
  counts <- src$counts
  cols <- if (is.null(cols)) seq_len(merged_ncol(src)) else as.integer(cols)
  if (!is.null(rows)) rows <- as.integer(rows)
  rs_merged_block(
    counts@i, counts@p, counts@x, nrow(counts), ncol(counts),
    src$cell_a, src$cell_b, cols, rows, as_threads(src$threads)
  )
}

# The dgCMatrix of rows `rows` and columns `cols` of the merged matrix of
# `src`, from its i, p and x.
merged_matrix <- function(src, parts, rows = NULL, cols = NULL) {
  genes <- rownames(src$counts)
  if (is.null(cols)) cols <- seq_len(merged_ncol(src))
  methods::new("dgCMatrix",
    i = parts$i, p = parts$p, x = parts$x,
    Dim = c(if (is.null(rows)) nrow(src$counts) else length(rows), length(cols)),
    Dimnames = list(if (is.null(rows)) genes else genes[rows], src$cells[cols])
  )
}

# Preprocesses the merged real + artificial counts of `src` (from
# merged_source()) with the parameters used on `seu`, as DoubletFinder does, and
# returns cells x PCs. Takes the lean path (merged_pcs_lean()) whenever it
# gives the same result as Seurat's, which covers the standard LogNormalize /
# vst / ScaleData / RunPCA workflow; options(doubletrs.lean = FALSE) forces
# the full Seurat path.
merged_pcs <- function(seu, src, PCs, sct) {
  if (!sct && isTRUE(getOption("doubletrs.lean", TRUE)) && lean_supported(seu, src$counts)) {
    return(merged_pcs_lean(seu, src, PCs))
  }
  merged_pcs_seurat(seu, src, PCs, sct)
}

# Seurat commands the merged preprocessing replays, with their recorded
# parameters.
merged_commands <- function(seu) {
  cmd <- seu@commands
  list(
    normalize = cmd$NormalizeData.RNA, variable = cmd$FindVariableFeatures.RNA,
    scale = cmd$ScaleData.RNA, pca = cmd$RunPCA.RNA
  )
}

# The lean path reproduces Seurat exactly only for this workflow; anything
# else goes through Seurat itself.
lean_supported <- function(seu, counts) {
  cmd <- merged_commands(seu)
  if (any(vapply(cmd[c("normalize", "scale", "pca")], is.null, logical(1)))) return(FALSE)
  arg <- function(command, name) command@params[[name]]
  features_recorded <- length(arg(cmd$scale, "features")) > 0
  vst <- !is.null(cmd$variable) && identical(arg(cmd$variable, "selection.method"), "vst")
  lean_seurat_version() &&
    # The merged object DoubletFinder builds gets a v5 assay, whose methods
    # the lean path calls; v3 assays normalise and select features otherwise.
    identical(getOption("Seurat.object.assay.version", "v5"), "v5") &&
    identical(arg(cmd$normalize, "normalization.method"), "LogNormalize") &&
    (features_recorded || (vst && (seurat_5_6() || vst_rows_supported()))) &&
    identical(arg(cmd$scale, "model.use"), "linear") &&
    !isTRUE(arg(cmd$pca, "rev.pca")) &&
    inherits(counts, "dgCMatrix") &&
    all(diff(counts@p) > 0) # Seurat 5's sparse LogNormalize mishandles empty cells
}

# Seurat versions the lean path has been checked against, step by step: 5.x
# and 6.x. The tests compare it with the Seurat path, so a release that
# changes these steps shows up there.
lean_seurat_version <- function() {
  version <- utils::packageVersion("Seurat")
  version >= "5.0.0" && version < "7.0.0"
}

# Seurat 5.6 rewrote normalisation, scaling and variable features in C++ and
# replaced irlba() in RunPCA() with a Gram-matrix PCA.
seurat_5_6 <- function() utils::packageVersion("Seurat") >= "5.6.0"

# The same PCs as merged_pcs_seurat(), with a fraction of the memory.
#
# Seurat's pipeline on the merged cells builds a Seurat object of them (a
# copy of the counts) and normalises every gene. But the PCs depend only on
# the variable features (FindVariableFeatures "vst" reads raw counts) and
# on those features' normalised values, scaled. So this
#   - finds the variable features with Seurat's own code on the counts,
#   - normalises blocks of cells with Seurat's NormalizeData() (each cell is
#     normalised on its own) and keeps only the variable features,
#   - scales blocks of features with Seurat's ScaleData() (each feature is
#     scaled on its own), and
#   - runs Seurat's RunPCA() on the result, as RunPCA() on the merged object
#     does after PrepDR5(), so the random number stream afterwards is the same.
# Each step calls the same Seurat method, with the same arguments, that the
# Seurat path reaches, so results are identical on every Seurat version.
merged_pcs_lean <- function(seu, src, PCs) {
  cmd <- merged_commands(seu)
  features <- cmd$scale$features
  rows <- if (length(features)) {
    match(features, rownames(src$counts))
  } else {
    # As Seurat: ScaleData() and RunPCA() fall back to the merged object's
    # variable features.
    variable_rows(src, cmd$variable)
  }
  rows <- rows[!is.na(rows)]

  # Normalise and scale the features in groups, so that the normalised values
  # of only one group are in memory next to the scaled matrix. Each group
  # takes one pass of normalisation over all the cells; at 200,000 deep
  # cells the normalised features take 1.9 GiB. Large scaled matrices go in
  # a file (see scaled_on_disk()).
  features <- rownames(src$counts)[rows]
  n <- merged_ncol(src)
  disk <- if (scaled_on_disk(length(rows), n)) disk_scaled(n)
  if (is.null(disk)) scaled <- matrix(0, length(rows), n, dimnames = list(features, src$cells))
  # Each feature's variance, as PrepDR5() computes it to drop features
  # without any; row by row, so the same on blocks of rows.
  vars <- numeric(length(rows))
  # With whole-number counts, each group normalises only its own rows.
  totals <- if (identical(cmd$normalize$normalization.method, "LogNormalize")) merged_totals(src)
  for (g in feature_groups(src, rows, getOption("doubletrs.group_bytes", 2^30))) {
    norm <- normalise_rows(src, rows[g], cmd$normalize, totals = totals)
    invisible(gc(verbose = FALSE))
    for (b in scale_blocks(norm)) {
      block <- scale_block(norm, b, cmd$scale)
      vars[g[b]] <- feature_variance(block)
      if (is.null(disk)) scaled[g[b], ] <- block else disk_add(disk, block, vars[g[b]] > 0)
      rm(block)
      invisible(gc(verbose = FALSE))
    }
    rm(norm)
    invisible(gc(verbose = FALSE))
  }

  # As PrepDR5(): drop features without variance.
  has_var <- vars > 0
  if (!any(has_var)) stop("None of the requested features have any variance", call. = FALSE)
  if (!is.null(disk)) {
    scaled <- disk_matrix(disk, list(features[has_var], src$cells), vars[has_var])
  } else if (!all(has_var)) {
    scaled <- scaled[has_var, , drop = FALSE]
  }

  # As RunPCA.StdAssay() calls it (approx, seed.use = 42).
  pca <- Seurat::RunPCA(scaled,
    assay = "RNA",
    npcs = length(PCs),
    rev.pca = FALSE,
    weight.by.var = cmd$pca$weight.by.var %||% TRUE,
    verbose = FALSE
  )
  rm(scaled)
  pcs <- SeuratObject::Embeddings(pca)[, PCs, drop = FALSE]
  rm(pca)
  # Collect the scaled matrix now: the neighbour search that follows takes
  # its memory in Rust, which R's collector does not see.
  invisible(gc(verbose = FALSE))
  pcs
}

# The merged object's "vst" variable features, as row indices of the merged
# matrix of `src` in rank order. Before Seurat 5.6, see vst_rows(); from 5.6,
# vst_info() gives them on blocks of genes when it can.
variable_rows <- function(src, command) {
  if (!seurat_5_6()) return(vst_rows(src, command))
  if (vst_info_supported()) {
    info <- vst_info(src, command)
  } else {
    info <- vst_info_whole(merged_block(src), command)
  }
  # As VariableFeatures(): variable features by rank.
  rows <- which(info$variable)
  utils::head(rows[order(info$rank[rows])], command$nfeatures)
}

# The variable feature info FindVariableFeatures.StdAssay() computes for
# "vst" on the whole merged `counts`: its own code, with the arguments
# FindVariableFeatures.Seurat() passes it, its own span and clip, and the
# method it picks for the counts layer.
vst_info_whole <- function(counts, command) {
  # As FindVariableFeatures.StdAssay() for selection.method "vst": the
  # arguments FindVariableFeatures.Seurat() passes it, with its own span and
  # clip, to the method it picks for the counts layer.
  defaults <- formals(seurat_internal("FindVariableFeatures.StdAssay"))
  hvf_function <- if (inherits(counts, "V3Matrix")) {
    seurat_internal("FindVariableFeatures.default")
  } else {
    Seurat::FindVariableFeatures
  }
  info <- hvf_function(
    object = counts,
    method = seurat_internal("VST"),
    nfeatures = command$nfeatures,
    span = eval(defaults$span),
    clip = eval(defaults$clip),
    verbose = FALSE,
    loess.span = command$loess.span,
    clip.max = command$clip.max,
    mean.function = command$mean.function,
    dispersion.function = command$dispersion.function,
    num.bin = command$num.bin,
    binning.method = command$binning.method,
    mean.cutoff = command$mean.cutoff,
    dispersion.cutoff = command$dispersion.cutoff
  )
  info
}

# What vst_info_whole() gives, from blocks of genes of the merged matrix built
# one at a time. This is VST.dgCMatrix() and .FindVariableFeaturesVSTInfo()
# (Seurat 5.6 and later) as FindVariableFeatures.StdAssay() calls them, with
# its own span and clip: Seurat's C++ row statistics treat each gene on its
# own, so calling them on blocks of genes gives exactly the same numbers, and
# the loess fit and ranking are the same R code on the same numbers.
vst_info <- function(src, command, max_nnz = getOption("doubletrs.max_nnz", 2^26)) {
  defaults <- formals(seurat_internal("FindVariableFeatures.StdAssay"))
  span <- eval(defaults$span)
  clip <- eval(defaults$clip)
  nselect <- command$nfeatures
  row_mean_var <- seurat_internal("SparseRowMeanVarLegacy")
  row_var_std <- seurat_internal("SparseRowVarStd")
  row_var_std_rows <- seurat_internal("SparseRowVarStdLegacyRows")
  nthreads <- seurat_internal("getThreads")(verbose = FALSE)

  n_genes <- nrow(src$counts)
  n_cells <- merged_ncol(src)
  blocks <- row_blocks(src, max_nnz)
  mean <- variance <- numeric(n_genes)
  for (b in blocks) {
    m <- merged_block(src, rows = b)
    mv <- row_mean_var(
      x = m@x, i = m@i, p = m@p, rows = nrow(m), cols = ncol(m),
      display_progress = FALSE
    )
    mean[b] <- mv$mean
    variance[b] <- mv$variance
    rm(m, mv)
    invisible(gc(verbose = FALSE))
  }
  hvf.info <- data.frame(mean = mean, variance = variance)
  rownames(hvf.info) <- rownames(src$counts)
  if (is.null(clip) || identical(clip, "auto")) clip <- sqrt(n_cells)
  hvf.info$variance.expected <- 0
  not.const <- hvf.info$variance > 0
  fit <- stats::loess(
    formula = log10(x = variance) ~ log10(x = mean),
    data = hvf.info[not.const, ], span = span
  )
  hvf.info$variance.expected[not.const] <- 10^fit$fitted
  sd <- sqrt(hvf.info$variance.expected)
  standardized <- numeric(n_genes)
  for (b in blocks) {
    m <- merged_block(src, rows = b)
    standardized[b] <- row_var_std(
      x = m@x, i = m@i, p = m@p, mu = mean[b], sd = sd[b],
      rows = nrow(m), cols = ncol(m), vmax = clip, nthreads = nthreads,
      display_progress = FALSE
    )
    rm(m)
    invisible(gc(verbose = FALSE))
  }
  if (!is.null(nselect)) {
    nselect <- min(as.integer(nselect), n_genes)
    candidates <- seurat_internal(".VSTLegacyRankCandidates")(scores = standardized, nselect = nselect)
    if (length(candidates) > 0) {
      m <- merged_block(src, rows = candidates)
      standardized[candidates] <- row_var_std_rows(
        x = m@x, i = m@i, p = m@p, mu = mean[candidates], sd = sd[candidates],
        vmax = clip, rows = nrow(m), cols = ncol(m),
        rows_use = seq_along(candidates) - 1L, nthreads = nthreads,
        display_progress = FALSE
      )
    }
  }
  hvf.info$variance.standardized <- standardized
  hvf.info$variable <- FALSE
  hvf.info$rank <- NA
  vf <- utils::head(order(hvf.info$variance.standardized, decreasing = TRUE), n = nselect)
  hvf.info$variable[vf] <- TRUE
  hvf.info$rank[vf] <- seq_along(vf)
  hvf.info
}

# vst_info() calls these Seurat internals; the selection must also reach
# VST.dgCMatrix() as it does in Seurat 6.0.
vst_info_supported <- function() {
  all(vapply(
    c(
      "FindVariableFeatures.StdAssay", "FindVariableFeatures.default", "VST.dgCMatrix",
      ".FindVariableFeaturesVSTInfo", "SparseRowMeanVarLegacy", "SparseRowVarStd",
      "SparseRowVarStdLegacyRows", ".VSTLegacyRankCandidates", "getThreads"
    ),
    exists, logical(1), envir = asNamespace("Seurat"), inherits = FALSE
  ))
}

# The normalised values of rows `rows` of the merged matrix of `src`, as
# NormalizeData() gives them for the merged object: Seurat's own
# NormalizeData(), on blocks of merged cells built one at a time, keeping
# only those rows.
normalise_rows <- function(src, rows, command, block = NULL, totals = NULL) {
  # The structure of those rows of the merged counts. R treats vectors from
  # Rust as shared and would copy one on its first change, so the normalised
  # values go in a vector of R's own, allocated once the counts' values are
  # collected, which each block then fills in place.
  parts <- merged_parts(src, rows = rows)
  i <- parts$i
  p <- parts$p
  rm(parts)
  invisible(gc(verbose = FALSE))
  x <- numeric(length(i))
  n <- merged_ncol(src)
  # Blocks of cells: all genes of 2,000 cells, or only these rows of 4,000
  # (a few copies of each block exist at a time).
  block <- block %||% if (is.null(totals)) 2000L else 4000L
  for (start in seq.int(1L, n, by = block)) {
    js <- start:min(n, start + block - 1L)
    values <- if (is.null(totals)) {
      # As NormalizeData.StdAssay() calls it on the counts layer.
      part <- Seurat::NormalizeData(merged_block(src, cols = js),
        normalization.method = command$normalization.method,
        scale.factor = command$scale.factor,
        margin = command$margin, verbose = FALSE
      )
      part[rows, , drop = FALSE]@x
    } else {
      normalise_with_rest(merged_block(src, rows = rows, cols = js), totals[js], command)
    }
    from <- p[js[1L]]
    to <- p[js[length(js)] + 1L]
    if (length(values) != to - from) stop("normalised block does not match the counts", call. = FALSE)
    if (to > from) x[(from + 1L):to] <- values
    rm(values)
    invisible(gc(verbose = FALSE, full = FALSE))
  }
  merged_matrix(src, list(i = i, p = p, x = x), rows)
}

# Each merged cell's total count, when the counts are whole numbers (so are
# the doublets' averages, to a half), else NULL. Sums of such numbers are
# exact in any order, as long as they stay well below 2^53.
merged_totals <- function(src) {
  counts <- src$counts
  if (!rs_whole_counts(counts@x)) return(NULL)
  totals <- rs_merged_col_sums(
    counts@i, counts@p, counts@x, nrow(counts), ncol(counts),
    src$cell_a, src$cell_b, as_threads(src$threads)
  )
  if (length(totals) && max(totals) >= 2^50) return(NULL)
  totals
}

# The non-zero values of `counts` (some genes x cells of the merged matrix),
# normalised as NormalizeData() normalises them among all the genes, given
# each cell's total. LogNormalize uses a cell's genes only through its
# total, so the block gets one more row with the rest of each cell's counts:
# its column sums are then the totals, exactly, as the counts are whole
# numbers. Its values are the same as with every gene's row.
normalise_with_rest <- function(counts, totals, command) {
  rest <- totals - Matrix::colSums(counts)
  has_rest <- rest != 0
  nnz <- length(counts@x)
  p <- counts@p + c(0L, cumsum(has_rest))
  # The rest is the last value of its column.
  last <- p[-1L][has_rest]
  is_rest <- logical(nnz + length(last))
  is_rest[last] <- TRUE
  i <- integer(length(is_rest))
  x <- numeric(length(is_rest))
  i[!is_rest] <- counts@i
  x[!is_rest] <- counts@x
  i[is_rest] <- nrow(counts)
  x[is_rest] <- rest[has_rest]
  with_rest <- methods::new("dgCMatrix",
    i = i, p = p, x = x, Dim = c(nrow(counts) + 1L, ncol(counts)),
    Dimnames = list(c(rownames(counts), "doubletrs-rest"), colnames(counts))
  )
  rm(i, x, is_rest)
  part <- Seurat::NormalizeData(with_rest,
    normalization.method = command$normalization.method,
    scale.factor = command$scale.factor,
    margin = command$margin, verbose = FALSE
  )
  part@x[part@i < nrow(counts)]
}

# Seurat's ScaleData() of every row of `norm`, as ScaleData.StdAssay() calls
# it, on blocks of features so only one block's working copies exist at a
# time. ScaleData() keeps a few dense copies of its block, so blocks hold
# about 64 MB (40 features at 200,000 cells): the scaled matrix and `norm`
# are already in memory.
scale_rows <- function(norm, command, block = NULL) {
  scaled <- matrix(0, nrow(norm), ncol(norm), dimnames = dimnames(norm))
  for (b in scale_blocks(norm, block)) {
    scaled[b, ] <- scale_block(norm, b, command)
    invisible(gc(verbose = FALSE))
  }
  scaled
}

# Blocks of rows of `norm` for scale_block().
scale_blocks <- function(norm, block = NULL) {
  block <- block %||% max(10L, min(250L, 2^23 %/% max(1L, ncol(norm))))
  n <- nrow(norm)
  unname(split(seq_len(n), (seq_len(n) - 1L) %/% block))
}

# Rows `b` of `norm` scaled as ScaleData.StdAssay() calls ScaleData().
scale_block <- function(norm, b, command) {
  Seurat::ScaleData(norm[b, , drop = FALSE],
    features = rownames(norm)[b],
    model.use = command$model.use,
    do.scale = command$do.scale,
    do.center = command$do.center,
    scale.max = command$scale.max,
    block.size = command$block.size,
    min.cells.to.block = command$min.cells.to.block, verbose = FALSE
  )
}

# Groups of positions in `rows` whose normalised values (a dgCMatrix of those
# rows of the merged matrix) take about `bytes` each.
feature_groups <- function(src, rows, bytes) {
  counts <- src$counts
  nnz <- rs_merged_row_nnz(
    counts@i, counts@p, counts@x, nrow(counts), ncol(counts),
    src$cell_a, src$cell_b, as_threads(src$threads)
  )[rows]
  size <- 12 * nnz # 4-byte row index and 8-byte value per non-zero
  unname(split(seq_along(rows), (cumsum(size) - size) %/% bytes))
}

# Each feature's variance, as PrepDR5() computes it to drop features without
# any: Seurat's C++ RowVar() from 5.6, apply(var) before.
feature_variance <- function(scaled) {
  if (seurat_5_6()) return(seurat_internal("RowVar")(scaled))
  vapply(seq_len(nrow(scaled)), function(i) stats::var(scaled[i, ]), 0)
}

# vst_rows() needs Seurat 5's C++ row variances.
vst_rows_supported <- function() {
  all(vapply(c("FindVariableFeatures.StdAssay", "SparseRowVar2", "SparseRowVarStd"),
             exists, logical(1), envir = asNamespace("Seurat"), inherits = FALSE))
}

# Seurat's internal function `name`.
seurat_internal <- function(name) get(name, envir = asNamespace("Seurat"), inherits = FALSE)

# The merged object's "vst" variable features in Seurat before 5.6, as row
# indices of the merged matrix of `src` in rank order, without transposing
# all the counts or building the whole merged matrix.
#
# This is Seurat's VST.dgCMatrix(), as FindVariableFeatures.StdAssay() calls
# it: the span and clip that reach it are StdAssay's own `span` and `clip`
# (it takes the recorded loess.span and clip.max in `...` and ignores
# them). Seurat's C++ row variances treat each gene on its own, so running
# them on blocks of genes gives exactly the same numbers. They are Seurat's
# own compiled functions, not a copy, so the floating point matches on every
# platform.
vst_rows <- function(src, command, max_nnz = getOption("doubletrs.max_nnz", 2^26)) {
  defaults <- formals(seurat_internal("FindVariableFeatures.StdAssay"))
  span <- eval(defaults$span)
  clip <- eval(defaults$clip)
  nselect <- command$nfeatures

  row_var <- seurat_internal("SparseRowVar2")
  row_var_std <- seurat_internal("SparseRowVarStd")
  n_genes <- nrow(src$counts)
  blocks <- row_blocks(src, max_nnz)
  mean <- variance <- numeric(n_genes)
  for (b in blocks) {
    m <- merged_block(src, rows = b)
    mean[b] <- Matrix::rowMeans(m)
    variance[b] <- row_var(m, mean[b], FALSE)
    rm(m)
    invisible(gc(verbose = FALSE))
  }
  expected <- numeric(n_genes)
  not_const <- variance > 0
  info <- data.frame(mean = mean, variance = variance)
  fit <- stats::loess(log10(variance) ~ log10(mean), data = info[not_const, , drop = TRUE], span = span)
  expected[not_const] <- 10^fit$fitted
  sd <- sqrt(expected)
  vmax <- clip %||% sqrt(merged_ncol(src))
  standardized <- numeric(n_genes)
  for (b in blocks) {
    standardized[b] <- row_var_std(merged_block(src, rows = b), mean[b], sd[b], vmax, FALSE)
    invisible(gc(verbose = FALSE))
  }
  utils::head(order(standardized, decreasing = TRUE), nselect)
}

find_variable_features <- function(m, command) {
  Seurat::FindVariableFeatures(m,
    selection.method = command$selection.method,
    loess.span = command$loess.span,
    clip.max = command$clip.max,
    mean.function = command$mean.function,
    dispersion.function = command$dispersion.function,
    num.bin = command$num.bin,
    binning.method = command$binning.method,
    nfeatures = command$nfeatures,
    mean.cutoff = command$mean.cutoff,
    dispersion.cutoff = command$dispersion.cutoff, verbose = FALSE
  )
}

# DoubletFinder's merged preprocessing, run through Seurat as DoubletFinder
# runs it.
merged_pcs_seurat <- function(seu, src, PCs, sct) {
  cmd <- seu@commands
  m <- SeuratObject::CreateSeuratObject(counts = merged_block(src))
  if (sct) {
    m <- Seurat::SCTransform(m, verbose = FALSE)
    m <- Seurat::RunPCA(m, npcs = length(PCs), verbose = FALSE)
  } else {
    m <- Seurat::NormalizeData(m,
      normalization.method = cmd$NormalizeData.RNA@params$normalization.method,
      scale.factor = cmd$NormalizeData.RNA@params$scale.factor,
      margin = cmd$NormalizeData.RNA@params$margin, verbose = FALSE
    )
    m <- find_variable_features(m, cmd$FindVariableFeatures.RNA)
    m <- Seurat::ScaleData(m,
      features = cmd$ScaleData.RNA$features,
      model.use = cmd$ScaleData.RNA$model.use,
      do.scale = cmd$ScaleData.RNA$do.scale,
      do.center = cmd$ScaleData.RNA$do.center,
      scale.max = cmd$ScaleData.RNA$scale.max,
      block.size = cmd$ScaleData.RNA$block.size,
      min.cells.to.block = cmd$ScaleData.RNA$min.cells.to.block, verbose = FALSE
    )
    m <- Seurat::RunPCA(m,
      features = cmd$ScaleData.RNA$features,
      npcs = length(PCs),
      rev.pca = cmd$RunPCA.RNA$rev.pca,
      weight.by.var = cmd$RunPCA.RNA$weight.by.var, verbose = FALSE
    )
  }
  SeuratObject::Embeddings(m, "pca")[, PCs, drop = FALSE]
}

top_calls <- function(pann, nExp) {
  if (nExp > length(pann)) {
    stop(sprintf("`nExp` (%d) is larger than the number of cells (%d).", nExp, length(pann)),
         call. = FALSE)
  }
  calls <- rep("Singlet", length(pann))
  calls[order(pann, decreasing = TRUE)[seq_len(nExp)]] <- "Doublet"
  calls
}

# Bimodality coefficient, with DoubletFinder's sample skewness and kurtosis
# written exactly as DoubletFinder writes them, so results match to the bit.
bimodality_coefficient <- function(x) {
  n <- length(x)
  S <- (1 / n) * sum((x - mean(x))^3) / (((1 / n) * sum((x - mean(x))^2))^1.5)
  G <- S * (sqrt(n * (n - 1))) / (n - 2)
  K <- (1 / n) * sum((x - mean(x))^4) / (((1 / n) * sum((x - mean(x))^2))^2) - 3
  K <- ((n - 1) * ((n + 1) * K - 3 * (n - 1)) / ((n - 2) * (n - 3))) + 3
  ((G^2) + 1) / (K + ((3 * ((n - 1)^2)) / ((n - 2) * (n - 3))))
}

# Area under the ROC curve: probability a positive scores above a negative,
# counting ties as half.
auc <- function(score, positive) {
  r <- rank(score)
  n_pos <- sum(positive)
  n_neg <- sum(!positive)
  (sum(r[positive]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)
}
