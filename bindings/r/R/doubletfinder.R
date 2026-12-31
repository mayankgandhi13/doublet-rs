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
  pcs <- merged_pcs(seu, merged_box(data, n_doublets, threads), PCs, sct)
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
    pcs <- merged_pcs(seu, merged_box(data, n_doublets, threads), PCs, sct)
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

# Real cells followed by `n_doublets` artificial doublets, drawn with the
# same R random number calls as DoubletFinder.
with_doublets <- function(data, n_doublets, threads) {
  data <- as_dgc(data)
  cell_a <- sample.int(ncol(data), n_doublets, replace = TRUE)
  cell_b <- sample.int(ncol(data), n_doublets, replace = TRUE)
  # cbind(data, build_doublets(...)), written by the core into one set of
  # slots: the doublets never exist apart from the merged matrix.
  out <- rs_with_doublets(
    data@i, data@p, data@x, nrow(data), ncol(data),
    as.integer(cell_a), as.integer(cell_b), as_threads(threads)
  )
  cells <- colnames(data) %||% rep("", ncol(data))
  methods::new("dgCMatrix",
    i = out$i, p = out$p, x = out$x,
    Dim = c(nrow(data), ncol(data) + as.integer(n_doublets)),
    Dimnames = list(rownames(data), c(cells, paste0("X", seq_len(n_doublets))))
  )
}

# The merged counts of with_doublets() in a box, as `box$counts`.
#
# merged_pcs() takes this box rather than the matrix, so it can free the
# matrix midway by removing it from the box: R keeps a function argument's
# value alive until the call returns.
merged_box <- function(data, n_doublets, threads) {
  box <- new.env(parent = emptyenv())
  box$counts <- with_doublets(data, n_doublets, threads)
  # The doublets and their copies are garbage now; R would keep them (2 GiB
  # at 100,000 cells) until well into the preprocessing.
  invisible(gc(verbose = FALSE))
  box
}

# Preprocesses the merged real + artificial counts in `box` (from
# merged_box()) with the parameters used on `seu`, as DoubletFinder does, and
# returns cells x PCs. Takes the lean path (merged_pcs_lean()) whenever it
# gives the same result as Seurat's, which covers the standard LogNormalize /
# vst / ScaleData / RunPCA workflow; options(doubletrs.lean = FALSE) forces
# the full Seurat path.
merged_pcs <- function(seu, box, PCs, sct) {
  if (!sct && isTRUE(getOption("doubletrs.lean", TRUE)) && lean_supported(seu, box$counts)) {
    return(merged_pcs_lean(seu, box, PCs))
  }
  merged_pcs_seurat(seu, box, PCs, sct)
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
merged_pcs_lean <- function(seu, box, PCs) {
  cmd <- merged_commands(seu)
  counts <- box$counts
  rm("counts", envir = box)

  features <- cmd$scale$features
  rows <- if (length(features)) {
    match(features, rownames(counts))
  } else {
    # As Seurat: ScaleData() and RunPCA() fall back to the merged object's
    # variable features.
    variable_rows(counts, cmd$variable)
  }
  rows <- rows[!is.na(rows)]

  norm <- normalise_rows(counts, rows, cmd$normalize)
  rm(counts)
  invisible(gc(verbose = FALSE))
  scaled <- scale_rows(norm, cmd$scale)
  rm(norm)
  invisible(gc(verbose = FALSE))

  # As PrepDR5(): drop features without variance.
  has_var <- feature_variance(scaled) > 0
  if (!any(has_var)) stop("None of the requested features have any variance", call. = FALSE)
  if (!all(has_var)) scaled <- scaled[has_var, , drop = FALSE]

  # As RunPCA.StdAssay() calls it (approx, seed.use = 42).
  pca <- Seurat::RunPCA(scaled,
    assay = "RNA",
    npcs = length(PCs),
    rev.pca = FALSE,
    weight.by.var = cmd$pca$weight.by.var %||% TRUE,
    verbose = FALSE
  )
  rm(scaled)
  SeuratObject::Embeddings(pca)[, PCs, drop = FALSE]
}

# The merged object's "vst" variable features, as row indices of `counts` in
# rank order. Seurat 5.6 and later compute them straight from the sparse
# counts, so call FindVariableFeatures.StdAssay()'s code on them; earlier
# versions transpose all the counts, so use vst_rows().
variable_rows <- function(counts, command) {
  if (!seurat_5_6()) return(vst_rows(counts, command))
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
  # As VariableFeatures(): variable features by rank.
  rows <- which(info$variable)
  utils::head(rows[order(info$rank[rows])], command$nfeatures)
}

# The normalised values of rows `rows` of `counts`, as NormalizeData() gives
# them for the merged object: Seurat's own NormalizeData(), on blocks of
# cells, keeping only those rows.
normalise_rows <- function(counts, rows, command, block = 2000L) {
  norm <- counts[rows, , drop = FALSE]
  p <- norm@p
  # Take the values out of the matrix so `x` is their only reference and
  # each block overwrites them in place, with no second vector of this size.
  x <- norm@x
  norm@x <- numeric(0)
  n <- ncol(counts)
  for (start in seq.int(1L, n, by = block)) {
    js <- start:min(n, start + block - 1L)
    # As NormalizeData.StdAssay() calls it on the counts layer.
    part <- Seurat::NormalizeData(counts[, js, drop = FALSE],
      normalization.method = command$normalization.method,
      scale.factor = command$scale.factor,
      margin = command$margin, verbose = FALSE
    )
    part <- part[rows, , drop = FALSE]
    from <- p[js[1L]]
    to <- p[js[length(js)] + 1L]
    if (length(part@x) != to - from) stop("normalised block does not match the counts", call. = FALSE)
    if (to > from) x[(from + 1L):to] <- part@x
    rm(part)
    invisible(gc(verbose = FALSE, full = FALSE))
  }
  norm@x <- x
  norm
}

# Seurat's ScaleData() of every row of `norm`, as ScaleData.StdAssay() calls
# it, on blocks of features so only one block's working copies exist at a
# time.
scale_rows <- function(norm, command, block = 250L) {
  features <- rownames(norm)
  scaled <- matrix(0, nrow(norm), ncol(norm), dimnames = list(features, colnames(norm)))
  for (start in seq.int(1L, length(features), by = block)) {
    b <- start:min(length(features), start + block - 1L)
    scaled[b, ] <- Seurat::ScaleData(norm[b, , drop = FALSE],
      features = features[b],
      model.use = command$model.use,
      do.scale = command$do.scale,
      do.center = command$do.center,
      scale.max = command$scale.max,
      block.size = command$block.size,
      min.cells.to.block = command$min.cells.to.block, verbose = FALSE
    )
    invisible(gc(verbose = FALSE, full = FALSE))
  }
  scaled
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
# indices of `counts` in rank order, without transposing all the counts.
#
# This is Seurat's VST.dgCMatrix(), as FindVariableFeatures.StdAssay() calls
# it: the span and clip that reach it are StdAssay's own `span` and `clip`
# (it takes the recorded loess.span and clip.max in `...` and ignores
# them). Seurat's C++ row variances treat each gene on its own, so running
# them on blocks of genes gives exactly the same numbers. They are Seurat's
# own compiled functions, not a copy, so the floating point matches on every
# platform.
vst_rows <- function(counts, command, block = 1000L) {
  defaults <- formals(seurat_internal("FindVariableFeatures.StdAssay"))
  span <- eval(defaults$span)
  clip <- eval(defaults$clip)
  nselect <- command$nfeatures

  row_var <- seurat_internal("SparseRowVar2")
  row_var_std <- seurat_internal("SparseRowVarStd")
  n_genes <- nrow(counts)
  mean <- Matrix::rowMeans(counts)
  blocks <- split(seq_len(n_genes), ceiling(seq_len(n_genes) / block))
  variance <- numeric(n_genes)
  for (b in blocks) {
    variance[b] <- row_var(counts[b, , drop = FALSE], mean[b], FALSE)
  }
  expected <- numeric(n_genes)
  not_const <- variance > 0
  info <- data.frame(mean = mean, variance = variance)
  fit <- stats::loess(log10(variance) ~ log10(mean), data = info[not_const, , drop = TRUE], span = span)
  expected[not_const] <- 10^fit$fitted
  sd <- sqrt(expected)
  vmax <- clip %||% sqrt(ncol(counts))
  standardized <- numeric(n_genes)
  for (b in blocks) {
    standardized[b] <- row_var_std(counts[b, , drop = FALSE], mean[b], sd[b], vmax, FALSE)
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
merged_pcs_seurat <- function(seu, box, PCs, sct) {
  cmd <- seu@commands
  m <- SeuratObject::CreateSeuratObject(counts = box$counts)
  rm("counts", envir = box)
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
