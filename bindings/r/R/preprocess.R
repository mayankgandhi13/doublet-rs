#' Seurat's standard preprocessing, with much less memory
#'
#' Builds the Seurat object that
#' ```
#' seu <- CreateSeuratObject(counts, project = project)
#' seu <- NormalizeData(seu, verbose = verbose)
#' seu <- FindVariableFeatures(seu, nfeatures = nfeatures, verbose = verbose)
#' seu <- ScaleData(seu, verbose = verbose)
#' seu <- RunPCA(seu, npcs = npcs, verbose = verbose)
#' ```
#' gives: the same layers, cell and feature metadata, variable features, PCA
#' and recorded command parameters (which [doubletFinder()] reads), using far
#' less memory. Seurat's own steps copy the whole counts matrix more than
#' once (`CreateSeuratObject()` peaks near 3.7 times the counts) and the
#' scaled data twice; here each step calls the same Seurat functions on
#' blocks of genes or cells and stores their results without copies.
#'
#' The memory-saving path needs Seurat 5.6 to 6.x and Seurat v5 assays. With
#' other versions this runs the five Seurat calls above.
#'
#' @section Large data:
#' On the memory-saving path, the normalised `data` layer has a value for every non-zero count (8
#' bytes each: 5 GiB for 300,000 brain cells). When it would take more
#' than 4 GiB, the values are computed in blocks of cells, written to a
#' temporary file and mapped into memory, as the scaled matrix is in
#' [doubletFinder()] (see "Large data" there). The layer is an ordinary
#' `dgCMatrix` with identical values, but the operating system keeps only
#' the pages in use and can drop them whenever memory is short. The file
#' stays until R collects the object; `saveRDS()` writes the values as
#' usual, so a saved object does not need it, and changing the values
#' makes an ordinary copy in memory. Options:
#' * `doubletrs.data_on_disk`: `TRUE` or `FALSE` to always or never use a
#'   file;
#' * `doubletrs.data_disk_bytes`: the size above which a file is used
#'   (default `2^32`, 4 GiB);
#' * `doubletrs.tmpdir`: the directory for the file (default [tempdir()]).
#'
#' On Linux, counts whose values and row indices take more than 8 GiB (about
#' 310,000 cells at that depth) are moved to a temporary file where they
#' are: the vectors stay the same R objects at the same place in memory,
#' with the same values, so nothing is copied, but the operating system can
#' drop their pages whenever memory is short and read them back when they
#' are used. This applies to the `counts` you pass in too (they are the same
#' vectors). The file's space (12 bytes per non-zero count) is freed when R
#' frees the counts. Options `doubletrs.counts_on_disk` (`TRUE` or `FALSE`)
#' and `doubletrs.counts_disk_bytes` (default `2^33`).
#'
#'
#' @param counts A genes x cells count matrix (a `dgCMatrix` is used as is).
#' @param project Project name, as in `CreateSeuratObject()`.
#' @param nfeatures Number of variable features (`"vst"`), as in
#'   `FindVariableFeatures()`.
#' @param npcs Number of principal components, as in `RunPCA()`.
#' @param keep.scale.data If `FALSE`, the `scale.data` layer is dropped once
#'   the PCA is done. It is the size of a dense matrix of the variable
#'   features (3 GiB at 200,000 cells); [doubletFinder()] does not use it.
#'   A large scaled matrix is then also kept in a temporary file for the
#'   PCA rather than in memory, with identical results (see "Large data" in
#'   [doubletFinder()]).
#' @param verbose Passed to the Seurat functions.
#' @param threads Number of threads for the Rust core.
#' @return A Seurat object.
#' @examplesIf requireNamespace("Seurat", quietly = TRUE)
#' counts <- SeuratObject::LayerData(SeuratObject::pbmc_small, layer = "counts")
#' seu <- lean_preprocess(counts, npcs = 10)
#' seu
#' @export
lean_preprocess <- function(counts, project = "SeuratProject", nfeatures = 2000,
                            npcs = 50, keep.scale.data = TRUE, verbose = FALSE,
                            threads = doubletrs_threads()) {
  if (!requireNamespace("Seurat", quietly = TRUE)) {
    stop("lean_preprocess() needs the Seurat package.", call. = FALSE)
  }
  counts <- as_dgc(counts)
  # The steps are called by these names, so the commands are logged under
  # Seurat's names.
  NormalizeData <- Seurat::NormalizeData
  if (lean_preprocess_supported()) {
    # Large counts are moved to a file in place (the caller's copy too, with
    # the same values), so the operating system can drop their pages while
    # the steps below need memory; see page_out().
    if (counts_on_disk(length(counts@x))) {
      page_out(counts@x)
      page_out(counts@i)
    }
    # ScaleData() hands its scaled matrix to RunPCA() here rather than
    # through the object; see lean_scale_data().
    state <- new.env(parent = emptyenv())
    # The scaled data can go in a file only when it is not kept.
    state$disk_ok <- !isTRUE(keep.scale.data)
    NormalizeData <- seurat_step("NormalizeData", lean_normalize(state))
    FindVariableFeatures <- seurat_step("FindVariableFeatures", lean_variable_features(threads))
    ScaleData <- seurat_step("ScaleData", lean_scale_data(threads, state))
    RunPCA <- seurat_step("RunPCA", lean_pca(state, keep.scale.data))
    seu <- lean_create(counts, project, threads)
  } else {
    FindVariableFeatures <- Seurat::FindVariableFeatures
    ScaleData <- Seurat::ScaleData
    RunPCA <- Seurat::RunPCA
    seu <- SeuratObject::CreateSeuratObject(counts, project = project)
  }
  rm(counts)
  invisible(gc(verbose = FALSE))
  seu <- NormalizeData(seu, verbose = verbose)
  invisible(gc(verbose = FALSE))
  seu <- FindVariableFeatures(seu, nfeatures = nfeatures, verbose = verbose)
  invisible(gc(verbose = FALSE))
  seu <- ScaleData(seu, verbose = verbose)
  invisible(gc(verbose = FALSE))
  seu <- RunPCA(seu, npcs = npcs, verbose = verbose)
  if (!isTRUE(keep.scale.data) && "scale.data" %in% SeuratObject::Layers(seu[["RNA"]])) {
    SeuratObject::LayerData(seu[["RNA"]], layer = "scale.data") <- NULL
    invisible(gc(verbose = FALSE))
  }
  seu
}

# The memory-saving path reproduces Seurat 5.6 to 6.x's steps on v5 assays.
lean_preprocess_supported <- function() {
  lean_seurat_version() && seurat_5_6() && vst_info_supported() &&
    identical(getOption("Seurat.object.assay.version", "v5"), "v5") &&
    exists("RowVar", envir = asNamespace("Seurat"), inherits = FALSE)
}

# A function with the formals of Seurat's method `<name>.Seurat` that runs
# `impl(object, args)`, `args` being its own frame, and then logs the command
# as that method does: LogSeuratCommand() names the command after the call
# and records the values of the caller's formals, so it records the same
# parameters. Defaults are evaluated in Seurat's namespace, as the method's.
seurat_step <- function(name, impl) {
  method <- seurat_internal(paste0(name, ".Seurat"))
  env <- new.env(parent = environment(method))
  env$.impl <- impl
  step <- function() NULL
  formals(step) <- formals(method)
  body(step) <- quote({
    # As each of these methods does before logging, so the command is
    # recorded with (and named after) the assay.
    assay <- assay[1L] %||% SeuratObject::DefaultAssay(object = object)
    object <- .impl(object, environment())
    SeuratObject::LogSeuratCommand(object = object)
  })
  environment(step) <- env
  step
}

# NormalizeData.Seurat(): NormalizeData.StdAssay() on the counts layer. A
# large normalised layer keeps its values in a file (see data_on_disk()):
# NormalizeData() normalises each cell by its own total, so it runs on blocks
# of cells and each block's values are appended to the file. The layer then
# shares the counts' indices, as NormalizeData() leaves them, and is stored
# as NormalizeData.StdAssay() stores it.
lean_normalize <- function(state, max_nnz = 2^24) {
  function(object, args) {
    assay <- args$assay
    a <- methods::slot(object, "assays")[[assay]]
    counts <- a@layers[["counts"]]
    disk <- identical(SeuratObject::Layers(a, search = "counts"), "counts") &&
      inherits(counts, "dgCMatrix") && data_on_disk(length(counts@x))
    state$data_on_disk <- disk
    if (!disk) {
      methods::slot(object, "assays")[[assay]] <- Seurat::NormalizeData(
        object = a, normalization.method = args$normalization.method,
        scale.factor = args$scale.factor, verbose = args$verbose, margin = args$margin
      )
      return(object)
    }
    if (isTRUE(args$verbose)) message("Normalizing layer: counts")
    nnz <- diff(counts@p)
    blocks <- unname(split(seq_along(nnz), (cumsum(nnz) - nnz) %/% max_nnz))
    x <- disk_vector(blocks, function(js) {
      Seurat::NormalizeData(counts[, js, drop = FALSE],
        normalization.method = args$normalization.method,
        scale.factor = args$scale.factor, margin = args$margin, verbose = FALSE
      )@x
    })
    if (length(x) != length(counts@x)) stop("normalised values do not match the counts", call. = FALSE)
    a@layers[["data"]] <- methods::new("dgCMatrix",
      i = counts@i, p = counts@p, x = x, Dim = counts@Dim, Dimnames = counts@Dimnames
    )
    a@cells[["data"]] <- a@cells[["counts"]]
    a@features[["data"]] <- a@features[["counts"]]
    methods::slot(object, "assays")[[assay]] <- a
    object
  }
}

# CreateSeuratObject(counts, project = project) without copying the counts.
# Seurat copies them to store them (LayerData<- subsets every layer it
# stores) and again to count genes per cell (CalcN() takes LayerData(),
# then `counts > 0`). So create the object from an all-zero matrix with the
# same names, which takes the same steps (feature renaming included), store
# the counts in its place, and count as CalcN() does: colSums() of the
# counts, and the positive values of each column counted in Rust (even
# blocks of `counts > 0` left about half the counts' size of garbage).
lean_create <- function(counts, project, threads) {
  empty <- methods::new("dgCMatrix",
    i = integer(0), p = integer(ncol(counts) + 1L), x = numeric(0),
    Dim = dim(counts), Dimnames = dimnames(counts)
  )
  seu <- SeuratObject::CreateSeuratObject(counts = empty, project = project)
  rm(empty)
  assay <- methods::slot(seu, "assays")[["RNA"]]
  stored <- methods::slot(assay, "layers")[["counts"]]
  counts@Dimnames <- stored@Dimnames
  rm(stored)
  methods::slot(assay, "layers")[["counts"]] <- counts
  methods::slot(seu, "assays")[["RNA"]] <- assay
  rm(assay)

  calcn <- getOption("Seurat.object.assay.calcn", default = TRUE) %||% TRUE
  if (isTRUE(calcn)) {
    # As .CalcN.default(): colSums() of the counts and of `counts > 0`.
    n_feature <- rs_col_positive(counts@p, counts@x)
    names(n_feature) <- colnames(counts)
    ncalc <- list(nCount = Matrix::colSums(counts), nFeature = n_feature)
    names(ncalc) <- paste(names(ncalc), "RNA", sep = "_")
    seu[[]] <- ncalc
  }
  seu
}

# FindVariableFeatures.Seurat() for "vst": FindVariableFeatures.StdAssay()'s
# variable feature info from vst_info() on blocks of genes (Seurat's own row
# statistics, identical to running them on all the counts), stored by
# StdAssay's own code.
lean_variable_features <- function(threads) {
  function(object, args) {
    if (!identical(args$selection.method, "vst")) {
      stop("lean_preprocess() selects variable features with \"vst\"", call. = FALSE)
    }
    assay <- args$assay[1L] %||% SeuratObject::DefaultAssay(object = object)
    a <- object[[assay]]
    counts <- methods::slot(a, "layers")[["counts"]]
    hvf.info <- vst_info(as_source(counts, threads), list(nfeatures = args$nfeatures))
    rm(counts)
    key <- "vst"
    colnames(hvf.info) <- paste("vf", key, "counts", colnames(hvf.info), sep = "_")
    rownames(hvf.info) <- SeuratObject::Features(x = a, layer = "counts")
    a[["var.features"]] <- NULL
    a[["var.features.rank"]] <- NULL
    a[[names(hvf.info)]] <- NULL
    a[[names(hvf.info)]] <- hvf.info
    SeuratObject::VariableFeatures(a) <- SeuratObject::VariableFeatures(a, nfeatures = args$nfeatures, method = key)
    set_assay(object, assay) <- a
    object
  }
}

# ScaleData.Seurat() of the variable features: ScaleData() on blocks of them,
# stored without the copies LayerData<- makes.
#
# Seurat stores layers without dimnames (the assay keeps the names), but
# RunPCA() needs them on the matrix it is given, and naming a matrix that the
# object also holds would copy it. So this stores an empty layer of the same
# shape (setting the assay's maps as Seurat does) and leaves the named scaled
# matrix in `state`; lean_pca() runs the PCA on it, then removes its names in
# place and stores it.
lean_scale_data <- function(threads, state) {
  function(object, args) {
    if (length(args$vars.to.regress) || length(args$split.by) || isTRUE(args$use.umi)) {
      stop("lean_preprocess() scales without regression", call. = FALSE)
    }
    assay <- args$assay[1L] %||% SeuratObject::DefaultAssay(object = object)
    a <- object[[assay]]
    features <- args$features %||% SeuratObject::VariableFeatures(object = a)
    if (!length(features)) features <- SeuratObject::Features(x = a, layer = "data")
    # ScaleData() of data[features, ], as LayerData(features = features)
    # gives it, in groups of features so that only one group of those
    # sparse rows is in memory next to the dense scaled matrix.
    # When the scaled data is not kept, a large scaled matrix goes in a file
    # that RunPCA() reads (see scaled_on_disk()), holding only the features
    # with variance, as PrepDR5() passes them on.
    src <- as_source(methods::slot(a, "layers")[["data"]], threads)
    rows <- match(features, SeuratObject::Features(x = a, layer = "data"))
    cells <- SeuratObject::Cells(x = a, layer = "data")
    disk <- if (isTRUE(state$disk_ok) && scaled_on_disk(length(features), length(cells))) {
      disk_scaled(length(cells))
    }
    if (is.null(disk)) scaled <- matrix(0, length(features), length(cells), dimnames = list(features, cells))
    vars <- numeric(length(features))
    # Each group is one pass over the normalised values: larger groups when
    # they are in a file, as then the memory is free.
    group_bytes <- getOption("doubletrs.group_bytes", if (isTRUE(state$data_on_disk)) 2^30 else 2^28)
    for (g in feature_groups(src, rows, group_bytes)) {
      norm <- merged_block(src, rows = rows[g])
      norm@Dimnames <- list(features[g], cells)
      for (b in scale_blocks(norm)) {
        block <- scale_block(norm, b, args)
        if (is.null(disk)) {
          scaled[g[b], ] <- block
        } else {
          vars[g[b]] <- seurat_internal("RowVar")(block)
          disk_add(disk, block, vars[g[b]] > 0)
        }
        rm(block)
        invisible(gc(verbose = FALSE))
      }
      rm(norm)
      invisible(gc(verbose = FALSE))
    }
    rm(src)
    if (!is.null(disk)) {
      keep <- vars > 0
      if (!any(keep)) stop("None of the requested features have any variance", call. = FALSE)
      scaled <- disk_matrix(disk, list(features[keep], cells), vars[keep])
      state$scaled_features <- features
    }
    empty <- methods::new("dgCMatrix",
      i = integer(0), p = integer(length(cells) + 1L), x = numeric(0),
      Dim = c(length(features), length(cells)), Dimnames = list(features, cells)
    )
    SeuratObject::LayerData(a, layer = "scale.data", features = features) <- empty
    state$assay <- assay
    state$scaled <- scaled
    rm(scaled)
    set_assay(object, assay) <- a
    object
  }
}

# object[[assay]] <- value without the copy of the whole assay that
# `[[<-` makes (6.5 GiB at 150,000 deep cells): store it as
# NormalizeData.Seurat() does, dropping the assay's `calcN` flag as `[[<-`
# does (the resulting objects are identical).
`set_assay<-` <- function(object, assay, value) {
  value@misc$calcN <- NULL
  methods::slot(object, "assays")[[assay]] <- value
  object
}

# RunPCA.Seurat(): RunPCA.StdAssay() on the scaled data as PrepDR5()
# prepares it (without copying it when it holds exactly the features with
# variance, in order), then the scaled data stored as ScaleData() stores it,
# or dropped.
lean_pca <- function(state, keep.scale.data) {
  function(object, args) {
    assay <- args$assay %||% SeuratObject::DefaultAssay(object = object)
    if (!identical(assay, state$assay) || is.null(state$scaled)) {
      stop("lean_preprocess() runs RunPCA() right after ScaleData()", call. = FALSE)
    }
    scaled <- state$scaled
    rm("scaled", envir = state)
    a <- object[[assay]]
    features <- args$features %||% SeuratObject::VariableFeatures(object = a)
    if (!is.null(state$scaled_features)) {
      # The scaled data is in a file, holding the features with variance.
      if (!identical(features, state$scaled_features)) {
        stop("lean_preprocess() runs RunPCA() on the features it scaled", call. = FALSE)
      }
      features <- rownames(scaled)
      rm("scaled_features", envir = state)
    }
    features <- features[features %in% rownames(scaled)]
    # Row variances as PrepDR5() computes them: already known for a scaled
    # matrix in a file (computed on its blocks; it holds the rows in order).
    vars <- attr(scaled, "feature.var") %||%
      seurat_internal("RowVar")(if (identical(rownames(scaled), features)) scaled else scaled[features, , drop = FALSE])
    keep <- vars > 0
    if (!any(keep)) stop("None of the requested features have any variance", call. = FALSE)
    data.use <- if (identical(rownames(scaled), features[keep])) scaled else scaled[features[keep], , drop = FALSE]
    pca <- Seurat::RunPCA(
      object = data.use, assay = assay, npcs = args$npcs, rev.pca = args$rev.pca,
      weight.by.var = args$weight.by.var, verbose = args$verbose,
      ndims.print = args$ndims.print, nfeatures.print = args$nfeatures.print,
      reduction.key = args$reduction.key, seed.use = args$seed.use
    )
    rm(data.use)
    if (isTRUE(keep.scale.data)) {
      # As LayerData<- stores it: rows in the assay's feature order (PCA
      # takes them in variable feature order, so this reorders a copy, at a
      # point where the PCA's memory is free again) and no dimnames.
      ord <- order(match(rownames(scaled), SeuratObject::Features(x = a, layer = "scale.data")))
      if (!identical(ord, seq_along(ord))) scaled <- scaled[ord, , drop = FALSE]
      dimnames(scaled) <- NULL
      methods::slot(a, "layers")[["scale.data"]] <- scaled
    } else {
      SeuratObject::LayerData(a, layer = "scale.data") <- NULL
    }
    rm(scaled)
    set_assay(object, assay) <- a
    object[[args$reduction.name]] <- pca
    object
  }
}
