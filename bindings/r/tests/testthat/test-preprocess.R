skip_if_not_installed("Seurat")
skip_if_not_installed("SeuratObject")

counts <- SeuratObject::LayerData(SeuratObject::pbmc_small, layer = "counts")

# Seurat's standard steps, called by the names Seurat logs them under.
standard <- function(counts, nfeatures, npcs) {
  NormalizeData <- Seurat::NormalizeData
  FindVariableFeatures <- Seurat::FindVariableFeatures
  ScaleData <- Seurat::ScaleData
  RunPCA <- Seurat::RunPCA
  seu <- SeuratObject::CreateSeuratObject(counts, project = "SeuratProject")
  seu <- NormalizeData(seu, verbose = FALSE)
  seu <- FindVariableFeatures(seu, nfeatures = nfeatures, verbose = FALSE)
  seu <- ScaleData(seu, verbose = FALSE)
  RunPCA(seu, npcs = npcs, verbose = FALSE)
}

expect_same_object <- function(lean, std) {
  expect_identical(lean[["RNA"]], std[["RNA"]])
  expect_identical(lean[[]], std[[]])
  expect_identical(SeuratObject::Idents(lean), SeuratObject::Idents(std))
  expect_identical(lean[["pca"]], std[["pca"]])
  expect_identical(names(lean@commands), names(std@commands))
  for (n in names(std@commands)) {
    expect_identical(lean@commands[[n]]@params, std@commands[[n]]@params)
    expect_identical(lean@commands[[n]]@assay.used, std@commands[[n]]@assay.used)
  }
}

test_that("lean_preprocess() gives Seurat's standard preprocessing exactly", {
  # Small blocks of genes, so blocking is exercised, and small groups of
  # features to scale.
  old <- options(doubletrs.max_nnz = 500, doubletrs.group_bytes = 3000)
  on.exit(options(old))
  for (nfeatures in c(100, 2000)) {
    std <- suppressWarnings(standard(counts, nfeatures, 10))
    # The normalised values in memory, and in a file.
    for (disk in c(FALSE, TRUE)) {
      opts <- options(doubletrs.data_on_disk = disk, doubletrs.counts_on_disk = disk)
      lean <- suppressWarnings(lean_preprocess(counts, nfeatures = nfeatures, npcs = 10, threads = 2L))
      options(opts)
      expect_same_object(lean, std)
    }
  }
})

test_that("a normalised layer kept in a file is normalised in blocks of cells", {
  skip_if_not(doubletrs:::lean_preprocess_supported(), "this Seurat version runs Seurat's steps")
  std <- suppressWarnings(standard(counts, 100, 10))
  old <- options(doubletrs.data_on_disk = TRUE)
  on.exit(options(old))
  state <- new.env()
  seu <- SeuratObject::CreateSeuratObject(counts)
  # Blocks of a few cells each.
  NormalizeData <- doubletrs:::seurat_step("NormalizeData", doubletrs:::lean_normalize(state, max_nnz = 300))
  seu <- NormalizeData(seu, verbose = FALSE)
  expect_true(state$data_on_disk)
  expect_identical(seu[["RNA"]]$data, std[["RNA"]]$data)
  expect_identical(seu@commands$NormalizeData.RNA@params, std@commands$NormalizeData.RNA@params)
  # Saved and read back, the layer is an ordinary one.
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file), add = TRUE)
  saveRDS(seu, file)
  expect_identical(readRDS(file)[["RNA"]]$data, std[["RNA"]]$data)
})

test_that("lean_preprocess() can drop the scaled data", {
  std <- suppressWarnings(standard(counts, 100, 10))
  SeuratObject::LayerData(std[["RNA"]], layer = "scale.data") <- NULL
  # The scaled data in memory, and in a file for the PCA.
  for (disk in c(FALSE, TRUE)) {
    old <- options(doubletrs.scaled_on_disk = disk, doubletrs.group_bytes = 3000)
    lean <- suppressWarnings(lean_preprocess(counts, nfeatures = 100, npcs = 10, keep.scale.data = FALSE))
    options(old)
    expect_same_object(lean, std)
    expect_false("scale.data" %in% SeuratObject::Layers(lean))
  }
})

test_that("doubletFinder() gives the same result on a lean_preprocess() object", {
  std <- suppressWarnings(standard(counts, 100, 10))
  run <- function(seu) {
    set.seed(9)
    out <- doubletFinder(seu, PCs = 1:5, pN = 0.25, pK = 0.1, nExp = 8)
    out$pANN_0.25_0.1_8
  }
  # Also with the normalised values and the scaled matrices in files.
  for (disk in c(FALSE, TRUE)) {
    old <- options(doubletrs.data_on_disk = disk, doubletrs.scaled_on_disk = disk, doubletrs.counts_on_disk = disk)
    lean <- suppressWarnings(lean_preprocess(counts, nfeatures = 100, npcs = 10, keep.scale.data = FALSE))
    expect_identical(run(lean), run(std))
    options(old)
  }
})

test_that("the lean path is used where it is checked", {
  skip_if_not(doubletrs:::lean_preprocess_supported(), "this Seurat version runs Seurat's steps")
  # Seurat's CreateSeuratObject() copies the counts; lean_preprocess() keeps them.
  lean <- suppressWarnings(lean_preprocess(counts, nfeatures = 100, npcs = 10))
  stored <- methods::slot(lean[["RNA"]], "layers")[["counts"]]
  for (slot in c("i", "p", "x")) {
    expect_identical(methods::slot(stored, slot), methods::slot(counts, slot))
  }
})

test_that("genes per cell are counted as colSums(counts > 0)", {
  m <- Matrix::sparseMatrix(
    i = c(1, 2, 3, 1, 2, 3, 2), j = c(1, 1, 1, 2, 2, 4, 5),
    x = c(1, 0, 2.5, -1, NA, Inf, NaN), dims = c(3, 6)
  )
  expect_identical(doubletrs:::rs_col_positive(m@p, m@x), Matrix::colSums(m > 0))
  expect_error(doubletrs:::rs_col_positive(m@p[-1], m@x))
})
