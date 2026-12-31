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
    lean <- suppressWarnings(lean_preprocess(counts, nfeatures = nfeatures, npcs = 10, threads = 2L))
    expect_same_object(lean, std)
  }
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
  lean <- suppressWarnings(lean_preprocess(counts, nfeatures = 100, npcs = 10, keep.scale.data = FALSE))
  run <- function(seu) {
    set.seed(9)
    out <- doubletFinder(seu, PCs = 1:5, pN = 0.25, pK = 0.1, nExp = 8)
    out$pANN_0.25_0.1_8
  }
  expect_identical(run(lean), run(std))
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
