skip_if_not_installed("Seurat")
skip_if_not_installed("SeuratObject")

seu <- SeuratObject::pbmc_small

# merged_pcs() takes the merged counts in a box.
boxed <- function(counts) {
  box <- new.env(parent = emptyenv())
  box$counts <- counts
  box
}

# Everything doubletFinder() does, written in plain R the way DoubletFinder
# does it (arithmetic doublets, dense distance matrix, sorting), using the
# same random draws.
reference_pann <- function(seu, PCs, pN, pK, seed) {
  set.seed(seed)
  data <- doubletrs:::seurat_counts(seu)
  n_real <- ncol(data)
  n_doublets <- round(n_real / (1 - pN) - n_real)
  cells1 <- sample(colnames(data), n_doublets, replace = TRUE)
  cells2 <- sample(colnames(data), n_doublets, replace = TRUE)
  doublets <- (data[, cells1] + data[, cells2]) / 2
  colnames(doublets) <- paste0("X", seq_len(n_doublets))
  pcs <- doubletrs:::merged_pcs(seu, boxed(cbind(data, doublets)), PCs, sct = FALSE)
  k <- round(nrow(pcs) * pK)
  d <- as.matrix(stats::dist(pcs))
  vapply(seq_len(n_real), function(i) {
    neighbors <- order(d[, i])[2:(k + 1)]
    sum(neighbors > n_real) / k
  }, 0)
}

test_that("doubletFinder() matches a plain-R DoubletFinder computation exactly", {
  set.seed(42)
  out <- doubletFinder(seu, PCs = 1:5, pN = 0.25, pK = 0.1, nExp = 8)
  expect_equal(unname(out$pANN_0.25_0.1_8), reference_pann(seu, 1:5, 0.25, 0.1, seed = 42))

  calls <- out$DF.classifications_0.25_0.1_8
  expect_setequal(unique(calls), c("Singlet", "Doublet"))
  expect_equal(sum(calls == "Doublet"), 8)
  expect_true(all(out$pANN_0.25_0.1_8[calls == "Doublet"] >=
                  max(out$pANN_0.25_0.1_8[calls == "Singlet"])))
})

# Merged PCs both ways, with the random number state each leaves behind.
pcs_both_ways <- function(seu, PCs) {
  set.seed(5)
  data <- doubletrs:::seurat_counts(seu)
  merged <- doubletrs:::with_doublets(data, round(ncol(data) / 3), 2L)
  run <- function(lean) {
    old <- options(doubletrs.lean = lean)
    on.exit(options(old))
    set.seed(1)
    pcs <- doubletrs:::merged_pcs(seu, boxed(merged), PCs, sct = FALSE)
    list(pcs = pcs, next_draw = stats::runif(1))
  }
  list(lean = run(TRUE), full = run(FALSE), supported = doubletrs:::lean_supported(seu, merged))
}

seurat5 <- function(selection.method = "vst") {
  s <- SeuratObject::CreateSeuratObject(doubletrs:::seurat_counts(seu))
  s <- Seurat::NormalizeData(s, verbose = FALSE)
  s <- Seurat::FindVariableFeatures(s, selection.method = selection.method, verbose = FALSE)
  s <- Seurat::ScaleData(s, verbose = FALSE)
  Seurat::RunPCA(s, npcs = 10, verbose = FALSE)
}

test_that("seurat_counts() gives LayerData()'s counts", {
  s <- seurat5()
  expect_identical(doubletrs:::seurat_counts(s), SeuratObject::LayerData(s, layer = "counts"))
  expect_identical(doubletrs:::seurat_counts(seu), SeuratObject::LayerData(seu, layer = "counts"))
})

test_that("with_doublets() is cbind() of the counts and their doublets", {
  counts <- doubletrs:::seurat_counts(seu)
  for (threads in c(1L, 2L)) {
    set.seed(3)
    merged <- doubletrs:::with_doublets(counts, 50L, threads)
    set.seed(3)
    cell_a <- sample.int(ncol(counts), 50L, replace = TRUE)
    cell_b <- sample.int(ncol(counts), 50L, replace = TRUE)
    doublets <- doubletrs:::build_doublets(counts, cell_a, cell_b, threads)
    colnames(doublets) <- paste0("X", seq_len(50L))
    expect_identical(merged, cbind(counts, doublets))
    expect_true(methods::validObject(merged))
  }
})

test_that("the lean merged-PCA path gives Seurat's PCs exactly", {
  skip_if_not(doubletrs:::lean_seurat_version(), "the lean path is checked for Seurat 5 and 6")
  # Seurat 3 object (ScaleData features recorded) and Seurat 5 object (merged
  # variable features used).
  for (s in list(seu, seurat5())) {
    out <- pcs_both_ways(s, 1:5)
    expect_true(out$supported)
    expect_identical(out$lean$pcs, out$full$pcs)
    expect_identical(out$lean$next_draw, out$full$next_draw)
  }
})

test_that("the lean steps match Seurat's on the merged object, block by block", {
  skip_if_not(doubletrs:::lean_seurat_version(), "the lean path is checked for Seurat 5 and 6")
  s <- seurat5()
  set.seed(5)
  merged <- doubletrs:::with_doublets(doubletrs:::seurat_counts(s), 30L, 2L)
  cmd <- doubletrs:::merged_commands(s)
  m <- SeuratObject::CreateSeuratObject(merged)
  m <- Seurat::NormalizeData(m, verbose = FALSE)
  m <- doubletrs:::find_variable_features(m, cmd$variable)
  m <- Seurat::ScaleData(m, verbose = FALSE)
  features <- SeuratObject::VariableFeatures(m)

  rows <- doubletrs:::variable_rows(merged, cmd$variable)
  expect_identical(rownames(merged)[rows], features)
  # Small blocks, so block edges are exercised.
  norm <- doubletrs:::normalise_rows(merged, rows, cmd$normalize, block = 7L)
  expect_identical(norm, SeuratObject::LayerData(m, "data")[features, ])
  scaled <- doubletrs:::scale_rows(norm, cmd$scale, block = 3L)
  expect_identical(scaled, SeuratObject::LayerData(m, "scale.data")[features, ])
})

test_that("vst_rows() picks Seurat's variable features, in rank order", {
  skip_if(doubletrs:::seurat_5_6(), "vst_rows() is for Seurat before 5.6")
  skip_if_not(doubletrs:::vst_rows_supported())
  counts <- doubletrs:::seurat_counts(seu)
  for (args in list(list(), list(loess.span = 0.5, nfeatures = 30, clip.max = 4))) {
    s <- SeuratObject::CreateSeuratObject(counts)
    s <- do.call(Seurat::FindVariableFeatures, c(list(s, verbose = FALSE), args))
    expected <- match(SeuratObject::VariableFeatures(s), rownames(s))
    # Small blocks, so blocking is exercised.
    got <- doubletrs:::vst_rows(counts, s@commands$FindVariableFeatures.RNA, block = 37L)
    expect_identical(got, expected)
  }
})

test_that("other Seurat versions go through Seurat", {
  skip_if(doubletrs:::lean_seurat_version(), "this Seurat version takes the lean path")
  out <- pcs_both_ways(seurat5(), 1:5)
  expect_false(out$supported)
  expect_identical(out$lean$pcs, out$full$pcs)
})

test_that("workflows the lean path does not cover go through Seurat", {
  out <- pcs_both_ways(seurat5("mean.var.plot"), 1:5)
  expect_false(out$supported)
  expect_identical(out$lean$pcs, out$full$pcs)
})

test_that("reuse.pANN only recomputes calls", {
  set.seed(1)
  out <- doubletFinder(seu, PCs = 1:5, pN = 0.25, pK = 0.1, nExp = 8)
  out <- doubletFinder(out, PCs = 1:5, pN = 0.25, pK = 0.1, nExp = 4,
                       reuse.pANN = "pANN_0.25_0.1_8")
  expect_equal(sum(out$DF.classifications_0.25_0.1_4 == "Doublet"), 4)
  expect_false("pANN_0.25_0.1_4" %in% colnames(out@meta.data))
})

test_that("paramSweep() covers the pN-pK grid and agrees with doubletFinder()", {
  set.seed(7)
  sweep <- paramSweep(seu, PCs = 1:5)
  # 80 cells: pK below 0.13 would give zero neighbours at pN = 0.05.
  pks <- seq(0.13, 0.3, by = 0.01)
  expect_length(sweep, 6 * length(pks))
  expect_equal(names(sweep)[1:2], c("pN_0.05_pK_0.13", "pN_0.05_pK_0.14"))
  expect_true(all(vapply(sweep, nrow, 0L) == ncol(seu)))
  expect_equal(rownames(sweep[[1]]), colnames(seu))

  # The first pN draws the same doublets as doubletFinder() with that seed.
  set.seed(7)
  single <- doubletFinder(seu, PCs = 1:5, pN = 0.05, pK = 0.2, nExp = 5)
  expect_equal(sweep[["pN_0.05_pK_0.2"]]$pANN, unname(single$pANN_0.05_0.2_5))
})

test_that("summarizeSweep() and find.pK() compute BCmvn", {
  set.seed(3)
  sweep <- paramSweep(seu, PCs = 1:5)
  stats <- summarizeSweep(sweep)
  expect_equal(nrow(stats), length(sweep))
  expect_s3_class(stats$pK, "factor")
  expect_true(all(is.finite(stats$BCreal)))

  bcmvn <- find.pK(stats, plot = FALSE)
  expect_equal(nrow(bcmvn), nlevels(stats$pK))
  first <- stats$BCreal[stats$pK == bcmvn$pK[1]]
  expect_equal(bcmvn$BCmetric[1], mean(first) / stats::var(first))

  truth <- ifelse(seq_len(ncol(seu)) %% 10 == 0, "Doublet", "Singlet")
  # Made-up labels can be perfectly separable, which glm() warns about.
  gt <- suppressWarnings(summarizeSweep(sweep[1:3], GT = TRUE, GT.calls = truth))
  expect_true(all(gt$AUC >= 0 & gt$AUC <= 1))
})

test_that("bimodality coefficient matches DoubletFinder's formula", {
  x <- c(stats::rnorm(50), stats::rnorm(50, 5))
  n <- length(x)
  skew <- (1 / n) * sum((x - mean(x))^3) / (((1 / n) * sum((x - mean(x))^2))^1.5)
  skew <- skew * (sqrt(n * (n - 1))) / (n - 2)
  kurt <- (1 / n) * sum((x - mean(x))^4) / (((1 / n) * sum((x - mean(x))^2))^2) - 3
  kurt <- ((n - 1) * ((n + 1) * kurt - 3 * (n - 1)) / ((n - 2) * (n - 3))) + 3
  expected <- ((skew^2) + 1) / (kurt + ((3 * ((n - 1)^2)) / ((n - 2) * (n - 3))))
  expect_identical(doubletrs:::bimodality_coefficient(x), expected)
})

test_that("modelHomotypic() and argument checks", {
  expect_equal(modelHomotypic(c("a", "a", "b", "b")), 0.5)
  expect_equal(modelHomotypic(rep("a", 3)), 1)
  expect_error(doubletFinder(seu, PCs = 1:5, pK = 0.1, nExp = 1000), "larger than")
  expect_error(doubletFinder(seu, PCs = 1:5, pK = 0.1, nExp = 5, annotations = "x"),
               "not supported")
})
