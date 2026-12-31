skip_if_not_installed("Seurat")
skip_if_not_installed("SeuratObject")

seu <- SeuratObject::pbmc_small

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
  pcs <- doubletrs:::merged_pcs(seu, doubletrs:::as_source(cbind(data, doublets)), PCs, sct = FALSE)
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
  src <- doubletrs:::merged_source(data, round(ncol(data) / 3), 2L)
  run <- function(lean) {
    old <- options(doubletrs.lean = lean)
    on.exit(options(old))
    set.seed(1)
    pcs <- doubletrs:::merged_pcs(seu, src, PCs, sct = FALSE)
    list(pcs = pcs, next_draw = stats::runif(1))
  }
  list(lean = run(TRUE), full = run(FALSE), supported = doubletrs:::lean_supported(seu, src$counts))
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

test_that("merged_block() gives blocks of cbind() of the counts and their doublets", {
  counts <- doubletrs:::seurat_counts(seu)
  for (threads in c(1L, 2L)) {
    set.seed(3)
    src <- doubletrs:::merged_source(counts, 50L, threads)
    set.seed(3)
    cell_a <- sample.int(ncol(counts), 50L, replace = TRUE)
    cell_b <- sample.int(ncol(counts), 50L, replace = TRUE)
    doublets <- doubletrs:::build_doublets(counts, cell_a, cell_b, threads)
    colnames(doublets) <- paste0("X", seq_len(50L))
    merged <- cbind(counts, doublets)
    whole <- doubletrs:::merged_block(src)
    expect_identical(whole, merged)
    expect_true(methods::validObject(whole))
    rows <- c(200L, 3L, 57L, 4L)
    cols <- c(125L, 1L, 80L, 81L, 130L, 2L)
    expect_identical(doubletrs:::merged_block(src, rows = rows), merged[rows, ])
    expect_identical(doubletrs:::merged_block(src, cols = cols), merged[, cols])
    expect_identical(doubletrs:::merged_block(src, rows = rows, cols = cols), merged[rows, cols])
    expect_identical(doubletrs:::merged_block(src, rows = 5:9), merged[5:9, ])
    expect_identical(
      doubletrs:::rs_merged_row_nnz(counts@i, counts@p, counts@x, nrow(counts), ncol(counts),
                                    src$cell_a, src$cell_b, threads),
      as.numeric(Matrix::rowSums(merged != 0))
    )
    blocks <- doubletrs:::row_blocks(src, 500)
    expect_identical(unlist(blocks), seq_len(nrow(merged)))
    expect_gt(length(blocks), 5)
  }
})

test_that("the lean merged-PCA path gives Seurat's PCs exactly", {
  skip_if_not(doubletrs:::lean_seurat_version(), "the lean path is checked for Seurat 5 and 6")
  # Seurat 3 object (ScaleData features recorded) and Seurat 5 object (merged
  # variable features used).
  # Several feature groups, normalised one at a time, as for large data.
  # The scaled matrix in memory and in a file.
  for (group_bytes in c(2^30, 3000)) for (disk in c(FALSE, TRUE)) {
    old <- options(doubletrs.group_bytes = group_bytes, doubletrs.scaled_on_disk = disk)
    for (s in list(seu, seurat5())) {
      out <- pcs_both_ways(s, 1:5)
      expect_true(out$supported)
      expect_identical(out$lean$pcs, out$full$pcs)
      expect_identical(out$lean$next_draw, out$full$next_draw)
    }
    options(old)
  }
})

test_that("the lean steps match Seurat's on the merged object, block by block", {
  skip_if_not(doubletrs:::lean_seurat_version(), "the lean path is checked for Seurat 5 and 6")
  s <- seurat5()
  set.seed(5)
  src <- doubletrs:::merged_source(doubletrs:::seurat_counts(s), 30L, 2L)
  merged <- doubletrs:::merged_block(src)
  cmd <- doubletrs:::merged_commands(s)
  m <- SeuratObject::CreateSeuratObject(merged)
  m <- Seurat::NormalizeData(m, verbose = FALSE)
  m <- doubletrs:::find_variable_features(m, cmd$variable)
  m <- Seurat::ScaleData(m, verbose = FALSE)
  features <- SeuratObject::VariableFeatures(m)

  rows <- doubletrs:::variable_rows(src, cmd$variable)
  expect_identical(rownames(merged)[rows], features)
  # Small blocks, so block edges are exercised.
  norm <- doubletrs:::normalise_rows(src, rows, cmd$normalize, block = 7L)
  expect_identical(norm, SeuratObject::LayerData(m, "data")[features, ])
  # Only these rows, with the rest of each cell's counts in one more row.
  totals <- doubletrs:::merged_totals(src)
  expect_identical(totals, Matrix::colSums(merged, na.rm = FALSE) |> unname())
  for (block in c(7L, 1000L)) {
    fast <- doubletrs:::normalise_rows(src, rows, cmd$normalize, block = block, totals = totals)
    expect_identical(fast, norm)
  }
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
    got <- doubletrs:::vst_rows(doubletrs:::as_source(counts), s@commands$FindVariableFeatures.RNA, max_nnz = 500)
    expect_identical(got, expected)
  }
})

test_that("vst_info() on blocks of genes gives FindVariableFeatures()'s info", {
  skip_if_not(doubletrs:::seurat_5_6(), "vst_info() is for Seurat 5.6 and later")
  skip_if_not(doubletrs:::vst_info_supported())
  set.seed(8)
  src <- doubletrs:::merged_source(doubletrs:::seurat_counts(seu), 40L, 2L)
  merged <- doubletrs:::merged_block(src)
  for (args in list(list(), list(loess.span = 0.5, nfeatures = 30, clip.max = 4), list(nfeatures = 150))) {
    s <- SeuratObject::CreateSeuratObject(merged)
    s <- do.call(Seurat::FindVariableFeatures, c(list(s, verbose = FALSE), args))
    command <- s@commands$FindVariableFeatures.RNA
    # Small blocks, so blocking is exercised.
    expect_identical(
      doubletrs:::vst_info(src, command, max_nnz = 500),
      doubletrs:::vst_info_whole(merged, command)
    )
    expected <- match(SeuratObject::VariableFeatures(s), rownames(s))
    expect_identical(doubletrs:::variable_rows(src, command), expected)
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

test_that("normalising some rows with the rest of each cell's counts is exact", {
  skip_if_not_installed("Seurat")
  set.seed(8)
  counts <- Matrix::rsparsematrix(40, 12, 0.3, rand.x = function(n) rpois(n, 20) + 1)
  counts[, 3] <- 0
  counts[c(2, 5), 3] <- c(4, 9) # all of cell 3's counts in the rows below
  counts[c(2, 5, 7), 4] <- 0 # none of cell 4's
  dimnames(counts) <- list(paste0("g", 1:40), paste0("c", 1:12))
  command <- list(normalization.method = "LogNormalize", scale.factor = 1e4, margin = 1)
  full <- Seurat::NormalizeData(counts, verbose = FALSE)
  rows <- c(7, 2, 5)
  part <- doubletrs:::normalise_with_rest(counts[rows, ], Matrix::colSums(counts), command)
  expect_identical(part, full[rows, ]@x)
  # Counts that are not whole numbers keep the all-genes path.
  src <- doubletrs:::merged_source(counts / 3, 4L, 1L)
  expect_null(doubletrs:::merged_totals(src))
})
