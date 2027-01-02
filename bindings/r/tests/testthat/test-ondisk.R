# A numeric matrix kept in a file (see R/ondisk.R).

disk_from_blocks <- function(m, sizes, keep) {
  disk <- doubletrs:::disk_scaled(ncol(m))
  start <- 0L
  for (size in sizes) {
    rows <- start + seq_len(size)
    doubletrs:::disk_add(disk, m[rows, , drop = FALSE], keep[rows])
    start <- start + size
  }
  doubletrs:::disk_matrix(disk, list(rownames(m)[keep], colnames(m)), seq_len(sum(keep)) / 2)
}

test_that("a matrix written block by block to a file reads back exactly", {
  set.seed(3)
  m <- matrix(rnorm(37 * 1001), 37, 1001, dimnames = list(paste0("f", 1:37), paste0("c", 1:1001)))
  keep <- rep(TRUE, 37)
  keep[c(2, 20, 37)] <- FALSE
  x <- disk_from_blocks(m, c(5, 1, 20, 11), keep)
  expected <- m[keep, ]
  attr(expected, "feature.var") <- seq_len(sum(keep)) / 2
  expect_identical(x, expected)
  expect_identical(x[3, 500], m[keep, ][3, 500])
  expect_identical(apply(x, 1, var), apply(m[keep, ], 1, var))
})

test_that("changing a file-backed matrix leaves other copies and the file alone", {
  set.seed(4)
  m <- matrix(rnorm(6 * 50), 6, 50)
  x <- disk_from_blocks(m, 6, rep(TRUE, 6))
  y <- x
  y[1, 1] <- 0
  expect_identical(as.vector(x), as.vector(m))
  expect_identical(y[1, 1], 0)
  expect_identical(as.vector(y)[-1], as.vector(m)[-1])
})

test_that("the file goes once R collects the matrix", {
  dir <- tempfile("ondisk-")
  dir.create(dir)
  old <- options(doubletrs.tmpdir = dir)
  on.exit({
    options(old)
    unlink(dir, recursive = TRUE)
  })
  x <- disk_from_blocks(matrix(1, 3, 4), 3, rep(TRUE, 3))
  expect_length(list.files(dir), 1)
  rm(x)
  invisible(gc())
  expect_length(list.files(dir), 0)
})

test_that("a saved file-backed vector reads back as an ordinary vector", {
  values <- c(1.5, -2, 0, 1e300, NA)
  x <- doubletrs:::disk_vector(list(1:2, 3:5), function(b) values[b])
  expect_identical(x, values)
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file))
  saveRDS(list(x = x, m = disk_from_blocks(matrix(1:6 / 4, 2, 3), 2, rep(TRUE, 2))), file)
  rm(x)
  invisible(gc())
  back <- readRDS(file)
  expect_identical(back$x, values)
  expect_identical(as.vector(back$m), 1:6 / 4)
})

test_that("a vector moved to a file where it is keeps its values", {
  skip_on_cran()
  skip_if_not(Sys.info()[["sysname"]] == "Linux", "only Linux moves vectors to a file")
  dir <- tempfile("ondisk-")
  dir.create(dir)
  old <- options(doubletrs.tmpdir = dir)
  on.exit({
    options(old)
    unlink(dir, recursive = TRUE)
  })
  set.seed(5)
  x <- rnorm(2^23 + 2^20)
  x_copy <- x + 0
  i <- sample.int(1000L, 2^24 + 2^21, replace = TRUE)
  i_copy <- i + 0L
  expect_gt(doubletrs:::page_out(x), 2^26 - 1)
  expect_gt(doubletrs:::page_out(i), 2^26 - 1)
  expect_length(list.files(dir), 0)
  expect_identical(x, x_copy)
  expect_identical(i, i_copy)
  at <- c(1, 2^22, length(x))
  x[at] <- -1
  x_copy[at] <- -1
  expect_identical(x, x_copy)
  expect_identical(sum(i), sum(i_copy))
  expect_identical(doubletrs:::page_out(seq(0, 1, length.out = 1000)), 0)
  expect_identical(doubletrs:::page_out(doubletrs:::disk_vector(list(1:2), function(b) b + 0)), 0)
  expect_error(doubletrs:::page_out(letters))
})

test_that("a matrix of several blocks of columns reads back exactly", {
  skip_on_cran()
  # Columns are moved to the file in blocks of 2^23 / rows (here 2,046):
  # three blocks, each freeing the row file's space behind it.
  set.seed(6)
  m <- matrix(rnorm(4100 * 4500), 4100, 4500)
  x <- disk_from_blocks(m, c(1000, 3100), rep(TRUE, 4100))
  expect_identical(as.vector(x), as.vector(m))
})
