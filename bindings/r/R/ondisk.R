# The scaled matrix that RunPCA() reads whole (2,000 variable features by
# every cell, 5 GiB at 250,000 real and 83,333 artificial cells) can be kept
# in a file instead of R's memory: rows are written as ScaleData() returns
# them, and the result is an ordinary-looking numeric matrix whose values the
# operating system maps in from the file (see src/rust/src/ondisk.rs). Seurat's
# Gram-matrix PCA (Seurat 5.6 and later) reads it in one sequential pass and
# gets exactly the values and layout of the in-memory matrix, so the PCs are
# identical; the operating system keeps only the pages being read and can drop
# them whenever memory is short.

# Whether a scaled matrix of `n_features` x `n_cells` goes in a file:
# options(doubletrs.scaled_on_disk = TRUE / FALSE) decides; by default, when
# Seurat runs the Gram-matrix PCA and the matrix takes more than
# getOption("doubletrs.disk_bytes") (2 GiB).
scaled_on_disk <- function(n_features, n_cells) {
  opt <- getOption("doubletrs.scaled_on_disk", NA)
  if (!is.na(opt)) return(isTRUE(opt))
  gram_pca_supported() && 8 * n_features * n_cells > getOption("doubletrs.disk_bytes", 2^31)
}

# Seurat's RunPCA() on a numeric matrix computes the Gram matrix (from 5.6),
# which reads the matrix where it is; irlba() first copies its transpose.
gram_pca_supported <- function() {
  exists("EigenGramPCA", envir = asNamespace("Seurat"), inherits = FALSE)
}

# A new file name in getOption("doubletrs.tmpdir", tempdir()).
disk_path <- function(prefix) {
  tempfile(prefix, tmpdir = getOption("doubletrs.tmpdir", tempdir()))
}

# A scaled matrix of `n_cells` columns being written to a file.
disk_scaled <- function(n_cells) {
  path <- disk_path("doubletrs-scaled-")
  list(path = path, writer = rs_disk_writer(paste0(path, ".rows"), as.integer(n_cells)))
}

# Appends the rows of `block` for which `keep` is TRUE.
disk_add <- function(disk, block, keep) {
  rs_disk_write_rows(disk$writer, block, keep)
  invisible(disk)
}

# The rows written so far, as a numeric matrix backed by the file, with the
# given dimnames and, as PrepDR5() sets it, the "feature.var" attribute
# (RunPCA() then needs no pass over the matrix for the total variance).
disk_matrix <- function(disk, dimnames, feature_var) {
  rs_disk_matrix(disk$writer, paste0(disk$path, ".bin"), dimnames, feature_var)
}

# Whether the normalised values of a layer of `nnz` non-zeros stay in a file:
# options(doubletrs.data_on_disk = TRUE / FALSE) decides; by default, when
# they take more than getOption("doubletrs.data_disk_bytes") (4 GiB, about
# 240,000 cells at 2,300 genes per cell).
data_on_disk <- function(nnz) {
  opt <- getOption("doubletrs.data_on_disk", NA)
  if (!is.na(opt)) return(isTRUE(opt))
  8 * nnz > getOption("doubletrs.data_disk_bytes", 2^32)
}

# The values of `f(block)` for consecutive blocks of `n` positions, appended
# to one file and mapped back as a numeric vector. `blocks` lists the
# positions of each block, in order.
disk_vector <- function(blocks, f) {
  writer <- rs_disk_vector_writer(paste0(disk_path("doubletrs-values-"), ".bin"))
  for (b in blocks) {
    rs_disk_append(writer, f(b))
    invisible(gc(verbose = FALSE))
  }
  rs_disk_vector(writer)
}

# Whether the counts' values are moved to a file (see page_out()):
# options(doubletrs.counts_on_disk = TRUE / FALSE) decides; by default, when
# their values and row indices take more than
# getOption("doubletrs.counts_disk_bytes") (8 GiB, about 310,000 cells at
# 2,300 genes per cell).
counts_on_disk <- function(nnz) {
  opt <- getOption("doubletrs.counts_on_disk", NA)
  if (!is.na(opt)) return(isTRUE(opt))
  12 * nnz > getOption("doubletrs.counts_disk_bytes", 2^33)
}

# Moves the values of the double or integer vector `x` to a temporary file
# where they are (Linux only): R keeps the same vector, with the same values
# at the same address, but the operating system holds its pages as pages of
# the file, which it can drop whenever memory is short and read back when
# they are used, rather than as the process's own memory. This is how a
# count matrix too large to sit in memory next to the rest of the work is
# still read in place: the caller's copy is the one moved, so nothing is
# copied. The file is removed from the directory at once; its space is
# freed when R frees the vector. Returns the number of bytes moved.
page_out <- function(x) {
  rs_page_out(x, paste0(disk_path("doubletrs-paged-"), ".bin"))
}
