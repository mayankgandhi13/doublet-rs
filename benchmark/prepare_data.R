#!/usr/bin/env Rscript
# Converts downloaded 10x Genomics matrices into the .rds format run_one.R
# reads: list(counts = genes x cells dgCMatrix, labels = NULL).
#
# Usage:
#   Rscript prepare_data.R h5  <matrix.h5> <out_prefix> <cells> [<cells> ...]
#   Rscript prepare_data.R mtx <dir with matrix.mtx, genes.tsv, barcodes.tsv> <out.rds>
#
# h5:  random subsamples of the given sizes, NESTED (each smaller set is part
#      of every larger one), so a size ladder differs only in size. Reads the
#      file in column blocks, so it works on the 1.3M-cell brain file (whose
#      non-zeros do not fit in one R sparse matrix) on a 16 GB machine.
#      Handles both the CellRanger 1-2 layout (one group per genome) and the
#      CellRanger 3+ layout (group "matrix").
# mtx: the whole matrix (for PBMC 68k).
#
# Both modes keep cells with at least 200 detected genes, the usual minimal
# QC, applied identically for every tool. Each output gets a line in
# <out dir>/manifest.tsv.

suppressPackageStartupMessages(library(Matrix))

min_genes <- 200
seed <- 2026
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("see the usage notes at the top of prepare_data.R")
mode <- args[1]

save_dataset <- function(counts, out, source) {
  dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
  saveRDS(list(counts = counts, labels = NULL), out)
  manifest <- file.path(dirname(out), "manifest.tsv")
  line <- data.frame(dataset = sub("\\.rds$", "", basename(out)), cells = ncol(counts),
                     genes = nrow(counts), nonzeros = length(counts@x),
                     source = basename(source), min_genes = min_genes, seed = seed,
                     created = format(Sys.time(), "%Y-%m-%d"))
  write.table(line, manifest, sep = "\t", quote = FALSE, row.names = FALSE,
              append = file.exists(manifest), col.names = !file.exists(manifest))
  cat(sprintf("wrote %s: %d genes x %d cells, %.0f M non-zeros\n", out, nrow(counts),
              ncol(counts), length(counts@x) / 1e6))
}

if (mode == "mtx") {
  counts <- Seurat::Read10X(args[2])
  counts <- counts[, Matrix::colSums(counts > 0) >= min_genes]
  save_dataset(counts, args[3], args[2])
  quit(save = "no")
}
if (mode != "h5") stop("mode must be h5 or mtx")

src <- args[2]
prefix <- args[3]
sizes <- sort(as.integer(args[-(1:3)]))

f <- hdf5r::H5File$new(src, mode = "r")
grp <- if (f$exists("matrix")) "matrix" else f$ls()$name[1]
g <- f[[grp]]
indptr <- g[["indptr"]]$read() # 0-based offsets, length cells + 1
genes <- if (g$exists("features")) g[["features/name"]]$read() else g[["gene_names"]]$read()
barcodes <- g[["barcodes"]]$read()
n_genes_per_cell <- diff(indptr) # non-zeros per column = detected genes
cat(sprintf("%s: %d genes x %d cells (group '%s')\n", basename(src), length(genes),
            length(barcodes), grp))

eligible <- which(n_genes_per_cell >= min_genes)
if (max(sizes) > length(eligible)) stop("only ", length(eligible), " cells pass QC")
set.seed(seed)
draw <- sample(eligible, max(sizes)) # draw[1:n] is the n-cell subsample
keep <- sort(draw)

# Read only the needed columns, in blocks of at most `span` stored values of
# the file, so memory stays bounded whatever the subsample size.
span <- as.numeric(Sys.getenv("PREPARE_SPAN", "5e7")) # overridable for testing
x_parts <- list()
i_parts <- list()
ds_x <- g[["data"]]
ds_i <- g[["indices"]]
groups <- split(keep, floor((indptr[keep] - indptr[keep[1]]) / span))
done <- 0L
for (cols in groups) {
  a <- indptr[cols[1]] + 1 # 1-based range of stored values covering these columns
  b <- indptr[cols[length(cols)] + 1]
  idx <- sequence(n_genes_per_cell[cols], from = indptr[cols] - a + 2)
  x_parts[[length(x_parts) + 1]] <- as.numeric(ds_x$read(args = list(a:b)))[idx]
  i_parts[[length(i_parts) + 1]] <- as.integer(ds_i$read(args = list(a:b)))[idx]
  done <- done + length(cols)
  cat(sprintf("\r  read %d / %d cells", done, length(keep)))
}
cat("\n")
f$close_all()

all_cells <- new("dgCMatrix",
  i = unlist(i_parts, use.names = FALSE),
  p = c(0L, as.integer(cumsum(n_genes_per_cell[keep]))),
  x = unlist(x_parts, use.names = FALSE),
  Dim = c(length(genes), length(keep)),
  Dimnames = list(make.unique(as.character(genes)), as.character(barcodes[keep])))
rm(x_parts, i_parts)
stopifnot(validObject(all_cells))

for (n in sizes) {
  cols <- match(sort(draw[seq_len(n)]), keep)
  label <- if (n %% 1000 == 0) paste0(n / 1000, "k") else as.character(n)
  save_dataset(all_cells[, cols], sprintf("%s-%s.rds", prefix, label), src)
}
