# doubletrs (development version)

* `doubletFinder()` and `compute_pann()` use far less memory on large
  datasets. Exact search kept one buffer the size of the whole dataset alive
  for every real cell, so memory grew with cells squared: 8 GiB of extra
  memory at 20,000 cells, about 200 GiB at 100,000. pANN is now counted as
  each cell is searched, and extra memory is a few MB at 100,000 cells.
  `find_neighbors()` no longer over-allocates either. Results are unchanged.
* `doubletFinder()` and `paramSweep()` preprocess the merged real and
  artificial cells with much less memory. Instead of building a Seurat object
  of the merged counts and several dense copies of the scaled data, the
  variable features are found with Seurat's own `vst` code on blocks of genes,
  only those features are normalised (with each cell's all-gene total),
  scaled with Seurat's `ScaleData()` and passed to `irlba()` as Seurat's
  `RunPCA()` does, and the merged counts are freed as soon as they are no
  longer needed. The variable features, PCs, pANN and the random number
  stream afterwards are identical to the Seurat path. Under a 14 GiB cap,
  100,000 shallow cells (332 genes per cell) went from out of memory to a
  10.2 GiB peak, and 50,000 cells at brain-like depth (2,300 genes per cell)
  from out of memory to 10.0 GiB; most of it is Seurat's own preprocessing
  of the real cells. The lean path covers LogNormalize, `vst` variable
  features, linear `ScaleData()` and standard `RunPCA()`; other workflows
  (SCTransform, other normalisations) still go through Seurat, as does
  everything with `options(doubletrs.lean = FALSE)`.

# doubletrs 0.1.0

* First release.
* DoubletFinder-compatible interface: `doubletFinder()`, `paramSweep()`,
  `summarizeSweep()`, `find.pK()` and `modelHomotypic()` take the same
  arguments and return the same outputs as the DoubletFinder functions of the
  same names. With the same seed, results are identical.
* Lower-level functions that do not need Seurat: `simulate_doublets()`,
  `find_neighbors()` and `compute_pann()`.
* Doublet simulation, nearest-neighbour search and pANN scoring run in Rust,
  in parallel; `doubletrs_threads()` sets the default thread count.
