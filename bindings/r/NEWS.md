# doubletrs (development version)

* `doubletFinder()` and `compute_pann()` use far less memory on large
  datasets. Exact search kept one buffer the size of the whole dataset alive
  for every real cell, so memory grew with cells squared: 8 GiB of extra
  memory at 20,000 cells, about 200 GiB at 100,000. pANN is now counted as
  each cell is searched, and extra memory is a few MB at 100,000 cells.
  `find_neighbors()` no longer over-allocates either. Results are unchanged.
* `doubletFinder()` and `paramSweep()` preprocess the merged real and
  artificial cells with much less memory. Instead of building a full Seurat
  object and several dense copies of the scaled data, only the variable
  features are normalised (with each cell's all-gene total), scaled with
  Seurat's `ScaleData()` and passed to `irlba()` as Seurat's `RunPCA()` does.
  The PCs, pANN and the random number stream afterwards are identical to the
  Seurat path. On 100,000 cells, peak memory of a full run fell from over
  14 GiB (out of memory) to 10.3 GiB, most of it Seurat's own preprocessing.
  The lean path covers LogNormalize, `vst` variable features, linear
  `ScaleData()` and standard `RunPCA()`; other workflows (SCTransform,
  other normalisations) still go through Seurat, as does everything with
  `options(doubletrs.lean = FALSE)`.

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
