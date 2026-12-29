# doubletrs (development version)

* `doubletFinder()` and `compute_pann()` use far less memory on large
  datasets. Exact search kept one buffer the size of the whole dataset alive
  for every real cell, so memory grew with cells squared: 8 GiB of extra
  memory at 20,000 cells, about 200 GiB at 100,000. pANN is now counted as
  each cell is searched, and extra memory is a few MB at 100,000 cells.
  `find_neighbors()` no longer over-allocates either. Results are unchanged.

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
