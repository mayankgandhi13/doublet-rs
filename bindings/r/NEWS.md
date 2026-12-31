# doubletrs (development version)

* `doubletFinder()` and `compute_pann()` use far less memory on large
  datasets. Exact search kept one buffer the size of the whole dataset alive
  for every real cell, so memory grew with cells squared: 8 GiB of extra
  memory at 20,000 cells, about 200 GiB at 100,000. pANN is now counted as
  each cell is searched, and extra memory is a few MB at 100,000 cells.
  `find_neighbors()` no longer over-allocates either. Results are unchanged.
* `doubletFinder()` and `paramSweep()` preprocess the merged real and
  artificial cells with much less memory, on Seurat 5 and 6. Instead of
  building a Seurat object of the merged counts and normalising and scaling
  every gene, each step calls the Seurat method that path reaches, on small
  inputs: the variable features are found from the counts (on blocks of
  genes before Seurat 5.6), cells are normalised in blocks keeping only the
  variable features, those are scaled in blocks, and `RunPCA()` runs on the
  result. The merged counts are freed as soon as they are no longer needed.
  The PCs, pANN and the random number stream afterwards are identical to the
  Seurat path (checked with Seurat 5.5.1 and 6.0.1).
* `doubletFinder()` and `paramSweep()` no longer copy the counts:
  `LayerData()` copies the whole layer, so the counts matrix of a Seurat v5
  assay is now used directly when it holds every feature and cell.
* New `lean_preprocess()`: Seurat's standard preprocessing
  (`CreateSeuratObject()`, `NormalizeData()`, `FindVariableFeatures()`,
  `ScaleData()`, `RunPCA()`) with the same result (layers, metadata,
  variable features, PCA and recorded parameters) and much less memory.
  Seurat's steps copy the counts more than once (`CreateSeuratObject()`
  peaks near 3.7 times their size) and the scaled data twice; here each
  step calls the same Seurat functions on blocks and stores their results
  without copies. `keep.scale.data = FALSE` drops the scaled data after the
  PCA. Needs Seurat 5.6 to 6.x; other versions run Seurat's five calls.
* `doubletFinder()` and `paramSweep()` never build the whole merged matrix
  of real and artificial cells on the lean path. It is larger than the
  counts (6 GiB at 150,000 brain-depth cells), so they keep only the counts
  and each doublet's two parents, and the Rust core builds the block each
  step needs straight into R vectors: blocks of cells to normalise, the
  variable features' rows of the normalised matrix (in groups of features,
  each written in place into a vector of R's own: R would copy a vector
  made in Rust on its first change), and blocks of genes for the `vst` variable features. On Seurat 5.6 and
  later the `vst` statistics are Seurat's own row functions run on those
  blocks; results stay identical. `ScaleData()` runs on small blocks, and
  each block's temporary copies are freed before the next.
* Together: with Seurat 6.0.1, 100,000 cells at brain-like depth (2,300
  genes per cell) went from out of memory under a 14 GiB cap to a 9.9 GiB
  peak for the whole run with Seurat's own preprocessing, and to 7.8 GiB
  with `lean_preprocess(keep.scale.data = FALSE)`. With `lean_preprocess()`,
  150,000 cells peak at 11.1 GiB (14.6 GiB with Seurat's preprocessing) and
  200,000 cells at 14.5 GiB, so 200,000 brain-depth cells fit in 16 GB.
  Detection then sets the peak: the user's object, the scaled matrix of the
  variable features for real and artificial cells (4 GiB at 200,000 cells)
  and `RunPCA()`'s working memory. The lean path covers
  LogNormalize, `vst` variable features, linear `ScaleData()` and standard `RunPCA()`; other workflows
  (SCTransform, other normalisations, v3 assays) still go through Seurat, as
  does everything with `options(doubletrs.lean = FALSE)`.
* Installing on Windows with Rust 1.101 or later failed to link: the
  package now links `synchronization` and `dbghelp` as Rust's standard
  library requires. Built with Rust 1.100 or later on Windows (R 4.6,
  Rtools45), R still crashes on the first call into Rust; build with Rust
  1.99 there for now.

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
