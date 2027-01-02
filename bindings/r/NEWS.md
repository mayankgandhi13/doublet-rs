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
* `doubletFinder()` and `lean_preprocess(keep.scale.data = FALSE)` keep a
  large scaled matrix in a temporary file instead of R's memory. `RunPCA()`
  needs the scaled matrix of the variable features whole: 5 GiB at 250,000
  cells and their artificial doublets. Above 2 GiB, with Seurat 5.6 or
  later, it is written to a file a block of rows at a time and mapped back
  as an R numeric matrix, so the operating system keeps only the pages being
  read. Seurat's Gram-matrix PCA reads exactly the same values, so results
  are identical. Options `doubletrs.scaled_on_disk`, `doubletrs.disk_bytes`
  and `doubletrs.tmpdir`; see "Large data" in `?doubletFinder`.
* `lean_preprocess()` keeps a large normalised `data` layer in a temporary
  file: above 4 GiB of values (5.1 GiB at 300,000 brain-depth cells), it
  normalises blocks of cells, writes their values to a file and maps it
  back as the layer's values, sharing the counts' indices. The layers are
  identical; `saveRDS()` writes the values as an ordinary vector. Options
  `doubletrs.data_on_disk` and `doubletrs.data_disk_bytes`; see "Large
  data" in `?lean_preprocess`.
* A scaled matrix kept in a file needs about its own size of free disk
  while it is written, not twice it: on Linux the row file's space is given
  back as each block of columns is copied to the final file.
* `lean_preprocess()` moves large counts (over 8 GiB of values and row
  indices) to a temporary file where they are, on Linux: the vectors keep
  their address and values, nothing is copied, and the operating system can
  drop their pages under memory pressure and read them back when used.
  Options `doubletrs.counts_on_disk` and `doubletrs.counts_disk_bytes`; see
  "Large data" in `?lean_preprocess`.
* `lean_preprocess()` counts each cell's genes (`nFeature_RNA`) in Rust
  instead of as `colSums(counts > 0)` on blocks of cells, whose garbage set
  the preprocessing peak (3.3 GiB above the counts at 300,000 brain-depth
  cells). The counts are identical.
* `doubletFinder()` and `paramSweep()` normalise each group of variable
  features on its own rows when the counts are whole numbers, with one more
  row holding the rest of each cell's counts, so the column sums are the
  cells' totals exactly. This gives `NormalizeData()`'s values without
  building every gene of every cell for each group: detection at 250,000
  brain-depth cells went from 18.6 to 9.8 minutes on 4 threads.
* Together: with Seurat 6.0.1, 100,000 cells at brain-like depth (2,300
  genes per cell) went from out of memory under a 14 GiB cap to a 9.9 GiB
  peak for the whole run with Seurat's own preprocessing, and to 7.8 GiB
  with `lean_preprocess(keep.scale.data = FALSE)`. With `lean_preprocess()`,
  150,000 cells peak at 11.0 GiB (14.6 GiB with Seurat's preprocessing),
  and with the scaled matrix in a file 250,000 cells run under a 14 GiB cap
  (13.0 GiB of memory of their own at most; 18 minutes on 4 threads). With
  the normalised data in a file as well, 300,000 cells run under a 14 GiB
  cap (11.6 GiB of their own at most; 32 minutes on 4 threads), and with
  genes counted in Rust, 350,000 cells (12.1 GiB; 38 minutes). With the
  counts moved to a file as well, 450,000 cells run under a 14 GiB cap in
  56 minutes, and 500,000 cells in 84 minutes, so 500,000 brain-depth cells
  fit in 16 GB: their own memory is at most 4.3 GiB once the counts are
  moved, and loading the counts (13.2 GiB) sets the peak.
  The lean path covers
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
