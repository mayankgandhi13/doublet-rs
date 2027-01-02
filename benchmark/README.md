# Memory benchmark: doubletrs vs DoubletFinder

The question: does doubletrs run large datasets on a 16 GB laptop, where
DoubletFinder needs 64 GB+? This directory measures peak memory, runtime and
agreement for both tools on the same data, with the same settings, under a
**hard 16 GiB memory cap with swap disabled**, and records the evidence for
each run.

## Before you start: what the dry run found

These scripts were tested end to end in a 4-core, 15.7 GiB container. The real
10x datasets could not be downloaded there, so the larger cases used
**resampled** PBMC data (cells drawn with replacement from `pbmc-ch`, counts
thinned): treat the numbers below as a preview, not results.

1. **doubletrs 0.1.0 (the CRAN release) has a quadratic memory bug in exact
   kNN.** `nearest()` kept a buffer the size of the whole dataset alive for every
   real cell (`truncate()` keeps capacity, and `collect()` reused it in place):
   extra memory of 0.5 / 2.1 / 8.2 GiB at 5k / 10k / 20k cells, about 16 bytes per
   real-cell × total-cell pair, which is *more* than DoubletFinder's 8-byte distance
   matrix. Under a 14 GiB cap, doubletrs 0.1.0 ran out of memory at 50k cells.
   **Fixed on `main`** (`src/knn.rs`): pANN is now counted as each cell is
   searched. Extra memory is 25 MB at 100k cells; pANN is still identical to
   DoubletFinder's (6,806 / 6,806 cells on hm-6k), and all Rust and R tests pass.
   The R package version is now `0.1.0.9000`, so every result row records which
   code ran. Benchmark `main`, and say "development version" until a CRAN
   0.1.1 is out.
2. **After that fix, the limit was Seurat's re-processing of the merged cells.**
   Like DoubletFinder, `doubletFinder()` re-ran `ScaleData` and `RunPCA` on the
   merged real + artificial cells while the user's own Seurat object was still in
   memory: at 50k cells they added 2.5 and 4.3 GiB (dense 2,000 genes × 66,667
   cells, copied several times), and 100k cells ran out of memory under 14 GiB.
   **Fixed with a lean merged-PCA path** (`bindings/r/R/doubletfinder.R`,
   `merged_pcs_lean()`): it finds the merged variable features with Seurat's own
   `vst` C++ code on blocks of genes (no Seurat object of the merged counts, which
   alone copied them for +5 GiB at 50k deep cells), normalises only those genes
   using each cell's all-gene total, scales them with Seurat's own `ScaleData()`,
   and calls `irlba()` exactly as `RunPCA()` does (same `set.seed(42)`). The
   merged counts are freed before scaling. Variable features, PCs and pANN are
   bit-identical to the Seurat path (hm-6k 6,806 / 6,806 cells, pbmc-ch 15,272 /
   15,272, pbmc_small; Seurat 3 and 5 objects), and so is the random number state
   afterwards, which `paramSweep()` relies on. Other workflows (SCTransform,
   non-`vst` features) fall back to Seurat; `options(doubletrs.lean = FALSE)`
   forces it.
3. **With Seurat 5.5, Seurat's own preprocessing was the limit at brain depth;
   Seurat 6 removes it.** `deep-50k` / `deep-100k` are resampled from hm-6k
   thinned to about 2,300 genes per cell (115M / 230M nonzeros), close to the
   1.3M-brain data. With Seurat 5.5.1 the shared preprocessing stage
   (`CreateSeuratObject` … `RunPCA`, the same for both tools) of 100k cells was
   killed under a 15 GiB cap. Seurat 5.6 rewrote those steps (threaded C++
   normalisation, scaling and variable features, and a Gram-matrix PCA), and
   with Seurat 6.0.1 the same stage peaks at 11.6 GiB and leaves a 6.3 GiB
   object. **The benchmark image now installs Seurat 6.0.1**
   (`container/install.R`; `SEURAT_VERSION=conda` keeps conda-forge's 5.5).
4. **The lean path works on Seurat 5 and 6.** Each step calls the Seurat method
   the full path reaches, on small inputs (blocks of cells for normalisation,
   only the variable features for scaling and PCA), so results stay identical on
   both: PCs, pANN and the random number state matched the Seurat path on
   5.5.1 and 6.0.1, and doubletrs matched DoubletFinder on hm-6k under Seurat
   6.0.1 (6,806 / 6,806 cells). doubletrs also no longer copies the counts
   before detection (`LayerData()` copied them: 2.6 GiB at 100k deep cells).
5. **The merged real + artificial matrix is never built whole.** It is larger
   than the counts (6 GiB at 150k deep cells: the doublets have the union of
   their parents' genes). doubletrs keeps only the counts and each doublet's
   two parents, and its Rust core builds whatever block a step needs straight
   into R's memory: blocks of cells to normalise, the variable features' rows
   of the normalised matrix, and blocks of genes for the `vst` statistics
   (Seurat's own C++ row functions, which treat each gene on its own, so the
   result is identical). Detection now stays below Seurat's own preprocessing
   at every size.

| Preview (14 GiB cap, 4 threads, whole-run peak) | Cells | DoubletFinder | doubletrs, Seurat 5.5.1 | doubletrs, Seurat 6.0.1 |
|---|---:|---|---|---|
| hm-6k (real, 4,000 genes/cell) | 6,806 | 4.7 GiB (Seurat 6) | 4.4 GiB (before the lean path) | **2.0 GiB** |
| resampled PBMC (332 genes/cell) | 50,000 | out of memory (tried to allocate 33.1 GiB) | 5.3 GiB | – |
| resampled PBMC (332 genes/cell) | 100,000 | not run | 10.2 GiB | **6.1 GiB** |
| deep resample (2,300 genes/cell) | 50,000 | not run | 10.0 GiB | **6.4 GiB** |
| deep resample (2,300 genes/cell) | 100,000 | not run | Seurat's preprocessing out of memory (15 GiB cap) | **9.9 GiB** (detection 9.3 GiB) |

DoubletFinder's refused allocation matches the model exactly: 8 bytes ×
(50,000 / 0.75)² = 33.1 GiB; at 100k cells it would need 132 GiB for the
distance matrix alone. With Seurat 6, 100k brain-depth cells take 4.4 minutes
end to end on 4 threads (doublet detection 3.1 minutes). Rows other than
deep 100k were measured with earlier versions of the lean path.

**What this means for the claim.** With Seurat 6, 100k cells fit in 16 GB at
both depths, including brain depth (9.9 GiB peak with Seurat's own
preprocessing), and 150k brain-depth cells fit (14.6 GiB = 15.6 GB peak,
under a 15 GiB cap). With doubletrs' `lean_preprocess(keep.scale.data =
FALSE)` in place of Seurat's five calls, **500k brain-depth cells fit in
16 GB**: they run under a 14 GiB cap with no swap in 84 minutes on 4
threads. The process's own memory peaks at 13.2 GiB right after loading
(the counts as `readRDS()` returns them) and stays under 4.5 GiB after
that. The large matrices go in temporary files, with identical results:
above 2 GiB, the scaled matrix that `RunPCA()` reads (10.7 GB at 500k);
above 4 GiB, the normalised `data` layer (9.2 GB); and on Linux above
8 GiB, the counts themselves (13.8 GB), moved in place. See "Where it stops" below. That is the headline to test
on Saturday with the real `brain-100k` and `brain-200k`. Quote the Seurat
version and the preprocessing with every number: with Seurat 5.5,
brain-depth 100k does not fit with Seurat's own preprocessing.

### Where it stops (brain depth, Seurat 6.0.1, 4 threads)

Brain-depth resamples (about 2,300 genes per cell) at growing sizes, each
run's peak memory per stage. "Seurat preprocessing" is the shared stage
(`CreateSeuratObject` … `RunPCA` on the real cells); "detection" is the
`doubletFinder()` call.

| Cells | Nonzeros | Cap | Seurat preprocessing peak | Detection peak | Result |
|---:|---:|---|---|---|---|
| 100,000 | 230M | 14 GiB | 9.9 GiB | 9.3 GiB | **ok**, 4.4 min |
| 110,000 | 253M | 14 GiB | 10.8 GiB | 10.2 GiB | **ok**, 5.1 min |
| 120,000 | 275M | 14 GiB | 11.7 GiB | 11.1 GiB | **ok**, 5.7 min |
| 125,000 | 287M | 14 GiB | 12.2 GiB | 11.5 GiB | **ok**, 5.8 min |
| 150,000 | 345M | 14 GiB | killed | – | Seurat preprocessing out of memory |
| 150,000 | 345M | 15 GiB | 14.6 GiB | 13.7 GiB | **ok**, 7.5 min |
| 200,000 | 459M | 14 GiB | killed | – | Seurat preprocessing out of memory |

The detection peak includes the user's Seurat object (6.3 GiB at 100k
cells, 9.2 GiB at 150k), so doublet detection itself adds about 3 GiB at
100k and 4.5 GiB at 150k. Most of that is the scaled matrix of the 2,000
variable features that `RunPCA()` needs (3 GiB at 150k merged cells). The
merged matrix itself would be 6 GiB at 150k, but no step builds it whole.

Both stages grow linearly. Seurat's preprocessing peaks at about
0.4 GiB + 0.094 GiB per 1,000 cells, and detection at about
0.6 GiB + 0.088 GiB per 1,000 cells. So with Seurat's own preprocessing,
**Seurat, not doublet detection, sets the limit**: under a 16 GiB cap the
run would stop near 165k cells. The preprocessing peak is inside
`CreateSeuratObject()` and `RunPCA()`; the benchmark collects garbage
between Seurat's steps, which lowers that stage's peak by about 2 GiB at
125k cells. At 200k cells Seurat's preprocessing alone would need about
19 GiB. DoubletFinder would need 8 × (200,000 / 0.75)² bytes = 530 GiB for
its distance matrix.

### With lean preprocessing (`BENCH_PREPROCESS=lean-noscale`)

`doubletrs::lean_preprocess(counts, npcs = 30, keep.scale.data = FALSE)`
gives the same Seurat object as the five Seurat calls (layers, metadata,
variable features, PCA, recorded commands; checked on hm-6k and pbmc-ch with
Seurat 6.0.1, and pANN identical). It stores each step's result without
Seurat's copies, and drops `scale.data` after the PCA (2.2 GiB at 150k
cells; doublet detection does not use it).

Both stages then hold one large dense matrix: the scaled matrix of the 2,000
variable features that `RunPCA()` reads whole (3.7 GiB for 250k real cells
in preprocessing, 5 GiB for them and their 83,333 artificial doublets in
detection). Above 2 GiB (`options(doubletrs.disk_bytes)`), doubletrs writes
it to a temporary file a block of rows at a time and maps the file back as
an ordinary R numeric matrix. Seurat 6's Gram-matrix PCA reads exactly the
same values in one pass, so PCs and pANN are identical (tests compare both
ways, and against Seurat's own path), and the kernel keeps only the pages
being read: it can drop them whenever memory is short, as they are on disk.
The file needs twice the matrix in free disk space while it is written
(10 GiB at 250k, 12 GiB at 300k) and is removed after the PCA.

`lean_preprocess()` does the same with the normalised `data` layer when its
values would take more than 4 GiB (`options(doubletrs.data_disk_bytes)`):
it normalises blocks of cells with `NormalizeData()`, appends their values
to a file and maps it back as the layer's `x`, which shares the counts'
indices. The object is an ordinary Seurat object with identical layers, but
the values stay in the file for as long as R holds the object (5.1 GiB of
disk at 300k); `saveRDS()` writes them as usual. So at 300k the temporary
files need about 17 GiB of free disk in all.

So the process's resident memory has two parts: its own (anonymous) memory,
and pages of that file, which count against a cgroup cap but which the
kernel drops instead of killing the process. `VmHWM`, the benchmark's
exact per-stage peak, includes both. When memory is free, the kernel simply
keeps the whole file cached, so under a 14 GiB cap the 200k and 250k runs
show a peak near the cap. The sampler (`.rss.tsv`) records both parts each
second. Same data and settings as above, all under a 14 GiB cap, no swap:

| Cells | Nonzeros | Object before detection | Peak resident (`VmHWM`) | Largest mapped file part | Own memory, peak (sampled) | Time |
|---:|---:|---|---|---|---|---|
| 100,000 | 230M | 4.8 GiB | 7.9 GiB | – (in memory) | 7.8 GiB | 4.0 min |
| 150,000 | 345M | 7.0 GiB | 11.0 GiB | 3.0 GiB | 8.0 GiB | 7.5 min |
| 200,000 | 459M | 9.1 GiB | 14.0 GiB | 4.0 GiB | 10.5 GiB | 10.5 min |
| 250,000 | 574M | 11.4 GiB | 14.0 GiB | 2.6 GiB | 13.0 GiB | 18.4 min |
| 250,000, `data` in a file | 574M | 11.4 GiB (4.3 in a file) | 13.9 GiB | 6.9 GiB | 9.7 GiB | 22.7 min |
| 300,000, `data` in a file | 688M | 13.5 GiB (5.1 in a file) | 13.9 GiB | 5.5 GiB | 11.6 GiB | 32.3 min |
| 350,000, and counting fixed | 803M | 15.6 GiB (6.0 in a file) | 14.0 GiB | 4.3 GiB | 12.1 GiB | 38.3 min |
| 400,000, and counting fixed | 918M | 17.7 GiB (6.8 in a file) | 14.0 GiB | 3.0 GiB | 13.8 GiB | 42.8 min |
| 450,000, and counting fixed | 1,033M | – | 14.0 GiB | – | 13.9 GiB | killed in preprocessing's `RunPCA()` after 8.6 min |
| 450,000, counts in a file | 1,033M | 20.1 GiB (19.2 in files) | 13.9 GiB | 13.1 GiB | 11.9 GiB on loading; then 1.8 (preprocessing), 3.9 (detection) | 55.9 min |
| 500,000, counts in a file | 1,148M | 22.4 GiB (21.4 in files) | 13.95 GiB | 13.0 GiB | 13.2 GiB on loading; then 1.9 (preprocessing), 4.3 (detection) | 83.5 min |

All ran to completion; at 200k and 250k the peak resident memory is the
cap itself, because the file fills the page cache. Under a 15 GiB cap,
250k took 14.2 minutes (the file stays cached longer; own memory again
13.0 GiB). Before the file and the normalisation shortcut below, 150k
peaked at 11.1 GiB and 200k needed 14.5 GiB of its own memory.

At 250k the process's own memory is R with the user's object (11.4 GiB:
counts 6.4 GiB as `dgCMatrix`, normalised data 4.3 GiB more as they share
the counts' indices) plus, for a
moment at the end of each PCA, about a third of the scaled matrix (1.7 GiB):
Seurat's Gram-matrix PCA with the default `options(Seurat.nthreads = 1)`.
With more Seurat threads that part shrinks (to a fifteenth with 4 threads,
in a test on a 1 GiB matrix), but the PCs differ in about the 12th digit, so
doubletrs keeps the user's setting and matches DoubletFinder run under the
same setting. Own memory grew by about 0.05 GiB per 1,000 cells, so it
would have reached 14 GiB near 270k cells and 15 GiB near 290k.

**The `data` layer in a file.** The last two rows keep the normalised values
in a file (the default once they would take more than 4 GiB). That takes
4.3 GiB off the own memory at 250k, and the peak moves to object creation
early in preprocessing: 9.7 GiB at 250k, 11.6 GiB at 300k (counts 7.7 GiB
plus transient copies), while detection peaks lower (8.8 and 10.4 GiB). It
costs time: reading the values back from the file, and the cache competing
with the scaled-matrix file, make 250k 4 minutes slower (22.7 minutes).
**Counting genes per cell.** At 300k the preprocessing peak was in
`lean_create()`: it counted each cell's genes as `colSums(counts > 0)` on
blocks of 10,000 cells, and R left up to 3.3 GiB of those blocks as garbage
before collecting it. The positive values of each column are now counted in
Rust with nothing allocated (`nFeature_RNA` is identical); at 100k that
step's peak fell from 4.2 to 2.95 GiB, the counts themselves. The 350k row
has this fix. Its own memory peaks at 11.5 GiB at the end of preprocessing
and 12.1 GiB in detection: R with the counts (9.0 GiB) plus, at the end of
each PCA, a third of the scaled matrix (Seurat's Gram-matrix PCA, see
above). At 400k those are 13.1 and 13.8 GiB (counts 10.3 GiB): the run
completed with 0.2 GiB to spare. 450k was killed at the end of
preprocessing's PCA: the counts (11.6 GiB) and R had 12.3 GiB, and the
PCA's working memory took the process's own memory to 13.9 GiB.

**The counts in a file.** So the counts went the way of the other large
matrices, but without a copy: R, the caller and the Seurat object all hold
the same `i` and `x` vectors. On Linux, `lean_preprocess()` writes the whole
memory pages inside each vector to a temporary file and maps the file over
those very pages (a private, writable mapping), then removes the file from
the directory. R sees the same vectors at the same addresses with the same
values, but the kernel now holds those pages as pages of a file, which it
drops under memory pressure and reads back when they are used, instead of
as the process's own memory. It does so when the values and row indices
take more than 8 GiB (`options(doubletrs.counts_on_disk,
doubletrs.counts_disk_bytes)`), and only for data of 64 MiB or more, which
the C allocator always maps on its own; R's headers are never touched. The
file's space is freed when R frees the vectors.

At 450k that moves 11.5 GiB in a few seconds, after which preprocessing
needs at most 1.8 GiB of its own memory and detection at most 3.9 GiB (at
the end of the PCA); the rest is file pages that the kernel can drop. It
costs time: the counts are read back from the file by each pass over them,
so detection took 47 minutes. The own-memory peak of the run is now loading
the counts at all, 12 bytes per non-zero count (11.9 GiB at 450k): under
this cap that allows about 520,000 cells at this depth, untested.

Disk is the other limit. At its peak the 450k run had about 30 GB of
temporary files (the counts 12.4 GB, the normalised data 8.3 GB, and the
scaled matrix being written). This host had too little free disk for that
and the 12.4 GB input file together, so the input file was deleted after
the load stage (the run does not read it again).

**500k.** The scaled matrix was written to a row file and then transposed
into a second file, so both existed at once: twice its size on disk
(21 GB at 500k). On Linux the row file's space is now given back
(`fallocate(PUNCH_HOLE)`) as each block of columns is copied, so the two
take about the matrix's size (8.1 GiB peak for an 8 GiB matrix in a test).
With that, the 500k run's temporary files peaked at about 32.5 GB, and
17.3 GB of disk stayed free; the input file was again deleted after
loading, though this time it would have fitted. Loading takes 13.2 GiB of
the 14 GiB cap (12 bytes per non-zero count plus R), which is now the
limit: about 520,000 cells at this depth. Detection took 71 minutes, as
each group of variable features (about 1 GiB of normalised values) reads
the counts back from the file, and the page cache cannot hold all 12.8 GiB
of them next to the rest.

**Normalisation shortcut.** Detection normalises the merged cells' variable
features in groups (one group's sparse values sit next to the scaled
matrix). It used to build every gene of every cell for each group, so that
`NormalizeData()` sees each cell's total; at 250k that took three passes
and most of detection's 18.6 minutes. LogNormalize uses a cell's other
genes only through its total, so each block now holds the group's rows plus
one row with the rest of each cell's counts. With whole-number counts (and
the doublets' averages of two cells, halves), every sum is exact in any
order, so the column sums equal the totals and the values are identical.
Detection at 250k now takes 9.8 minutes under a 15 GiB cap. Other counts
keep the all-genes path.

`keep.scale.data = TRUE` keeps the scaled real cells in the object, in
memory, which adds 7.5 GiB at 500k cells.

A 16 GB laptop has less than 16 GiB free, so quote 500k as the size that
fits in 14 GiB; this host could not apply a 16 GiB cap. It needs about
33 GB of free disk for the temporary files, besides the input.

## Datasets

| Name | Cells | Source | Why |
|---|---:|---|---|
| `pdx-MULTI` | 10,296 | Xi & Li 2021, [Zenodo 4062232](https://zenodo.org/records/4062232) | known doublets (MULTI-seq) |
| `pbmc-ch` | 15,272 | same | known doublets (cell hashing) |
| `HMEC-orig-MULTI` | 26,426 | same | known doublets, largest with ground truth |
| `pbmc-68k` | ~68,500 | 10x Genomics, Fresh 68k PBMCs (Donor A), Zheng et al. 2017 | a standard real dataset in the "50k" range |
| `brain-10k` … `brain-200k` | 10k, 25k, 50k, 100k, 200k | 10x Genomics, 1.3 Million Brain Cells from E18 Mice | size ladder: nested random subsamples, so only size changes |

`benchmark/fetch_data.sh` downloads everything (about 6 GB) and
`prepare_data.R` converts it (cells with ≥ 200 detected genes; nested
subsamples, seed 2026; a `manifest.tsv` records each file). The 10x files are
fetched from `cf.10xgenomics.com`; if a URL has moved, find the dataset on
10xgenomics.com/datasets and save it under the name the script prints.

There are no public datasets with experimentally identified doublets much
beyond 26k cells, so accuracy against ground truth comes from the three Xi & Li
sets. On the large sets, accuracy is checked as **agreement with
DoubletFinder** on the same seed. Wherever DoubletFinder can run, it should be
exact (identical pANN for every cell), which is a stronger statement than
"similar AUPRC".

## What is measured, and why it is trustworthy

Each case is one dataset × one tool × one seed, in a **fresh R process**
(`run_one.R`), wrapped by `run_case.sh`:

- **Pipeline, identical for both tools:** load → `NormalizeData`,
  `FindVariableFeatures`, `ScaleData`, `RunPCA` → `doubletFinder(PCs = 1:10,
  pN = 0.25, pK = 0.09, nExp = 7.5% or the true count)`. Only the package that
  provides `doubletFinder()` differs. pK is fixed (as in `validation/`) because
  neither tool's memory depends on it.
- **Peak memory:** the kernel's high-water mark of resident memory
  (`VmHWM`), reset between stages through `/proc/self/clear_refs`. So you get
  exact peaks for load, Seurat preprocessing (shared) and doublet detection, not
  samples. The headline is the peak of the whole process.
- **Memory over time:** RSS and swap sampled every second (`.rss.tsv`), for the
  timeline figure.
- **Time:** wall time per stage. Headline: the `doubletFinder()` call, median of 3 seeds.
- **The cap is verified, not assumed:** `run_case.sh` reads the memory limit
  from the process's cgroup (v1 or v2, walking up to parents). With
  `BENCH_REQUIRE_CAP_GIB` set, it refuses to run unless the limit is in force.
  It refuses if swap is possible, unless you set `BENCH_ALLOW_SWAP=1`. It reads
  the cgroup's OOM-kill counter before and after, so "out of memory" means the
  kernel killed the run, or R refused an allocation (the requested size is recorded).
- **Pinned software:** R 4.4 from conda-forge, Seurat 6.0.1 from its release tag; DoubletFinder at commit
  `1b244d8` (2.0.6); doubletrs from this checkout. Versions, the commit, BLAS,
  CPU model and host are written into every result row. BLAS is single-threaded
  for both tools; doubletrs gets the job's CPUs as threads, and DoubletFinder is
  single-threaded by design (say so when quoting times).

Enforcing the cap:

| Where | How | Swap off |
|---|---|---|
| Laptop, Docker | `docker run --memory=16g` | `--memory-swap=16g` (same value) |
| Linux, no Docker | `systemd-run --user --scope -p MemoryMax=16G` | `-p MemorySwapMax=0` |
| Explorer | `sbatch --mem=16G` (the job's memory cgroup) | checked; set `BENCH_ALLOW_SWAP=1` only if nodes have swap and Slurm does not limit it, then check the swap column |

Docker Desktop (macOS/Windows) runs containers inside a VM. On a 16 GB Mac the
VM cannot get 16 GB, so give it 14 GB and use `CAP=12g`. A 12 GiB result is a
*stronger* claim (it leaves room for the OS and a browser). Without Docker,
`MODE=native` runs directly and records peak RSS with `/usr/bin/time -l`. That
proves it ran on the laptop, but macOS compresses and swaps memory instead of
failing, so the hard-cap numbers should come from Docker or Explorer.

## How to run

Everything runs from the repository root.

### Laptop (Docker)

```bash
docker build -f benchmark/container/Dockerfile -t doubletrs-bench .
```

```bash
RSCRIPT="docker run --rm -v $PWD:$PWD -w $PWD doubletrs-bench Rscript" benchmark/fetch_data.sh
```

```bash
CPUS=8 benchmark/bench_local.sh benchmark/cases/smoke.tsv
```

```bash
CPUS=8 benchmark/bench_local.sh benchmark/cases/laptop.tsv
```

```bash
docker run --rm -v $PWD:$PWD -w $PWD doubletrs-bench Rscript benchmark/report.R benchmark/results
```

### Explorer (Slurm + Apptainer)

```bash
mkdir -p /scratch/$USER/doublet-rs/logs && sbatch benchmark/hpc/build.sbatch
```

If `--fakeroot` builds are not allowed, build on the laptop and copy the image:
`docker save doubletrs-bench -o doubletrs-bench.tar`, `scp` it to
`/scratch/$USER/doublet-rs/`, then on Explorer
`apptainer build /scratch/$USER/doublet-rs/doubletrs-bench.sif docker-archive://doubletrs-bench.tar`.

```bash
sbatch benchmark/hpc/prepare.sbatch
```

The headline grid (46 runs, at most 12 at a time, hard 16 GiB cap):

```bash
sbatch --mem=16G --array=1-$(grep -vc '^#' benchmark/cases/capped.tsv)%12 benchmark/hpc/bench.sbatch benchmark/cases/capped.tsv capped-16G
```

Uncapped reference runs (how much the out-of-memory runs really need, and
DoubletFinder's scores at 50k–100k for the agreement check). DoubletFinder at
100k cells needs ~150 GB, so check which partitions have large-memory nodes
(`sinfo -o "%P %m %N"`) and adjust `--mem` and `--partition`:

```bash
sbatch --mem=256G --array=1-$(grep -vc '^#' benchmark/cases/reference.tsv) benchmark/hpc/bench.sbatch benchmark/cases/reference.tsv reference
```

To keep timings comparable, pin one CPU type: list features with
`sinfo -p short -o "%f" | sort -u` and add `--constraint=<feature>` to both
`sbatch` commands. Then build the report:

```bash
apptainer exec -B $PWD /scratch/$USER/doublet-rs/doubletrs-bench.sif Rscript benchmark/report.R benchmark/results 16
```

## Outputs

`report.R` writes `benchmark/results/report/`:

- `summary.md`: headline table (peak memory and detection time per dataset and
  tool, with "out of memory at 16 GiB (needs N GiB)" where a run failed),
  accuracy against known doublets, and agreement with DoubletFinder (identical
  pANN, max difference, Pearson r, shared doublet calls).
- `memory.png/.svg`: peak memory vs cells, log scale, with the 16 GiB line,
  measured points, ✕ for out-of-memory runs, Seurat-alone memory, and
  DoubletFinder's predicted curve (Seurat-alone + 8 bytes × (cells/0.75)²),
  clearly labelled as predicted.
- `runtime.png/.svg`: detection time vs cells.
- `timeline.png/.svg`: memory over time for one dataset, preferably one where
  DoubletFinder runs out of memory and doubletrs finishes. This is the most
  readable figure for a blog post.
- `runs.csv`, `summary.csv`, `agreement.csv`: everything behind the tables.

Copy the figures you use into the repository (e.g. `docs/`); per-run score
files are git-ignored.

### Templates (fill in from summary.md; do not round in your favour)

README, replacing "Memory benchmarks are next":

> **Memory.** Under a hard 16 GiB memory cap (cgroup, swap off), doubletrs ran
> doublet detection on up to **N** cells (peak **X** GiB), while DoubletFinder ran
> out of memory from **M** cells; at **M** cells it needs **Y** GiB (measured
> uncapped). Scores were identical to DoubletFinder's wherever both ran (**n / n**
> cells). Full table and method: [benchmark/](benchmark/).

CV bullet:

> Built doubletrs (Rust + R/extendr, on CRAN), a reimplementation of the
> DoubletFinder doublet detector that reproduces its scores exactly while cutting
> peak memory from **Y** GB to **X** GB at **M** cells, running **N**-cell datasets
> within a 16 GB memory cap; found and fixed a quadratic-memory bug and a
> dense-copy bottleneck through per-stage memory profiling, keeping results
> bit-identical.

Substack outline: (1) the 64 GB problem, and why the distance matrix is
8 × N² bytes; (2) how to measure memory honestly (cgroup cap, swap off, kernel
high-water mark, refusing unverified runs); (3) the bug the benchmark found in
my own code (`truncate` + in-place `collect`); (4) the second wall: Seurat's dense
copies of the merged data, and the lean path that reproduces them bit for bit
with a fraction of the memory; (5) results: the memory figure and the timeline
figure, the table; (6) exactness, as identical pANN.

## Weekend schedule

Approximate times; Explorer queue waits are not included.

**Saturday**

| When | What | How long |
|---|---|---|
| 09:00 | Pull `main` (kNN fix and lean PCA path); build the Docker image; run `cases/smoke.tsv` (checks the image, cap and harness) | 45 min |
| 10:00 | Explorer: `git pull`, `build.sbatch`, then `prepare.sbatch` (4 GB download + subsampling) | 1–2 h, unattended |
| 10:00 | Meanwhile on the laptop: `fetch_data.sh` (same downloads) | 1 h |
| 11:30 | **Decision point.** Run `brain-100k` and `brain-200k` with doubletrs under the cap first (two lines of `capped.tsv` as their own cases file). This decides the headline: the largest size that fits in 16 GiB, and how much of its memory is Seurat's own preprocessing. | 1 h |
| 12:30 | Submit the full capped grid (46 runs) | 3–4 h, unattended |
| 12:30 | Laptop: `cases/laptop.tsv` (the "on my laptop" demonstration) | 2–3 h, unattended |
| 16:30 | Submit `reference.tsv` on a large-memory partition | 2–4 h, unattended |
| 17:00 | First `report.R` pass: check statuses, swap column, CPU models; resubmit failures | 1 h |

**Sunday**

| When | What | How long |
|---|---|---|
| 09:00 | Resubmit anything missing; final `report.R` | 1 h |
| 10:00 | Read every number in `summary.md` against the raw `runs.csv`; check one OOM log by hand; copy figures to `docs/` | 1 h |
| 11:00 | README: Memory section, update the checklist and the "next" note; NEWS for 0.1.1 | 1 h |
| 13:00 | Substack draft from the outline; CV bullet | 3 h |
| 16:00 | Optional: prepare the CRAN 0.1.1 submission with the fix, so "on CRAN" and the measured numbers refer to the same code | 1 h |
