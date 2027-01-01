//! R bindings for doublet-rs.
//!
//! These `rs_*` functions are internal: the exported, documented R API in
//! `R/` validates arguments and calls them. Count matrices are borrowed
//! straight from R memory (dgCMatrix slots) without copying; PC matrices are
//! transposed to row-major once, which is small next to the counts.
//!
//! Computation runs on a thread pool of `threads` workers, and R objects
//! are only created afterwards, on R's own thread.

mod ondisk;

use doublet_rs::matrix::col_major_to_row_major;
use doublet_rs::{with_threads, CscView, Embedding, KnnMethod};
use extendr_api::prelude::*;
use extendr_api::{Error, Result};

fn fail(msg: impl std::fmt::Display) -> Error {
    Error::Other(msg.to_string())
}

fn to_usize(value: i32, name: &str) -> Result<usize> {
    usize::try_from(value).map_err(|_| fail(format!("`{name}` must be non-negative, got {value}")))
}

/// Row-major copy of an R numeric matrix, as (data, n_points, dims).
fn row_major(pcs: &RMatrix<f64>) -> (Vec<f64>, usize, usize) {
    let (n, d) = (pcs.nrows(), pcs.ncols());
    (col_major_to_row_major(pcs.data(), n, d), n, d)
}

/// dgCMatrix slots as a borrowed CSC matrix.
fn csc_view<'a>(
    i: &'a Robj,
    p: &'a Robj,
    x: &'a Robj,
    n_genes: i32,
    n_cells: i32,
) -> Result<CscView<'a, i32>> {
    let i = i
        .as_integer_slice()
        .ok_or_else(|| fail("`i` slot must be integer"))?;
    let p = p
        .as_integer_slice()
        .ok_or_else(|| fail("`p` slot must be integer"))?;
    let x = x
        .as_real_slice()
        .ok_or_else(|| fail("`x` slot must be double"))?;
    CscView::new(
        to_usize(n_genes, "n_genes")?,
        to_usize(n_cells, "n_cells")?,
        p,
        i,
        x,
    )
    .map_err(fail)
}

/// 0-based (cell_a, cell_b) pairs from 1-based R indices.
fn parent_pairs(cell_a: &[i32], cell_b: &[i32]) -> Result<Vec<(usize, usize)>> {
    if cell_a.len() != cell_b.len() {
        return Err(fail("`cell_a` and `cell_b` must have the same length"));
    }
    cell_a
        .iter()
        .zip(cell_b)
        .map(|(&a, &b)| Ok((to_usize(a - 1, "cell_a")?, to_usize(b - 1, "cell_b")?)))
        .collect()
}

/// Build doublets from dgCMatrix slots and 1-based parent cell indices
/// (drawn in R, so `set.seed()` controls them). Returns the doublet matrix
/// slots.
/// @noRd
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_build_doublets(
    i: Robj,
    p: Robj,
    x: Robj,
    n_genes: i32,
    n_cells: i32,
    cell_a: Vec<i32>,
    cell_b: Vec<i32>,
    threads: i32,
) -> Result<List> {
    let expr = csc_view(&i, &p, &x, n_genes, n_cells)?;
    let pairs = parent_pairs(&cell_a, &cell_b)?;
    let matrix = with_threads(to_usize(threads, "threads")?, || {
        doublet_rs::simulate::build_doublets(expr, &pairs)
    })
    .and_then(|r| r)
    .map_err(fail)?;

    let (indptr, indices, data) = matrix.into_parts();
    Ok(list!(i = indices, p = indptr, x = data))
}

/// A block of the merged matrix cbind(counts, doublets) for the given
/// 1-based doublet parents: its columns `cols` and, unless `rows` is NULL,
/// its rows `rows` in that order (both 1-based). Written by the core
/// straight into new R vectors, so the whole merged matrix never has to
/// exist.
/// @noRd
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_merged_block(
    i: Robj,
    p: Robj,
    x: Robj,
    n_genes: i32,
    n_cells: i32,
    cell_a: Vec<i32>,
    cell_b: Vec<i32>,
    cols: Vec<i32>,
    rows: Robj,
    threads: i32,
) -> Result<List> {
    let expr = csc_view(&i, &p, &x, n_genes, n_cells)?;
    let pairs = parent_pairs(&cell_a, &cell_b)?;
    let cols = cols
        .iter()
        .map(|&c| to_usize(c - 1, "cols"))
        .collect::<Result<Vec<_>>>()?;
    let rows = if rows.is_null() {
        None
    } else {
        let rows = rows
            .as_integer_slice()
            .ok_or_else(|| fail("`rows` must be integer or NULL"))?;
        Some(
            rows.iter()
                .map(|&r| to_usize(r - 1, "rows"))
                .collect::<Result<Vec<_>>>()?,
        )
    };
    let threads = to_usize(threads, "threads")?;
    let nnz = with_threads(threads, || {
        doublet_rs::simulate::merged_nnz(expr, &pairs, &cols, rows.as_deref())
    })
    .and_then(|r| r)
    .map_err(fail)?;
    let total = nnz.iter().sum::<usize>();
    if total > i32::MAX as usize {
        return Err(fail(format!(
            "the merged matrix would have {total} non-zeros, more than a dgCMatrix holds"
        )));
    }

    // R vectors, allocated here on R's thread and filled by the thread pool.
    let mut out_p: Robj = Integers::new(cols.len() + 1).into();
    let mut out_i: Robj = Integers::new(total).into();
    let mut out_x: Robj = Doubles::new(total).into();
    {
        let indptr = out_p
            .as_integer_slice_mut()
            .ok_or_else(|| fail("integer vector expected"))?;
        let indices = out_i
            .as_integer_slice_mut()
            .ok_or_else(|| fail("integer vector expected"))?;
        let data = out_x
            .as_real_slice_mut()
            .ok_or_else(|| fail("double vector expected"))?;
        with_threads(threads, || {
            doublet_rs::simulate::write_merged(
                expr,
                &pairs,
                &cols,
                rows.as_deref(),
                &nnz,
                indptr,
                indices,
                data,
            )
        })
        .and_then(|r| r)
        .map_err(fail)?;
    }
    Ok(list!(i = out_i, p = out_p, x = out_x))
}

/// Number of non-zeros of each row of the merged matrix cbind(counts,
/// doublets) for the given 1-based doublet parents.
/// @noRd
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_merged_row_nnz(
    i: Robj,
    p: Robj,
    x: Robj,
    n_genes: i32,
    n_cells: i32,
    cell_a: Vec<i32>,
    cell_b: Vec<i32>,
    threads: i32,
) -> Result<Vec<f64>> {
    let expr = csc_view(&i, &p, &x, n_genes, n_cells)?;
    let pairs = parent_pairs(&cell_a, &cell_b)?;
    let nnz = with_threads(to_usize(threads, "threads")?, || {
        doublet_rs::simulate::merged_row_nnz(expr, &pairs)
    })
    .and_then(|r| r)
    .map_err(fail)?;
    Ok(nnz.into_iter().map(|n| n as f64).collect())
}

/// k nearest neighbours of the first `n_real` rows, 1-based.
/// @noRd
#[extendr]
fn rs_find_neighbors(pcs: RMatrix<f64>, n_real: i32, k: i32, threads: i32) -> Result<RMatrix<i32>> {
    let (data, n_points, dims) = row_major(&pcs);
    let (n_real, k) = (to_usize(n_real, "n_real")?, to_usize(k, "k")?);
    let neighbors = with_threads(to_usize(threads, "threads")?, || {
        let emb = Embedding::new(&data, n_points, dims)?;
        doublet_rs::find_neighbors(emb, n_real, k, KnnMethod::Exact)
    })
    .and_then(|r| r)
    .map_err(fail)?;

    Ok(RMatrix::new_matrix(n_real, k, |r, c| {
        neighbors[r][c] as i32 + 1
    }))
}

/// pANN for the first `n_real` rows.
/// @noRd
#[extendr]
fn rs_compute_pann(pcs: RMatrix<f64>, n_real: i32, k: i32, threads: i32) -> Result<Vec<f64>> {
    let (data, n_points, dims) = row_major(&pcs);
    let (n_real, k) = (to_usize(n_real, "n_real")?, to_usize(k, "k")?);
    with_threads(to_usize(threads, "threads")?, || {
        let emb = Embedding::new(&data, n_points, dims)?;
        doublet_rs::pann_from_embedding(emb, n_real, k, KnnMethod::Exact)
    })
    .and_then(|r| r)
    .map_err(fail)
}

/// pANN for the first `n_real` rows at each k in `ks`: an n_real x length(ks)
/// matrix.
/// @noRd
#[extendr]
fn rs_pann_sweep(
    pcs: RMatrix<f64>,
    n_real: i32,
    ks: Vec<i32>,
    threads: i32,
) -> Result<RMatrix<f64>> {
    let (data, n_points, dims) = row_major(&pcs);
    let n_real = to_usize(n_real, "n_real")?;
    let ks: Vec<usize> = ks
        .iter()
        .map(|&k| to_usize(k, "k"))
        .collect::<Result<_>>()?;
    let sweep = with_threads(to_usize(threads, "threads")?, || {
        let emb = Embedding::new(&data, n_points, dims)?;
        doublet_rs::pann_sweep(emb, n_real, &ks)
    })
    .and_then(|r| r)
    .map_err(fail)?;

    Ok(RMatrix::new_matrix(n_real, ks.len(), |r, c| sweep[c][r]))
}

// Macro to generate exports.
// This ensures exported functions are registered with R.
/// Sum of each column of the merged matrix cbind(counts, doublets) for the
/// given 1-based doublet parents: each merged cell's total count.
/// @noRd
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_merged_col_sums(
    i: Robj,
    p: Robj,
    x: Robj,
    n_genes: i32,
    n_cells: i32,
    cell_a: Vec<i32>,
    cell_b: Vec<i32>,
    threads: i32,
) -> Result<Vec<f64>> {
    let expr = csc_view(&i, &p, &x, n_genes, n_cells)?;
    let pairs = parent_pairs(&cell_a, &cell_b)?;
    with_threads(to_usize(threads, "threads")?, || {
        doublet_rs::simulate::merged_col_sums(expr, &pairs)
    })
    .and_then(|r| r)
    .map_err(fail)
}

/// Whether every value of `x` is a whole number from 0 to 2^31.
/// @noRd
#[extendr]
fn rs_whole_counts(x: &[f64]) -> bool {
    x.iter()
        .all(|&v| (0.0..=2_147_483_648.0).contains(&v) && v.fract() == 0.0)
}

/// `Matrix::colSums(m > 0)` of a `dgCMatrix` with column pointers `p` and
/// values `x`, without building `m > 0`: the number of positive values in
/// each column, or NA for a column holding NA or NaN.
/// @noRd
#[extendr]
fn rs_col_positive(p: &[i32], x: &[f64]) -> Result<Integers> {
    if p.first() != Some(&0) || p.last().map(|&n| n as usize) != Some(x.len()) {
        return Err(Error::Other(
            "column pointers do not match the values".into(),
        ));
    }
    let mut out = Vec::with_capacity(p.len() - 1);
    for w in p.windows(2) {
        if w[1] < w[0] {
            return Err(Error::Other("column pointers must not decrease".into()));
        }
        let col = &x[w[0] as usize..w[1] as usize];
        out.push(if col.iter().any(|v| v.is_nan()) {
            Rint::na()
        } else {
            Rint::from(col.iter().filter(|&&v| v > 0.0).count() as i32)
        });
    }
    Ok(Integers::from_values(out))
}

// See corresponding C code in `entrypoint.c`.
extendr_module! {
    mod doubletrs;
    use ondisk;
    fn rs_build_doublets;
    fn rs_merged_block;
    fn rs_merged_row_nnz;
    fn rs_merged_col_sums;
    fn rs_whole_counts;
    fn rs_col_positive;
    fn rs_find_neighbors;
    fn rs_compute_pann;
    fn rs_pann_sweep;
}
