//! Artificial doublet simulation.
//!
//! Like DoubletFinder, each doublet is the average of two cells sampled
//! independently and with replacement. Only the `(cell_a, cell_b)` pairs are
//! drawn up front (two integers per doublet); expression columns are built
//! in parallel, either all at once or in fixed-size batches so the full
//! doublet matrix never has to exist in memory.
//!
//! Functions are generic over the sparse index type so callers can pass
//! borrowed matrices without converting indices, e.g. R's `dgCMatrix`,
//! which stores 32-bit `i` and `p` slots.

use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use rayon::prelude::*;

use crate::matrix::{CscMatrix, CscView, SparseIndex};
use crate::{round_half_even, Error, Result};

/// Number of doublets DoubletFinder simulates for a given `pN`, the
/// fraction of the merged (real + artificial) dataset that is artificial:
/// `round(n_real / (1 - pN) - n_real)`.
pub fn n_doublets_for_pn(n_real: usize, pn: f64) -> Result<usize> {
    if !(0.0..1.0).contains(&pn) {
        return Err(Error::InvalidArgument(format!(
            "pN must be in [0, 1), got {pn}"
        )));
    }
    let n = n_real as f64;
    Ok(round_half_even(n / (1.0 - pn) - n) as usize)
}

/// Draws `n_doublets` cell pairs from `0..n_cells`, reproducibly for a seed.
pub fn sample_pairs(n_cells: usize, n_doublets: usize, seed: u64) -> Result<Vec<(usize, usize)>> {
    if n_cells == 0 {
        return Err(Error::InvalidArgument(
            "expression matrix has no cells".into(),
        ));
    }
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    Ok((0..n_doublets)
        .map(|_| (rng.random_range(0..n_cells), rng.random_range(0..n_cells)))
        .collect())
}

/// Simulated doublets plus the parent cells each one was built from.
#[derive(Debug, Clone)]
pub struct Doublets<I> {
    /// genes × doublets.
    pub matrix: CscMatrix<I>,
    pub pairs: Vec<(usize, usize)>,
}

/// Simulates `n_doublets` doublets from a genes × cells matrix.
pub fn simulate_doublets<I: SparseIndex>(
    expr: CscView<'_, I>,
    n_doublets: usize,
    seed: u64,
) -> Result<Doublets<I>> {
    let pairs = sample_pairs(expr.n_cols(), n_doublets, seed)?;
    let matrix = build_doublets(expr, &pairs)?;
    Ok(Doublets { matrix, pairs })
}

/// Builds the genes × `pairs.len()` doublet matrix for the given pairs.
pub fn build_doublets<I: SparseIndex>(
    expr: CscView<'_, I>,
    pairs: &[(usize, usize)],
) -> Result<CscMatrix<I>> {
    check_pairs(expr, pairs)?;

    let columns: Vec<(Vec<I>, Vec<f64>)> = pairs
        .par_iter()
        .map(|&(a, b)| average_columns(expr, a, b))
        .collect();

    let nnz: usize = columns.iter().map(|(idx, _)| idx.len()).sum();
    let to_index = |n: usize| {
        I::from_usize(n).ok_or_else(|| {
            Error::InvalidArgument(format!("{nnz} non-zeros do not fit the matrix index type"))
        })
    };
    let mut indptr = Vec::with_capacity(columns.len() + 1);
    indptr.push(to_index(0)?);
    let mut indices = Vec::with_capacity(nnz);
    let mut data = Vec::with_capacity(nnz);
    for (idx, vals) in columns {
        indices.extend(idx);
        data.extend(vals);
        indptr.push(to_index(indices.len())?);
    }
    CscMatrix::new(expr.n_rows(), pairs.len(), indptr, indices, data)
}

/// The rows a block of the merged matrix keeps, and where each goes.
struct RowMap {
    /// New row of each old row, or `usize::MAX` if it is dropped; `None`
    /// keeps every row where it is.
    new_row: Option<Vec<usize>>,
    /// Whether kept rows stay in their order, so columns stay sorted.
    in_order: bool,
}

impl RowMap {
    fn new(n_rows: usize, rows: Option<&[usize]>) -> Result<Self> {
        let Some(rows) = rows else {
            return Ok(Self {
                new_row: None,
                in_order: true,
            });
        };
        let mut new_row = vec![usize::MAX; n_rows];
        for (k, &r) in rows.iter().enumerate() {
            if r >= n_rows || new_row[r] != usize::MAX {
                return Err(Error::InvalidArgument(format!(
                    "row {r} is out of range or repeated"
                )));
            }
            new_row[r] = k;
        }
        Ok(Self {
            in_order: rows.windows(2).all(|w| w[0] < w[1]),
            new_row: Some(new_row),
        })
    }

    fn get(&self, row: usize) -> Option<usize> {
        match &self.new_row {
            None => Some(row),
            Some(map) => Some(map[row]).filter(|&r| r != usize::MAX),
        }
    }
}

/// Calls `emit(row, value)` for each non-zero of column `col` of the merged
/// matrix `cbind(expr, doublets(pairs))`, in row order: a real cell for
/// `col < expr.n_cols()`, else the doublet `pairs[col - expr.n_cols()]`.
fn merged_column<I: SparseIndex>(
    expr: CscView<'_, I>,
    pairs: &[(usize, usize)],
    col: usize,
    mut emit: impl FnMut(I, f64),
) {
    if col < expr.n_cols() {
        let (idx, vals) = expr.column(col);
        idx.iter().zip(vals).for_each(|(&r, &v)| emit(r, v));
    } else {
        let (a, b) = pairs[col - expr.n_cols()];
        merge_average(expr, a, b, emit);
    }
}

fn check_block<I: SparseIndex>(
    expr: CscView<'_, I>,
    pairs: &[(usize, usize)],
    cols: &[usize],
) -> Result<()> {
    check_pairs(expr, pairs)?;
    let n = expr.n_cols() + pairs.len();
    if let Some(&c) = cols.iter().find(|&&c| c >= n) {
        return Err(Error::InvalidArgument(format!(
            "column {c} out of range for {n} merged cells"
        )));
    }
    Ok(())
}

/// Number of non-zeros of each column of a block of the merged real +
/// doublet matrix `cbind(expr, doublets(pairs))`: its columns `cols` and,
/// unless `rows` is `None`, only its rows `rows` (0-based, in any order).
/// Sizes the buffers [`write_merged`] fills.
pub fn merged_nnz<I: SparseIndex>(
    expr: CscView<'_, I>,
    pairs: &[(usize, usize)],
    cols: &[usize],
    rows: Option<&[usize]>,
) -> Result<Vec<usize>> {
    check_block(expr, pairs, cols)?;
    let map = RowMap::new(expr.n_rows(), rows)?;
    Ok(cols
        .par_iter()
        .map(|&c| {
            if map.new_row.is_none() && c < expr.n_cols() {
                return expr.column(c).0.len();
            }
            let mut n = 0;
            merged_column(expr, pairs, c, |r, _| {
                if r.to_usize().and_then(|r| map.get(r)).is_some() {
                    n += 1;
                }
            });
            n
        })
        .collect())
}

/// Sum of each column of the merged real + doublet matrix
/// `cbind(expr, doublets(pairs))`: each cell's total count.
pub fn merged_col_sums<I: SparseIndex>(
    expr: CscView<'_, I>,
    pairs: &[(usize, usize)],
) -> Result<Vec<f64>> {
    check_pairs(expr, pairs)?;
    Ok((0..expr.n_cols() + pairs.len())
        .into_par_iter()
        .map(|c| {
            let mut total = 0.0;
            merged_column(expr, pairs, c, |_, v| total += v);
            total
        })
        .collect())
}

/// Number of non-zeros of each row of the merged real + doublet matrix
/// `cbind(expr, doublets(pairs))`, e.g. to split it into blocks of rows of
/// similar size.
pub fn merged_row_nnz<I: SparseIndex>(
    expr: CscView<'_, I>,
    pairs: &[(usize, usize)],
) -> Result<Vec<usize>> {
    check_pairs(expr, pairs)?;
    let n_rows = expr.n_rows();
    Ok((0..expr.n_cols() + pairs.len())
        .into_par_iter()
        .fold(
            || vec![0usize; n_rows],
            |mut counts, c| {
                merged_column(expr, pairs, c, |r, _| {
                    if let Some(r) = r.to_usize() {
                        counts[r] += 1;
                    }
                });
                counts
            },
        )
        .reduce(
            || vec![0usize; n_rows],
            |mut a, b| {
                a.iter_mut().zip(b).for_each(|(x, y)| *x += y);
                a
            },
        ))
}

/// Writes the CSC slots of a block of the merged real + doublet matrix
/// `cbind(expr, doublets(pairs))[rows, cols]` (all rows if `rows` is
/// `None`) straight into caller-owned buffers, so the block is never held
/// twice and the whole merged matrix never has to exist. `nnz` is
/// [`merged_nnz`]'s result for the same block; the buffers must have exactly
/// the block's lengths. Doublet values are those of [`build_doublets`].
#[allow(clippy::too_many_arguments)]
pub fn write_merged<I: SparseIndex>(
    expr: CscView<'_, I>,
    pairs: &[(usize, usize)],
    cols: &[usize],
    rows: Option<&[usize]>,
    nnz: &[usize],
    indptr: &mut [I],
    indices: &mut [I],
    data: &mut [f64],
) -> Result<()> {
    check_block(expr, pairs, cols)?;
    let map = RowMap::new(expr.n_rows(), rows)?;
    let total = nnz.iter().sum::<usize>();
    if nnz.len() != cols.len()
        || indptr.len() != cols.len() + 1
        || indices.len() != total
        || data.len() != total
    {
        return Err(Error::InvalidArgument(
            "buffers do not match the merged block".into(),
        ));
    }
    let to_index = |n: usize| {
        I::from_usize(n).ok_or_else(|| {
            Error::InvalidArgument(format!(
                "{total} non-zeros do not fit the matrix index type"
            ))
        })
    };
    let mut end = 0;
    indptr[0] = to_index(0)?;
    for (slot, &n) in indptr[1..].iter_mut().zip(nnz) {
        end += n;
        *slot = to_index(end)?;
    }

    // One disjoint piece of the buffers per column, filled in parallel.
    let mut pieces = Vec::with_capacity(cols.len());
    let (mut idx_rest, mut data_rest) = (indices, data);
    for &n in nnz {
        let (idx, idx_tail) = idx_rest.split_at_mut(n);
        let (vals, data_tail) = data_rest.split_at_mut(n);
        pieces.push((idx, vals));
        idx_rest = idx_tail;
        data_rest = data_tail;
    }
    pieces
        .into_par_iter()
        .zip(cols.par_iter())
        .try_for_each(|((idx, vals), &c)| {
            let mut k = 0;
            let mut fault = None;
            merged_column(expr, pairs, c, |r, v| {
                let Some(new) = r.to_usize().and_then(|r| map.get(r)) else {
                    return;
                };
                if k < idx.len() {
                    match I::from_usize(new) {
                        Some(new) => idx[k] = new,
                        None => fault = Some("row index does not fit the index type"),
                    }
                    vals[k] = v;
                } else {
                    fault = Some("`nnz` does not match the block");
                }
                k += 1;
            });
            if k != idx.len() {
                fault = Some("`nnz` does not match the block");
            }
            if let Some(msg) = fault {
                return Err(Error::InvalidArgument(msg.into()));
            }
            if !map.in_order {
                // Rows were reordered: sort the column by its new rows.
                let mut entries: Vec<(I, f64)> =
                    idx.iter().copied().zip(vals.iter().copied()).collect();
                entries.sort_unstable_by_key(|e| e.0);
                for (k, (r, v)) in entries.into_iter().enumerate() {
                    idx[k] = r;
                    vals[k] = v;
                }
            }
            Ok(())
        })
}

fn check_pairs<I: SparseIndex>(expr: CscView<'_, I>, pairs: &[(usize, usize)]) -> Result<()> {
    if let Some(&(a, b)) = pairs
        .iter()
        .find(|&&(a, b)| a >= expr.n_cols() || b >= expr.n_cols())
    {
        return Err(Error::InvalidArgument(format!(
            "pair ({a}, {b}) out of range for {} cells",
            expr.n_cols()
        )));
    }
    Ok(())
}

/// Iterator over doublets in batches of at most `batch_size` columns.
///
/// Each batch is built in parallel; peak memory is one batch rather than
/// the whole doublet matrix.
pub struct DoubletBatches<'a, I> {
    expr: CscView<'a, I>,
    pairs: Vec<(usize, usize)>,
    batch_size: usize,
    next: usize,
}

impl<'a, I: SparseIndex> DoubletBatches<'a, I> {
    pub fn new(
        expr: CscView<'a, I>,
        n_doublets: usize,
        batch_size: usize,
        seed: u64,
    ) -> Result<Self> {
        if batch_size == 0 {
            return Err(Error::InvalidArgument("batch_size must be > 0".into()));
        }
        let pairs = sample_pairs(expr.n_cols(), n_doublets, seed)?;
        Ok(Self {
            expr,
            pairs,
            batch_size,
            next: 0,
        })
    }

    pub fn pairs(&self) -> &[(usize, usize)] {
        &self.pairs
    }
}

impl<I: SparseIndex> Iterator for DoubletBatches<'_, I> {
    type Item = Result<CscMatrix<I>>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.next >= self.pairs.len() {
            return None;
        }
        let end = (self.next + self.batch_size).min(self.pairs.len());
        let batch = build_doublets(self.expr, &self.pairs[self.next..end]);
        self.next = end;
        Some(batch)
    }
}

/// Merges two sorted sparse columns into their element-wise average.
fn average_columns<I: SparseIndex>(expr: CscView<'_, I>, a: usize, b: usize) -> (Vec<I>, Vec<f64>) {
    let capacity = expr.column(a).0.len() + expr.column(b).0.len();
    let mut indices = Vec::with_capacity(capacity);
    let mut values = Vec::with_capacity(capacity);
    merge_average(expr, a, b, |row, value| {
        indices.push(row);
        values.push(value);
    });
    (indices, values)
}

/// Calls `emit(row, value)` for each non-zero of the average of columns `a`
/// and `b`, in row order.
fn merge_average<I: SparseIndex>(
    expr: CscView<'_, I>,
    a: usize,
    b: usize,
    mut emit: impl FnMut(I, f64),
) {
    let (ia, va) = expr.column(a);
    let (ib, vb) = expr.column(b);
    let (mut i, mut j) = (0, 0);
    while i < ia.len() || j < ib.len() {
        let (row, sum) = if j == ib.len() || (i < ia.len() && ia[i] < ib[j]) {
            i += 1;
            (ia[i - 1], va[i - 1])
        } else if i == ia.len() || ib[j] < ia[i] {
            j += 1;
            (ib[j - 1], vb[j - 1])
        } else {
            i += 1;
            j += 1;
            (ia[i - 1], va[i - 1] + vb[j - 1])
        };
        emit(row, sum / 2.0);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 3 genes × 3 cells, laid out like R's dgCMatrix slots:
    /// cell0 = [2, 0, 4], cell1 = [0, 6, 2], cell2 = [0, 0, 0]
    const P: [i32; 4] = [0, 2, 4, 4];
    const I: [i32; 4] = [0, 2, 1, 2];
    const X: [f64; 4] = [2.0, 4.0, 6.0, 2.0];

    fn toy() -> CscView<'static, i32> {
        CscView::new(3, 3, &P, &I, &X).unwrap()
    }

    fn dense_col<T: SparseIndex>(m: &CscMatrix<T>, c: usize) -> Vec<f64> {
        (0..m.view().n_rows()).map(|r| m.view().get(r, c)).collect()
    }

    #[test]
    fn n_doublets_matches_doubletfinder() {
        // DoubletFinder: round(1000 / (1 - 0.25) - 1000) = 333
        assert_eq!(n_doublets_for_pn(1000, 0.25).unwrap(), 333);
        assert_eq!(n_doublets_for_pn(1000, 0.0).unwrap(), 0);
        assert!(n_doublets_for_pn(1000, 1.0).is_err());
    }

    #[test]
    fn doublet_is_average_of_parents() {
        let m = build_doublets(toy(), &[(0, 1), (0, 2), (1, 1)]).unwrap();
        assert_eq!(dense_col(&m, 0), vec![1.0, 3.0, 3.0]);
        assert_eq!(dense_col(&m, 1), vec![1.0, 0.0, 2.0]);
        assert_eq!(dense_col(&m, 2), vec![0.0, 6.0, 2.0]);
    }

    #[test]
    fn same_seed_same_doublets() {
        let a = simulate_doublets(toy(), 50, 7).unwrap();
        let b = simulate_doublets(toy(), 50, 7).unwrap();
        let c = simulate_doublets(toy(), 50, 8).unwrap();
        assert_eq!(a.pairs, b.pairs);
        assert_eq!(a.matrix, b.matrix);
        assert_ne!(a.pairs, c.pairs);
    }

    #[test]
    fn index_type_does_not_change_results() {
        let p: Vec<usize> = P.iter().map(|&v| v as usize).collect();
        let i: Vec<usize> = I.iter().map(|&v| v as usize).collect();
        let wide = CscView::new(3, 3, &p, &i, &X).unwrap();
        let a = simulate_doublets(toy(), 20, 5).unwrap();
        let b = simulate_doublets(wide, 20, 5).unwrap();
        assert_eq!(a.pairs, b.pairs);
        for c in 0..20 {
            assert_eq!(dense_col(&a.matrix, c), dense_col(&b.matrix, c));
        }
    }

    #[test]
    fn batches_concatenate_to_full_matrix() {
        let full = simulate_doublets(toy(), 10, 3).unwrap();
        let batches: Vec<_> = DoubletBatches::new(toy(), 10, 4, 3)
            .unwrap()
            .map(|b| b.unwrap())
            .collect();
        assert_eq!(
            batches
                .iter()
                .map(|b| b.view().n_cols())
                .collect::<Vec<_>>(),
            vec![4, 4, 2]
        );

        let mut col = 0;
        for batch in &batches {
            for c in 0..batch.view().n_cols() {
                assert_eq!(dense_col(batch, c), dense_col(&full.matrix, col));
                col += 1;
            }
        }
    }

    fn merged_block(
        pairs: &[(usize, usize)],
        cols: &[usize],
        rows: Option<&[usize]>,
    ) -> Result<CscMatrix<i32>> {
        let nnz = merged_nnz(toy(), pairs, cols, rows)?;
        let total = nnz.iter().sum::<usize>();
        let (mut p, mut i, mut x) = (
            vec![0i32; cols.len() + 1],
            vec![0i32; total],
            vec![0.0; total],
        );
        write_merged(toy(), pairs, cols, rows, &nnz, &mut p, &mut i, &mut x)?;
        CscMatrix::new(rows.map_or(3, <[usize]>::len), cols.len(), p, i, x)
    }

    #[test]
    fn merged_blocks_are_blocks_of_cbind_of_real_and_doublets() {
        let pairs = [(0, 1), (0, 2), (1, 1), (2, 2), (1, 0)];
        let doublets = build_doublets(toy(), &pairs).unwrap();
        let column = |c: usize| -> Vec<f64> {
            if c < 3 {
                (0..3).map(|r| toy().get(r, c)).collect()
            } else {
                dense_col(&doublets, c - 3)
            }
        };
        let all: Vec<usize> = (0..3 + pairs.len()).collect();
        let merged = merged_block(&pairs, &all, None).unwrap();
        for &c in &all {
            assert_eq!(dense_col(&merged, c), column(c));
        }
        // Real cells keep their slots and doublets are build_doublets()'s.
        let (_, d_idx, d_val) = doublets.clone().into_parts();
        let (m_p, m_idx, m_val) = merged.into_parts();
        assert_eq!(&m_p[..4], &P[..]);
        assert_eq!(&m_idx[..X.len()], &I[..]);
        assert_eq!(&m_idx[X.len()..], &d_idx[..]);
        assert_eq!(&m_val[X.len()..], &d_val[..]);

        // Any columns, and any rows in any order.
        let cols = [7, 0, 3, 3, 1];
        for rows in [vec![2, 0], vec![0, 2], vec![1], vec![]] {
            let block = merged_block(&pairs, &cols, Some(&rows)).unwrap();
            for (k, &c) in cols.iter().enumerate() {
                let want: Vec<f64> = rows.iter().map(|&r| column(c)[r]).collect();
                assert_eq!(dense_col(&block, k), want);
                let (idx, _) = block.view().column(k);
                assert!(idx.windows(2).all(|w| w[0] < w[1]));
            }
        }

        let row_nnz = merged_row_nnz(toy(), &pairs).unwrap();
        let want: Vec<usize> = (0..3)
            .map(|r| all.iter().filter(|&&c| column(c)[r] != 0.0).count())
            .collect();
        assert_eq!(row_nnz, want);

        let col_sums = merged_col_sums(toy(), &pairs).unwrap();
        let want: Vec<f64> = all.iter().map(|&c| column(c).iter().sum()).collect();
        assert_eq!(col_sums, want);

        assert!(merged_block(&pairs, &[8], None).is_err());
        assert!(merged_block(&pairs, &[0], Some(&[3])).is_err());
        assert!(merged_block(&pairs, &[0], Some(&[1, 1])).is_err());
        let nnz = merged_nnz(toy(), &pairs, &all, None).unwrap();
        let total = nnz.iter().sum::<usize>();
        let (mut p, mut i, mut x) = (
            vec![0i32; all.len() + 1],
            vec![0i32; total],
            vec![0.0; total - 1],
        );
        assert!(write_merged(toy(), &pairs, &all, None, &nnz, &mut p, &mut i, &mut x).is_err());
        let mut wrong = nnz.clone();
        wrong[0] += 1;
        wrong[1] -= 1;
        let mut x = vec![0.0; total];
        assert!(write_merged(toy(), &pairs, &all, None, &wrong, &mut p, &mut i, &mut x).is_err());
    }

    #[test]
    fn rejects_out_of_range_pairs() {
        assert!(build_doublets(toy(), &[(0, 3)]).is_err());
    }
}
