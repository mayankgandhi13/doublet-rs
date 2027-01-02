//! Dense matrices kept in a file instead of R's memory.
//!
//! Seurat's PCA reads the scaled matrix of the variable features whole: at
//! 250,000 deep cells and their 83,333 artificial doublets that matrix takes
//! 5 GiB. Here it is written to a file a block of rows at a time and mapped
//! back into memory as an R double vector (ALTREP), so Seurat's own C++ runs
//! on exactly the values and layout it would get from an R matrix, while the
//! operating system keeps in memory only the pages being read and can drop
//! them again whenever memory is short.
//!
//! Rows arrive as blocks of R matrices (rows x cells, as Seurat's
//! `ScaleData()` returns them) and are appended to a first file one row after
//! another, so every write is sequential. The finished matrix is then built
//! by blocks of columns into the column-major layout R uses. The mapping is
//! private (copy-on-write): R or Seurat may write into it, which changes only
//! their own copy of the pages written, never the file.

use std::fmt;
use std::fs::{File, OpenOptions};
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::{Arc, OnceLock};

use extendr_api::prelude::*;
use extendr_api::{Error, Result, SEXP};
use memmap2::{MmapMut, MmapOptions};

fn io_fail(what: &str, path: &Path, err: io::Error) -> Error {
    Error::Other(format!("{what} {}: {err}", path.display()))
}

/// Writes out the pages of `file` and drops them from the page cache, so
/// that written data never piles up in memory (under a cgroup memory limit,
/// dirty pages count against it until they reach the disk).
fn settle(file: &File) -> io::Result<()> {
    file.sync_data()?;
    #[cfg(target_os = "linux")]
    {
        use std::os::unix::io::AsRawFd;
        // Advisory only: failure leaves the pages in the cache, as usual.
        unsafe {
            libc::posix_fadvise(file.as_raw_fd(), 0, 0, libc::POSIX_FADV_DONTNEED);
        }
    }
    Ok(())
}

/// Gives back the disk space of `len` bytes of `file` from `offset` (Linux;
/// advisory: where the file system cannot, the space stays in use until the
/// file is removed). The bytes read as zeros afterwards.
fn release(file: &File, offset: u64, len: u64) {
    #[cfg(target_os = "linux")]
    {
        use std::os::unix::io::AsRawFd;
        unsafe {
            libc::fallocate(
                file.as_raw_fd(),
                libc::FALLOC_FL_PUNCH_HOLE | libc::FALLOC_FL_KEEP_SIZE,
                offset as libc::off_t,
                len as libc::off_t,
            );
        }
    }
    #[cfg(not(target_os = "linux"))]
    let _ = (file, offset, len);
}

#[cfg(unix)]
fn read_exact_at(file: &File, buf: &mut [u8], offset: u64) -> io::Result<()> {
    use std::os::unix::fs::FileExt;
    file.read_exact_at(buf, offset)
}

#[cfg(windows)]
fn read_exact_at(file: &File, mut buf: &mut [u8], mut offset: u64) -> io::Result<()> {
    use std::os::windows::fs::FileExt;
    while !buf.is_empty() {
        let n = file.seek_read(buf, offset)?;
        if n == 0 {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "file too short",
            ));
        }
        buf = &mut buf[n..];
        offset += n as u64;
    }
    Ok(())
}

fn as_bytes(values: &[f64]) -> &[u8] {
    // f64 has no padding and every byte pattern is a valid u8.
    unsafe {
        std::slice::from_raw_parts(values.as_ptr().cast::<u8>(), std::mem::size_of_val(values))
    }
}

fn as_bytes_mut(values: &mut [f64]) -> &mut [u8] {
    // Every byte pattern is a valid f64.
    unsafe {
        std::slice::from_raw_parts_mut(
            values.as_mut_ptr().cast::<u8>(),
            std::mem::size_of_val(values),
        )
    }
}

/// Rows of a matrix being written, each row's values for every column
/// stored one after another. Its file is removed when it is dropped.
#[derive(Debug)]
pub struct RowWriter {
    file: Option<BufWriter<File>>,
    path: PathBuf,
    ncol: usize,
    nrow: usize,
    row: Vec<f64>,
}

impl Drop for RowWriter {
    fn drop(&mut self) {
        self.file.take();
        let _ = std::fs::remove_file(&self.path);
    }
}

impl RowWriter {
    fn create(path: PathBuf, ncol: usize) -> Result<Self> {
        let file = File::create(&path).map_err(|e| io_fail("cannot create", &path, e))?;
        Ok(RowWriter {
            file: Some(BufWriter::with_capacity(1 << 20, file)),
            path,
            ncol,
            nrow: 0,
            row: vec![0.0; ncol],
        })
    }

    /// Appends the rows `r` of the column-major `block` (`nrow` x ncol)
    /// for which `keep[r]` is true.
    fn append(&mut self, block: &[f64], nrow: usize, keep: &[bool]) -> Result<()> {
        if block.len() != nrow * self.ncol || keep.len() != nrow {
            return Err(Error::Other(
                "block does not match the matrix being written".into(),
            ));
        }
        let file = self
            .file
            .as_mut()
            .ok_or_else(|| Error::Other("matrix already finished".into()))?;
        let fail = |e| io_fail("cannot write", &self.path, e);
        for r in (0..nrow).filter(|&r| keep[r]) {
            for (j, v) in self.row.iter_mut().enumerate() {
                *v = block[r + j * nrow];
            }
            file.write_all(as_bytes(&self.row)).map_err(fail)?;
            self.nrow += 1;
        }
        file.flush().map_err(fail)?;
        settle(file.get_ref()).map_err(fail)
    }

    /// Writes the matrix in column-major order to `path`, a block of
    /// columns at a time, and removes the row file.
    fn finish(&mut self, path: &Path) -> Result<()> {
        let rows_file = self
            .file
            .take()
            .ok_or_else(|| Error::Other("matrix already finished".into()))?;
        let rows_file = rows_file
            .into_inner()
            .map_err(|e| io_fail("cannot write", &self.path, e.into_error()))?;
        settle(&rows_file).map_err(|e| io_fail("cannot write", &self.path, e))?;
        drop(rows_file);
        let rows_file = OpenOptions::new()
            .read(true)
            .write(true)
            .open(&self.path)
            .map_err(|e| io_fail("cannot read", &self.path, e))?;

        let (nrow, ncol) = (self.nrow, self.ncol);
        let out = File::create(path).map_err(|e| io_fail("cannot create", path, e))?;
        let mut out = BufWriter::with_capacity(1 << 20, out);
        // Blocks of about 64 MB: `rows` holds them row by row as read,
        // `cols` column by column as written.
        let width = ((1usize << 23) / nrow.max(1)).clamp(1, ncol.max(1));
        let mut rows = vec![0.0f64; nrow * width];
        let mut cols = vec![0.0f64; nrow * width];
        let mut start = 0;
        while start < ncol {
            let w = width.min(ncol - start);
            for r in 0..nrow {
                let offset = ((r * ncol + start) * 8) as u64;
                read_exact_at(
                    &rows_file,
                    as_bytes_mut(&mut rows[r * w..(r + 1) * w]),
                    offset,
                )
                .map_err(|e| io_fail("cannot read", &self.path, e))?;
            }
            for j in 0..w {
                for r in 0..nrow {
                    cols[j * nrow + r] = rows[r * w + j];
                }
            }
            out.write_all(as_bytes(&cols[..nrow * w]))
                .map_err(|e| io_fail("cannot write", path, e))?;
            out.flush().map_err(|e| io_fail("cannot write", path, e))?;
            settle(out.get_ref()).map_err(|e| io_fail("cannot write", path, e))?;
            start += w;
            // The columns written are no longer needed in the row file: give
            // their disk space back, so the two files together take about
            // the matrix's size rather than twice it.
            for r in 0..nrow {
                release(&rows_file, (r * ncol * 8) as u64, (start * 8) as u64);
            }
        }
        drop(rows_file);
        let _ = std::fs::remove_file(&self.path);
        Ok(())
    }
}

/// Values of a vector being written one block after another. Its file is
/// removed when it is dropped, unless it was mapped (see [`mapped_vector`]).
#[derive(Debug)]
pub struct VecWriter {
    file: Option<BufWriter<File>>,
    path: PathBuf,
    len: usize,
    mapped: bool,
}

impl Drop for VecWriter {
    fn drop(&mut self) {
        self.file.take();
        if !self.mapped {
            let _ = std::fs::remove_file(&self.path);
        }
    }
}

impl VecWriter {
    fn create(path: PathBuf) -> Result<Self> {
        let file = File::create(&path).map_err(|e| io_fail("cannot create", &path, e))?;
        Ok(VecWriter {
            file: Some(BufWriter::with_capacity(1 << 20, file)),
            path,
            len: 0,
            mapped: false,
        })
    }

    fn append(&mut self, values: &[f64]) -> Result<()> {
        let file = self
            .file
            .as_mut()
            .ok_or_else(|| Error::Other("vector already finished".into()))?;
        let fail = |e| io_fail("cannot write", &self.path, e);
        file.write_all(as_bytes(values)).map_err(fail)?;
        file.flush().map_err(fail)?;
        settle(file.get_ref()).map_err(fail)?;
        self.len += values.len();
        Ok(())
    }

    /// Closes the file and maps it.
    fn finish(&mut self) -> Result<Robj> {
        let file = self
            .file
            .take()
            .ok_or_else(|| Error::Other("vector already finished".into()))?;
        let file = file
            .into_inner()
            .map_err(|e| io_fail("cannot write", &self.path, e.into_error()))?;
        settle(&file).map_err(|e| io_fail("cannot write", &self.path, e))?;
        drop(file);
        self.mapped = true;
        mapped_vector(self.path.clone(), self.len)
    }
}

/// A file of f64 values mapped into memory; the file is removed once the
/// mapping is gone.
struct MappedFile {
    map: Option<MmapMut>,
    len: usize,
    path: PathBuf,
}

impl Drop for MappedFile {
    fn drop(&mut self) {
        // Unmap before removing: Windows cannot remove a mapped file.
        self.map.take();
        let _ = std::fs::remove_file(&self.path);
    }
}

/// State of the ALTREP vector over a [`MappedFile`].
#[derive(Clone)]
pub struct MappedReals(Arc<MappedFile>);

impl fmt::Debug for MappedReals {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "doubletrs file-backed doubles: {} values in {}",
            self.0.len,
            self.0.path.display()
        )
    }
}

impl MappedReals {
    fn ptr(&self) -> *mut u8 {
        match &self.0.map {
            Some(map) if self.0.len > 0 => map.as_ptr() as *mut u8,
            // A zero-length vector: any non-null, aligned pointer.
            _ => std::ptr::NonNull::<f64>::dangling().as_ptr().cast(),
        }
    }

    fn values(&self) -> &[f64] {
        unsafe { std::slice::from_raw_parts(self.ptr().cast::<f64>(), self.0.len) }
    }

    /// The state of the ALTREP vector `x` of this class.
    unsafe fn of<'a>(x: SEXP) -> &'a MappedReals {
        let state = extendr_ffi::R_ExternalPtrAddr(extendr_ffi::R_altrep_data1(x));
        &*(state as *const MappedReals)
    }
}

impl AltrepImpl for MappedReals {
    fn length(&self) -> usize {
        self.0.len
    }

    unsafe fn dataptr(x: SEXP, _writeable: bool) -> *mut u8 {
        Self::of(x).ptr()
    }

    unsafe fn dataptr_or_null(x: SEXP) -> *const u8 {
        Self::of(x).ptr()
    }
}

impl AltRealImpl for MappedReals {
    fn elt(&self, index: usize) -> Rfloat {
        self.values()[index].into()
    }

    fn get_region(&self, index: usize, data: &mut [Rfloat]) -> usize {
        let values = self.values();
        let n = data.len().min(values.len().saturating_sub(index));
        for (d, v) in data.iter_mut().zip(&values[index..index + n]) {
            *d = (*v).into();
        }
        n
    }
}

/// The ALTREP class, made once per session (R keeps it registered).
fn mapped_class() -> Robj {
    static CLASS: OnceLock<usize> = OnceLock::new();
    let sexp = *CLASS.get_or_init(|| {
        let class =
            Altrep::make_altreal_class::<MappedReals>("doubletrs_file_doubles", "doubletrs");
        // extendr's default serialized state is R's NULL, which R writes as
        // the state of an ALTREP object and cannot read back. A C NULL makes
        // R serialize the values as an ordinary double vector instead, so a
        // saved object needs neither the file nor doubletrs to be read.
        unsafe extern "C" fn plain_state(_x: SEXP) -> SEXP {
            std::ptr::null_mut()
        }
        unsafe {
            extendr_ffi::R_set_altrep_Serialized_state_method(
                extendr_ffi::R_altrep_class_t { ptr: class.get() },
                Some(plain_state),
            );
            class.get() as usize
        }
    });
    unsafe { Robj::from_sexp(sexp as SEXP) }
}

/// An R double vector of the `len` values in the file `path`, mapped into
/// memory; the file is removed once R collects the vector (or if mapping
/// fails).
fn mapped_vector(path: PathBuf, len: usize) -> Result<Robj> {
    let map = if len > 0 {
        let mapped = OpenOptions::new()
            .read(true)
            .open(&path)
            .and_then(|file| unsafe { MmapOptions::new().len(len * 8).map_copy(&file) });
        match mapped {
            Ok(map) => Some(map),
            Err(e) => {
                let _ = std::fs::remove_file(&path);
                return Err(io_fail("cannot map", &path, e));
            }
        }
    } else {
        None
    };
    let state = MappedReals(Arc::new(MappedFile { map, len, path }));
    Ok(Altrep::from_state_and_class(state, mapped_class(), false).into_robj())
}

/// Starts a vector whose values are written to `path`.
#[extendr]
fn rs_disk_vector_writer(path: &str) -> Result<ExternalPtr<VecWriter>> {
    Ok(ExternalPtr::new(VecWriter::create(PathBuf::from(path))?))
}

/// Appends the numeric vector `values`.
#[extendr]
fn rs_disk_append(mut writer: ExternalPtr<VecWriter>, values: Robj) -> Result<()> {
    let values = values
        .as_real_slice()
        .ok_or_else(|| Error::Other("`values` must be double".into()))?;
    writer.append(values)
}

/// The written values as an R numeric vector whose values stay in the file.
/// The file is removed when R collects the vector.
#[extendr]
fn rs_disk_vector(mut writer: ExternalPtr<VecWriter>) -> Result<Robj> {
    writer.finish()
}

/// Starts a matrix of `ncol` columns whose rows are written to `path`.
#[extendr]
fn rs_disk_writer(path: &str, ncol: i32) -> Result<ExternalPtr<RowWriter>> {
    let ncol =
        usize::try_from(ncol).map_err(|_| Error::Other("`ncol` must be non-negative".into()))?;
    Ok(ExternalPtr::new(RowWriter::create(
        PathBuf::from(path),
        ncol,
    )?))
}

/// Appends the rows of the numeric matrix `block` (rows x ncol) that
/// `keep` marks.
#[extendr]
fn rs_disk_write_rows(
    mut writer: ExternalPtr<RowWriter>,
    block: RMatrix<f64>,
    keep: Logicals,
) -> Result<()> {
    let keep: Vec<bool> = keep.iter().map(|k| k.is_true()).collect();
    if block.ncols() != writer.ncol {
        return Err(Error::Other(format!(
            "block has {} columns, not {}",
            block.ncols(),
            writer.ncol
        )));
    }
    let nrow = block.nrows();
    writer.append(block.data(), nrow, &keep)
}

/// The written rows as an R numeric matrix whose values stay in the file
/// `path`, with the given `dimnames` and `feature.var` attribute. The file is
/// removed when R collects the matrix.
#[extendr]
fn rs_disk_matrix(
    mut writer: ExternalPtr<RowWriter>,
    path: &str,
    dimnames: Robj,
    feature_var: Robj,
) -> Result<Robj> {
    let path = PathBuf::from(path);
    writer.finish(&path)?;
    let (nrow, ncol) = (writer.nrow, writer.ncol);
    let mut x = mapped_vector(path, nrow * ncol)?;
    let dim = i32::try_from(ncol)
        .ok()
        .zip(i32::try_from(nrow).ok())
        .ok_or_else(|| Error::Other("matrix too large".into()))?;
    x.set_attrib("dim", [dim.1, dim.0])?;
    if !dimnames.is_null() {
        x.set_attrib("dimnames", dimnames)?;
    }
    if !feature_var.is_null() {
        x.set_attrib("feature.var", feature_var)?;
    }
    Ok(x)
}

/// Moves the values of the R vector `x` (double or integer) into the file
/// `path` where they are: the whole memory pages inside its data are written
/// to the file, which is then mapped over those same pages (private,
/// writable) and removed from the directory. R sees the same vector at the
/// same address with the same values, and may still write into it (writes
/// change only the process's own copy of a page); but the operating system
/// can now drop the pages whenever memory is short and read them back from
/// the file, instead of holding them as the process's own memory. The file's
/// space is freed when R frees the vector. Only the pages wholly inside the
/// data are moved, never R's header or the allocator's, and only for data of
/// 64 MiB or more, which the C allocator always maps on its own and returns
/// with munmap(). Returns the number of bytes moved: 0 when nothing was done
/// (ALTREP vectors, small vectors, or other systems than Linux).
#[extendr]
fn rs_page_out(x: Robj, path: &str) -> Result<f64> {
    let width = match x.rtype() {
        Rtype::Doubles => 8,
        Rtype::Integers => 4,
        _ => {
            return Err(Error::Other(
                "`x` must be a double or integer vector".into(),
            ))
        }
    };
    page_out(&x, width, Path::new(path))
}

#[cfg(target_os = "linux")]
fn page_out(x: &Robj, width: usize, path: &Path) -> Result<f64> {
    use std::os::unix::io::AsRawFd;

    let sexp = unsafe { x.get() };
    if unsafe { extendr_ffi::ALTREP(sexp) } != 0 {
        return Ok(0.0);
    }
    let len = unsafe { extendr_ffi::Rf_xlength(sexp) } as usize * width;
    let start = unsafe { extendr_ffi::DATAPTR_RO(sexp) } as usize;
    let page = match unsafe { libc::sysconf(libc::_SC_PAGESIZE) } {
        p if p > 0 => p as usize,
        _ => return Ok(0.0),
    };
    let first = (start + page - 1) / page * page;
    let end = (start + len) / page * page;
    if end <= first || end - first < 1 << 26 {
        return Ok(0.0);
    }
    let n = end - first;
    let mut file = OpenOptions::new()
        .read(true)
        .write(true)
        .create_new(true)
        .open(path)
        .map_err(|e| io_fail("cannot create", path, e))?;
    // The values, as they are now: nothing else runs while this does.
    let bytes = unsafe { std::slice::from_raw_parts(first as *const u8, n) };
    let written = bytes.chunks(1 << 26).try_for_each(|chunk| {
        file.write_all(chunk)?;
        settle(&file)
    });
    if let Err(e) = written {
        drop(file);
        let _ = std::fs::remove_file(path);
        return Err(io_fail("cannot write", path, e));
    }
    let mapped = unsafe {
        libc::mmap(
            first as *mut libc::c_void,
            n,
            libc::PROT_READ | libc::PROT_WRITE,
            libc::MAP_PRIVATE | libc::MAP_FIXED,
            file.as_raw_fd(),
            0,
        )
    };
    let _ = std::fs::remove_file(path);
    if mapped == libc::MAP_FAILED || mapped as usize != first {
        return Err(io_fail("cannot map", path, io::Error::last_os_error()));
    }
    Ok(n as f64)
}

#[cfg(not(target_os = "linux"))]
fn page_out(_x: &Robj, _width: usize, _path: &Path) -> Result<f64> {
    Ok(0.0)
}

extendr_module! {
    mod ondisk;
    fn rs_disk_vector_writer;
    fn rs_disk_append;
    fn rs_disk_vector;
    fn rs_disk_writer;
    fn rs_disk_write_rows;
    fn rs_disk_matrix;
    fn rs_page_out;
}
