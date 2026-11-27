use crate::buffer::ByteInput;
use crate::exceptions::{format_err, index_io_err};
use crate::fasta::record::Record;
use pyo3::prelude::*;
use rammap::fasta::{FastxError, Reader as RustFastxReader};
use std::io::BufRead;
use std::path::PathBuf;
use std::sync::Mutex;

pub(crate) fn fastx_err_to_py(err: FastxError) -> PyErr {
    match err {
        FastxError::Io(io_err) => index_io_err(io_err.to_string()),
        other => format_err(other.to_string()),
    }
}

pub(crate) fn io_or_format_err(err: std::io::Error) -> PyErr {
    if err.kind() == std::io::ErrorKind::InvalidData {
        format_err(err.to_string())
    } else {
        index_io_err(err.to_string())
    }
}

/// Sequential reader for uncompressed or gzip-compressed FASTA/FASTQ files.
///
/// Supports direct iteration (`for rec in FastxReader(path):`) as well as
/// optional deterministic file-descriptor cleanup via `with FastxReader(path) as r:`.
#[pyclass(module = "rammappy._rammappy", frozen)]
pub struct FastxReader {
    reader: Mutex<Option<RustFastxReader<Box<dyn BufRead + Send>>>>,
}

#[pymethods]
impl FastxReader {
    #[new]
    fn new(py: Python<'_>, path: PathBuf) -> PyResult<Self> {
        let reader = py
            .detach(move || rammap::fasta::open(path))
            .map_err(io_or_format_err)?;
        Ok(Self {
            reader: Mutex::new(Some(reader)),
        })
    }

    /// Whether the underlying file handle has been explicitly closed.
    #[getter]
    fn closed(&self) -> PyResult<bool> {
        let guard = self
            .reader
            .lock()
            .map_err(|_| format_err("FastxReader lock poisoned"))?;
        Ok(guard.is_none())
    }

    /// Deterministically close the underlying OS file descriptor.
    fn close(&self) -> PyResult<()> {
        let mut guard = self
            .reader
            .lock()
            .map_err(|_| format_err("FastxReader lock poisoned"))?;
        *guard = None;
        Ok(())
    }

    fn __enter__(slf: PyRef<'_, Self>) -> PyResult<PyRef<'_, Self>> {
        if slf.closed()? {
            return Err(format_err("cannot enter closed FastxReader"));
        }
        Ok(slf)
    }

    #[pyo3(signature = (_exc_type=None, _exc_val=None, _exc_tb=None))]
    fn __exit__(
        &self,
        _exc_type: Option<&Bound<'_, PyAny>>,
        _exc_val: Option<&Bound<'_, PyAny>>,
        _exc_tb: Option<&Bound<'_, PyAny>>,
    ) -> PyResult<bool> {
        self.close()?;
        Ok(false)
    }

    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(&self, py: Python<'_>) -> PyResult<Option<Record>> {
        py.detach(|| {
            let mut guard = self
                .reader
                .lock()
                .map_err(|_| format_err("FastxReader lock poisoned"))?;
            let reader = guard
                .as_mut()
                .ok_or_else(|| format_err("I/O operation on closed FastxReader"))?;
            match reader.read_next() {
                Ok(Some(rec)) => Ok(Some(Record::from_rammap(rec))),
                Ok(None) => Ok(None),
                Err(err) => Err(fastx_err_to_py(err)),
            }
        })
    }

    /// Read records until cumulative bases reach or exceed `batch_size`.
    /// Returns `(records, is_eof)`.
    fn read_batch(&self, py: Python<'_>, batch_size: u64) -> PyResult<(Vec<Record>, bool)> {
        py.detach(|| {
            let mut guard = self
                .reader
                .lock()
                .map_err(|_| format_err("FastxReader lock poisoned"))?;
            let reader = guard
                .as_mut()
                .ok_or_else(|| format_err("I/O operation on closed FastxReader"))?;
            let (seqs, is_eof) = reader.read_batch(batch_size).map_err(fastx_err_to_py)?;
            let records = seqs
                .into_iter()
                .map(|(name, seq)| Record::from_name_seq(name, seq))
                .collect();
            Ok((records, is_eof))
        })
    }
}

/// Read all records from a FASTA/FASTQ file into memory.
#[pyfunction]
pub fn read_fasta(py: Python<'_>, path: PathBuf) -> PyResult<Vec<Record>> {
    py.detach(move || {
        let seqs = rammap::fasta::read_fasta(path).map_err(io_or_format_err)?;
        Ok(seqs
            .into_iter()
            .map(|(name, seq)| Record::from_name_seq(name, seq))
            .collect())
    })
}

/// Parse FASTA records directly from any contiguous 1D byte buffer (`bytes`,
/// `bytearray`, `memoryview`, or `mmap`).
#[pyfunction]
pub fn parse_fasta_bytes(py: Python<'_>, data: ByteInput) -> PyResult<Vec<Record>> {
    py.detach(|| {
        let seqs = rammap::fasta::parse_fasta_bytes(data.as_slice()).map_err(io_or_format_err)?;
        Ok(seqs
            .into_iter()
            .map(|(name, seq)| Record::from_name_seq(name, seq))
            .collect())
    })
}
