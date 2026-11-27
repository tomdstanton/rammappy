use crate::buffer::{ByteInput, ColumnBuffer, fill_readonly_byte_buffer};
use crate::exceptions::format_err;
use pyo3::ffi;
use pyo3::prelude::*;
use pyo3::types::{PyBytes, PyMemoryView};
use rammap::fasta::Record as RustRecord;
use std::ffi::c_int;
use std::sync::Arc;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RecordData {
    pub name: Vec<u8>,
    pub description: Option<Vec<u8>>,
    pub sequence: Vec<u8>,
    pub quality: Option<Vec<u8>>,
}

/// An immutable FASTA/FASTQ sequence record supporting the PEP 3118 buffer protocol.
#[pyclass(module = "rammappy._rammappy", frozen, eq, skip_from_py_object)]
#[derive(Clone, Debug)]
pub struct Record {
    pub(crate) data: Arc<RecordData>,
    shape: [isize; 1],
    strides: [isize; 1],
}

impl PartialEq for Record {
    fn eq(&self, other: &Self) -> bool {
        self.data == other.data
    }
}

impl Record {
    pub fn from_data(data: RecordData) -> Self {
        let len = data.sequence.len() as isize;
        Self {
            data: Arc::new(data),
            shape: [len],
            strides: [1],
        }
    }

    pub fn from_rammap(rec: RustRecord) -> Self {
        Self::from_data(RecordData {
            name: rec.name().as_bytes().to_vec(),
            description: rec.description().map(|d| d.as_bytes().to_vec()),
            sequence: rec.sequence().to_vec(),
            quality: rec.quality().map(|q| q.to_vec()),
        })
    }

    pub fn from_name_seq(name: String, sequence: Vec<u8>) -> Self {
        Self::from_data(RecordData {
            name: name.into_bytes(),
            description: None,
            sequence,
            quality: None,
        })
    }
}

#[pymethods]
impl Record {
    #[new]
    #[pyo3(signature = (name, sequence, *, description=None, quality=None))]
    fn new(
        name: ByteInput,
        sequence: ByteInput,
        description: Option<ByteInput>,
        quality: Option<ByteInput>,
    ) -> PyResult<Self> {
        let seq_slice = sequence.as_slice();
        if let Some(ref q) = quality
            && q.as_slice().len() != seq_slice.len()
        {
            return Err(format_err(format!(
                "Record quality length ({}) must match sequence length ({})",
                q.as_slice().len(),
                seq_slice.len()
            )));
        }
        Ok(Self::from_data(RecordData {
            name: name.as_slice().to_vec(),
            description: description.map(|d| d.as_slice().to_vec()),
            sequence: seq_slice.to_vec(),
            quality: quality.map(|q| q.as_slice().to_vec()),
        }))
    }

    #[getter]
    fn name<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        PyBytes::new(py, &self.data.name)
    }

    #[getter]
    fn description<'py>(&self, py: Python<'py>) -> Option<Bound<'py, PyBytes>> {
        self.data.description.as_ref().map(|d| PyBytes::new(py, d))
    }

    #[getter]
    fn sequence<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        PyBytes::new(py, &self.data.sequence)
    }

    #[getter]
    fn quality<'py>(&self, py: Python<'py>) -> Option<Bound<'py, PyBytes>> {
        self.data.quality.as_ref().map(|q| PyBytes::new(py, q))
    }

    /// Zero-copy read-only `memoryview` over the record's sequence bytes.
    #[getter]
    fn sequence_view<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe { ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.sequence) }
    }

    /// Zero-copy read-only `memoryview` over the record's quality bytes, if present.
    #[getter]
    fn quality_view<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyMemoryView>>> {
        match self.data.quality {
            Some(ref q) => Ok(Some(unsafe {
                ColumnBuffer::memoryview_from_slice(py, self.data.clone(), q)?
            })),
            None => Ok(None),
        }
    }

    fn __len__(&self) -> usize {
        self.data.sequence.len()
    }

    fn __repr__(&self) -> String {
        format!(
            "Record(name={:?}, len={})",
            String::from_utf8_lossy(&self.data.name),
            self.data.sequence.len()
        )
    }

    unsafe fn __getbuffer__(
        slf: Bound<'_, Self>,
        view: *mut ffi::Py_buffer,
        flags: c_int,
    ) -> PyResult<()> {
        let inner = slf.get();
        let seq = inner.data.sequence.as_slice();
        let shape = &inner.shape;
        let strides = &inner.strides;
        unsafe { fill_readonly_byte_buffer(&slf, view, flags, seq, shape, strides) }
    }
}
