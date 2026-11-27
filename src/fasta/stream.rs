use crate::buffer::ByteInput;
use crate::exceptions::format_err;
use crate::fasta::record::Record;
use pyo3::prelude::*;
use rammap::fasta::stream::{
    FastaStreamer as RustFastaStreamer, FastqStreamer as RustFastqStreamer,
};
use std::sync::Mutex;

pub(crate) enum StreamerBackend {
    Fasta(RustFastaStreamer),
    Fastq(RustFastqStreamer),
}

/// Abstract base class for chunk-fed streaming sequence parsers (`FastaStreamer`, `FastqStreamer`).
#[pyclass(module = "rammappy._rammappy", frozen, subclass)]
pub struct SequenceStreamer {
    backend: Mutex<StreamerBackend>,
    rna_to_dna: bool,
}

impl SequenceStreamer {
    fn with_backend(backend: StreamerBackend, rna_to_dna: bool) -> Self {
        Self {
            backend: Mutex::new(backend),
            rna_to_dna,
        }
    }
}

#[pymethods]
impl SequenceStreamer {
    /// Whether `U`/`u` bases are converted to `T`/`t` on ingest.
    #[getter]
    fn rna_to_dna(&self) -> bool {
        self.rna_to_dna
    }

    /// Feed an arbitrary chunk of bytes (`bytes`, `bytearray`, `memoryview`, `mmap`).
    fn push(&self, py: Python<'_>, chunk: ByteInput) -> PyResult<()> {
        py.detach(|| {
            let mut guard = self
                .backend
                .lock()
                .map_err(|_| format_err("SequenceStreamer lock poisoned"))?;
            match &mut *guard {
                StreamerBackend::Fasta(s) => s.push(chunk.as_slice()),
                StreamerBackend::Fastq(s) => s.push(chunk.as_slice()),
            }
            Ok(())
        })
    }

    /// Pop the next completed `Record` from the internal queue, if available.
    fn next_record(&self) -> PyResult<Option<Record>> {
        let mut guard = self
            .backend
            .lock()
            .map_err(|_| format_err("SequenceStreamer lock poisoned"))?;
        let next = match &mut *guard {
            StreamerBackend::Fasta(s) => s.next_record(),
            StreamerBackend::Fastq(s) => s.next_record(),
        };
        Ok(next.map(|(name, seq)| Record::from_name_seq(name, seq)))
    }

    /// Flush any trailing partial line and queue the final in-flight record.
    fn finalize(&self) -> PyResult<()> {
        let mut guard = self
            .backend
            .lock()
            .map_err(|_| format_err("SequenceStreamer lock poisoned"))?;
        match &mut *guard {
            StreamerBackend::Fasta(s) => s.finalize(),
            StreamerBackend::Fastq(s) => s.finalize(),
        }
        Ok(())
    }

    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(&self) -> PyResult<Option<Record>> {
        self.next_record()
    }
}

/// Chunk-fed streaming FASTA parser yielding `Record` instances.
#[pyclass(module = "rammappy._rammappy", frozen, extends = SequenceStreamer)]
pub struct FastaStreamer;

#[pymethods]
impl FastaStreamer {
    #[new]
    #[pyo3(signature = (*, rna_to_dna=true))]
    fn new(rna_to_dna: bool) -> PyClassInitializer<Self> {
        let inner = RustFastaStreamer::new().with_rna_to_dna(rna_to_dna);
        let base = SequenceStreamer::with_backend(StreamerBackend::Fasta(inner), rna_to_dna);
        PyClassInitializer::from(base).add_subclass(Self)
    }

    fn __repr__(slf: PyRef<'_, Self>) -> String {
        format!("FastaStreamer(rna_to_dna={})", slf.as_super().rna_to_dna)
    }
}

/// Chunk-fed streaming FASTQ parser yielding `Record` instances.
#[pyclass(module = "rammappy._rammappy", frozen, extends = SequenceStreamer)]
pub struct FastqStreamer;

#[pymethods]
impl FastqStreamer {
    #[new]
    #[pyo3(signature = (*, rna_to_dna=true))]
    fn new(rna_to_dna: bool) -> PyClassInitializer<Self> {
        let inner = RustFastqStreamer::new().with_rna_to_dna(rna_to_dna);
        let base = SequenceStreamer::with_backend(StreamerBackend::Fastq(inner), rna_to_dna);
        PyClassInitializer::from(base).add_subclass(Self)
    }

    fn __repr__(slf: PyRef<'_, Self>) -> String {
        format!("FastqStreamer(rna_to_dna={})", slf.as_super().rna_to_dna)
    }
}
