use crate::align::strand_py;
use crate::buffer::{ByteInput, ColumnBuffer};
use crate::exceptions::format_err;
use pyo3::exceptions::PyIndexError;
use pyo3::prelude::*;
use pyo3::types::PyMemoryView;
use rammap::align::sketch::{
    Minimizer as RustMinimizer, MinimizerSketcher as RustMinimizerSketcher,
    Sketcher as RustSketcherTrait,
};
use rammap::align::strobemer::RandstrobeSketcher as RustRandstrobeSketcher;
use rammap::align::syncmer::SyncmerSketcher as RustSyncmerSketcher;
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};

/// Single k-mer / strobemer seed with both decoded attributes and raw packed `(x, y)` words.
#[pyclass(module = "rammappy._rammappy", frozen, eq, skip_from_py_object)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Minimizer {
    #[pyo3(get)]
    pub x: u64,
    #[pyo3(get)]
    pub y: u64,
}

#[pymethods]
impl Minimizer {
    /// Canonical invertible 64-bit k-mer / strobemer hash (`x >> 8`).
    #[getter]
    fn hash(&self) -> u64 {
        self.x >> 8
    }

    /// Span of bases covered by the seed (`x & 0xFF`).
    #[getter]
    fn span(&self) -> u32 {
        (self.x & 0xFF) as u32
    }

    /// Encoded sequence coordinate (`(y as u32) >> 1`).
    #[getter]
    fn position(&self) -> u32 {
        (self.y as u32) >> 1
    }

    /// Canonical strand selected for this seed (`y & 1`).
    #[getter]
    fn strand<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        strand_py(py, (self.y & 1) == 0)
    }

    /// Reference/read numeric identifier stored in upper 32 bits of `y`.
    #[getter]
    fn rid(&self) -> u32 {
        (self.y >> 32) as u32
    }

    fn __repr__(&self) -> String {
        let s = if (self.y & 1) == 0 { "+" } else { "-" };
        format!(
            "Minimizer(pos={}, span={}, strand={:?}, hash=0x{:x})",
            self.position(),
            self.span(),
            s,
            self.hash()
        )
    }
}

pub(crate) struct SketchData {
    pub x: Vec<u64>,
    pub y: Vec<u64>,
    pub hashes: Vec<u64>,
    pub positions: Vec<u32>,
    pub spans: Vec<u8>,
    pub strands: Vec<i8>,
}

impl SketchData {
    fn from_raw(raw: Vec<RustMinimizer>) -> Self {
        let n = raw.len();
        let mut x = Vec::with_capacity(n);
        let mut y = Vec::with_capacity(n);
        let mut hashes = Vec::with_capacity(n);
        let mut positions = Vec::with_capacity(n);
        let mut spans = Vec::with_capacity(n);
        let mut strands = Vec::with_capacity(n);

        for m in raw {
            x.push(m.x);
            y.push(m.y);
            hashes.push(m.x >> 8);
            positions.push((m.y as u32) >> 1);
            spans.push((m.x & 0xFF) as u8);
            strands.push(if (m.y & 1) == 0 { 1 } else { -1 });
        }

        Self {
            x,
            y,
            hashes,
            positions,
            spans,
            strands,
        }
    }
}

/// Immutable sequence of sketched seeds supporting both `Sequence[Minimizer]`
/// indexing and zero-copy PEP 3118 `memoryview` columns.
#[pyclass(module = "rammappy._rammappy", frozen)]
pub struct Sketch {
    data: Arc<SketchData>,
}

#[pymethods]
impl Sketch {
    fn __len__(&self) -> usize {
        self.data.x.len()
    }

    fn __bool__(&self) -> bool {
        !self.data.x.is_empty()
    }

    fn __getitem__(&self, index: isize) -> PyResult<Minimizer> {
        let len = self.data.x.len() as isize;
        let idx = if index < 0 { len + index } else { index };
        if idx < 0 || idx >= len {
            return Err(PyIndexError::new_err("Sketch index out of range"));
        }
        let i = idx as usize;
        Ok(Minimizer {
            x: self.data.x[i],
            y: self.data.y[i],
        })
    }

    fn __iter__(&self) -> SketchIterator {
        SketchIterator {
            data: self.data.clone(),
            pos: AtomicUsize::new(0),
        }
    }

    /// Zero-copy `memoryview` (`format='Q'`, `uint64`) of raw `x` words.
    #[getter]
    fn x<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe { ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.x) }
    }

    /// Zero-copy `memoryview` (`format='Q'`, `uint64`) of raw `y` words.
    #[getter]
    fn y<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe { ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.y) }
    }

    /// Zero-copy `memoryview` (`format='Q'`, `uint64`) of seed hashes.
    #[getter]
    fn hashes<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe { ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.hashes) }
    }

    /// Zero-copy `memoryview` (`format='I'`, `uint32`) of seed positions.
    #[getter]
    fn positions<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe { ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.positions) }
    }

    /// Zero-copy `memoryview` (`format='B'`, `uint8`) of seed spans.
    #[getter]
    fn spans<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe { ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.spans) }
    }

    /// Zero-copy `memoryview` (`format='b'`, `int8`: `+1` Forward, `-1` Reverse) of seed strands.
    #[getter]
    fn strands<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe { ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.strands) }
    }

    fn __repr__(&self) -> String {
        format!("Sketch(len={})", self.data.x.len())
    }
}

#[pyclass(module = "rammappy._rammappy", frozen)]
pub struct SketchIterator {
    data: Arc<SketchData>,
    pos: AtomicUsize,
}

#[pymethods]
impl SketchIterator {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(&self) -> Option<Minimizer> {
        let i = self.pos.fetch_add(1, Ordering::Relaxed);
        if i < self.data.x.len() {
            Some(Minimizer {
                x: self.data.x[i],
                y: self.data.y[i],
            })
        } else {
            None
        }
    }
}

enum SketcherBackend {
    Minimizer(RustMinimizerSketcher),
    Syncmer(RustSyncmerSketcher),
    Randstrobe(RustRandstrobeSketcher),
}

// SAFETY: All three sketcher structs contain only `usize` and `bool` configuration fields.
unsafe impl Send for SketcherBackend {}
unsafe impl Sync for SketcherBackend {}

/// Abstract base class for sequence k-mer / strobemer sketchers.
#[pyclass(module = "rammappy._rammappy", frozen, subclass)]
pub struct Sketcher {
    backend: SketcherBackend,
}

#[pymethods]
impl Sketcher {
    /// K-mer (or strobe) length `k`.
    #[getter]
    fn k(&self) -> usize {
        match &self.backend {
            SketcherBackend::Minimizer(s) => s.k,
            SketcherBackend::Syncmer(s) => s.k,
            SketcherBackend::Randstrobe(s) => s.k,
        }
    }

    /// Extract seeds from any 1D contiguous byte buffer (`bytes`, `bytearray`, `memoryview`, `mmap`).
    #[pyo3(signature = (seq, *, rid=0))]
    fn sketch(&self, py: Python<'_>, seq: ByteInput, rid: usize) -> Sketch {
        let data = py.detach(|| {
            let bytes = seq.as_slice();
            let mut out = Vec::new();
            match &self.backend {
                SketcherBackend::Minimizer(s) => s.sketch(bytes, bytes.len(), rid, &mut out),
                SketcherBackend::Syncmer(s) => s.sketch(bytes, bytes.len(), rid, &mut out),
                SketcherBackend::Randstrobe(s) => s.sketch(bytes, bytes.len(), rid, &mut out),
            }
            SketchData::from_raw(out)
        });
        Sketch {
            data: Arc::new(data),
        }
    }
}

/// Sliding-window `(k, w)` minimizer sketcher.
#[pyclass(module = "rammappy._rammappy", frozen, extends = Sketcher)]
pub struct MinimizerSketcher {
    #[pyo3(get)]
    w: usize,
    #[pyo3(get)]
    is_hpc: bool,
}

#[pymethods]
impl MinimizerSketcher {
    #[new]
    #[pyo3(signature = (k, w, *, is_hpc=false))]
    fn new(k: usize, w: usize, is_hpc: bool) -> PyResult<PyClassInitializer<Self>> {
        if k == 0 || k > 28 {
            return Err(format_err(format!(
                "MinimizerSketcher k must be in 1..=28, got {k}"
            )));
        }
        if w == 0 || w >= 256 {
            return Err(format_err(format!(
                "MinimizerSketcher w must be in 1..=255, got {w}"
            )));
        }
        let inner = RustMinimizerSketcher { w, k, is_hpc };
        let base = Sketcher {
            backend: SketcherBackend::Minimizer(inner),
        };
        Ok(PyClassInitializer::from(base).add_subclass(Self { w, is_hpc }))
    }

    fn __repr__(slf: PyRef<'_, Self>) -> String {
        format!(
            "MinimizerSketcher(k={}, w={}, is_hpc={})",
            slf.as_super().k(),
            slf.w,
            slf.is_hpc
        )
    }
}

/// Open `(k, s)` syncmer sketcher.
#[pyclass(module = "rammappy._rammappy", frozen, extends = Sketcher)]
pub struct SyncmerSketcher {
    #[pyo3(get)]
    s: usize,
}

#[pymethods]
impl SyncmerSketcher {
    #[new]
    fn new(k: usize, s: usize) -> PyResult<PyClassInitializer<Self>> {
        if k <= 1 || k > 28 {
            return Err(format_err(format!(
                "SyncmerSketcher k must be in 2..=28, got {k}"
            )));
        }
        if s == 0 || s >= k {
            return Err(format_err(format!(
                "SyncmerSketcher s must be in 1..k (k={k}), got {s}"
            )));
        }
        let inner = RustSyncmerSketcher::new(k, s);
        let base = Sketcher {
            backend: SketcherBackend::Syncmer(inner),
        };
        Ok(PyClassInitializer::from(base).add_subclass(Self { s }))
    }

    fn __repr__(slf: PyRef<'_, Self>) -> String {
        format!("SyncmerSketcher(k={}, s={})", slf.as_super().k(), slf.s)
    }
}

/// Order-2 `(k, w_min, w_max)` randstrobe sketcher.
#[pyclass(module = "rammappy._rammappy", frozen, extends = Sketcher)]
pub struct RandstrobeSketcher {
    #[pyo3(get)]
    w_min: usize,
    #[pyo3(get)]
    w_max: usize,
}

#[pymethods]
impl RandstrobeSketcher {
    #[new]
    fn new(k: usize, w_min: usize, w_max: usize) -> PyResult<PyClassInitializer<Self>> {
        if k == 0 || k > 14 {
            return Err(format_err(format!(
                "RandstrobeSketcher k must be in 1..=14, got {k}"
            )));
        }
        if w_min < k {
            return Err(format_err(format!(
                "RandstrobeSketcher w_min ({w_min}) must be >= k ({k})"
            )));
        }
        if w_max < w_min {
            return Err(format_err(format!(
                "RandstrobeSketcher w_max ({w_max}) must be >= w_min ({w_min})"
            )));
        }
        let inner = RustRandstrobeSketcher::new(k, w_min, w_max);
        let base = Sketcher {
            backend: SketcherBackend::Randstrobe(inner),
        };
        Ok(PyClassInitializer::from(base).add_subclass(Self { w_min, w_max }))
    }

    fn __repr__(slf: PyRef<'_, Self>) -> String {
        format!(
            "RandstrobeSketcher(k={}, w_min={}, w_max={})",
            slf.as_super().k(),
            slf.w_min,
            slf.w_max
        )
    }
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<Minimizer>()?;
    m.add_class::<Sketch>()?;
    m.add_class::<SketchIterator>()?;
    m.add_class::<Sketcher>()?;
    m.add_class::<MinimizerSketcher>()?;
    m.add_class::<SyncmerSketcher>()?;
    m.add_class::<RandstrobeSketcher>()?;
    Ok(())
}
