use crate::align::{CigarElement, format_bam_cigar_words};
use crate::buffer::{ByteInput, ColumnBuffer};
use crate::exceptions::format_err;
use crate::fasta::record::{Record, RecordData};
use crate::pool::ExecutionPool;
use pyo3::exceptions::{PyIndexError, PyTypeError};
use pyo3::prelude::*;
use pyo3::sync::PyOnceLock;
use pyo3::types::{PyBytes, PyMemoryView, PyTuple};
use rammap::align::dp::{
    self, APPROX_DROP, APPROX_MAX, DEFAULT_DP_CACHE_CAP_MB, DP_CACHE_UNBOUNDED, DpResult,
    EXTENSION_ONLY, NEG_INF, REV_CIGAR, SimdCap as RustSimdCap,
};
use rammap::align::extend::build_scoring_matrix_full;
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};

struct CachedDpEnums {
    dp_mode_cls: Py<PyAny>,
    dp_modes: [Py<PyAny>; 4],
    simd_cap_cls: Py<PyAny>,
}

static DP_ENUMS: PyOnceLock<CachedDpEnums> = PyOnceLock::new();

fn dp_enums(py: Python<'_>) -> PyResult<&CachedDpEnums> {
    DP_ENUMS.get_or_try_init(py, || -> PyResult<CachedDpEnums> {
        let m = py.import("rammappy.dp")?;
        let mode_cls = m.getattr("DpMode")?;
        let dp_modes = [
            mode_cls.getattr("Global")?.unbind(),
            mode_cls.getattr("Local")?.unbind(),
            mode_cls.getattr("SemiGlobal")?.unbind(),
            mode_cls.getattr("Extension")?.unbind(),
        ];
        let simd_cap_cls = m.getattr("SimdCap")?.unbind();
        Ok(CachedDpEnums {
            dp_mode_cls: mode_cls.unbind(),
            dp_modes,
            simd_cap_cls,
        })
    })
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DpModeCode {
    Global = 0,
    Local = 1,
    SemiGlobal = 2,
    Extension = 3,
}

impl<'a, 'py> FromPyObject<'a, 'py> for DpModeCode {
    type Error = PyErr;

    fn extract(obj: Borrowed<'a, 'py, PyAny>) -> Result<Self, Self::Error> {
        let py = obj.py();
        let enums = dp_enums(py)?;
        if !obj.is_instance(enums.dp_mode_cls.bind(py))? {
            return Err(PyTypeError::new_err("expected DpMode"));
        }
        let code: u8 = obj.extract()?;
        match code {
            0 => Ok(Self::Global),
            1 => Ok(Self::Local),
            2 => Ok(Self::SemiGlobal),
            3 => Ok(Self::Extension),
            _ => Err(PyTypeError::new_err("unknown DpMode discriminant")),
        }
    }
}

/// Set the per-process cap (in MiB) on retained per-thread DP scratch buffers (`0` = unbounded).
#[pyfunction]
fn set_dp_cache_cap_mb(mb: usize) {
    dp::set_dp_cache_cap_mb(mb);
}

/// Set the process-global SIMD width cap (`SimdCap.Auto`, `Avx2`, `Sse`, or `Scalar`).
#[pyfunction]
fn set_simd_cap(py: Python<'_>, cap: &Bound<'_, PyAny>) -> PyResult<()> {
    let enums = dp_enums(py)?;
    if !cap.is_instance(enums.simd_cap_cls.bind(py))? {
        return Err(PyTypeError::new_err("expected SimdCap"));
    }
    let code: u8 = cap.extract()?;
    let rust_cap = match code {
        0 => RustSimdCap::Auto,
        1 => RustSimdCap::Avx2,
        2 => RustSimdCap::Sse,
        3 => RustSimdCap::Scalar,
        _ => return Err(PyTypeError::new_err("unknown SimdCap discriminant")),
    };
    dp::set_simd_cap(rust_cap);
    Ok(())
}

/// Immutable single- or dual-affine scoring parameters for pairwise SIMD DP alignment.
#[pyclass(module = "rammappy._rammappy", frozen, eq, from_py_object)]
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DpScoring {
    #[pyo3(get)]
    pub match_score: i32,
    #[pyo3(get)]
    pub mismatch_penalty: i32,
    #[pyo3(get)]
    pub gap_open: i32,
    #[pyo3(get)]
    pub gap_extend: i32,
    #[pyo3(get)]
    pub gap_open2: i32,
    #[pyo3(get)]
    pub gap_extend2: i32,
    #[pyo3(get)]
    pub ambig_penalty: i32,
}

impl Default for DpScoring {
    fn default() -> Self {
        Self {
            match_score: 2,
            mismatch_penalty: 4,
            gap_open: 4,
            gap_extend: 2,
            gap_open2: 0,
            gap_extend2: 0,
            ambig_penalty: 1,
        }
    }
}

impl DpScoring {
    fn validate(&self) -> PyResult<()> {
        for (name, val) in [
            ("match_score", self.match_score),
            ("mismatch_penalty", self.mismatch_penalty),
            ("gap_open", self.gap_open),
            ("gap_extend", self.gap_extend),
            ("gap_open2", self.gap_open2),
            ("gap_extend2", self.gap_extend2),
            ("ambig_penalty", self.ambig_penalty),
        ] {
            if !(0..=127).contains(&val) {
                return Err(format_err(format!(
                    "DpScoring.{name} must be in 0..=127, got {val}"
                )));
            }
        }
        Ok(())
    }
}

#[pymethods]
impl DpScoring {
    #[new]
    #[pyo3(signature = (
        *,
        match_score=None,
        mismatch_penalty=None,
        gap_open=None,
        gap_extend=None,
        gap_open2=None,
        gap_extend2=None,
        ambig_penalty=None,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        match_score: Option<i32>,
        mismatch_penalty: Option<i32>,
        gap_open: Option<i32>,
        gap_extend: Option<i32>,
        gap_open2: Option<i32>,
        gap_extend2: Option<i32>,
        ambig_penalty: Option<i32>,
    ) -> PyResult<Self> {
        Self::default().replace(
            match_score,
            mismatch_penalty,
            gap_open,
            gap_extend,
            gap_open2,
            gap_extend2,
            ambig_penalty,
        )
    }

    #[pyo3(signature = (
        *,
        match_score=None,
        mismatch_penalty=None,
        gap_open=None,
        gap_extend=None,
        gap_open2=None,
        gap_extend2=None,
        ambig_penalty=None,
    ))]
    #[allow(clippy::too_many_arguments)]
    pub fn replace(
        &self,
        match_score: Option<i32>,
        mismatch_penalty: Option<i32>,
        gap_open: Option<i32>,
        gap_extend: Option<i32>,
        gap_open2: Option<i32>,
        gap_extend2: Option<i32>,
        ambig_penalty: Option<i32>,
    ) -> PyResult<Self> {
        let out = Self {
            match_score: match_score.unwrap_or(self.match_score),
            mismatch_penalty: mismatch_penalty.unwrap_or(self.mismatch_penalty),
            gap_open: gap_open.unwrap_or(self.gap_open),
            gap_extend: gap_extend.unwrap_or(self.gap_extend),
            gap_open2: gap_open2.unwrap_or(self.gap_open2),
            gap_extend2: gap_extend2.unwrap_or(self.gap_extend2),
            ambig_penalty: ambig_penalty.unwrap_or(self.ambig_penalty),
        };
        out.validate()?;
        Ok(out)
    }

    #[pyo3(signature = (
        *,
        match_score=None,
        mismatch_penalty=None,
        gap_open=None,
        gap_extend=None,
        gap_open2=None,
        gap_extend2=None,
        ambig_penalty=None,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn __replace__(
        &self,
        match_score: Option<i32>,
        mismatch_penalty: Option<i32>,
        gap_open: Option<i32>,
        gap_extend: Option<i32>,
        gap_open2: Option<i32>,
        gap_extend2: Option<i32>,
        ambig_penalty: Option<i32>,
    ) -> PyResult<Self> {
        self.replace(
            match_score,
            mismatch_penalty,
            gap_open,
            gap_extend,
            gap_open2,
            gap_extend2,
            ambig_penalty,
        )
    }

    fn __repr__(&self) -> String {
        format!(
            "DpScoring(match_score={}, mismatch_penalty={}, gap_open={}, gap_extend={}, gap_open2={}, gap_extend2={}, ambig_penalty={})",
            self.match_score,
            self.mismatch_penalty,
            self.gap_open,
            self.gap_extend,
            self.gap_open2,
            self.gap_extend2,
            self.ambig_penalty
        )
    }
}

enum OwnedSeqBytes {
    Record(Arc<RecordData>),
    Buffer(ByteInput),
}

impl OwnedSeqBytes {
    #[inline]
    fn as_slice(&self) -> &[u8] {
        match self {
            Self::Record(r) => &r.sequence,
            Self::Buffer(b) => b.as_slice(),
        }
    }
}

fn extract_seq_bytes(obj: &Bound<'_, PyAny>) -> PyResult<OwnedSeqBytes> {
    if let Ok(rec) = obj.cast::<Record>() {
        Ok(OwnedSeqBytes::Record(rec.get().data.clone()))
    } else {
        Ok(OwnedSeqBytes::Buffer(obj.extract::<ByteInput>()?))
    }
}

fn extract_dp_pairs(items: &Bound<'_, PyAny>) -> PyResult<Vec<(OwnedSeqBytes, OwnedSeqBytes)>> {
    let iter = items.try_iter()?;
    let (lower, _) = iter.size_hint();
    let mut out = Vec::with_capacity(lower);
    for elem in iter {
        let elem = elem?;
        let Ok(tup) = elem.cast::<PyTuple>() else {
            return Err(PyTypeError::new_err(
                "expected a 2-tuple of (query, target) sequences",
            ));
        };
        if tup.len() != 2 {
            return Err(PyTypeError::new_err(
                "expected a 2-tuple of (query, target) sequences",
            ));
        }
        let q = extract_seq_bytes(&tup.get_item(0)?)?;
        let t = extract_seq_bytes(&tup.get_item(1)?)?;
        out.push((q, t));
    }
    Ok(out)
}

#[inline]
fn encode_ascii_to_nt4_into(ascii: &[u8], out: &mut Vec<u8>) {
    out.clear();
    out.reserve(ascii.len());
    out.extend(ascii.iter().map(|&b| match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' | b'U' | b'u' => 3,
        _ => 4,
    }));
}

#[inline]
fn cigar_bounds(cigar: &[u32]) -> (usize, usize, usize, usize) {
    let mut qlen = 0usize;
    let mut tlen = 0usize;
    for &c in cigar {
        let len = (c >> 4) as usize;
        match c & 0xF {
            0 => {
                qlen += len;
                tlen += len;
            }
            1 => qlen += len,
            2 => tlen += len,
            _ => {}
        }
    }
    (0, qlen, 0, tlen)
}

fn compute_score_from_cigar(
    cigar: &[u32],
    query: &[u8],
    target: &[u8],
    mat: &[i8; 25],
    sc: &DpScoring,
) -> i32 {
    let dual = sc.gap_open2 > 0 || sc.gap_extend2 > 0;
    let mut score = 0i32;
    let mut qi = 0usize;
    let mut ti = 0usize;
    for &c in cigar {
        let len = (c >> 4) as usize;
        match c & 0xF {
            0 => {
                for _ in 0..len {
                    if qi < query.len() && ti < target.len() {
                        score += i32::from(
                            mat[target[ti].min(4) as usize * 5 + query[qi].min(4) as usize],
                        );
                    }
                    qi += 1;
                    ti += 1;
                }
            }
            1 => {
                let cost = sc.gap_open + sc.gap_extend * len as i32;
                score -= if dual {
                    cost.min(sc.gap_open2 + sc.gap_extend2 * len as i32)
                } else {
                    cost
                };
                qi += len;
            }
            2 => {
                let cost = sc.gap_open + sc.gap_extend * len as i32;
                score -= if dual {
                    cost.min(sc.gap_open2 + sc.gap_extend2 * len as i32)
                } else {
                    cost
                };
                ti += len;
            }
            _ => {}
        }
    }
    score
}

struct RawDpHit {
    score: i32,
    qs: u64,
    qe: u64,
    ts: u64,
    te: u64,
    cigar: Vec<u32>,
}

#[derive(Default)]
struct DpScratch {
    q_nt4: Vec<u8>,
    t_nt4: Vec<u8>,
    q_rev: Vec<u8>,
    t_rev: Vec<u8>,
    ez: DpResult,
}

pub(crate) struct DpBatchData {
    pub scores: Vec<i32>,
    pub query_starts: Vec<u64>,
    pub query_ends: Vec<u64>,
    pub target_starts: Vec<u64>,
    pub target_ends: Vec<u64>,
    pub cigar_offsets: Vec<u64>,
    pub cigar_data: Vec<u32>,
}

impl DpBatchData {
    fn from_hits(hits: Vec<RawDpHit>) -> Self {
        let n = hits.len();
        let mut scores = Vec::with_capacity(n);
        let mut query_starts = Vec::with_capacity(n);
        let mut query_ends = Vec::with_capacity(n);
        let mut target_starts = Vec::with_capacity(n);
        let mut target_ends = Vec::with_capacity(n);
        let mut cigar_offsets = Vec::with_capacity(n + 1);
        cigar_offsets.push(0);
        let mut cigar_data = Vec::new();

        for h in hits {
            scores.push(h.score);
            query_starts.push(h.qs);
            query_ends.push(h.qe);
            target_starts.push(h.ts);
            target_ends.push(h.te);
            cigar_data.extend_from_slice(&h.cigar);
            cigar_offsets.push(cigar_data.len() as u64);
        }

        Self {
            scores,
            query_starts,
            query_ends,
            target_starts,
            target_ends,
            cigar_offsets,
            cigar_data,
        }
    }
}

/// Result of a single SIMD pairwise DP alignment.
#[pyclass(module = "rammappy._rammappy", frozen, skip_from_py_object)]
#[derive(Clone)]
pub struct DpAlignment {
    batch: Arc<DpBatchData>,
    row: usize,
}

#[pymethods]
impl DpAlignment {
    #[getter]
    fn score(&self) -> i32 {
        self.batch.scores[self.row]
    }

    #[getter]
    fn query_start(&self) -> u64 {
        self.batch.query_starts[self.row]
    }

    #[getter]
    fn query_end(&self) -> u64 {
        self.batch.query_ends[self.row]
    }

    #[getter]
    fn target_start(&self) -> u64 {
        self.batch.target_starts[self.row]
    }

    #[getter]
    fn target_end(&self) -> u64 {
        self.batch.target_ends[self.row]
    }

    #[getter]
    fn cigar<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        let start = self.batch.cigar_offsets[self.row] as usize;
        let end = self.batch.cigar_offsets[self.row + 1] as usize;
        let s = format_bam_cigar_words(&self.batch.cigar_data[start..end]);
        PyBytes::new(py, s.as_bytes())
    }

    #[getter]
    fn cigar_ops(&self) -> Vec<CigarElement> {
        let start = self.batch.cigar_offsets[self.row] as usize;
        let end = self.batch.cigar_offsets[self.row + 1] as usize;
        self.batch.cigar_data[start..end]
            .iter()
            .map(|&w| CigarElement {
                len: w >> 4,
                op_code: ((w & 0xF) as u8).min(9),
            })
            .collect()
    }

    /// Zero-copy `memoryview` (`format='I'`, BAM `uint32`: `(len << 4) | op`) of this alignment's CIGAR words.
    #[getter]
    fn cigar_packed<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        let start = self.batch.cigar_offsets[self.row] as usize;
        let end = self.batch.cigar_offsets[self.row + 1] as usize;
        unsafe {
            ColumnBuffer::memoryview_from_slice(
                py,
                self.batch.clone(),
                &self.batch.cigar_data[start..end],
            )
        }
    }

    fn __repr__(&self) -> String {
        let start = self.batch.cigar_offsets[self.row] as usize;
        let end = self.batch.cigar_offsets[self.row + 1] as usize;
        let cig = format_bam_cigar_words(&self.batch.cigar_data[start..end]);
        format!(
            "DpAlignment(score={}, query_span={}..{}, target_span={}..{}, cigar={cig:?})",
            self.score(),
            self.query_start(),
            self.query_end(),
            self.target_start(),
            self.target_end(),
        )
    }
}

/// Zero-copy Struct-of-Arrays + CSR CIGAR container for batched pairwise SIMD DP alignments.
#[pyclass(module = "rammappy._rammappy", frozen, skip_from_py_object)]
#[derive(Clone)]
pub struct DpAlignmentBatch {
    data: Arc<DpBatchData>,
}

#[pymethods]
impl DpAlignmentBatch {
    fn __len__(&self) -> usize {
        self.data.scores.len()
    }

    fn __getitem__(&self, index: isize) -> PyResult<DpAlignment> {
        let n = self.data.scores.len() as isize;
        let resolved = if index < 0 { n + index } else { index };
        if resolved < 0 || resolved >= n {
            return Err(PyIndexError::new_err("DpAlignmentBatch index out of range"));
        }
        Ok(DpAlignment {
            batch: self.data.clone(),
            row: resolved as usize,
        })
    }

    fn __iter__(&self) -> DpAlignmentBatchIterator {
        DpAlignmentBatchIterator {
            data: self.data.clone(),
            pos: AtomicUsize::new(0),
            len: self.data.scores.len(),
        }
    }

    #[getter]
    fn scores<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe { ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.scores) }
    }

    #[getter]
    fn query_starts<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe {
            ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.query_starts)
        }
    }

    #[getter]
    fn query_ends<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe { ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.query_ends) }
    }

    #[getter]
    fn target_starts<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe {
            ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.target_starts)
        }
    }

    #[getter]
    fn target_ends<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe {
            ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.target_ends)
        }
    }

    #[getter]
    fn cigar_offsets<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe {
            ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.cigar_offsets)
        }
    }

    #[getter]
    fn cigar_data<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe { ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.cigar_data) }
    }

    fn __repr__(&self) -> String {
        format!("DpAlignmentBatch(len={})", self.data.scores.len())
    }
}

#[pyclass(module = "rammappy._rammappy", frozen)]
pub struct DpAlignmentBatchIterator {
    data: Arc<DpBatchData>,
    pos: AtomicUsize,
    len: usize,
}

#[pymethods]
impl DpAlignmentBatchIterator {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(&self) -> Option<DpAlignment> {
        let i = self.pos.fetch_add(1, Ordering::Relaxed);
        if i < self.len {
            Some(DpAlignment {
                batch: self.data.clone(),
                row: i,
            })
        } else {
            None
        }
    }
}

/// Immutable, thread-safe SIMD pairwise sequence aligner (`Global`, `Local`, `SemiGlobal`, `Extension`).
#[pyclass(module = "rammappy._rammappy", frozen)]
pub struct PairwiseAligner {
    mode: DpModeCode,
    scoring: DpScoring,
    mat: [i8; 25],
    bandwidth: i32,
    zdrop: i32,
    pool: ExecutionPool,
}

#[inline]
fn reset_ez(ez: &mut DpResult) {
    ez.max = 0;
    ez.max_score_query_pos = -1;
    ez.max_score_target_pos = -1;
    ez.max_query_end_score = NEG_INF;
    ez.max_target_end_score = NEG_INF;
    ez.max_query_end_target_pos = -1;
    ez.max_target_end_query_pos = -1;
    ez.score = NEG_INF;
    ez.cigar_len = 0;
    ez.reach_end = 0;
    ez.zdropped = 0;
    ez.cigar.clear();
}

impl PairwiseAligner {
    fn run_one(&self, q_ascii: &[u8], t_ascii: &[u8], sc: &mut DpScratch) -> RawDpHit {
        encode_ascii_to_nt4_into(q_ascii, &mut sc.q_nt4);
        encode_ascii_to_nt4_into(t_ascii, &mut sc.t_nt4);
        reset_ez(&mut sc.ez);

        let query = &sc.q_nt4;
        let target = &sc.t_nt4;
        if query.is_empty() || target.is_empty() {
            if self.mode == DpModeCode::Global && (!query.is_empty() || !target.is_empty()) {
                dp::global_align(
                    query,
                    target,
                    5,
                    &self.mat,
                    self.scoring.gap_open,
                    self.scoring.gap_extend,
                    self.bandwidth,
                    &mut sc.ez,
                );
                let (qs, qe, ts, te) = cigar_bounds(&sc.ez.cigar);
                return RawDpHit {
                    score: sc.ez.score,
                    qs: qs as u64,
                    qe: qe as u64,
                    ts: ts as u64,
                    te: te as u64,
                    cigar: std::mem::take(&mut sc.ez.cigar),
                };
            }
            return RawDpHit {
                score: 0,
                qs: 0,
                qe: 0,
                ts: 0,
                te: 0,
                cigar: Vec::new(),
            };
        }

        let dual = self.scoring.gap_open2 > 0 || self.scoring.gap_extend2 > 0;

        match self.mode {
            DpModeCode::Global => {
                dp::global_align(
                    query,
                    target,
                    5,
                    &self.mat,
                    self.scoring.gap_open,
                    self.scoring.gap_extend,
                    self.bandwidth,
                    &mut sc.ez,
                );
                let (qs, qe, ts, te) = cigar_bounds(&sc.ez.cigar);
                RawDpHit {
                    score: sc.ez.score,
                    qs: qs as u64,
                    qe: qe as u64,
                    ts: ts as u64,
                    te: te as u64,
                    cigar: std::mem::take(&mut sc.ez.cigar),
                }
            }
            DpModeCode::Local => {
                let mut qp = dp::lightweight_profile_init(query.len() as i32, query, 5, &self.mat);
                let (score, q_end, t_end) = dp::lightweight_align_i16(
                    &mut qp,
                    target.len() as i32,
                    target,
                    self.scoring.gap_open,
                    self.scoring.gap_extend,
                );
                if score <= 0 || q_end < 0 || t_end < 0 {
                    return RawDpHit {
                        score: 0,
                        qs: 0,
                        qe: 0,
                        ts: 0,
                        te: 0,
                        cigar: Vec::new(),
                    };
                }
                let qe = q_end as usize + 1;
                let te = t_end as usize + 1;
                sc.q_rev.clear();
                sc.q_rev.extend(query[..qe].iter().rev().copied());
                sc.t_rev.clear();
                sc.t_rev.extend(target[..te].iter().rev().copied());

                dp::extend_single_affine(
                    &sc.q_rev,
                    &sc.t_rev,
                    5,
                    &self.mat,
                    self.scoring.gap_open as i8,
                    self.scoring.gap_extend as i8,
                    -1,
                    score,
                    0,
                    APPROX_MAX | APPROX_DROP | EXTENSION_ONLY | REV_CIGAR,
                    &mut sc.ez,
                );
                let (_, cig_qlen, _, cig_tlen) = cigar_bounds(&sc.ez.cigar);
                let qs = qe.saturating_sub(cig_qlen);
                let ts = te.saturating_sub(cig_tlen);
                RawDpHit {
                    score,
                    qs: qs as u64,
                    qe: qe as u64,
                    ts: ts as u64,
                    te: te as u64,
                    cigar: std::mem::take(&mut sc.ez.cigar),
                }
            }
            DpModeCode::SemiGlobal => {
                if dual {
                    dp::extend_dual_affine(
                        query,
                        target,
                        5,
                        &self.mat,
                        self.scoring.gap_open as i8,
                        self.scoring.gap_extend as i8,
                        self.scoring.gap_open2 as i8,
                        self.scoring.gap_extend2 as i8,
                        self.bandwidth,
                        -1,
                        0,
                        APPROX_MAX,
                        &mut sc.ez,
                    );
                } else {
                    dp::extend_single_affine(
                        query,
                        target,
                        5,
                        &self.mat,
                        self.scoring.gap_open as i8,
                        self.scoring.gap_extend as i8,
                        self.bandwidth,
                        -1,
                        0,
                        APPROX_MAX,
                        &mut sc.ez,
                    );
                }
                let (qs, qe, ts, te) = cigar_bounds(&sc.ez.cigar);
                let score =
                    compute_score_from_cigar(&sc.ez.cigar, query, target, &self.mat, &self.scoring);
                RawDpHit {
                    score,
                    qs: qs as u64,
                    qe: qe as u64,
                    ts: ts as u64,
                    te: te as u64,
                    cigar: std::mem::take(&mut sc.ez.cigar),
                }
            }
            DpModeCode::Extension => {
                if dual {
                    dp::extend_dual_affine(
                        query,
                        target,
                        5,
                        &self.mat,
                        self.scoring.gap_open as i8,
                        self.scoring.gap_extend as i8,
                        self.scoring.gap_open2 as i8,
                        self.scoring.gap_extend2 as i8,
                        self.bandwidth,
                        self.zdrop,
                        0,
                        APPROX_MAX | APPROX_DROP | EXTENSION_ONLY,
                        &mut sc.ez,
                    );
                } else {
                    dp::extend_single_affine(
                        query,
                        target,
                        5,
                        &self.mat,
                        self.scoring.gap_open as i8,
                        self.scoring.gap_extend as i8,
                        self.bandwidth,
                        self.zdrop,
                        0,
                        APPROX_MAX | APPROX_DROP | EXTENSION_ONLY,
                        &mut sc.ez,
                    );
                }
                let (qs, qe, ts, te) = cigar_bounds(&sc.ez.cigar);
                let score = if sc.ez.cigar.is_empty() {
                    0
                } else {
                    compute_score_from_cigar(&sc.ez.cigar, query, target, &self.mat, &self.scoring)
                };
                RawDpHit {
                    score,
                    qs: qs as u64,
                    qe: qe as u64,
                    ts: ts as u64,
                    te: te as u64,
                    cigar: std::mem::take(&mut sc.ez.cigar),
                }
            }
        }
    }
}

#[pymethods]
impl PairwiseAligner {
    #[new]
    #[pyo3(signature = (
        mode=DpModeCode::Global,
        *,
        scoring=None,
        bandwidth=-1,
        zdrop=400,
        threads=1,
    ))]
    fn new(
        mode: DpModeCode,
        scoring: Option<DpScoring>,
        bandwidth: i32,
        zdrop: i32,
        threads: usize,
    ) -> Self {
        let sc = scoring.unwrap_or_default();
        let mat =
            build_scoring_matrix_full(sc.match_score, sc.mismatch_penalty, 0, sc.ambig_penalty);
        Self {
            mode,
            scoring: sc,
            mat,
            bandwidth,
            zdrop,
            pool: ExecutionPool::new(threads),
        }
    }

    #[getter]
    fn mode<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let enums = dp_enums(py)?;
        Ok(enums.dp_modes[self.mode as usize].bind(py).clone())
    }

    #[getter]
    fn scoring(&self) -> DpScoring {
        self.scoring.clone()
    }

    #[getter]
    fn bandwidth(&self) -> i32 {
        self.bandwidth
    }

    #[getter]
    fn zdrop(&self) -> i32 {
        self.zdrop
    }

    #[getter]
    fn threads(&self) -> usize {
        self.pool.threads()
    }

    fn with_mode(&self, mode: DpModeCode) -> Self {
        Self {
            mode,
            scoring: self.scoring.clone(),
            mat: self.mat,
            bandwidth: self.bandwidth,
            zdrop: self.zdrop,
            pool: self.pool.clone(),
        }
    }

    fn with_scoring(&self, scoring: DpScoring) -> Self {
        let mat = build_scoring_matrix_full(
            scoring.match_score,
            scoring.mismatch_penalty,
            0,
            scoring.ambig_penalty,
        );
        Self {
            mode: self.mode,
            scoring,
            mat,
            bandwidth: self.bandwidth,
            zdrop: self.zdrop,
            pool: self.pool.clone(),
        }
    }

    fn with_bandwidth(&self, bandwidth: i32) -> Self {
        Self {
            mode: self.mode,
            scoring: self.scoring.clone(),
            mat: self.mat,
            bandwidth,
            zdrop: self.zdrop,
            pool: self.pool.clone(),
        }
    }

    fn with_zdrop(&self, zdrop: i32) -> Self {
        Self {
            mode: self.mode,
            scoring: self.scoring.clone(),
            mat: self.mat,
            bandwidth: self.bandwidth,
            zdrop,
            pool: self.pool.clone(),
        }
    }

    /// Align one `(query, target)` pair (each a `Record` or 1D contiguous byte buffer).
    fn align(
        &self,
        py: Python<'_>,
        query: &Bound<'_, PyAny>,
        target: &Bound<'_, PyAny>,
    ) -> PyResult<DpAlignment> {
        let q = extract_seq_bytes(query)?;
        let t = extract_seq_bytes(target)?;
        let batch_data = py.detach(|| {
            let mut scratch = DpScratch::default();
            let hit = self.run_one(q.as_slice(), t.as_slice(), &mut scratch);
            DpBatchData::from_hits(vec![hit])
        });
        drop(q);
        drop(t);
        Ok(DpAlignment {
            batch: Arc::new(batch_data),
            row: 0,
        })
    }

    /// Align an iterable of `(query, target)` pairs in parallel, returning a zero-copy `DpAlignmentBatch`.
    fn align_batch(&self, py: Python<'_>, pairs: &Bound<'_, PyAny>) -> PyResult<DpAlignmentBatch> {
        let inputs = extract_dp_pairs(pairs)?;
        let hits = self.pool.map_with_scratch(
            py,
            &inputs,
            false,
            DpScratch::default,
            |scratch, (q, t)| self.run_one(q.as_slice(), t.as_slice(), scratch),
        )?;
        drop(inputs);
        let batch_data = py.detach(|| DpBatchData::from_hits(hits));
        Ok(DpAlignmentBatch {
            data: Arc::new(batch_data),
        })
    }

    fn __repr__(&self) -> String {
        let mode_name = match self.mode {
            DpModeCode::Global => "Global",
            DpModeCode::Local => "Local",
            DpModeCode::SemiGlobal => "SemiGlobal",
            DpModeCode::Extension => "Extension",
        };
        format!(
            "PairwiseAligner(mode=DpMode.{mode_name}, bandwidth={}, zdrop={}, threads={})",
            self.bandwidth,
            self.zdrop,
            self.pool.threads()
        )
    }
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("DEFAULT_DP_CACHE_CAP_MB", DEFAULT_DP_CACHE_CAP_MB)?;
    m.add("DP_CACHE_UNBOUNDED", DP_CACHE_UNBOUNDED)?;
    m.add_function(wrap_pyfunction!(set_dp_cache_cap_mb, m)?)?;
    m.add_function(wrap_pyfunction!(set_simd_cap, m)?)?;
    m.add_class::<DpScoring>()?;
    m.add_class::<DpAlignment>()?;
    m.add_class::<DpAlignmentBatch>()?;
    m.add_class::<DpAlignmentBatchIterator>()?;
    m.add_class::<PairwiseAligner>()?;
    Ok(())
}
