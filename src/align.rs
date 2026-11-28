use crate::buffer::{ByteInput, ColumnBuffer};
use crate::exceptions::{alignment_err, format_err, index_io_err, seq_not_found_err};
use crate::fasta::reader::io_or_format_err;
use crate::fasta::record::{Record, RecordData};
use crate::options::PyMapOptions;
use pyo3::exceptions::{PyIndexError, PyTypeError};
use pyo3::prelude::*;
use pyo3::sync::PyOnceLock;
use pyo3::types::{PyBytes, PyMemoryView, PyTuple};
use rammap::align::extend::AlignmentContext;
use rammap::align::index::Index as RustIndex;
use rammap::align::junc::{self, JunctionDb};
use rammap::align::map::{AlignFlags, MapContext, MapOptions};
use rammap::align::pipeline::{self, OutputConfig, ProcessedQuery};
use rammap::api::{Preset as RustPreset, apply_preset_str};
use rayon::prelude::*;
use rayon::{ThreadPool, ThreadPoolBuilder};
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};

fn build_thread_pool(threads: usize) -> PyResult<Arc<ThreadPool>> {
    let mut builder = ThreadPoolBuilder::new();
    if threads > 0 {
        builder = builder.num_threads(threads);
    }
    builder
        .build()
        .map(Arc::new)
        .map_err(|e| alignment_err(format!("failed to build Rayon thread pool: {e}")))
}

fn path_to_str(path: &Path) -> PyResult<&str> {
    path.to_str()
        .ok_or_else(|| format_err("file path contains non-UTF-8 characters"))
}

enum OwnedSeqInput {
    Record(Arc<RecordData>),
    Pair { name: ByteInput, seq: ByteInput },
}

impl OwnedSeqInput {
    #[inline]
    fn name_bytes(&self) -> &[u8] {
        match self {
            Self::Record(r) => &r.name,
            Self::Pair { name, .. } => name.as_slice(),
        }
    }

    #[inline]
    fn seq_bytes(&self) -> &[u8] {
        match self {
            Self::Record(r) => &r.sequence,
            Self::Pair { seq, .. } => seq.as_slice(),
        }
    }
}

fn extract_seq_inputs(items: &Bound<'_, PyAny>) -> PyResult<Vec<OwnedSeqInput>> {
    let iter = items.try_iter()?;
    let (lower, _) = iter.size_hint();
    let mut out = Vec::with_capacity(lower);
    for elem in iter {
        let elem = elem?;
        if let Ok(rec) = elem.cast::<Record>() {
            out.push(OwnedSeqInput::Record(rec.get().data.clone()));
        } else if let Ok(tup) = elem.cast::<PyTuple>() {
            if tup.len() != 2 {
                return Err(PyTypeError::new_err(
                    "expected Record or a 2-tuple of (name, sequence) byte buffers",
                ));
            }
            let name = tup.get_item(0)?.extract::<ByteInput>()?;
            let seq = tup.get_item(1)?.extract::<ByteInput>()?;
            out.push(OwnedSeqInput::Pair { name, seq });
        } else {
            return Err(PyTypeError::new_err(
                "expected Record or a 2-tuple of (name, sequence) byte buffers",
            ));
        }
    }
    Ok(out)
}

pub(crate) struct CachedAlignEnums {
    pub preset_cls: Py<PyAny>,
    pub cigar_op_cls: Py<PyAny>,
    pub strand_forward: Py<PyAny>,
    pub strand_reverse: Py<PyAny>,
    pub cigar_ops: [Py<PyAny>; 10],
}

static ALIGN_ENUMS: PyOnceLock<CachedAlignEnums> = PyOnceLock::new();

pub(crate) fn align_enums(py: Python<'_>) -> PyResult<&CachedAlignEnums> {
    ALIGN_ENUMS.get_or_try_init(py, || -> PyResult<CachedAlignEnums> {
        let m = py.import("rammappy.align")?;
        let preset_cls = m.getattr("Preset")?.unbind();
        let cigar_op_cls = m.getattr("CigarOp")?;
        let strand_cls = m.getattr("Strand")?;
        let strand_forward = strand_cls.getattr("Forward")?.unbind();
        let strand_reverse = strand_cls.getattr("Reverse")?.unbind();
        let cigar_ops = [
            cigar_op_cls.getattr("M")?.unbind(),
            cigar_op_cls.getattr("I")?.unbind(),
            cigar_op_cls.getattr("D")?.unbind(),
            cigar_op_cls.getattr("N")?.unbind(),
            cigar_op_cls.getattr("S")?.unbind(),
            cigar_op_cls.getattr("H")?.unbind(),
            cigar_op_cls.getattr("P")?.unbind(),
            cigar_op_cls.getattr("EQ")?.unbind(),
            cigar_op_cls.getattr("X")?.unbind(),
            cigar_op_cls.getattr("B")?.unbind(),
        ];
        Ok(CachedAlignEnums {
            preset_cls,
            cigar_op_cls: cigar_op_cls.unbind(),
            strand_forward,
            strand_reverse,
            cigar_ops,
        })
    })
}

pub(crate) fn strand_py<'py>(py: Python<'py>, is_forward: bool) -> PyResult<Bound<'py, PyAny>> {
    let enums = align_enums(py)?;
    if is_forward {
        Ok(enums.strand_forward.bind(py).clone())
    } else {
        Ok(enums.strand_reverse.bind(py).clone())
    }
}

/// Extractor for `preset: Preset | None` preserving distinction between omitted default and explicit `None`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PresetArg {
    None,
    Preset(RustPreset),
}

impl PresetArg {
    pub fn as_option(self) -> Option<RustPreset> {
        match self {
            Self::None => None,
            Self::Preset(p) => Some(p),
        }
    }
}

impl<'a, 'py> FromPyObject<'a, 'py> for PresetArg {
    type Error = PyErr;

    fn extract(obj: Borrowed<'a, 'py, PyAny>) -> Result<Self, Self::Error> {
        if obj.is_none() {
            return Ok(Self::None);
        }
        let py = obj.py();
        let enums = align_enums(py)?;
        if !obj.is_instance(enums.preset_cls.bind(py))? {
            return Err(PyTypeError::new_err("expected Preset or None"));
        }
        let code: u8 = obj.extract()?;
        let p = match code {
            0 => RustPreset::MapOnt,
            1 => RustPreset::MapHifi,
            2 => RustPreset::MapPb,
            3 => RustPreset::LrHq,
            4 => RustPreset::LrHqae,
            5 => RustPreset::MapIclr,
            6 => RustPreset::Sr,
            7 => RustPreset::Splice,
            8 => RustPreset::SpliceHq,
            9 => RustPreset::SpliceSr,
            10 => RustPreset::Cdna,
            11 => RustPreset::Asm5,
            12 => RustPreset::Asm10,
            13 => RustPreset::Asm20,
            14 => RustPreset::AvaOnt,
            15 => RustPreset::AvaPb,
            _ => return Err(PyTypeError::new_err("unknown Preset discriminant")),
        };
        Ok(Self::Preset(p))
    }
}

/// Structured CIGAR operation `(len, op)`.
#[pyclass(module = "rammappy._rammappy", frozen, eq, skip_from_py_object)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CigarElement {
    #[pyo3(get)]
    pub len: u32,
    pub op_code: u8,
}

#[pymethods]
impl CigarElement {
    #[new]
    fn new(py: Python<'_>, len: u32, op: &Bound<'_, PyAny>) -> PyResult<Self> {
        let enums = align_enums(py)?;
        if !op.is_instance(enums.cigar_op_cls.bind(py))? {
            return Err(PyTypeError::new_err("expected CigarOp"));
        }
        let op_code: u8 = op.extract()?;
        if op_code > 9 {
            return Err(PyTypeError::new_err("unknown CigarOp discriminant"));
        }
        Ok(Self { len, op_code })
    }

    #[getter]
    fn op<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let enums = align_enums(py)?;
        Ok(enums.cigar_ops[usize::from(self.op_code.min(9))]
            .bind(py)
            .clone())
    }

    fn __repr__(&self) -> String {
        let ch = match self.op_code {
            0 => 'M',
            1 => 'I',
            2 => 'D',
            3 => 'N',
            4 => 'S',
            5 => 'H',
            6 => 'P',
            7 => '=',
            8 => 'X',
            9 => 'B',
            _ => 'M',
        };
        format!("{}{}", self.len, ch)
    }
}

fn append_bam_cigar(cigar: &str, out: &mut Vec<u32>) {
    let mut num = 0u32;
    for b in cigar.bytes() {
        if b.is_ascii_digit() {
            num = num * 10 + u32::from(b - b'0');
        } else {
            let op_code: u32 = match b {
                b'M' => 0,
                b'I' => 1,
                b'D' => 2,
                b'N' => 3,
                b'S' => 4,
                b'H' => 5,
                b'P' => 6,
                b'=' => 7,
                b'X' => 8,
                b'B' => 9,
                _ => continue,
            };
            if num > 0 {
                out.push((num << 4) | op_code);
                num = 0;
            }
        }
    }
}

/// Shared CSR + Struct-of-Arrays backing store for both single-read and batch alignments.
pub(crate) struct MappingBatchData {
    pub index: Arc<RustIndex>,
    pub offsets: Vec<u64>,
    pub query_ids: Vec<u64>,
    pub target_ids: Vec<u64>,
    pub target_lens: Vec<u64>,
    pub query_starts: Vec<u64>,
    pub query_ends: Vec<u64>,
    pub target_starts: Vec<u64>,
    pub target_ends: Vec<u64>,
    pub matches: Vec<u64>,
    pub block_lens: Vec<u64>,
    pub edit_distances: Vec<u32>,
    pub scores: Vec<i32>,
    pub mapqs: Vec<i32>,
    pub divergences: Vec<f64>,
    pub strands: Vec<i8>,
    pub is_primary: Vec<bool>,
    pub is_supplementary: Vec<bool>,
    pub is_spliced: Vec<bool>,
    pub trans_strands: Vec<i8>,
    pub cigar_offsets: Vec<u64>,
    pub cigar_data: Vec<u32>,
    pub cigars: Option<Vec<Option<Box<[u8]>>>>,
    pub cs_tags: Option<Vec<Option<Box<[u8]>>>>,
    pub md_tags: Option<Vec<Option<Box<[u8]>>>>,
}

impl MappingBatchData {
    fn from_processed_queries(
        index: Arc<RustIndex>,
        per_query: Vec<ProcessedQuery>,
        out: &OutputConfig,
    ) -> Self {
        let total: usize = per_query.iter().map(|pq| pq.results.len()).sum();
        let mut offsets = Vec::with_capacity(per_query.len() + 1);
        offsets.push(0);

        let mut query_ids = Vec::with_capacity(total);
        let mut target_ids = Vec::with_capacity(total);
        let mut target_lens = Vec::with_capacity(total);
        let mut query_starts = Vec::with_capacity(total);
        let mut query_ends = Vec::with_capacity(total);
        let mut target_starts = Vec::with_capacity(total);
        let mut target_ends = Vec::with_capacity(total);
        let mut matches = Vec::with_capacity(total);
        let mut block_lens = Vec::with_capacity(total);
        let mut edit_distances = Vec::with_capacity(total);
        let mut scores = Vec::with_capacity(total);
        let mut mapqs = Vec::with_capacity(total);
        let mut divergences = Vec::with_capacity(total);
        let mut strands = Vec::with_capacity(total);
        let mut is_primary = Vec::with_capacity(total);
        let mut is_supplementary = Vec::with_capacity(total);
        let mut is_spliced = Vec::with_capacity(total);
        let mut trans_strands = Vec::with_capacity(total);

        let mut cigar_offsets = Vec::with_capacity(total + 1);
        cigar_offsets.push(0);
        let mut cigar_data = Vec::new();

        let mut cigars = out.do_cigar.then(|| Vec::with_capacity(total));
        let mut cs_tags = out.do_cs.then(|| Vec::with_capacity(total));
        let mut md_tags = out.do_md.then(|| Vec::with_capacity(total));

        for (qid, pq) in per_query.into_iter().enumerate() {
            for (r, mapq) in pq.results.into_iter().zip(pq.mapqs) {
                query_ids.push(qid as u64);
                target_ids.push(r.ref_id as u64);
                target_lens.push(index.seqs[r.ref_id].len as u64);
                query_starts.push(r.query_start as u64);
                query_ends.push(r.query_end as u64);
                target_starts.push(r.ref_start as u64);
                target_ends.push(r.ref_end as u64);
                matches.push(r.matches as u64);
                block_lens.push(r.block_len as u64);
                edit_distances.push(r.edit_distance);
                scores.push(r.align_score);
                mapqs.push(mapq);
                divergences.push(r.divergence);
                strands.push(if r.is_reverse { -1 } else { 1 });
                is_primary.push(!r.is_secondary);
                is_supplementary.push(r.split != 0);
                is_spliced.push(r.is_spliced);
                trans_strands.push(match r.trans_strand {
                    1 => 1,
                    2 => -1,
                    _ => 0,
                });

                if out.do_cigar && !r.cigar_str.is_empty() {
                    append_bam_cigar(&r.cigar_str, &mut cigar_data);
                }
                cigar_offsets.push(cigar_data.len() as u64);

                if let Some(ref mut vec) = cigars {
                    vec.push(if r.cigar_str.is_empty() {
                        None
                    } else {
                        Some(r.cigar_str.into_bytes().into_boxed_slice())
                    });
                }
                if let Some(ref mut vec) = cs_tags {
                    vec.push(if r.cs_str.is_empty() {
                        None
                    } else {
                        Some(r.cs_str.into_bytes().into_boxed_slice())
                    });
                }
                if let Some(ref mut vec) = md_tags {
                    vec.push(if r.md_str.is_empty() {
                        None
                    } else {
                        Some(r.md_str.into_bytes().into_boxed_slice())
                    });
                }
            }
            offsets.push(query_ids.len() as u64);
        }

        Self {
            index,
            offsets,
            query_ids,
            target_ids,
            target_lens,
            query_starts,
            query_ends,
            target_starts,
            target_ends,
            matches,
            block_lens,
            edit_distances,
            scores,
            mapqs,
            divergences,
            strands,
            is_primary,
            is_supplementary,
            is_spliced,
            trans_strands,
            cigar_offsets,
            cigar_data,
            cigars,
            cs_tags,
            md_tags,
        }
    }
}

/// Lazy view of a single alignment hit backed by `MappingBatchData`.
#[pyclass(module = "rammappy._rammappy", frozen, skip_from_py_object)]
#[derive(Clone)]
pub struct Mapping {
    batch: Arc<MappingBatchData>,
    row: usize,
}

#[pymethods]
impl Mapping {
    #[getter]
    fn query_id(&self) -> u64 {
        self.batch.query_ids[self.row]
    }

    #[getter]
    fn target_id(&self) -> usize {
        self.batch.target_ids[self.row] as usize
    }

    #[getter]
    fn target_name<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        let tid = self.batch.target_ids[self.row] as usize;
        PyBytes::new(py, self.batch.index.seqs[tid].name.as_bytes())
    }

    #[getter]
    fn target_len(&self) -> u64 {
        self.batch.target_lens[self.row]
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
    fn query_start(&self) -> u64 {
        self.batch.query_starts[self.row]
    }

    #[getter]
    fn query_end(&self) -> u64 {
        self.batch.query_ends[self.row]
    }

    #[getter]
    fn strand<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        strand_py(py, self.batch.strands[self.row] >= 0)
    }

    #[getter]
    fn score(&self) -> i32 {
        self.batch.scores[self.row]
    }

    #[getter]
    fn mapq(&self) -> i32 {
        self.batch.mapqs[self.row]
    }

    #[getter]
    fn is_primary(&self) -> bool {
        self.batch.is_primary[self.row]
    }

    #[getter]
    fn is_supplementary(&self) -> bool {
        self.batch.is_supplementary[self.row]
    }

    #[getter]
    fn is_spliced(&self) -> bool {
        self.batch.is_spliced[self.row]
    }

    #[getter]
    fn trans_strand<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyAny>>> {
        match self.batch.trans_strands[self.row] {
            1 => Ok(Some(strand_py(py, true)?)),
            -1 => Ok(Some(strand_py(py, false)?)),
            _ => Ok(None),
        }
    }

    #[getter]
    fn matches(&self) -> u64 {
        self.batch.matches[self.row]
    }

    #[getter]
    fn block_len(&self) -> u64 {
        self.batch.block_lens[self.row]
    }

    #[getter]
    fn edit_distance(&self) -> u32 {
        self.batch.edit_distances[self.row]
    }

    #[getter]
    fn divergence(&self) -> f64 {
        self.batch.divergences[self.row]
    }

    #[getter]
    fn cigar<'py>(&self, py: Python<'py>) -> Option<Bound<'py, PyBytes>> {
        self.batch
            .cigars
            .as_ref()
            .and_then(|v| v[self.row].as_ref())
            .map(|b| PyBytes::new(py, b))
    }

    #[getter]
    fn cigar_ops(&self) -> Option<Vec<CigarElement>> {
        self.batch.cigars.as_ref()?;
        let start = self.batch.cigar_offsets[self.row] as usize;
        let end = self.batch.cigar_offsets[self.row + 1] as usize;
        if start == end {
            return None;
        }
        Some(
            self.batch.cigar_data[start..end]
                .iter()
                .map(|&w| CigarElement {
                    len: w >> 4,
                    op_code: ((w & 0xF) as u8).min(9),
                })
                .collect(),
        )
    }

    /// Zero-copy `memoryview` (`format='I'`, BAM `uint32`: `(len << 4) | op`) of this hit's CIGAR words.
    #[getter]
    fn cigar_packed<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyMemoryView>>> {
        if self.batch.cigars.is_none() {
            return Ok(None);
        }
        let start = self.batch.cigar_offsets[self.row] as usize;
        let end = self.batch.cigar_offsets[self.row + 1] as usize;
        if start == end {
            return Ok(None);
        }
        Ok(Some(unsafe {
            ColumnBuffer::memoryview_from_slice(
                py,
                self.batch.clone(),
                &self.batch.cigar_data[start..end],
            )?
        }))
    }

    #[getter]
    fn cs<'py>(&self, py: Python<'py>) -> Option<Bound<'py, PyBytes>> {
        self.batch
            .cs_tags
            .as_ref()
            .and_then(|v| v[self.row].as_ref())
            .map(|b| PyBytes::new(py, b))
    }

    #[getter]
    fn md<'py>(&self, py: Python<'py>) -> Option<Bound<'py, PyBytes>> {
        self.batch
            .md_tags
            .as_ref()
            .and_then(|v| v[self.row].as_ref())
            .map(|b| PyBytes::new(py, b))
    }

    fn __str__(&self) -> String {
        let tid = self.batch.target_ids[self.row] as usize;
        let tname = &self.batch.index.seqs[tid].name;
        let strand = if self.batch.strands[self.row] >= 0 {
            "+"
        } else {
            "-"
        };
        let primary = if self.batch.is_primary[self.row] {
            "*"
        } else {
            ""
        };
        format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}{}",
            self.batch.query_starts[self.row],
            self.batch.query_ends[self.row],
            strand,
            tname,
            self.batch.target_lens[self.row],
            self.batch.target_starts[self.row],
            self.batch.target_ends[self.row],
            self.batch.scores[self.row],
            primary
        )
    }

    fn __repr__(&self) -> String {
        let tid = self.batch.target_ids[self.row] as usize;
        let tname = &self.batch.index.seqs[tid].name;
        let strand = if self.batch.strands[self.row] >= 0 {
            "+"
        } else {
            "-"
        };
        format!(
            "Mapping(target={:?}, target_span={}..{}, query_span={}..{}, strand={:?}, mapq={}, score={})",
            tname,
            self.batch.target_starts[self.row],
            self.batch.target_ends[self.row],
            self.batch.query_starts[self.row],
            self.batch.query_ends[self.row],
            strand,
            self.batch.mapqs[self.row],
            self.batch.scores[self.row]
        )
    }
}

/// Lazy iterator over a contiguous `[start..end)` range of `Mapping` hits.
#[pyclass(module = "rammappy._rammappy", frozen)]
pub struct MappingIterator {
    batch: Arc<MappingBatchData>,
    pos: AtomicUsize,
    end: usize,
}

#[pymethods]
impl MappingIterator {
    fn __len__(&self) -> usize {
        let cur = self.pos.load(Ordering::Relaxed);
        self.end.saturating_sub(cur)
    }

    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(&self) -> Option<Mapping> {
        let cur = self.pos.fetch_add(1, Ordering::Relaxed);
        if cur < self.end {
            Some(Mapping {
                batch: self.batch.clone(),
                row: cur,
            })
        } else {
            None
        }
    }
}

/// Zero-copy `Sequence[Mapping]` slice representing all alignments for a single query in a `MappingBatch`.
#[pyclass(module = "rammappy._rammappy", frozen, skip_from_py_object)]
#[derive(Clone)]
pub struct QueryMappings {
    batch: Arc<MappingBatchData>,
    start: usize,
    end: usize,
}

#[pymethods]
impl QueryMappings {
    fn __len__(&self) -> usize {
        self.end - self.start
    }

    fn __bool__(&self) -> bool {
        self.end > self.start
    }

    fn __getitem__(&self, index: isize) -> PyResult<Mapping> {
        let len = (self.end - self.start) as isize;
        let idx = if index < 0 { len + index } else { index };
        if idx < 0 || idx >= len {
            return Err(PyIndexError::new_err("QueryMappings index out of range"));
        }
        Ok(Mapping {
            batch: self.batch.clone(),
            row: self.start + idx as usize,
        })
    }

    fn __iter__(&self) -> MappingIterator {
        MappingIterator {
            batch: self.batch.clone(),
            pos: AtomicUsize::new(self.start),
            end: self.end,
        }
    }

    fn __repr__(&self) -> String {
        format!("QueryMappings(len={})", self.end - self.start)
    }
}

/// CSR batch alignment container combining lazy Python `Sequence[QueryMappings]` access
/// with zero-copy PEP 3118 Struct-of-Arrays `memoryview` columns.
#[pyclass(module = "rammappy._rammappy", frozen)]
pub struct MappingBatch {
    data: Arc<MappingBatchData>,
}

#[pymethods]
impl MappingBatch {
    /// Number of queries in the batch.
    fn __len__(&self) -> usize {
        self.data.offsets.len().saturating_sub(1)
    }

    /// Total number of alignment hits across all queries in the batch.
    #[getter]
    fn total_mappings(&self) -> usize {
        self.data.query_ids.len()
    }

    fn __getitem__(&self, query_index: isize) -> PyResult<QueryMappings> {
        let n_queries = self.__len__() as isize;
        let idx = if query_index < 0 {
            n_queries + query_index
        } else {
            query_index
        };
        if idx < 0 || idx >= n_queries {
            return Err(PyIndexError::new_err(
                "MappingBatch query index out of range",
            ));
        }
        let q = idx as usize;
        let start = self.data.offsets[q] as usize;
        let end = self.data.offsets[q + 1] as usize;
        Ok(QueryMappings {
            batch: self.data.clone(),
            start,
            end,
        })
    }

    fn __iter__(&self) -> MappingBatchIterator {
        MappingBatchIterator {
            data: self.data.clone(),
            pos: AtomicUsize::new(0),
            n_queries: self.__len__(),
        }
    }

    /// Flat lazy iterator over all `Mapping` hits across every query in the batch.
    fn iter_mappings(&self) -> MappingIterator {
        MappingIterator {
            batch: self.data.clone(),
            pos: AtomicUsize::new(0),
            end: self.data.query_ids.len(),
        }
    }

    /// CSR record-index offsets (`format='Q'`, length `len(batch) + 1`).
    /// Hits for query `i` occupy `offsets[i]..offsets[i + 1]` in every column view.
    #[getter]
    fn offsets<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe { ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.offsets) }
    }

    #[getter]
    fn query_ids<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe { ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.query_ids) }
    }

    #[getter]
    fn target_ids<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe { ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.target_ids) }
    }

    #[getter]
    fn target_lens<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe {
            ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.target_lens)
        }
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
    fn matches<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe { ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.matches) }
    }

    #[getter]
    fn block_lens<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe { ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.block_lens) }
    }

    #[getter]
    fn edit_distances<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe {
            ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.edit_distances)
        }
    }

    #[getter]
    fn scores<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe { ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.scores) }
    }

    #[getter]
    fn mapqs<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe { ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.mapqs) }
    }

    #[getter]
    fn divergences<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe {
            ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.divergences)
        }
    }

    /// Strand column (`format='b'`, `int8`: `+1` Forward, `-1` Reverse).
    #[getter]
    fn strands<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe { ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.strands) }
    }

    #[getter]
    fn is_primary<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe { ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.is_primary) }
    }

    #[getter]
    fn is_supplementary<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe {
            ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.is_supplementary)
        }
    }

    #[getter]
    fn is_spliced<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe { ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.is_spliced) }
    }

    /// CSR CIGAR word offsets per hit (`format='Q'`, length `total_mappings + 1`).
    /// Hit `k`'s BAM CIGAR words occupy `cigar_data[cigar_offsets[k]:cigar_offsets[k + 1]]`.
    #[getter]
    fn cigar_offsets<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe {
            ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.cigar_offsets)
        }
    }

    /// Flat BAM-encoded CIGAR words (`format='I'`, `uint32`: `(op_len << 4) | op_code`).
    #[getter]
    fn cigar_data<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe { ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.cigar_data) }
    }

    fn __repr__(&self) -> String {
        format!(
            "MappingBatch(queries={}, total_mappings={})",
            self.__len__(),
            self.total_mappings()
        )
    }
}

#[pyclass(module = "rammappy._rammappy", frozen)]
pub struct MappingBatchIterator {
    data: Arc<MappingBatchData>,
    pos: AtomicUsize,
    n_queries: usize,
}

#[pymethods]
impl MappingBatchIterator {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(&self) -> Option<QueryMappings> {
        let q = self.pos.fetch_add(1, Ordering::Relaxed);
        if q < self.n_queries {
            let start = self.data.offsets[q] as usize;
            let end = self.data.offsets[q + 1] as usize;
            Some(QueryMappings {
                batch: self.data.clone(),
                start,
                end,
            })
        } else {
            None
        }
    }
}

fn extract_seq_region<'py>(
    py: Python<'py>,
    index: &RustIndex,
    rid: usize,
    start: Option<usize>,
    end: Option<usize>,
) -> PyResult<Bound<'py, PyBytes>> {
    if index.packed_seqs.is_empty() && index.seqs[rid].len > 0 {
        return Err(format_err(
            "cannot extract sequence from an Index whose sequences were stripped",
        ));
    }
    let seq_len = index.seqs[rid].len;
    let s = start.unwrap_or(0).min(seq_len);
    let e = end.unwrap_or(seq_len).min(seq_len);
    if s >= e {
        return Ok(PyBytes::new(py, &[]));
    }
    let nt4 = index.get_region_nt4(rid, s, e);
    let ascii: Vec<u8> = nt4
        .into_iter()
        .map(|b| RustIndex::NT4_TO_ASCII[b as usize])
        .collect();
    Ok(PyBytes::new(py, &ascii))
}

fn find_rid(index: &RustIndex, name_bytes: &[u8]) -> PyResult<usize> {
    index
        .seqs
        .iter()
        .position(|s| s.name.as_bytes() == name_bytes)
        .ok_or_else(|| {
            seq_not_found_err(format!(
                "sequence not found in Index: {:?}",
                String::from_utf8_lossy(name_bytes)
            ))
        })
}

/// Immutable minimizer index over reference target sequences.
#[pyclass(module = "rammappy._rammappy", frozen, skip_from_py_object)]
#[derive(Clone)]
pub struct Index {
    pub(crate) inner: Arc<RustIndex>,
}

// SAFETY: `RustIndex` is read-only after construction (`OnceLock` is Sync).
unsafe impl Send for Index {}
unsafe impl Sync for Index {}

#[pymethods]
impl Index {
    /// Build an `Index` in memory from an iterable of `Record` or `(name, sequence)` buffer pairs.
    #[staticmethod]
    #[pyo3(signature = (
        seqs,
        *,
        w=10,
        k=15,
        is_hpc=false,
        max_occ=50000,
        strip_sequences=false,
        threads=1,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn build(
        py: Python<'_>,
        seqs: &Bound<'_, PyAny>,
        w: usize,
        k: usize,
        is_hpc: bool,
        max_occ: usize,
        strip_sequences: bool,
        threads: usize,
    ) -> PyResult<Self> {
        if w == 0 || w >= 256 {
            return Err(format_err(format!("Index w must be in 1..=255, got {w}")));
        }
        if k == 0 || k > 28 {
            return Err(format_err(format!("Index k must be in 1..=28, got {k}")));
        }

        let inputs = extract_seq_inputs(seqs)?;
        let pool = build_thread_pool(threads)?;

        let inner = py.detach(move || {
            let rust_seqs: Vec<(String, Vec<u8>)> = inputs
                .iter()
                .map(|item| {
                    (
                        String::from_utf8_lossy(item.name_bytes()).into_owned(),
                        item.seq_bytes().to_vec(),
                    )
                })
                .collect();
            drop(inputs);

            let mut built = pool.install(|| RustIndex::build(rust_seqs, w, k, is_hpc, max_occ));
            if strip_sequences {
                built.strip_sequences();
            }
            built
        });

        Ok(Self {
            inner: Arc::new(inner),
        })
    }

    /// Load a serialized `.mmi` / `RMMI` index from disk.
    #[staticmethod]
    fn load(py: Python<'_>, path: PathBuf) -> PyResult<Self> {
        let path_str = path_to_str(&path)?.to_owned();
        let inner = py
            .detach(move || RustIndex::load(&path_str))
            .map_err(|e| index_io_err(e.to_string()))?;
        Ok(Self {
            inner: Arc::new(inner),
        })
    }

    /// Save this index to disk.
    fn save(&self, py: Python<'_>, path: PathBuf) -> PyResult<()> {
        let path_str = path_to_str(&path)?.to_owned();
        let idx = self.inner.clone();
        py.detach(move || idx.save(&path_str))
            .map_err(|e| index_io_err(e.to_string()))
    }

    /// Return a new `Index` with packed base-level sequences removed to reduce memory footprint.
    fn without_sequences(&self) -> Self {
        let mut cloned = (*self.inner).clone();
        cloned.strip_sequences();
        Self {
            inner: Arc::new(cloned),
        }
    }

    #[getter]
    fn kmer_size(&self) -> usize {
        self.inner.kmer_size
    }

    #[getter]
    fn window_size(&self) -> usize {
        self.inner.window_size
    }

    #[getter]
    fn homopolymer_compressed(&self) -> bool {
        self.inner.homopolymer_compressed
    }

    #[getter]
    fn has_sequences(&self) -> bool {
        !self.inner.packed_seqs.is_empty() || self.inner.seqs.iter().all(|s| s.len == 0)
    }

    #[getter]
    fn seq_names<'py>(&self, py: Python<'py>) -> Vec<Bound<'py, PyBytes>> {
        self.inner
            .seqs
            .iter()
            .map(|s| PyBytes::new(py, s.name.as_bytes()))
            .collect()
    }

    #[pyo3(signature = (name, start=None, end=None))]
    fn seq<'py>(
        &self,
        py: Python<'py>,
        name: ByteInput,
        start: Option<usize>,
        end: Option<usize>,
    ) -> PyResult<Bound<'py, PyBytes>> {
        let rid = find_rid(&self.inner, name.as_slice())?;
        extract_seq_region(py, &self.inner, rid, start, end)
    }

    fn __len__(&self) -> usize {
        self.inner.seqs.len()
    }

    fn __contains__(&self, name: ByteInput) -> bool {
        let needle = name.as_slice();
        self.inner.seqs.iter().any(|s| s.name.as_bytes() == needle)
    }

    fn __getitem__<'py>(
        &self,
        py: Python<'py>,
        key: &Bound<'_, PyAny>,
    ) -> PyResult<Bound<'py, PyBytes>> {
        if let Ok(idx) = key.extract::<isize>() {
            let n = self.inner.seqs.len() as isize;
            let resolved = if idx < 0 { n + idx } else { idx };
            if resolved < 0 || resolved >= n {
                return Err(PyIndexError::new_err("Index target index out of range"));
            }
            return extract_seq_region(py, &self.inner, resolved as usize, None, None);
        }
        let name = key.extract::<ByteInput>()?;
        let rid = find_rid(&self.inner, name.as_slice())?;
        extract_seq_region(py, &self.inner, rid, None, None)
    }

    fn __repr__(&self) -> String {
        format!(
            "Index(targets={}, k={}, w={}, is_hpc={})",
            self.inner.seqs.len(),
            self.inner.kmer_size,
            self.inner.window_size,
            self.inner.homopolymer_compressed
        )
    }
}

fn load_bed_junc_db(index: &RustIndex, path: &Path) -> PyResult<Arc<JunctionDb>> {
    let path_str = path_to_str(path)?;
    let name_to_rid: HashMap<String, usize> = index
        .seqs
        .iter()
        .enumerate()
        .map(|(i, sq)| (sq.name.clone(), i))
        .collect();
    junc::load_bed_junctions(path_str, &name_to_rid, index.seqs.len())
        .map(Arc::new)
        .map_err(|e| index_io_err(format!("failed to load BED junctions: {e}")))
}

fn load_spsc_junc_db(
    index: &RustIndex,
    options: &MapOptions,
    path: &Path,
    scale: Option<f32>,
) -> PyResult<Arc<JunctionDb>> {
    let path_str = path_to_str(path)?;
    let name_to_rid: HashMap<String, usize> = index
        .seqs
        .iter()
        .enumerate()
        .map(|(i, sq)| (sq.name.clone(), i))
        .collect();
    let seq_lens: Vec<usize> = index.seqs.iter().map(|s| s.len).collect();
    let max_sc = junc::max_spsc_bonus(options.scoring.gap_open2, options.scoring.gap_open);
    junc::load_spsc_scores(
        path_str,
        &name_to_rid,
        index.seqs.len(),
        &seq_lens,
        max_sc,
        scale.unwrap_or(0.7),
    )
    .map(Arc::new)
    .map_err(|e| index_io_err(format!("failed to load SPSC scores: {e}")))
}

/// Immutable, thread-safe sequence aligner sharing `Arc<Index>` and an isolated Rayon thread pool.
#[pyclass(module = "rammappy._rammappy", frozen)]
pub struct Aligner {
    index_py: Py<Index>,
    index: Arc<RustIndex>,
    options: MapOptions,
    out_cfg: OutputConfig,
    junc_db: Option<Arc<JunctionDb>>,
    pool: Arc<ThreadPool>,
    threads: usize,
}

// SAFETY: All fields are immutable after construction (`Arc<RustIndex>`, `Arc<JunctionDb>`,
// `Arc<ThreadPool>`, `Py<Index>`).
unsafe impl Send for Aligner {}
unsafe impl Sync for Aligner {}

#[pymethods]
impl Aligner {
    #[new]
    #[pyo3(signature = (
        index,
        *,
        preset=PresetArg::Preset(RustPreset::MapOnt),
        options=None,
        do_cigar=true,
        do_cs=false,
        do_md=false,
        junctions_bed=None,
        junctions_spsc=None,
        spsc_scale=None,
        threads=1,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        py: Python<'_>,
        index: Bound<'_, Index>,
        preset: PresetArg,
        options: Option<PyMapOptions>,
        do_cigar: bool,
        do_cs: bool,
        do_md: bool,
        junctions_bed: Option<PathBuf>,
        junctions_spsc: Option<PathBuf>,
        spsc_scale: Option<f32>,
        threads: usize,
    ) -> PyResult<Self> {
        if junctions_bed.is_some() && junctions_spsc.is_some() {
            return Err(format_err(
                "cannot specify both junctions_bed and junctions_spsc simultaneously",
            ));
        }

        let rust_index = index.get().inner.clone();
        let pool = build_thread_pool(threads)?;

        let (mut opt, effective_cigar) = if let Some(user_opts) = options {
            let converted: MapOptions = user_opts.into();
            let cig = do_cigar || converted.flags.contains(AlignFlags::OUT_CIGAR);
            (converted, cig)
        } else {
            let mut k = rust_index.kmer_size;
            let mut w = rust_index.window_size;
            let mut is_hpc = rust_index.homopolymer_compressed;
            let mut built = MapOptions::default();
            if let Some(rust_preset) = preset.as_option() {
                apply_preset_str(
                    &mut built,
                    &mut k,
                    &mut w,
                    &mut is_hpc,
                    rust_preset.as_str(),
                )
                .expect("all Preset variants are valid");
            }
            built.chaining.chn_pen_gap = (built.chaining.chain_gap_scale as f64
                * 0.01
                * (rust_index.kmer_size as f64)) as f32;
            built.seeding.mid_occ =
                rust_index.cal_mid_occ(2e-4, built.seeding.min_mid_occ, built.seeding.max_mid_occ);
            let want_cigar = do_cigar || do_cs || do_md;
            if want_cigar {
                built.flags.insert(AlignFlags::OUT_CIGAR);
            } else {
                built.flags.remove(AlignFlags::OUT_CIGAR);
            }
            (built, want_cigar)
        };

        if opt.seeding.mid_occ == 0 {
            opt.seeding.mid_occ =
                rust_index.cal_mid_occ(2e-4, opt.seeding.min_mid_occ, opt.seeding.max_mid_occ);
        }
        if do_cs || do_md {
            opt.flags.insert(AlignFlags::OUT_CIGAR);
        }

        let out_cfg = OutputConfig {
            do_cigar: effective_cigar || do_cs || do_md,
            do_cs,
            cs_long: false,
            do_md,
            do_ds: false,
            eqx: opt.flags.contains(AlignFlags::EQX),
            output_sam: false,
            rg_id: None,
            split_mode: false,
        };

        let junc_db = if let Some(ref bed_path) = junctions_bed {
            Some(load_bed_junc_db(&rust_index, bed_path)?)
        } else if let Some(ref spsc_path) = junctions_spsc {
            Some(load_spsc_junc_db(&rust_index, &opt, spsc_path, spsc_scale)?)
        } else {
            None
        };

        let _ = py;
        Ok(Self {
            index_py: index.unbind(),
            index: rust_index,
            options: opt,
            out_cfg,
            junc_db,
            pool,
            threads,
        })
    }

    /// Build both the `Index` and `Aligner` directly from a FASTA/FASTQ reference file.
    #[staticmethod]
    #[pyo3(signature = (
        path,
        *,
        preset=PresetArg::Preset(RustPreset::MapOnt),
        options=None,
        do_cigar=true,
        do_cs=false,
        do_md=false,
        threads=1,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn from_fasta(
        py: Python<'_>,
        path: PathBuf,
        preset: PresetArg,
        options: Option<PyMapOptions>,
        do_cigar: bool,
        do_cs: bool,
        do_md: bool,
        threads: usize,
    ) -> PyResult<Self> {
        let mut k = 15usize;
        let mut w = 10usize;
        let mut is_hpc = false;
        let mut tmp_opt = MapOptions::default();
        if let Some(rust_preset) = preset.as_option() {
            apply_preset_str(
                &mut tmp_opt,
                &mut k,
                &mut w,
                &mut is_hpc,
                rust_preset.as_str(),
            )
            .expect("all Preset variants are valid");
        }

        let pool = build_thread_pool(threads)?;
        let build_pool = pool.clone();
        let rust_index = py.detach(move || -> PyResult<RustIndex> {
            let seqs = rammap::fasta::read_fasta(&path).map_err(io_or_format_err)?;
            Ok(build_pool.install(|| RustIndex::build(seqs, w, k, is_hpc, usize::MAX)))
        })?;

        let idx_bound = Bound::new(
            py,
            Index {
                inner: Arc::new(rust_index),
            },
        )?;
        Self::new(
            py, idx_bound, preset, options, do_cigar, do_cs, do_md, None, None, None, threads,
        )
    }

    /// Load a saved index file from disk and construct an `Aligner`.
    #[staticmethod]
    #[pyo3(signature = (
        path,
        *,
        preset=PresetArg::Preset(RustPreset::MapOnt),
        options=None,
        do_cigar=true,
        do_cs=false,
        do_md=false,
        threads=1,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn from_index(
        py: Python<'_>,
        path: PathBuf,
        preset: PresetArg,
        options: Option<PyMapOptions>,
        do_cigar: bool,
        do_cs: bool,
        do_md: bool,
        threads: usize,
    ) -> PyResult<Self> {
        let idx = Index::load(py, path)?;
        let idx_bound = Bound::new(py, idx)?;
        Self::new(
            py, idx_bound, preset, options, do_cigar, do_cs, do_md, None, None, None, threads,
        )
    }

    /// Reference `Index` shared by this aligner.
    #[getter]
    fn index<'py>(&self, py: Python<'py>) -> Bound<'py, Index> {
        self.index_py.bind(py).clone()
    }

    /// Snapshot of this aligner's `MapOptions`.
    #[getter]
    fn options(&self) -> PyMapOptions {
        self.options.clone().into()
    }

    /// Configured Rayon worker thread count (`0` means auto/available parallelism).
    #[getter]
    fn threads(&self) -> usize {
        self.threads
    }

    /// Return a new `Aligner` sharing the same `Index` and thread pool with updated `MapOptions`.
    fn with_options(&self, py: Python<'_>, options: PyMapOptions) -> Self {
        let mut opt: MapOptions = options.into();
        if opt.seeding.mid_occ == 0 {
            opt.seeding.mid_occ =
                self.index
                    .cal_mid_occ(2e-4, opt.seeding.min_mid_occ, opt.seeding.max_mid_occ);
        }
        let mut out_cfg = self.out_cfg.clone();
        out_cfg.do_cigar = opt.flags.contains(AlignFlags::OUT_CIGAR);
        out_cfg.eqx = opt.flags.contains(AlignFlags::EQX);
        Self {
            index_py: self.index_py.clone_ref(py),
            index: self.index.clone(),
            options: opt,
            out_cfg,
            junc_db: self.junc_db.clone(),
            pool: self.pool.clone(),
            threads: self.threads,
        }
    }

    /// Return a new `Aligner` sharing the same `Index` and thread pool with BED splice junctions loaded.
    fn with_junctions_bed(&self, py: Python<'_>, path: PathBuf) -> PyResult<Self> {
        let db = load_bed_junc_db(&self.index, &path)?;
        Ok(Self {
            index_py: self.index_py.clone_ref(py),
            index: self.index.clone(),
            options: self.options.clone(),
            out_cfg: self.out_cfg.clone(),
            junc_db: Some(db),
            pool: self.pool.clone(),
            threads: self.threads,
        })
    }

    /// Return a new `Aligner` sharing the same `Index` and thread pool with SPSC splice scores loaded.
    #[pyo3(signature = (path, scale=None))]
    fn with_junctions_spsc(
        &self,
        py: Python<'_>,
        path: PathBuf,
        scale: Option<f32>,
    ) -> PyResult<Self> {
        let db = load_spsc_junc_db(&self.index, &self.options, &path, scale)?;
        Ok(Self {
            index_py: self.index_py.clone_ref(py),
            index: self.index.clone(),
            options: self.options.clone(),
            out_cfg: self.out_cfg.clone(),
            junc_db: Some(db),
            pool: self.pool.clone(),
            threads: self.threads,
        })
    }

    #[getter]
    fn seq_names<'py>(&self, py: Python<'py>) -> Vec<Bound<'py, PyBytes>> {
        self.index_py.bind(py).get().seq_names(py)
    }

    #[pyo3(signature = (name, start=None, end=None))]
    fn seq<'py>(
        &self,
        py: Python<'py>,
        name: ByteInput,
        start: Option<usize>,
        end: Option<usize>,
    ) -> PyResult<Bound<'py, PyBytes>> {
        self.index_py.bind(py).get().seq(py, name, start, end)
    }

    /// Align a single query passed either as `(record,)` or `(query_name, query_seq)`.
    #[pyo3(signature = (query_or_record, query_seq=None))]
    fn map(
        &self,
        py: Python<'_>,
        query_or_record: &Bound<'_, PyAny>,
        query_seq: Option<ByteInput>,
    ) -> PyResult<MappingIterator> {
        let input = if let Ok(rec) = query_or_record.cast::<Record>() {
            if query_seq.is_some() {
                return Err(PyTypeError::new_err(
                    "query_seq must not be passed when mapping a Record",
                ));
            }
            OwnedSeqInput::Record(rec.get().data.clone())
        } else {
            let name = query_or_record.extract::<ByteInput>()?;
            let seq = query_seq.ok_or_else(|| {
                PyTypeError::new_err(
                    "missing required argument 'query_seq' when mapping by (query_name, query_seq)",
                )
            })?;
            OwnedSeqInput::Pair { name, seq }
        };

        let batch_data = py.detach(|| {
            let mut ctx = AlignmentContext::new();
            let mut map_ctx = MapContext::new();
            let qname = String::from_utf8_lossy(input.name_bytes());
            let pq = pipeline::process_query(
                &self.options,
                &self.index,
                &qname,
                input.seq_bytes(),
                &mut ctx,
                &mut map_ctx,
                self.junc_db.as_deref(),
                &self.out_cfg,
            );
            MappingBatchData::from_processed_queries(self.index.clone(), vec![pq], &self.out_cfg)
        });
        drop(input);

        let end = batch_data.query_ids.len();
        Ok(MappingIterator {
            batch: Arc::new(batch_data),
            pos: AtomicUsize::new(0),
            end,
        })
    }

    /// Align a batch of queries in parallel across the aligner's Rayon thread pool,
    /// reusing per-worker DP/chaining contexts and returning a CSR `MappingBatch`.
    fn map_batch(&self, py: Python<'_>, queries: &Bound<'_, PyAny>) -> PyResult<MappingBatch> {
        let inputs = extract_seq_inputs(queries)?;
        let batch_data = py.detach(|| {
            self.pool.install(|| {
                let per_query: Vec<ProcessedQuery> = inputs
                    .par_iter()
                    .map_init(
                        || (AlignmentContext::new(), MapContext::new()),
                        |(ctx, map_ctx), q| {
                            let qname = String::from_utf8_lossy(q.name_bytes());
                            pipeline::process_query(
                                &self.options,
                                &self.index,
                                &qname,
                                q.seq_bytes(),
                                ctx,
                                map_ctx,
                                self.junc_db.as_deref(),
                                &self.out_cfg,
                            )
                        },
                    )
                    .collect();
                MappingBatchData::from_processed_queries(
                    self.index.clone(),
                    per_query,
                    &self.out_cfg,
                )
            })
        });
        drop(inputs);

        Ok(MappingBatch {
            data: Arc::new(batch_data),
        })
    }

    fn __repr__(&self) -> String {
        format!(
            "Aligner(targets={}, k={}, w={}, threads={})",
            self.index.seqs.len(),
            self.index.kmer_size,
            self.index.window_size,
            self.threads
        )
    }
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<CigarElement>()?;
    m.add_class::<Index>()?;
    m.add_class::<Aligner>()?;
    m.add_class::<Mapping>()?;
    m.add_class::<MappingIterator>()?;
    m.add_class::<QueryMappings>()?;
    m.add_class::<MappingBatch>()?;
    m.add_class::<MappingBatchIterator>()?;
    Ok(())
}
