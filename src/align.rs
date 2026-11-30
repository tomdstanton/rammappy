use crate::buffer::{ByteInput, ColumnBuffer};
use crate::exceptions::{format_err, index_io_err, seq_not_found_err};
use crate::fasta::reader::io_or_format_err;
use crate::fasta::record::{Record, RecordData};
use crate::options::PyMapOptions;
use crate::pool::ExecutionPool;
use pyo3::exceptions::{PyIndexError, PyTypeError};
use pyo3::prelude::*;
use pyo3::sync::PyOnceLock;
use pyo3::types::{PyBytes, PyMemoryView, PyTuple};
use rammap::align::extend::{AlignmentContext, rev_comp};
use rammap::align::index::{Index as RustIndex, IndexBuilder as RustIndexBuilder};
use rammap::align::jump::{self, JumpDb};
use rammap::align::junc::{self, JunctionDb};
use rammap::align::map::{self, AlignFlags, MapContext, MapOptions};
use rammap::align::pair::{PeReg, pair_alignments};
use rammap::align::pipeline::{self, AlnResult, OutputConfig, ProcessedQuery};
use rammap::api::{
    MAX_KMER, Preset as RustPreset, apply_preset_str, calibrate_mid_occ, finalize_options,
};
use std::borrow::Cow;
use std::collections::HashMap;
use std::fmt::Write as _;
use std::io::Cursor;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};

fn path_to_str(path: &Path) -> PyResult<&str> {
    path.to_str()
        .ok_or_else(|| format_err("file path contains non-UTF-8 characters"))
}

pub(crate) enum OwnedSeqInput {
    Record(Arc<RecordData>),
    Pair { name: ByteInput, seq: ByteInput },
}

impl OwnedSeqInput {
    #[inline]
    pub fn name_bytes(&self) -> &[u8] {
        match self {
            Self::Record(r) => &r.name,
            Self::Pair { name, .. } => name.as_slice(),
        }
    }

    #[inline]
    pub fn seq_bytes(&self) -> &[u8] {
        match self {
            Self::Record(r) => &r.sequence,
            Self::Pair { seq, .. } => seq.as_slice(),
        }
    }
}

fn extract_one_seq_input(elem: &Bound<'_, PyAny>) -> PyResult<OwnedSeqInput> {
    if let Ok(rec) = elem.cast::<Record>() {
        Ok(OwnedSeqInput::Record(rec.get().data.clone()))
    } else if let Ok(tup) = elem.cast::<PyTuple>() {
        if tup.len() != 2 {
            return Err(PyTypeError::new_err(
                "expected Record or a 2-tuple of (name, sequence) byte buffers",
            ));
        }
        let name = tup.get_item(0)?.extract::<ByteInput>()?;
        let seq = tup.get_item(1)?.extract::<ByteInput>()?;
        Ok(OwnedSeqInput::Pair { name, seq })
    } else {
        Err(PyTypeError::new_err(
            "expected Record or a 2-tuple of (name, sequence) byte buffers",
        ))
    }
}

fn extract_seq_inputs(items: &Bound<'_, PyAny>) -> PyResult<Vec<OwnedSeqInput>> {
    let iter = items.try_iter()?;
    let (lower, _) = iter.size_hint();
    let mut out = Vec::with_capacity(lower);
    for elem in iter {
        out.push(extract_one_seq_input(&elem?)?);
    }
    Ok(out)
}

enum OwnedPairInput {
    TwoRecords(Arc<RecordData>, Arc<RecordData>),
    TwoSeqInputs(OwnedSeqInput, OwnedSeqInput),
    SharedName {
        name: ByteInput,
        seq1: ByteInput,
        seq2: ByteInput,
    },
}

impl OwnedPairInput {
    #[inline]
    fn parts(&self) -> (&[u8], &[u8], &[u8], &[u8]) {
        match self {
            Self::TwoRecords(r1, r2) => (&r1.name, &r1.sequence, &r2.name, &r2.sequence),
            Self::TwoSeqInputs(a, b) => {
                (a.name_bytes(), a.seq_bytes(), b.name_bytes(), b.seq_bytes())
            }
            Self::SharedName { name, seq1, seq2 } => {
                let n = name.as_slice();
                (n, seq1.as_slice(), n, seq2.as_slice())
            }
        }
    }
}

fn extract_pair_inputs(items: &Bound<'_, PyAny>) -> PyResult<Vec<OwnedPairInput>> {
    let iter = items.try_iter()?;
    let (lower, _) = iter.size_hint();
    let mut out = Vec::with_capacity(lower);
    for elem in iter {
        let elem = elem?;
        let Ok(tup) = elem.cast::<PyTuple>() else {
            return Err(PyTypeError::new_err(
                "expected a 2-tuple (read1, read2) or 3-tuple (name, seq1, seq2)",
            ));
        };
        match tup.len() {
            2 => {
                let a = tup.get_item(0)?;
                let b = tup.get_item(1)?;
                if let (Ok(r1), Ok(r2)) = (a.cast::<Record>(), b.cast::<Record>()) {
                    out.push(OwnedPairInput::TwoRecords(
                        r1.get().data.clone(),
                        r2.get().data.clone(),
                    ));
                } else {
                    out.push(OwnedPairInput::TwoSeqInputs(
                        extract_one_seq_input(&a)?,
                        extract_one_seq_input(&b)?,
                    ));
                }
            }
            3 => {
                let name = tup.get_item(0)?.extract::<ByteInput>()?;
                let seq1 = tup.get_item(1)?.extract::<ByteInput>()?;
                let seq2 = tup.get_item(2)?.extract::<ByteInput>()?;
                out.push(OwnedPairInput::SharedName { name, seq1, seq2 });
            }
            _ => {
                return Err(PyTypeError::new_err(
                    "expected a 2-tuple (read1, read2) or 3-tuple (name, seq1, seq2)",
                ));
            }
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

#[inline]
pub(crate) fn bam_op_char(op_code: u8) -> char {
    match op_code {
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
    }
}

pub(crate) fn format_bam_cigar_words(words: &[u32]) -> String {
    let mut out = String::with_capacity(words.len() * 4);
    for &w in words {
        let len = w >> 4;
        let ch = bam_op_char((w & 0xF) as u8);
        let _ = write!(out, "{len}{ch}");
    }
    out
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

    /// True if this CIGAR operation consumes query bases present in `SEQ`/`QUAL` (`M`, `I`, `S`, `=`, `X`).
    #[getter]
    fn consumes_query(&self) -> bool {
        matches!(self.op_code, 0 | 1 | 4 | 7 | 8)
    }

    fn __repr__(&self) -> String {
        format!("{}{}", self.len, bam_op_char(self.op_code))
    }
}

/// Full SAM-compliant CIGAR including leading/trailing soft (`S`) or hard (`H`) clips
/// paired with the forward-read `(start, end)` `seq_range` for `SEQ`/`QUAL`.
#[pyclass(module = "rammappy._rammappy", frozen, eq, skip_from_py_object)]
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FullCigar {
    words: Arc<Vec<u32>>,
    pub seq_range: Option<(u64, u64)>,
}

#[pymethods]
impl FullCigar {
    fn __len__(&self) -> usize {
        self.words.len()
    }

    /// Formatted CIGAR byte string including clips (e.g. `b"19S202M14S"`).
    #[getter]
    fn cigar<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        let s = format_bam_cigar_words(&self.words);
        PyBytes::new(py, s.as_bytes())
    }

    /// Structured list of `CigarElement` operations including leading/trailing clips.
    #[getter]
    fn ops(&self) -> Vec<CigarElement> {
        self.words
            .iter()
            .map(|&w| CigarElement {
                len: w >> 4,
                op_code: ((w & 0xF) as u8).min(9),
            })
            .collect()
    }

    /// Zero-copy `memoryview` (`format='I'`, BAM `uint32`: `(len << 4) | op`) including clips.
    #[getter]
    fn packed<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe { ColumnBuffer::memoryview_from_slice(py, self.words.clone(), &self.words) }
    }

    /// Forward-read `(start, end)` slice range matching this CIGAR's query-consuming ops,
    /// or `None` when SAM `SEQ`/`QUAL` would be written as `*`.
    #[getter]
    fn seq_range(&self) -> Option<(u64, u64)> {
        self.seq_range
    }

    fn __repr__(&self) -> String {
        let cig = format_bam_cigar_words(&self.words);
        format!("FullCigar(cigar={cig:?}, seq_range={:?})", self.seq_range)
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

/// Shared CSR + Struct-of-Arrays backing store for single-read, batch, and paired-end alignments.
pub(crate) struct MappingBatchData {
    pub index: Arc<RustIndex>,
    pub flags_bits: u64,
    pub offsets: Vec<u64>,
    pub query_ids: Vec<u64>,
    pub query_lens: Vec<u64>,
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
    pub is_zdrop_rescued: Vec<bool>,
    pub is_spliced: Vec<bool>,
    pub is_proper_pair: Vec<bool>,
    pub sam_pri: Vec<bool>,
    pub trans_strands: Vec<i8>,
    pub cigar_offsets: Vec<u64>,
    pub cigar_data: Vec<u32>,
    pub cigars: Option<Vec<Option<Box<[u8]>>>>,
    pub cs_tags: Option<Vec<Option<Box<[u8]>>>>,
    pub md_tags: Option<Vec<Option<Box<[u8]>>>>,
    pub ds_tags: Option<Vec<Option<Box<[u8]>>>>,
}

impl MappingBatchData {
    fn from_processed_queries(
        index: Arc<RustIndex>,
        per_query: Vec<(ProcessedQuery, usize)>,
        opt: &MapOptions,
        out: &OutputConfig,
    ) -> Self {
        let total: usize = per_query.iter().map(|(pq, _)| pq.results.len()).sum();
        let mut offsets = Vec::with_capacity(per_query.len() + 1);
        offsets.push(0);

        let mut query_ids = Vec::with_capacity(total);
        let mut query_lens = Vec::with_capacity(total);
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
        let mut is_zdrop_rescued = Vec::with_capacity(total);
        let mut is_spliced = Vec::with_capacity(total);
        let mut is_proper_pair = Vec::with_capacity(total);
        let mut sam_pri = Vec::with_capacity(total);
        let mut trans_strands = Vec::with_capacity(total);

        let mut cigar_offsets = Vec::with_capacity(total + 1);
        cigar_offsets.push(0);
        let mut cigar_data = Vec::new();

        let mut cigars = out.do_cigar.then(|| Vec::with_capacity(total));
        let mut cs_tags = out.do_cs.then(|| Vec::with_capacity(total));
        let mut md_tags = out.do_md.then(|| Vec::with_capacity(total));
        let mut ds_tags = out.do_ds.then(|| Vec::with_capacity(total));

        for (qid, (pq, qlen)) in per_query.into_iter().enumerate() {
            let sam_pri_vec = pq.sam_pri;
            for ((r, mapq), sp) in pq.results.into_iter().zip(pq.mapqs).zip(sam_pri_vec) {
                query_ids.push(qid as u64);
                query_lens.push(qlen as u64);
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
                is_supplementary.push(!r.is_secondary && !sp);
                is_zdrop_rescued.push(r.split != 0);
                is_spliced.push(r.is_spliced);
                is_proper_pair.push(r.proper_frag);
                sam_pri.push(sp);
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
                if let Some(ref mut vec) = ds_tags {
                    vec.push(if r.ds_str.is_empty() {
                        None
                    } else {
                        Some(r.ds_str.into_bytes().into_boxed_slice())
                    });
                }
            }
            offsets.push(query_ids.len() as u64);
        }

        Self {
            index,
            flags_bits: opt.flags.bits(),
            offsets,
            query_ids,
            query_lens,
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
            is_zdrop_rescued,
            is_spliced,
            is_proper_pair,
            sam_pri,
            trans_strands,
            cigar_offsets,
            cigar_data,
            cigars,
            cs_tags,
            md_tags,
            ds_tags,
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
    fn query_len(&self) -> u64 {
        self.batch.query_lens[self.row]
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

    /// True if this alignment receives SAM FLAG `0x800` (supplementary).
    #[getter]
    fn is_supplementary(&self) -> bool {
        self.batch.is_supplementary[self.row]
    }

    /// True if this alignment originated from a z-drop chain-split rescue (`split != 0`).
    #[getter]
    fn is_zdrop_rescued(&self) -> bool {
        self.batch.is_zdrop_rescued[self.row]
    }

    #[getter]
    fn is_spliced(&self) -> bool {
        self.batch.is_spliced[self.row]
    }

    /// True if concordantly paired on the paired-end alignment path (SAM FLAG `0x2`).
    #[getter]
    fn is_proper_pair(&self) -> bool {
        self.batch.is_proper_pair[self.row]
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

    /// Zero-copy `memoryview` (`format='I'`, BAM `uint32`: `(len << 4) | op`) of this hit's aligned CIGAR words.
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

    /// Full CIGAR including leading/trailing `S`/`H` clips and matching `seq_range`,
    /// following minimap2's SAM `-Y` (`SOFTCLIP`) and `--secondary-seq` (`SECONDARY_SEQ`) rules.
    #[getter]
    fn full_cigar(&self) -> Option<FullCigar> {
        self.batch.cigars.as_ref()?;
        let c_start = self.batch.cigar_offsets[self.row] as usize;
        let c_end = self.batch.cigar_offsets[self.row + 1] as usize;
        if c_start == c_end {
            return None;
        }

        let is_secondary = !self.batch.is_primary[self.row];
        let is_sam_primary = self.batch.sam_pri[self.row];
        let flags = AlignFlags::from_bits_retain(self.batch.flags_bits);
        let soft_clip = flags.contains(AlignFlags::SOFTCLIP);
        let secondary_seq = flags.contains(AlignFlags::SECONDARY_SEQ);

        let qlen = self.batch.query_lens[self.row];
        let qs = self.batch.query_starts[self.row];
        let qe = self.batch.query_ends[self.row];
        let is_rev = self.batch.strands[self.row] < 0;

        let (head, tail) = if is_rev {
            (qlen.saturating_sub(qe), qs)
        } else {
            (qs, qlen.saturating_sub(qe))
        };

        let (clip_op_code, seq_range): (u32, Option<(u64, u64)>) = if is_secondary {
            if secondary_seq {
                (5, Some((qs, qe)))
            } else {
                (4, None)
            }
        } else if is_sam_primary || soft_clip {
            (4, Some((0, qlen)))
        } else {
            (5, Some((qs, qe)))
        };

        let mid = &self.batch.cigar_data[c_start..c_end];
        let mut words = Vec::with_capacity(mid.len() + 2);
        if head > 0 {
            words.push(((head as u32) << 4) | clip_op_code);
        }
        words.extend_from_slice(mid);
        if tail > 0 {
            words.push(((tail as u32) << 4) | clip_op_code);
        }

        Some(FullCigar {
            words: Arc::new(words),
            seq_range,
        })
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

    /// Rich difference string (`ds:Z`) with microhomology context when `do_ds=True`.
    #[getter]
    fn ds<'py>(&self, py: Python<'py>) -> Option<Bound<'py, PyBytes>> {
        self.batch
            .ds_tags
            .as_ref()
            .and_then(|v| v[self.row].as_ref())
            .map(|b| PyBytes::new(py, b))
    }

    /// SAM `SA:Z` chimeric sibling tag value (`b"rname,pos,strand,CIGAR,mapq,NM;"`), or `None`.
    #[getter]
    fn sa_tag<'py>(&self, py: Python<'py>) -> Option<Bound<'py, PyBytes>> {
        if !self.batch.is_primary[self.row] || self.batch.cigars.is_none() {
            return None;
        }
        let qid = self.batch.query_ids[self.row] as usize;
        let q_start = self.batch.offsets[qid] as usize;
        let q_end = self.batch.offsets[qid + 1] as usize;
        if q_end - q_start <= 1 {
            return None;
        }

        let mut sa = String::new();
        for j in q_start..q_end {
            if j == self.row
                || !self.batch.is_primary[j]
                || self.batch.cigar_offsets[j] == self.batch.cigar_offsets[j + 1]
            {
                continue;
            }
            let qs = self.batch.query_starts[j];
            let qe = self.batch.query_ends[j];
            let rs = self.batch.target_starts[j];
            let re = self.batch.target_ends[j];
            let qspan = qe - qs;
            let rspan = re - rs;
            let (l_m, l_i, l_d) = if qspan < rspan {
                (qspan, 0u64, rspan - qspan)
            } else {
                (rspan, qspan - rspan, 0u64)
            };
            let qlen = self.batch.query_lens[j];
            let is_rev = self.batch.strands[j] < 0;
            let clip5 = if is_rev { qlen.saturating_sub(qe) } else { qs };
            let clip3 = if is_rev { qs } else { qlen.saturating_sub(qe) };
            let strand_ch = if is_rev { '-' } else { '+' };
            let tid = self.batch.target_ids[j] as usize;
            let tname = &self.batch.index.seqs[tid].name;

            let _ = write!(sa, "{tname},{},{strand_ch},", rs + 1);
            if clip5 > 0 {
                let _ = write!(sa, "{clip5}S");
            }
            if l_m > 0 {
                let _ = write!(sa, "{l_m}M");
            }
            if l_i > 0 {
                let _ = write!(sa, "{l_i}I");
            }
            if l_d > 0 {
                let _ = write!(sa, "{l_d}D");
            }
            if clip3 > 0 {
                let _ = write!(sa, "{clip3}S");
            }
            let _ = write!(
                sa,
                ",{},{};",
                self.batch.mapqs[j], self.batch.edit_distances[j]
            );
        }
        if sa.is_empty() {
            None
        } else {
            Some(PyBytes::new(py, sa.as_bytes()))
        }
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
#[pyclass(module = "rammappy._rammappy", frozen, skip_from_py_object)]
#[derive(Clone)]
pub struct MappingBatch {
    pub(crate) data: Arc<MappingBatchData>,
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

    pub(crate) fn query_slice(&self, query_index: isize) -> PyResult<QueryMappings> {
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

    fn __getitem__(&self, query_index: isize) -> PyResult<QueryMappings> {
        self.query_slice(query_index)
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
    #[getter]
    fn offsets<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe { ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.offsets) }
    }

    #[getter]
    fn query_ids<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe { ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.query_ids) }
    }

    #[getter]
    fn query_lens<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe { ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.query_lens) }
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

    /// SAM `0x800` supplementary alignment column (`format='?'`, `bool`).
    #[getter]
    fn is_supplementary<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe {
            ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.is_supplementary)
        }
    }

    /// Z-drop chain-split rescue provenance column (`format='?'`, `bool`).
    #[getter]
    fn is_zdrop_rescued<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe {
            ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.is_zdrop_rescued)
        }
    }

    #[getter]
    fn is_spliced<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe { ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.is_spliced) }
    }

    /// Paired-end concordant pair column (`format='?'`, `bool`).
    #[getter]
    fn is_proper_pair<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMemoryView>> {
        unsafe {
            ColumnBuffer::memoryview_from_slice(py, self.data.clone(), &self.data.is_proper_pair)
        }
    }

    /// CSR CIGAR word offsets per hit (`format='Q'`, length `total_mappings + 1`).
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

/// Paired-end batch alignment container exposing mate-separated `MappingBatch`es
/// (`.read1`, `.read2`) and per-pair `(QueryMappings, QueryMappings)` indexing/iteration.
#[pyclass(module = "rammappy._rammappy", frozen, skip_from_py_object)]
#[derive(Clone)]
pub struct PairedMappingBatch {
    read1: MappingBatch,
    read2: MappingBatch,
}

#[pymethods]
impl PairedMappingBatch {
    /// Number of read pairs in the batch.
    fn __len__(&self) -> usize {
        self.read1.__len__()
    }

    /// `MappingBatch` containing all mate-1 (`R1`) alignments and zero-copy SoA columns.
    #[getter]
    fn read1(&self) -> MappingBatch {
        self.read1.clone()
    }

    /// `MappingBatch` containing all mate-2 (`R2`) alignments and zero-copy SoA columns.
    #[getter]
    fn read2(&self) -> MappingBatch {
        self.read2.clone()
    }

    /// Total alignment hits across both mates (`read1.total_mappings + read2.total_mappings`).
    #[getter]
    fn total_mappings(&self) -> usize {
        self.read1.total_mappings() + self.read2.total_mappings()
    }

    fn __getitem__(&self, pair_index: isize) -> PyResult<(QueryMappings, QueryMappings)> {
        Ok((
            self.read1.query_slice(pair_index)?,
            self.read2.query_slice(pair_index)?,
        ))
    }

    fn __iter__(&self) -> PairedMappingBatchIterator {
        PairedMappingBatchIterator {
            read1: self.read1.data.clone(),
            read2: self.read2.data.clone(),
            pos: AtomicUsize::new(0),
            n_pairs: self.__len__(),
        }
    }

    fn __repr__(&self) -> String {
        format!(
            "PairedMappingBatch(pairs={}, read1_mappings={}, read2_mappings={})",
            self.__len__(),
            self.read1.total_mappings(),
            self.read2.total_mappings()
        )
    }
}

#[pyclass(module = "rammappy._rammappy", frozen)]
pub struct PairedMappingBatchIterator {
    read1: Arc<MappingBatchData>,
    read2: Arc<MappingBatchData>,
    pos: AtomicUsize,
    n_pairs: usize,
}

#[pymethods]
impl PairedMappingBatchIterator {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(&self) -> Option<(QueryMappings, QueryMappings)> {
        let i = self.pos.fetch_add(1, Ordering::Relaxed);
        if i < self.n_pairs {
            let s1 = self.read1.offsets[i] as usize;
            let e1 = self.read1.offsets[i + 1] as usize;
            let s2 = self.read2.offsets[i] as usize;
            let e2 = self.read2.offsets[i + 1] as usize;
            Some((
                QueryMappings {
                    batch: self.read1.clone(),
                    start: s1,
                    end: e1,
                },
                QueryMappings {
                    batch: self.read2.clone(),
                    start: s2,
                    end: e2,
                },
            ))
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

fn validate_index_geometry(w: usize, k: usize) -> PyResult<()> {
    if w == 0 || w >= 256 {
        return Err(format_err(format!("Index w must be in 1..=255, got {w}")));
    }
    if k == 0 || k > MAX_KMER {
        return Err(format_err(format!(
            "Index k must be in 1..={MAX_KMER}, got {k}"
        )));
    }
    Ok(())
}

/// Streaming low-RSS index builder that packs and sketches sequences one-by-one,
/// immediately dropping raw sequence bytes before the next chromosome arrives.
#[pyclass(module = "rammappy._rammappy", frozen, skip_from_py_object)]
pub struct IndexBuilder {
    inner: Mutex<Option<RustIndexBuilder>>,
    w: usize,
    k: usize,
    is_hpc: bool,
    pool: ExecutionPool,
}

#[pymethods]
impl IndexBuilder {
    #[new]
    #[pyo3(signature = (
        *,
        w=10,
        k=15,
        is_hpc=false,
        max_occ=50000,
        expected_bases=None,
        threads=1,
    ))]
    fn new(
        w: usize,
        k: usize,
        is_hpc: bool,
        max_occ: usize,
        expected_bases: Option<usize>,
        threads: usize,
    ) -> PyResult<Self> {
        validate_index_geometry(w, k)?;
        let mut builder = RustIndexBuilder::new(w, k, is_hpc, max_occ);
        if let Some(bases) = expected_bases {
            builder.reserve_bases(bases);
        }
        Ok(Self {
            inner: Mutex::new(Some(builder)),
            w,
            k,
            is_hpc,
            pool: ExecutionPool::new(threads),
        })
    }

    #[getter]
    fn kmer_size(&self) -> usize {
        self.k
    }

    #[getter]
    fn window_size(&self) -> usize {
        self.w
    }

    #[getter]
    fn homopolymer_compressed(&self) -> bool {
        self.is_hpc
    }

    #[getter]
    fn finished(&self) -> bool {
        self.inner
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .is_none()
    }

    #[getter]
    fn num_sequences(&self) -> PyResult<usize> {
        let guard = self.inner.lock().unwrap_or_else(|e| e.into_inner());
        let b = guard
            .as_ref()
            .ok_or_else(|| format_err("IndexBuilder has already been finalized"))?;
        Ok(b.num_sequences())
    }

    #[getter]
    fn total_bases(&self) -> PyResult<usize> {
        let guard = self.inner.lock().unwrap_or_else(|e| e.into_inner());
        let b = guard
            .as_ref()
            .ok_or_else(|| format_err("IndexBuilder has already been finalized"))?;
        Ok(b.total_bases())
    }

    /// Add one reference contig passed either as `(record,)` or `(name, sequence)`.
    #[pyo3(signature = (seq_or_record, sequence=None))]
    fn add(
        &self,
        py: Python<'_>,
        seq_or_record: &Bound<'_, PyAny>,
        sequence: Option<ByteInput>,
    ) -> PyResult<()> {
        let input = if let Ok(rec) = seq_or_record.cast::<Record>() {
            if sequence.is_some() {
                return Err(PyTypeError::new_err(
                    "sequence must not be passed when adding a Record",
                ));
            }
            OwnedSeqInput::Record(rec.get().data.clone())
        } else {
            let name = seq_or_record.extract::<ByteInput>()?;
            let seq = sequence.ok_or_else(|| {
                PyTypeError::new_err(
                    "missing required argument 'sequence' when adding by (name, sequence)",
                )
            })?;
            OwnedSeqInput::Pair { name, seq }
        };

        py.detach(|| {
            let mut guard = self.inner.lock().unwrap_or_else(|e| e.into_inner());
            let builder = guard
                .as_mut()
                .ok_or_else(|| format_err("IndexBuilder has already been finalized"))?;
            let name_str = String::from_utf8_lossy(input.name_bytes()).into_owned();
            let seq_vec = input.seq_bytes().to_vec();
            builder.add_sequence(name_str, seq_vec);
            Ok::<(), PyErr>(())
        })?;
        drop(input);
        Ok(())
    }

    /// Finalize bucket sorting and return the immutable `Index`.
    #[pyo3(signature = (*, strip_sequences=false))]
    fn finish(&self, py: Python<'_>, strip_sequences: bool) -> PyResult<Index> {
        let builder = {
            let mut guard = self.inner.lock().unwrap_or_else(|e| e.into_inner());
            guard
                .take()
                .ok_or_else(|| format_err("IndexBuilder has already been finalized"))?
        };
        let built = self.pool.run_bounded(py, true, move || {
            let mut idx = builder.finish();
            if strip_sequences {
                idx.strip_sequences();
            }
            idx
        })?;
        Ok(Index {
            inner: Arc::new(built),
        })
    }

    fn __repr__(&self) -> String {
        let guard = self.inner.lock().unwrap_or_else(|e| e.into_inner());
        match guard.as_ref() {
            Some(b) => format!(
                "IndexBuilder(targets={}, total_bases={}, k={}, w={}, is_hpc={})",
                b.num_sequences(),
                b.total_bases(),
                self.k,
                self.w,
                self.is_hpc
            ),
            None => format!(
                "IndexBuilder(finished=True, k={}, w={}, is_hpc={})",
                self.k, self.w, self.is_hpc
            ),
        }
    }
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
        validate_index_geometry(w, k)?;

        let inputs = extract_seq_inputs(seqs)?;
        let pool = ExecutionPool::new(threads);

        let inner = pool.run_bounded(py, true, move || {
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

            let mut built = RustIndex::build(rust_seqs, w, k, is_hpc, max_occ);
            if strip_sequences {
                built.strip_sequences();
            }
            built
        })?;

        Ok(Self {
            inner: Arc::new(inner),
        })
    }

    /// Sniff a file's 4-byte magic header (`RMMI` or minimap2 `MMI\x02`) to detect a binary index.
    #[staticmethod]
    fn is_index_file(path: PathBuf) -> PyResult<bool> {
        let path_str = path_to_str(&path)?;
        Ok(RustIndex::sniff_is_index_file(path_str))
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

    /// Load a serialized `RMMI` or minimap2 `.mmi` index directly from any 1D byte buffer (`bytes`, `memoryview`, `mmap`).
    #[staticmethod]
    fn load_bytes(py: Python<'_>, data: ByteInput) -> PyResult<Self> {
        let loaded = py.detach(|| {
            let mut cursor = Cursor::new(data.as_slice());
            RustIndex::load_part(&mut cursor)
        });
        drop(data);
        match loaded {
            Ok(Some(inner)) => Ok(Self {
                inner: Arc::new(inner),
            }),
            Ok(None) => Err(format_err("empty index buffer")),
            Err(e) => Err(index_io_err(e.to_string())),
        }
    }

    /// Save this index to disk.
    fn save(&self, py: Python<'_>, path: PathBuf) -> PyResult<()> {
        let path_str = path_to_str(&path)?.to_owned();
        let idx = self.inner.clone();
        py.detach(move || idx.save(&path_str))
            .map_err(|e| index_io_err(e.to_string()))
    }

    /// Serialize this index into an in-memory `RMMI` `bytes` object.
    fn to_bytes<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyBytes>> {
        let idx = self.inner.clone();
        let bytes = py
            .detach(move || {
                let mut buf = Vec::new();
                idx.save_part(&mut buf)?;
                Ok::<Vec<u8>, std::io::Error>(buf)
            })
            .map_err(|e| index_io_err(e.to_string()))?;
        Ok(PyBytes::new(py, &bytes))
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

fn load_jump_bed_db(index: &RustIndex, path: &Path) -> PyResult<Arc<JumpDb>> {
    let path_str = path_to_str(path)?;
    JumpDb::load(index, path_str, 0x1, -1)
        .map(Arc::new)
        .map_err(|e| index_io_err(format!("failed to load jump BED12 junctions: {e}")))
}

fn is_index_path(path: &Path) -> PyResult<bool> {
    let path_str = path_to_str(path)?;
    if RustIndex::sniff_is_index_file(path_str) {
        return Ok(true);
    }
    let ext = path
        .extension()
        .and_then(|s| s.to_str())
        .map(|s| s.to_ascii_lowercase());
    Ok(matches!(ext.as_deref(), Some("mmi" | "rmmi" | "idx")))
}

fn flip_processed_query_coords(results: &mut [AlnResult], qlen: usize) {
    for r in results.iter_mut() {
        let t = r.query_start;
        r.query_start = qlen.saturating_sub(r.query_end);
        r.query_end = qlen.saturating_sub(t);
        r.is_reverse = !r.is_reverse;
        if r.trans_strand == 1 {
            r.trans_strand = 2;
        } else if r.trans_strand == 2 {
            r.trans_strand = 1;
        }
    }
}

/// Immutable, thread-safe sequence aligner sharing `Arc<Index>` and a lazy Rayon `ExecutionPool`.
#[pyclass(module = "rammappy._rammappy", frozen)]
pub struct Aligner {
    index_py: Py<Index>,
    index: Arc<RustIndex>,
    options: MapOptions,
    out_cfg: OutputConfig,
    mid_occ_frac: f32,
    junc_db: Option<Arc<JunctionDb>>,
    jump_db: Option<Arc<JumpDb>>,
    pool: ExecutionPool,
}

// SAFETY: All fields are immutable after construction (`Arc<RustIndex>`, `Arc<JunctionDb>`,
// `Arc<JumpDb>`, `ExecutionPool`, `Py<Index>`).
unsafe impl Send for Aligner {}
unsafe impl Sync for Aligner {}

impl Aligner {
    #[allow(clippy::too_many_arguments)]
    fn build_with_pool(
        py: Python<'_>,
        index: Bound<'_, Index>,
        preset: PresetArg,
        options: Option<PyMapOptions>,
        do_cigar: bool,
        do_cs: bool,
        cs_long: bool,
        do_md: bool,
        do_ds: bool,
        mid_occ_frac: f32,
        junctions_bed: Option<PathBuf>,
        junctions_spsc: Option<PathBuf>,
        spsc_scale: Option<f32>,
        jump_bed: Option<PathBuf>,
        pool: ExecutionPool,
    ) -> PyResult<Self> {
        if junctions_bed.is_some() && junctions_spsc.is_some() {
            return Err(format_err(
                "cannot specify both junctions_bed and junctions_spsc simultaneously",
            ));
        }
        if !(0.0..1.0).contains(&mid_occ_frac) {
            return Err(format_err(format!(
                "mid_occ_frac must be in [0.0, 1.0), got {mid_occ_frac}"
            )));
        }

        let rust_index = index.get().inner.clone();
        let eff_cs = do_cs || cs_long;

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
            finalize_options(&mut built, rust_index.kmer_size);
            calibrate_mid_occ(&mut built, &rust_index, mid_occ_frac);
            let want_cigar = do_cigar || eff_cs || do_md || do_ds;
            if want_cigar {
                built.flags.insert(AlignFlags::OUT_CIGAR);
            } else {
                built.flags.remove(AlignFlags::OUT_CIGAR);
            }
            (built, want_cigar)
        };

        calibrate_mid_occ(&mut opt, &rust_index, mid_occ_frac);
        if eff_cs || do_md || do_ds {
            opt.flags.insert(AlignFlags::OUT_CIGAR);
        }

        let eqx = opt.flags.contains(AlignFlags::EQX);
        if jump_bed.is_some() && eqx {
            return Err(format_err(
                "jump_bed (-j) cannot be combined with AlignFlags.EQX (--eqx)",
            ));
        }

        let out_cfg = OutputConfig {
            do_cigar: effective_cigar || eff_cs || do_md || do_ds,
            do_cs: eff_cs,
            cs_long,
            do_md,
            do_ds,
            eqx,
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

        let jump_db = match jump_bed {
            Some(ref jpath) => Some(load_jump_bed_db(&rust_index, jpath)?),
            None => None,
        };

        let _ = py;
        Ok(Self {
            index_py: index.unbind(),
            index: rust_index,
            options: opt,
            out_cfg,
            mid_occ_frac,
            junc_db,
            jump_db,
            pool,
        })
    }

    #[inline]
    fn align_one_query(
        &self,
        qname: &str,
        qseq: &[u8],
        ctx: &mut AlignmentContext,
        map_ctx: &mut MapContext,
    ) -> ProcessedQuery {
        let mut pq = pipeline::process_query(
            &self.options,
            &self.index,
            qname,
            qseq,
            ctx,
            map_ctx,
            self.junc_db.as_deref(),
            &self.out_cfg,
        );
        if let Some(jdb) = self
            .jump_db
            .as_deref()
            .filter(|_| self.options.flags.contains(AlignFlags::SPLICE))
        {
            let qlen = qseq.len();
            for r in pq.results.iter_mut() {
                jump::jump_split(
                    &self.index,
                    &self.options,
                    &self.out_cfg,
                    qlen,
                    qseq,
                    r,
                    jdb,
                );
            }
        }
        pq
    }

    fn align_one_pair(
        &self,
        qname1: &str,
        qseq1: &[u8],
        qname2: &str,
        qseq2: &[u8],
        ctx: &mut AlignmentContext,
        map_ctx: &mut MapContext,
    ) -> (ProcessedQuery, ProcessedQuery) {
        if !pipeline::qname_same(qname1, qname2) {
            let pq1 = self.align_one_query(qname1, qseq1, ctx, map_ctx);
            let pq2 = self.align_one_query(qname2, qseq2, ctx, map_ctx);
            return (pq1, pq2);
        }

        let pe_ori = self.options.pairing.pe_ori;
        let flip_r1 = ((pe_ori >> 1) & 1) != 0;
        let flip_r2 = (pe_ori & 1) != 0;

        let qseq1_work: Cow<'_, [u8]> = if flip_r1 {
            Cow::Owned(rev_comp(qseq1))
        } else {
            Cow::Borrowed(qseq1)
        };
        let qseq2_work: Cow<'_, [u8]> = if flip_r2 {
            Cow::Owned(rev_comp(qseq2))
        } else {
            Cow::Borrowed(qseq2)
        };

        let is_weak =
            self.options.flags.contains(AlignFlags::WEAK_PAIRING) && self.out_cfg.do_cigar;
        let is_independ = self.options.flags.contains(AlignFlags::INDEPEND_SEG);

        let (mut pq1, mut pq2, frag_gap) = if is_independ {
            let p1 = pipeline::process_query(
                &self.options,
                &self.index,
                qname1,
                &qseq1_work,
                ctx,
                map_ctx,
                self.junc_db.as_deref(),
                &self.out_cfg,
            );
            let p2 = pipeline::process_query(
                &self.options,
                &self.index,
                qname2,
                &qseq2_work,
                ctx,
                map_ctx,
                self.junc_db.as_deref(),
                &self.out_cfg,
            );
            (p1, p2, self.options.chaining.max_gap_ref)
        } else if is_weak {
            let mut p1 = pipeline::process_query(
                &self.options,
                &self.index,
                qname1,
                &qseq1_work,
                ctx,
                map_ctx,
                self.junc_db.as_deref(),
                &self.out_cfg,
            );
            let p2 = pipeline::process_query(
                &self.options,
                &self.index,
                qname1,
                &qseq2_work,
                ctx,
                map_ctx,
                self.junc_db.as_deref(),
                &self.out_cfg,
            );
            p1.rep_len = p2.rep_len;
            (p1, p2, self.options.chaining.max_gap_ref)
        } else {
            let seqs: [&[u8]; 2] = [&qseq1_work, &qseq2_work];
            let qlens: [usize; 2] = [qseq1_work.len(), qseq2_work.len()];
            let multi =
                map::map_query_multi(&self.options, &self.index, qname1, &seqs, &qlens, map_ctx);
            let shared_rep_len = multi.rep_len;
            let fg = multi.frag_gap;
            let mut per_seg = multi.per_seg;
            let (regs2, _) = if per_seg.len() > 1 {
                per_seg.remove(1)
            } else {
                (Vec::new(), Vec::new())
            };
            let (regs1, _) = if !per_seg.is_empty() {
                per_seg.remove(0)
            } else {
                (Vec::new(), Vec::new())
            };
            let p1 = pipeline::process_query_from_regs(
                &self.options,
                &self.index,
                &qseq1_work,
                ctx,
                map_ctx,
                self.junc_db.as_deref(),
                &self.out_cfg,
                regs1,
                shared_rep_len,
            );
            let p2 = pipeline::process_query_from_regs(
                &self.options,
                &self.index,
                &qseq2_work,
                ctx,
                map_ctx,
                self.junc_db.as_deref(),
                &self.out_cfg,
                regs2,
                shared_rep_len,
            );
            (p1, p2, fg)
        };

        if self.out_cfg.do_cigar && self.options.pairing.pe_ori >= 0 && !is_independ {
            let qlens = [qseq1_work.len() as i32, qseq2_work.len() as i32];
            let sub_diff =
                self.options.scoring.match_score * 2 + self.options.scoring.mismatch_penalty;

            let mut pe_regs: [Vec<PeReg>; 2] = [
                Vec::with_capacity(pq1.results.len()),
                Vec::with_capacity(pq2.results.len()),
            ];
            for (s, pq) in [&pq1, &pq2].iter().enumerate() {
                for (i, r) in pq.results.iter().enumerate() {
                    pe_regs[s].push(PeReg {
                        dp_score: r.dp_score,
                        ref_id: r.ref_id,
                        ref_start: r.ref_start,
                        ref_end: r.ref_end,
                        is_reverse: r.is_reverse,
                        hash: r.hash,
                        mapq: pq.mapqs[i],
                        id: i,
                        parent: pq.parent_indices[i],
                        sam_pri: pq.sam_pri[i],
                        proper_frag: r.proper_frag,
                    });
                }
            }

            pair_alignments(
                frag_gap,
                self.options.pairing.pe_bonus,
                sub_diff,
                self.options.scoring.match_score,
                &qlens,
                &mut pe_regs,
            );

            for (s, pq) in [&mut pq1, &mut pq2].iter_mut().enumerate() {
                for pr in &pe_regs[s] {
                    let i = pr.id;
                    if i < pq.results.len() {
                        pq.results[i].proper_frag = pr.proper_frag;
                        pq.mapqs[i] = pr.mapq;
                        pq.sam_pri[i] = pr.sam_pri;
                        pq.results[i].is_secondary = pr.parent != pr.id;
                    }
                }
            }
        }

        if flip_r1 {
            flip_processed_query_coords(&mut pq1.results, qseq1.len());
        }
        if flip_r2 {
            flip_processed_query_coords(&mut pq2.results, qseq2.len());
        }

        (pq1, pq2)
    }
}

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
        cs_long=false,
        do_md=false,
        do_ds=false,
        mid_occ_frac=2e-4,
        junctions_bed=None,
        junctions_spsc=None,
        spsc_scale=None,
        jump_bed=None,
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
        cs_long: bool,
        do_md: bool,
        do_ds: bool,
        mid_occ_frac: f32,
        junctions_bed: Option<PathBuf>,
        junctions_spsc: Option<PathBuf>,
        spsc_scale: Option<f32>,
        jump_bed: Option<PathBuf>,
        threads: usize,
    ) -> PyResult<Self> {
        Self::build_with_pool(
            py,
            index,
            preset,
            options,
            do_cigar,
            do_cs,
            cs_long,
            do_md,
            do_ds,
            mid_occ_frac,
            junctions_bed,
            junctions_spsc,
            spsc_scale,
            jump_bed,
            ExecutionPool::new(threads),
        )
    }

    /// Build both the `Index` and `Aligner` directly from a FASTA/FASTQ reference file,
    /// supporting optional `k`, `w`, `is_hpc`, `max_occ`, and `mid_occ_frac` overrides.
    #[staticmethod]
    #[pyo3(signature = (
        path,
        *,
        preset=PresetArg::Preset(RustPreset::MapOnt),
        options=None,
        k=None,
        w=None,
        is_hpc=None,
        max_occ=None,
        mid_occ_frac=2e-4,
        do_cigar=true,
        do_cs=false,
        cs_long=false,
        do_md=false,
        do_ds=false,
        junctions_bed=None,
        junctions_spsc=None,
        spsc_scale=None,
        jump_bed=None,
        threads=1,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn from_fasta(
        py: Python<'_>,
        path: PathBuf,
        preset: PresetArg,
        options: Option<PyMapOptions>,
        k: Option<usize>,
        w: Option<usize>,
        is_hpc: Option<bool>,
        max_occ: Option<usize>,
        mid_occ_frac: f32,
        do_cigar: bool,
        do_cs: bool,
        cs_long: bool,
        do_md: bool,
        do_ds: bool,
        junctions_bed: Option<PathBuf>,
        junctions_spsc: Option<PathBuf>,
        spsc_scale: Option<f32>,
        jump_bed: Option<PathBuf>,
        threads: usize,
    ) -> PyResult<Self> {
        let mut eff_k = 15usize;
        let mut eff_w = 10usize;
        let mut eff_hpc = false;
        let mut tmp_opt = MapOptions::default();
        if let Some(rust_preset) = preset.as_option() {
            apply_preset_str(
                &mut tmp_opt,
                &mut eff_k,
                &mut eff_w,
                &mut eff_hpc,
                rust_preset.as_str(),
            )
            .expect("all Preset variants are valid");
        }
        let eff_k = k.unwrap_or(eff_k);
        let eff_w = w.unwrap_or(eff_w);
        let eff_hpc = is_hpc.unwrap_or(eff_hpc);
        let eff_max_occ = max_occ.unwrap_or(usize::MAX);
        validate_index_geometry(eff_w, eff_k)?;

        let pool = ExecutionPool::new(threads);
        let fasta_path = path;
        let rust_index = pool.run_bounded(py, true, move || -> PyResult<RustIndex> {
            let seqs = rammap::fasta::read_fasta(&fasta_path).map_err(io_or_format_err)?;
            Ok(RustIndex::build(seqs, eff_w, eff_k, eff_hpc, eff_max_occ))
        })??;

        let idx_bound = Bound::new(
            py,
            Index {
                inner: Arc::new(rust_index),
            },
        )?;
        Self::build_with_pool(
            py,
            idx_bound,
            preset,
            options,
            do_cigar,
            do_cs,
            cs_long,
            do_md,
            do_ds,
            mid_occ_frac,
            junctions_bed,
            junctions_spsc,
            spsc_scale,
            jump_bed,
            pool,
        )
    }

    /// Load a saved index file from disk and construct an `Aligner`.
    #[staticmethod]
    #[pyo3(signature = (
        path,
        *,
        preset=PresetArg::Preset(RustPreset::MapOnt),
        options=None,
        mid_occ_frac=2e-4,
        do_cigar=true,
        do_cs=false,
        cs_long=false,
        do_md=false,
        do_ds=false,
        junctions_bed=None,
        junctions_spsc=None,
        spsc_scale=None,
        jump_bed=None,
        threads=1,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn from_index(
        py: Python<'_>,
        path: PathBuf,
        preset: PresetArg,
        options: Option<PyMapOptions>,
        mid_occ_frac: f32,
        do_cigar: bool,
        do_cs: bool,
        cs_long: bool,
        do_md: bool,
        do_ds: bool,
        junctions_bed: Option<PathBuf>,
        junctions_spsc: Option<PathBuf>,
        spsc_scale: Option<f32>,
        jump_bed: Option<PathBuf>,
        threads: usize,
    ) -> PyResult<Self> {
        let idx = Index::load(py, path)?;
        let idx_bound = Bound::new(py, idx)?;
        Self::build_with_pool(
            py,
            idx_bound,
            preset,
            options,
            do_cigar,
            do_cs,
            cs_long,
            do_md,
            do_ds,
            mid_occ_frac,
            junctions_bed,
            junctions_spsc,
            spsc_scale,
            jump_bed,
            ExecutionPool::new(threads),
        )
    }

    /// Construct an `Aligner` from any reference path, automatically detecting pre-built
    /// binary indexes (`RMMI` / minimap2 `.mmi`) via magic-byte sniffing vs FASTA/FASTQ files.
    #[staticmethod]
    #[pyo3(signature = (
        path,
        *,
        preset=PresetArg::Preset(RustPreset::MapOnt),
        options=None,
        k=None,
        w=None,
        is_hpc=None,
        max_occ=None,
        mid_occ_frac=2e-4,
        do_cigar=true,
        do_cs=false,
        cs_long=false,
        do_md=false,
        do_ds=false,
        junctions_bed=None,
        junctions_spsc=None,
        spsc_scale=None,
        jump_bed=None,
        threads=1,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn from_reference(
        py: Python<'_>,
        path: PathBuf,
        preset: PresetArg,
        options: Option<PyMapOptions>,
        k: Option<usize>,
        w: Option<usize>,
        is_hpc: Option<bool>,
        max_occ: Option<usize>,
        mid_occ_frac: f32,
        do_cigar: bool,
        do_cs: bool,
        cs_long: bool,
        do_md: bool,
        do_ds: bool,
        junctions_bed: Option<PathBuf>,
        junctions_spsc: Option<PathBuf>,
        spsc_scale: Option<f32>,
        jump_bed: Option<PathBuf>,
        threads: usize,
    ) -> PyResult<Self> {
        if is_index_path(&path)? {
            let idx = Index::load(py, path)?;
            if let Some(exp_k) = k
                && exp_k != idx.inner.kmer_size
            {
                return Err(format_err(format!(
                    "k={exp_k} does not match pre-built index k={}",
                    idx.inner.kmer_size
                )));
            }
            if let Some(exp_w) = w
                && exp_w != idx.inner.window_size
            {
                return Err(format_err(format!(
                    "w={exp_w} does not match pre-built index w={}",
                    idx.inner.window_size
                )));
            }
            if let Some(exp_hpc) = is_hpc
                && exp_hpc != idx.inner.homopolymer_compressed
            {
                return Err(format_err(format!(
                    "is_hpc={exp_hpc} does not match pre-built index is_hpc={}",
                    idx.inner.homopolymer_compressed
                )));
            }
            let idx_bound = Bound::new(py, idx)?;
            Self::build_with_pool(
                py,
                idx_bound,
                preset,
                options,
                do_cigar,
                do_cs,
                cs_long,
                do_md,
                do_ds,
                mid_occ_frac,
                junctions_bed,
                junctions_spsc,
                spsc_scale,
                jump_bed,
                ExecutionPool::new(threads),
            )
        } else {
            Self::from_fasta(
                py,
                path,
                preset,
                options,
                k,
                w,
                is_hpc,
                max_occ,
                mid_occ_frac,
                do_cigar,
                do_cs,
                cs_long,
                do_md,
                do_ds,
                junctions_bed,
                junctions_spsc,
                spsc_scale,
                jump_bed,
                threads,
            )
        }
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

    /// Configured Rayon worker thread count (`0` means shared global pool / all cores).
    #[getter]
    fn threads(&self) -> usize {
        self.pool.threads()
    }

    /// Return a new `Aligner` sharing the same `Index` and thread pool with updated `MapOptions`.
    fn with_options(&self, py: Python<'_>, options: PyMapOptions) -> PyResult<Self> {
        let mut opt: MapOptions = options.into();
        calibrate_mid_occ(&mut opt, &self.index, self.mid_occ_frac);
        let eqx = opt.flags.contains(AlignFlags::EQX);
        if self.jump_db.is_some() && eqx {
            return Err(format_err(
                "jump_bed (-j) cannot be combined with AlignFlags.EQX (--eqx)",
            ));
        }
        let mut out_cfg = self.out_cfg.clone();
        out_cfg.do_cigar = opt.flags.contains(AlignFlags::OUT_CIGAR)
            || out_cfg.do_cs
            || out_cfg.do_md
            || out_cfg.do_ds;
        if out_cfg.do_cigar {
            opt.flags.insert(AlignFlags::OUT_CIGAR);
        }
        out_cfg.eqx = eqx;
        Ok(Self {
            index_py: self.index_py.clone_ref(py),
            index: self.index.clone(),
            options: opt,
            out_cfg,
            mid_occ_frac: self.mid_occ_frac,
            junc_db: self.junc_db.clone(),
            jump_db: self.jump_db.clone(),
            pool: self.pool.clone(),
        })
    }

    /// Return a new `Aligner` sharing the same `Index` and thread pool with BED splice junctions (`--junc-bed`) loaded.
    fn with_junctions_bed(&self, py: Python<'_>, path: PathBuf) -> PyResult<Self> {
        let db = load_bed_junc_db(&self.index, &path)?;
        Ok(Self {
            index_py: self.index_py.clone_ref(py),
            index: self.index.clone(),
            options: self.options.clone(),
            out_cfg: self.out_cfg.clone(),
            mid_occ_frac: self.mid_occ_frac,
            junc_db: Some(db),
            jump_db: self.jump_db.clone(),
            pool: self.pool.clone(),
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
            mid_occ_frac: self.mid_occ_frac,
            junc_db: Some(db),
            jump_db: self.jump_db.clone(),
            pool: self.pool.clone(),
        })
    }

    /// Return a new `Aligner` sharing the same `Index` and thread pool with a BED12 jump-splice DB (`-j`) loaded.
    fn with_jump_bed(&self, py: Python<'_>, path: PathBuf) -> PyResult<Self> {
        if self.out_cfg.eqx || self.options.flags.contains(AlignFlags::EQX) {
            return Err(format_err(
                "jump_bed (-j) cannot be combined with AlignFlags.EQX (--eqx)",
            ));
        }
        let db = load_jump_bed_db(&self.index, &path)?;
        Ok(Self {
            index_py: self.index_py.clone_ref(py),
            index: self.index.clone(),
            options: self.options.clone(),
            out_cfg: self.out_cfg.clone(),
            mid_occ_frac: self.mid_occ_frac,
            junc_db: self.junc_db.clone(),
            jump_db: Some(db),
            pool: self.pool.clone(),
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

        let uses_par_chain = self.options.flags.contains(AlignFlags::PAR_CHAIN);
        let batch_data = self.pool.run_bounded(py, uses_par_chain, || {
            let mut ctx = AlignmentContext::new();
            let mut map_ctx = MapContext::new();
            let qseq = input.seq_bytes();
            let qname = String::from_utf8_lossy(input.name_bytes());
            let pq = self.align_one_query(&qname, qseq, &mut ctx, &mut map_ctx);
            MappingBatchData::from_processed_queries(
                self.index.clone(),
                vec![(pq, qseq.len())],
                &self.options,
                &self.out_cfg,
            )
        })?;
        drop(input);

        let end = batch_data.query_ids.len();
        Ok(MappingIterator {
            batch: Arc::new(batch_data),
            pos: AtomicUsize::new(0),
            end,
        })
    }

    /// Align a batch of single-end queries, reusing per-worker DP/chaining contexts and returning a CSR `MappingBatch`.
    fn map_batch(&self, py: Python<'_>, queries: &Bound<'_, PyAny>) -> PyResult<MappingBatch> {
        let inputs = extract_seq_inputs(queries)?;
        let uses_par_chain = self.options.flags.contains(AlignFlags::PAR_CHAIN);

        let per_query = self.pool.map_with_scratch(
            py,
            &inputs,
            uses_par_chain,
            || (AlignmentContext::new(), MapContext::new()),
            |(ctx, map_ctx), q| {
                let qseq = q.seq_bytes();
                let qname = String::from_utf8_lossy(q.name_bytes());
                let pq = self.align_one_query(&qname, qseq, ctx, map_ctx);
                (pq, qseq.len())
            },
        )?;
        drop(inputs);

        let batch_data = py.detach(|| {
            MappingBatchData::from_processed_queries(
                self.index.clone(),
                per_query,
                &self.options,
                &self.out_cfg,
            )
        });

        Ok(MappingBatch {
            data: Arc::new(batch_data),
        })
    }

    /// Align a paired-end read pair passed either as `(record1, record2)` or `(name, seq1, seq2)`,
    /// returning `(read1_iterator, read2_iterator)` with full `is_proper_pair` and `FullCigar` support.
    #[pyo3(signature = (first, second, third=None))]
    fn map_pair(
        &self,
        py: Python<'_>,
        first: &Bound<'_, PyAny>,
        second: &Bound<'_, PyAny>,
        third: Option<ByteInput>,
    ) -> PyResult<(MappingIterator, MappingIterator)> {
        let pair = if let Some(seq2) = third {
            let name = first.extract::<ByteInput>()?;
            let seq1 = second.extract::<ByteInput>()?;
            OwnedPairInput::SharedName { name, seq1, seq2 }
        } else if let (Ok(r1), Ok(r2)) = (first.cast::<Record>(), second.cast::<Record>()) {
            OwnedPairInput::TwoRecords(r1.get().data.clone(), r2.get().data.clone())
        } else {
            OwnedPairInput::TwoSeqInputs(
                extract_one_seq_input(first)?,
                extract_one_seq_input(second)?,
            )
        };

        let uses_par_chain = self.options.flags.contains(AlignFlags::PAR_CHAIN);
        let (b1, b2) = self.pool.run_bounded(py, uses_par_chain, || {
            let mut ctx = AlignmentContext::new();
            let mut map_ctx = MapContext::new();
            let (n1, s1, n2, s2) = pair.parts();
            let qn1 = String::from_utf8_lossy(n1);
            let qn2 = String::from_utf8_lossy(n2);
            let (pq1, pq2) = self.align_one_pair(&qn1, s1, &qn2, s2, &mut ctx, &mut map_ctx);
            let d1 = MappingBatchData::from_processed_queries(
                self.index.clone(),
                vec![(pq1, s1.len())],
                &self.options,
                &self.out_cfg,
            );
            let d2 = MappingBatchData::from_processed_queries(
                self.index.clone(),
                vec![(pq2, s2.len())],
                &self.options,
                &self.out_cfg,
            );
            (d1, d2)
        })?;
        drop(pair);

        let end1 = b1.query_ids.len();
        let end2 = b2.query_ids.len();
        Ok((
            MappingIterator {
                batch: Arc::new(b1),
                pos: AtomicUsize::new(0),
                end: end1,
            },
            MappingIterator {
                batch: Arc::new(b2),
                pos: AtomicUsize::new(0),
                end: end2,
            },
        ))
    }

    /// Align a batch of paired-end reads (`(rec1, rec2)`, `((n1, s1), (n2, s2))`, or `(name, s1, s2)`),
    /// returning a `PairedMappingBatch` with `.read1` and `.read2` `MappingBatch`es.
    fn map_pairs_batch(
        &self,
        py: Python<'_>,
        pairs: &Bound<'_, PyAny>,
    ) -> PyResult<PairedMappingBatch> {
        let inputs = extract_pair_inputs(pairs)?;
        let uses_par_chain = self.options.flags.contains(AlignFlags::PAR_CHAIN);

        let per_pair = self.pool.map_with_scratch(
            py,
            &inputs,
            uses_par_chain,
            || (AlignmentContext::new(), MapContext::new()),
            |(ctx, map_ctx), p| {
                let (n1, s1, n2, s2) = p.parts();
                let qn1 = String::from_utf8_lossy(n1);
                let qn2 = String::from_utf8_lossy(n2);
                let (pq1, pq2) = self.align_one_pair(&qn1, s1, &qn2, s2, ctx, map_ctx);
                ((pq1, s1.len()), (pq2, s2.len()))
            },
        )?;
        drop(inputs);

        let (d1, d2) = py.detach(|| {
            let mut v1 = Vec::with_capacity(per_pair.len());
            let mut v2 = Vec::with_capacity(per_pair.len());
            for (r1, r2) in per_pair {
                v1.push(r1);
                v2.push(r2);
            }
            (
                MappingBatchData::from_processed_queries(
                    self.index.clone(),
                    v1,
                    &self.options,
                    &self.out_cfg,
                ),
                MappingBatchData::from_processed_queries(
                    self.index.clone(),
                    v2,
                    &self.options,
                    &self.out_cfg,
                ),
            )
        });

        Ok(PairedMappingBatch {
            read1: MappingBatch { data: Arc::new(d1) },
            read2: MappingBatch { data: Arc::new(d2) },
        })
    }

    fn __repr__(&self) -> String {
        format!(
            "Aligner(targets={}, k={}, w={}, threads={})",
            self.index.seqs.len(),
            self.index.kmer_size,
            self.index.window_size,
            self.pool.threads()
        )
    }
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<CigarElement>()?;
    m.add_class::<FullCigar>()?;
    m.add_class::<IndexBuilder>()?;
    m.add_class::<Index>()?;
    m.add_class::<Aligner>()?;
    m.add_class::<Mapping>()?;
    m.add_class::<MappingIterator>()?;
    m.add_class::<QueryMappings>()?;
    m.add_class::<MappingBatch>()?;
    m.add_class::<MappingBatchIterator>()?;
    m.add_class::<PairedMappingBatch>()?;
    m.add_class::<PairedMappingBatchIterator>()?;
    Ok(())
}
