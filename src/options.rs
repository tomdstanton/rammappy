use crate::align::PresetArg;
use pyo3::prelude::*;
use pyo3::sync::PyOnceLock;
use rammap::align::map::{
    AlignFlags, AlignmentParams, ChainingParams, FilteringParams, MapOptions, PairedEndParams,
    ScoringParams, SeedingParams,
};
use rammap::api::{Preset as RustPreset, apply_preset_str, finalize_options};
use std::collections::HashMap;

static ALIGN_FLAGS_TYPE: PyOnceLock<Py<PyAny>> = PyOnceLock::new();

fn wrap_align_flags<'py>(py: Python<'py>, bits: u64) -> PyResult<Bound<'py, PyAny>> {
    let cls = ALIGN_FLAGS_TYPE.get_or_try_init(py, || -> PyResult<Py<PyAny>> {
        let m = py.import("rammappy.options")?;
        Ok(m.getattr("AlignFlags")?.unbind())
    })?;
    cls.bind(py).call1((bits,))
}

#[pyfunction]
fn _align_flag_bits() -> HashMap<&'static str, u64> {
    HashMap::from([
        ("NO_DIAG", AlignFlags::NO_DIAG.bits()),
        ("NO_DUAL", AlignFlags::NO_DUAL.bits()),
        ("NO_QUAL", AlignFlags::NO_QUAL.bits()),
        ("OUT_CIGAR", AlignFlags::OUT_CIGAR.bits()),
        ("SPLICE", AlignFlags::SPLICE.bits()),
        ("SPLICE_FOR", AlignFlags::SPLICE_FOR.bits()),
        ("SPLICE_REV", AlignFlags::SPLICE_REV.bits()),
        ("NO_LJOIN", AlignFlags::NO_LJOIN.bits()),
        ("INDEPEND_SEG", AlignFlags::INDEPEND_SEG.bits()),
        ("SHORT_READ", AlignFlags::SHORT_READ.bits()),
        ("FRAG_MODE", AlignFlags::FRAG_MODE.bits()),
        ("NO_PRINT_2ND", AlignFlags::NO_PRINT_2ND.bits()),
        ("EQX", AlignFlags::EQX.bits()),
        ("LONG_CIGAR", AlignFlags::LONG_CIGAR.bits()),
        ("SOFTCLIP", AlignFlags::SOFTCLIP.bits()),
        ("SPLICE_FLANK", AlignFlags::SPLICE_FLANK.bits()),
        ("FOR_ONLY", AlignFlags::FOR_ONLY.bits()),
        ("REV_ONLY", AlignFlags::REV_ONLY.bits()),
        ("HEAP_SORT", AlignFlags::HEAP_SORT.bits()),
        ("ALL_CHAINS", AlignFlags::ALL_CHAINS.bits()),
        ("NO_END_FLT", AlignFlags::NO_END_FLT.bits()),
        ("HARD_MASK_LEVEL", AlignFlags::HARD_MASK_LEVEL.bits()),
        ("SAM_HIT_ONLY", AlignFlags::SAM_HIT_ONLY.bits()),
        ("PAF_NO_HIT", AlignFlags::PAF_NO_HIT.bits()),
        ("NO_HASH_NAME", AlignFlags::NO_HASH_NAME.bits()),
        ("RMQ_CHAIN", AlignFlags::RMQ_CHAIN.bits()),
        ("QSTRAND", AlignFlags::QSTRAND.bits()),
        ("NO_INV", AlignFlags::NO_INV.bits()),
        ("SPLICE_OLD", AlignFlags::SPLICE_OLD.bits()),
        ("SECONDARY_SEQ", AlignFlags::SECONDARY_SEQ.bits()),
        ("WEAK_PAIRING", AlignFlags::WEAK_PAIRING.bits()),
        ("SR_RNA", AlignFlags::SR_RNA.bits()),
        ("OUT_JUNC", AlignFlags::OUT_JUNC.bits()),
        ("PAR_CHAIN", AlignFlags::PAR_CHAIN.bits()),
    ])
}

/// Immutable seeding parameters.
#[pyclass(
    module = "rammappy._rammappy",
    name = "SeedingParams",
    frozen,
    eq,
    from_py_object
)]
#[derive(Clone, Debug, PartialEq)]
pub struct PySeedingParams {
    #[pyo3(get)]
    pub mid_occ: usize,
    #[pyo3(get)]
    pub max_occ: usize,
    #[pyo3(get)]
    pub max_max_occ: usize,
    #[pyo3(get)]
    pub occ_dist: i32,
    #[pyo3(get)]
    pub q_occ_frac: f32,
    #[pyo3(get)]
    pub min_mid_occ: i32,
    #[pyo3(get)]
    pub max_mid_occ: i32,
}

#[pymethods]
impl PySeedingParams {
    #[new]
    #[pyo3(signature = (
        *,
        mid_occ=None,
        max_occ=None,
        max_max_occ=None,
        occ_dist=None,
        q_occ_frac=None,
        min_mid_occ=None,
        max_mid_occ=None,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        mid_occ: Option<usize>,
        max_occ: Option<usize>,
        max_max_occ: Option<usize>,
        occ_dist: Option<i32>,
        q_occ_frac: Option<f32>,
        min_mid_occ: Option<i32>,
        max_mid_occ: Option<i32>,
    ) -> Self {
        let d: Self = MapOptions::default().seeding.into();
        d.replace(
            mid_occ,
            max_occ,
            max_max_occ,
            occ_dist,
            q_occ_frac,
            min_mid_occ,
            max_mid_occ,
        )
    }

    #[pyo3(signature = (
        *,
        mid_occ=None,
        max_occ=None,
        max_max_occ=None,
        occ_dist=None,
        q_occ_frac=None,
        min_mid_occ=None,
        max_mid_occ=None,
    ))]
    #[allow(clippy::too_many_arguments)]
    pub fn replace(
        &self,
        mid_occ: Option<usize>,
        max_occ: Option<usize>,
        max_max_occ: Option<usize>,
        occ_dist: Option<i32>,
        q_occ_frac: Option<f32>,
        min_mid_occ: Option<i32>,
        max_mid_occ: Option<i32>,
    ) -> Self {
        Self {
            mid_occ: mid_occ.unwrap_or(self.mid_occ),
            max_occ: max_occ.unwrap_or(self.max_occ),
            max_max_occ: max_max_occ.unwrap_or(self.max_max_occ),
            occ_dist: occ_dist.unwrap_or(self.occ_dist),
            q_occ_frac: q_occ_frac.unwrap_or(self.q_occ_frac),
            min_mid_occ: min_mid_occ.unwrap_or(self.min_mid_occ),
            max_mid_occ: max_mid_occ.unwrap_or(self.max_mid_occ),
        }
    }

    #[pyo3(signature = (
        *,
        mid_occ=None,
        max_occ=None,
        max_max_occ=None,
        occ_dist=None,
        q_occ_frac=None,
        min_mid_occ=None,
        max_mid_occ=None,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn __replace__(
        &self,
        mid_occ: Option<usize>,
        max_occ: Option<usize>,
        max_max_occ: Option<usize>,
        occ_dist: Option<i32>,
        q_occ_frac: Option<f32>,
        min_mid_occ: Option<i32>,
        max_mid_occ: Option<i32>,
    ) -> Self {
        self.replace(
            mid_occ,
            max_occ,
            max_max_occ,
            occ_dist,
            q_occ_frac,
            min_mid_occ,
            max_mid_occ,
        )
    }

    fn __repr__(&self) -> String {
        format!(
            "SeedingParams(mid_occ={}, max_occ={}, max_max_occ={}, occ_dist={}, q_occ_frac={}, min_mid_occ={}, max_mid_occ={})",
            self.mid_occ,
            self.max_occ,
            self.max_max_occ,
            self.occ_dist,
            self.q_occ_frac,
            self.min_mid_occ,
            self.max_mid_occ
        )
    }
}

impl From<SeedingParams> for PySeedingParams {
    fn from(c: SeedingParams) -> Self {
        Self {
            mid_occ: c.mid_occ,
            max_occ: c.max_occ,
            max_max_occ: c.max_max_occ,
            occ_dist: c.occ_dist,
            q_occ_frac: c.q_occ_frac,
            min_mid_occ: c.min_mid_occ,
            max_mid_occ: c.max_mid_occ,
        }
    }
}

impl From<PySeedingParams> for SeedingParams {
    fn from(p: PySeedingParams) -> Self {
        Self {
            mid_occ: p.mid_occ,
            max_occ: p.max_occ,
            max_max_occ: p.max_max_occ,
            occ_dist: p.occ_dist,
            q_occ_frac: p.q_occ_frac,
            min_mid_occ: p.min_mid_occ,
            max_mid_occ: p.max_mid_occ,
        }
    }
}

/// Immutable chaining parameters.
#[pyclass(
    module = "rammappy._rammappy",
    name = "ChainingParams",
    frozen,
    eq,
    from_py_object
)]
#[derive(Clone, Debug, PartialEq)]
pub struct PyChainingParams {
    #[pyo3(get)]
    pub min_cnt: i32,
    #[pyo3(get)]
    pub min_chain_score: i32,
    #[pyo3(get)]
    pub max_gap: i32,
    #[pyo3(get)]
    pub max_gap_ref: i32,
    #[pyo3(get)]
    pub max_dist_x: i32,
    #[pyo3(get)]
    pub max_dist_y: i32,
    #[pyo3(get)]
    pub bandwidth: i32,
    #[pyo3(get)]
    pub bandwidth_long: i32,
    #[pyo3(get)]
    pub max_chain_skip: i32,
    #[pyo3(get)]
    pub max_chain_iter: i32,
    #[pyo3(get)]
    pub chn_pen_gap: f32,
    #[pyo3(get)]
    pub chn_pen_skip: f32,
    #[pyo3(get)]
    pub chain_gap_scale: f32,
    #[pyo3(get)]
    pub rmq_rescue_size: i32,
    #[pyo3(get)]
    pub rmq_rescue_ratio: f32,
    #[pyo3(get)]
    pub rmq_inner_dist: i32,
    #[pyo3(get)]
    pub rmq_size_cap: i32,
}

#[pymethods]
impl PyChainingParams {
    #[new]
    #[pyo3(signature = (
        *,
        min_cnt=None,
        min_chain_score=None,
        max_gap=None,
        max_gap_ref=None,
        max_dist_x=None,
        max_dist_y=None,
        bandwidth=None,
        bandwidth_long=None,
        max_chain_skip=None,
        max_chain_iter=None,
        chn_pen_gap=None,
        chn_pen_skip=None,
        chain_gap_scale=None,
        rmq_rescue_size=None,
        rmq_rescue_ratio=None,
        rmq_inner_dist=None,
        rmq_size_cap=None,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        min_cnt: Option<i32>,
        min_chain_score: Option<i32>,
        max_gap: Option<i32>,
        max_gap_ref: Option<i32>,
        max_dist_x: Option<i32>,
        max_dist_y: Option<i32>,
        bandwidth: Option<i32>,
        bandwidth_long: Option<i32>,
        max_chain_skip: Option<i32>,
        max_chain_iter: Option<i32>,
        chn_pen_gap: Option<f32>,
        chn_pen_skip: Option<f32>,
        chain_gap_scale: Option<f32>,
        rmq_rescue_size: Option<i32>,
        rmq_rescue_ratio: Option<f32>,
        rmq_inner_dist: Option<i32>,
        rmq_size_cap: Option<i32>,
    ) -> Self {
        let d: Self = MapOptions::default().chaining.into();
        d.replace(
            min_cnt,
            min_chain_score,
            max_gap,
            max_gap_ref,
            max_dist_x,
            max_dist_y,
            bandwidth,
            bandwidth_long,
            max_chain_skip,
            max_chain_iter,
            chn_pen_gap,
            chn_pen_skip,
            chain_gap_scale,
            rmq_rescue_size,
            rmq_rescue_ratio,
            rmq_inner_dist,
            rmq_size_cap,
        )
    }

    #[pyo3(signature = (
        *,
        min_cnt=None,
        min_chain_score=None,
        max_gap=None,
        max_gap_ref=None,
        max_dist_x=None,
        max_dist_y=None,
        bandwidth=None,
        bandwidth_long=None,
        max_chain_skip=None,
        max_chain_iter=None,
        chn_pen_gap=None,
        chn_pen_skip=None,
        chain_gap_scale=None,
        rmq_rescue_size=None,
        rmq_rescue_ratio=None,
        rmq_inner_dist=None,
        rmq_size_cap=None,
    ))]
    #[allow(clippy::too_many_arguments)]
    pub fn replace(
        &self,
        min_cnt: Option<i32>,
        min_chain_score: Option<i32>,
        max_gap: Option<i32>,
        max_gap_ref: Option<i32>,
        max_dist_x: Option<i32>,
        max_dist_y: Option<i32>,
        bandwidth: Option<i32>,
        bandwidth_long: Option<i32>,
        max_chain_skip: Option<i32>,
        max_chain_iter: Option<i32>,
        chn_pen_gap: Option<f32>,
        chn_pen_skip: Option<f32>,
        chain_gap_scale: Option<f32>,
        rmq_rescue_size: Option<i32>,
        rmq_rescue_ratio: Option<f32>,
        rmq_inner_dist: Option<i32>,
        rmq_size_cap: Option<i32>,
    ) -> Self {
        Self {
            min_cnt: min_cnt.unwrap_or(self.min_cnt),
            min_chain_score: min_chain_score.unwrap_or(self.min_chain_score),
            max_gap: max_gap.unwrap_or(self.max_gap),
            max_gap_ref: max_gap_ref.unwrap_or(self.max_gap_ref),
            max_dist_x: max_dist_x.unwrap_or(self.max_dist_x),
            max_dist_y: max_dist_y.unwrap_or(self.max_dist_y),
            bandwidth: bandwidth.unwrap_or(self.bandwidth),
            bandwidth_long: bandwidth_long.unwrap_or(self.bandwidth_long),
            max_chain_skip: max_chain_skip.unwrap_or(self.max_chain_skip),
            max_chain_iter: max_chain_iter.unwrap_or(self.max_chain_iter),
            chn_pen_gap: chn_pen_gap.unwrap_or(self.chn_pen_gap),
            chn_pen_skip: chn_pen_skip.unwrap_or(self.chn_pen_skip),
            chain_gap_scale: chain_gap_scale.unwrap_or(self.chain_gap_scale),
            rmq_rescue_size: rmq_rescue_size.unwrap_or(self.rmq_rescue_size),
            rmq_rescue_ratio: rmq_rescue_ratio.unwrap_or(self.rmq_rescue_ratio),
            rmq_inner_dist: rmq_inner_dist.unwrap_or(self.rmq_inner_dist),
            rmq_size_cap: rmq_size_cap.unwrap_or(self.rmq_size_cap),
        }
    }

    #[pyo3(signature = (
        *,
        min_cnt=None,
        min_chain_score=None,
        max_gap=None,
        max_gap_ref=None,
        max_dist_x=None,
        max_dist_y=None,
        bandwidth=None,
        bandwidth_long=None,
        max_chain_skip=None,
        max_chain_iter=None,
        chn_pen_gap=None,
        chn_pen_skip=None,
        chain_gap_scale=None,
        rmq_rescue_size=None,
        rmq_rescue_ratio=None,
        rmq_inner_dist=None,
        rmq_size_cap=None,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn __replace__(
        &self,
        min_cnt: Option<i32>,
        min_chain_score: Option<i32>,
        max_gap: Option<i32>,
        max_gap_ref: Option<i32>,
        max_dist_x: Option<i32>,
        max_dist_y: Option<i32>,
        bandwidth: Option<i32>,
        bandwidth_long: Option<i32>,
        max_chain_skip: Option<i32>,
        max_chain_iter: Option<i32>,
        chn_pen_gap: Option<f32>,
        chn_pen_skip: Option<f32>,
        chain_gap_scale: Option<f32>,
        rmq_rescue_size: Option<i32>,
        rmq_rescue_ratio: Option<f32>,
        rmq_inner_dist: Option<i32>,
        rmq_size_cap: Option<i32>,
    ) -> Self {
        self.replace(
            min_cnt,
            min_chain_score,
            max_gap,
            max_gap_ref,
            max_dist_x,
            max_dist_y,
            bandwidth,
            bandwidth_long,
            max_chain_skip,
            max_chain_iter,
            chn_pen_gap,
            chn_pen_skip,
            chain_gap_scale,
            rmq_rescue_size,
            rmq_rescue_ratio,
            rmq_inner_dist,
            rmq_size_cap,
        )
    }

    fn __repr__(&self) -> String {
        format!(
            "ChainingParams(min_cnt={}, min_chain_score={}, max_gap={}, max_gap_ref={}, bandwidth={}, bandwidth_long={}, max_chain_skip={}, max_chain_iter={})",
            self.min_cnt,
            self.min_chain_score,
            self.max_gap,
            self.max_gap_ref,
            self.bandwidth,
            self.bandwidth_long,
            self.max_chain_skip,
            self.max_chain_iter
        )
    }
}

impl From<ChainingParams> for PyChainingParams {
    fn from(c: ChainingParams) -> Self {
        Self {
            min_cnt: c.min_cnt,
            min_chain_score: c.min_chain_score,
            max_gap: c.max_gap,
            max_gap_ref: c.max_gap_ref,
            max_dist_x: c.max_dist_x,
            max_dist_y: c.max_dist_y,
            bandwidth: c.bandwidth,
            bandwidth_long: c.bandwidth_long,
            max_chain_skip: c.max_chain_skip,
            max_chain_iter: c.max_chain_iter,
            chn_pen_gap: c.chn_pen_gap,
            chn_pen_skip: c.chn_pen_skip,
            chain_gap_scale: c.chain_gap_scale,
            rmq_rescue_size: c.rmq_rescue_size,
            rmq_rescue_ratio: c.rmq_rescue_ratio,
            rmq_inner_dist: c.rmq_inner_dist,
            rmq_size_cap: c.rmq_size_cap,
        }
    }
}

impl From<PyChainingParams> for ChainingParams {
    fn from(p: PyChainingParams) -> Self {
        Self {
            min_cnt: p.min_cnt,
            min_chain_score: p.min_chain_score,
            max_gap: p.max_gap,
            max_gap_ref: p.max_gap_ref,
            max_dist_x: p.max_dist_x,
            max_dist_y: p.max_dist_y,
            bandwidth: p.bandwidth,
            bandwidth_long: p.bandwidth_long,
            max_chain_skip: p.max_chain_skip,
            max_chain_iter: p.max_chain_iter,
            chn_pen_gap: p.chn_pen_gap,
            chn_pen_skip: p.chn_pen_skip,
            chain_gap_scale: p.chain_gap_scale,
            rmq_rescue_size: p.rmq_rescue_size,
            rmq_rescue_ratio: p.rmq_rescue_ratio,
            rmq_inner_dist: p.rmq_inner_dist,
            rmq_size_cap: p.rmq_size_cap,
        }
    }
}

/// Immutable scoring parameters.
#[pyclass(
    module = "rammappy._rammappy",
    name = "ScoringParams",
    frozen,
    eq,
    from_py_object
)]
#[derive(Clone, Debug, PartialEq)]
pub struct PyScoringParams {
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
    pub transition: i32,
    #[pyo3(get)]
    pub ambig_penalty: i32,
    #[pyo3(get)]
    pub noncanon_penalty: i32,
    #[pyo3(get)]
    pub junc_bonus: i32,
    #[pyo3(get)]
    pub junc_pen: i32,
}

#[pymethods]
impl PyScoringParams {
    #[new]
    #[pyo3(signature = (
        *,
        match_score=None,
        mismatch_penalty=None,
        gap_open=None,
        gap_extend=None,
        gap_open2=None,
        gap_extend2=None,
        transition=None,
        ambig_penalty=None,
        noncanon_penalty=None,
        junc_bonus=None,
        junc_pen=None,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        match_score: Option<i32>,
        mismatch_penalty: Option<i32>,
        gap_open: Option<i32>,
        gap_extend: Option<i32>,
        gap_open2: Option<i32>,
        gap_extend2: Option<i32>,
        transition: Option<i32>,
        ambig_penalty: Option<i32>,
        noncanon_penalty: Option<i32>,
        junc_bonus: Option<i32>,
        junc_pen: Option<i32>,
    ) -> Self {
        let d: Self = MapOptions::default().scoring.into();
        d.replace(
            match_score,
            mismatch_penalty,
            gap_open,
            gap_extend,
            gap_open2,
            gap_extend2,
            transition,
            ambig_penalty,
            noncanon_penalty,
            junc_bonus,
            junc_pen,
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
        transition=None,
        ambig_penalty=None,
        noncanon_penalty=None,
        junc_bonus=None,
        junc_pen=None,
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
        transition: Option<i32>,
        ambig_penalty: Option<i32>,
        noncanon_penalty: Option<i32>,
        junc_bonus: Option<i32>,
        junc_pen: Option<i32>,
    ) -> Self {
        Self {
            match_score: match_score.unwrap_or(self.match_score),
            mismatch_penalty: mismatch_penalty.unwrap_or(self.mismatch_penalty),
            gap_open: gap_open.unwrap_or(self.gap_open),
            gap_extend: gap_extend.unwrap_or(self.gap_extend),
            gap_open2: gap_open2.unwrap_or(self.gap_open2),
            gap_extend2: gap_extend2.unwrap_or(self.gap_extend2),
            transition: transition.unwrap_or(self.transition),
            ambig_penalty: ambig_penalty.unwrap_or(self.ambig_penalty),
            noncanon_penalty: noncanon_penalty.unwrap_or(self.noncanon_penalty),
            junc_bonus: junc_bonus.unwrap_or(self.junc_bonus),
            junc_pen: junc_pen.unwrap_or(self.junc_pen),
        }
    }

    #[pyo3(signature = (
        *,
        match_score=None,
        mismatch_penalty=None,
        gap_open=None,
        gap_extend=None,
        gap_open2=None,
        gap_extend2=None,
        transition=None,
        ambig_penalty=None,
        noncanon_penalty=None,
        junc_bonus=None,
        junc_pen=None,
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
        transition: Option<i32>,
        ambig_penalty: Option<i32>,
        noncanon_penalty: Option<i32>,
        junc_bonus: Option<i32>,
        junc_pen: Option<i32>,
    ) -> Self {
        self.replace(
            match_score,
            mismatch_penalty,
            gap_open,
            gap_extend,
            gap_open2,
            gap_extend2,
            transition,
            ambig_penalty,
            noncanon_penalty,
            junc_bonus,
            junc_pen,
        )
    }

    fn __repr__(&self) -> String {
        format!(
            "ScoringParams(match_score={}, mismatch_penalty={}, gap_open={}, gap_extend={}, gap_open2={}, gap_extend2={})",
            self.match_score,
            self.mismatch_penalty,
            self.gap_open,
            self.gap_extend,
            self.gap_open2,
            self.gap_extend2
        )
    }
}

impl From<ScoringParams> for PyScoringParams {
    fn from(c: ScoringParams) -> Self {
        Self {
            match_score: c.match_score,
            mismatch_penalty: c.mismatch_penalty,
            gap_open: c.gap_open,
            gap_extend: c.gap_extend,
            gap_open2: c.gap_open2,
            gap_extend2: c.gap_extend2,
            transition: c.transition,
            ambig_penalty: c.ambig_penalty,
            noncanon_penalty: c.noncanon_penalty,
            junc_bonus: c.junc_bonus,
            junc_pen: c.junc_pen,
        }
    }
}

impl From<PyScoringParams> for ScoringParams {
    fn from(p: PyScoringParams) -> Self {
        Self {
            match_score: p.match_score,
            mismatch_penalty: p.mismatch_penalty,
            gap_open: p.gap_open,
            gap_extend: p.gap_extend,
            gap_open2: p.gap_open2,
            gap_extend2: p.gap_extend2,
            transition: p.transition,
            ambig_penalty: p.ambig_penalty,
            noncanon_penalty: p.noncanon_penalty,
            junc_bonus: p.junc_bonus,
            junc_pen: p.junc_pen,
        }
    }
}

/// Immutable base-level DP alignment parameters.
#[pyclass(
    module = "rammappy._rammappy",
    name = "AlignmentParams",
    frozen,
    eq,
    from_py_object
)]
#[derive(Clone, Debug, PartialEq)]
pub struct PyAlignmentParams {
    #[pyo3(get)]
    pub zdrop: i32,
    #[pyo3(get)]
    pub zdrop_inv: i32,
    #[pyo3(get)]
    pub end_bonus: i32,
    #[pyo3(get)]
    pub max_sw_mat: i64,
    #[pyo3(get)]
    pub min_dp_max: i32,
    #[pyo3(get)]
    pub min_dp_len: i32,
    #[pyo3(get)]
    pub anchor_ext_len: i32,
    #[pyo3(get)]
    pub anchor_ext_shift: i32,
    #[pyo3(get)]
    pub max_clip_ratio: f32,
}

#[pymethods]
impl PyAlignmentParams {
    #[new]
    #[pyo3(signature = (
        *,
        zdrop=None,
        zdrop_inv=None,
        end_bonus=None,
        max_sw_mat=None,
        min_dp_max=None,
        min_dp_len=None,
        anchor_ext_len=None,
        anchor_ext_shift=None,
        max_clip_ratio=None,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        zdrop: Option<i32>,
        zdrop_inv: Option<i32>,
        end_bonus: Option<i32>,
        max_sw_mat: Option<i64>,
        min_dp_max: Option<i32>,
        min_dp_len: Option<i32>,
        anchor_ext_len: Option<i32>,
        anchor_ext_shift: Option<i32>,
        max_clip_ratio: Option<f32>,
    ) -> Self {
        let d: Self = MapOptions::default().alignment.into();
        d.replace(
            zdrop,
            zdrop_inv,
            end_bonus,
            max_sw_mat,
            min_dp_max,
            min_dp_len,
            anchor_ext_len,
            anchor_ext_shift,
            max_clip_ratio,
        )
    }

    #[pyo3(signature = (
        *,
        zdrop=None,
        zdrop_inv=None,
        end_bonus=None,
        max_sw_mat=None,
        min_dp_max=None,
        min_dp_len=None,
        anchor_ext_len=None,
        anchor_ext_shift=None,
        max_clip_ratio=None,
    ))]
    #[allow(clippy::too_many_arguments)]
    pub fn replace(
        &self,
        zdrop: Option<i32>,
        zdrop_inv: Option<i32>,
        end_bonus: Option<i32>,
        max_sw_mat: Option<i64>,
        min_dp_max: Option<i32>,
        min_dp_len: Option<i32>,
        anchor_ext_len: Option<i32>,
        anchor_ext_shift: Option<i32>,
        max_clip_ratio: Option<f32>,
    ) -> Self {
        Self {
            zdrop: zdrop.unwrap_or(self.zdrop),
            zdrop_inv: zdrop_inv.unwrap_or(self.zdrop_inv),
            end_bonus: end_bonus.unwrap_or(self.end_bonus),
            max_sw_mat: max_sw_mat.unwrap_or(self.max_sw_mat),
            min_dp_max: min_dp_max.unwrap_or(self.min_dp_max),
            min_dp_len: min_dp_len.unwrap_or(self.min_dp_len),
            anchor_ext_len: anchor_ext_len.unwrap_or(self.anchor_ext_len),
            anchor_ext_shift: anchor_ext_shift.unwrap_or(self.anchor_ext_shift),
            max_clip_ratio: max_clip_ratio.unwrap_or(self.max_clip_ratio),
        }
    }

    #[pyo3(signature = (
        *,
        zdrop=None,
        zdrop_inv=None,
        end_bonus=None,
        max_sw_mat=None,
        min_dp_max=None,
        min_dp_len=None,
        anchor_ext_len=None,
        anchor_ext_shift=None,
        max_clip_ratio=None,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn __replace__(
        &self,
        zdrop: Option<i32>,
        zdrop_inv: Option<i32>,
        end_bonus: Option<i32>,
        max_sw_mat: Option<i64>,
        min_dp_max: Option<i32>,
        min_dp_len: Option<i32>,
        anchor_ext_len: Option<i32>,
        anchor_ext_shift: Option<i32>,
        max_clip_ratio: Option<f32>,
    ) -> Self {
        self.replace(
            zdrop,
            zdrop_inv,
            end_bonus,
            max_sw_mat,
            min_dp_max,
            min_dp_len,
            anchor_ext_len,
            anchor_ext_shift,
            max_clip_ratio,
        )
    }

    fn __repr__(&self) -> String {
        format!(
            "AlignmentParams(zdrop={}, zdrop_inv={}, end_bonus={}, min_dp_max={}, min_dp_len={})",
            self.zdrop, self.zdrop_inv, self.end_bonus, self.min_dp_max, self.min_dp_len
        )
    }
}

impl From<AlignmentParams> for PyAlignmentParams {
    fn from(c: AlignmentParams) -> Self {
        Self {
            zdrop: c.zdrop,
            zdrop_inv: c.zdrop_inv,
            end_bonus: c.end_bonus,
            max_sw_mat: c.max_sw_mat,
            min_dp_max: c.min_dp_max,
            min_dp_len: c.min_dp_len,
            anchor_ext_len: c.anchor_ext_len,
            anchor_ext_shift: c.anchor_ext_shift,
            max_clip_ratio: c.max_clip_ratio,
        }
    }
}

impl From<PyAlignmentParams> for AlignmentParams {
    fn from(p: PyAlignmentParams) -> Self {
        Self {
            zdrop: p.zdrop,
            zdrop_inv: p.zdrop_inv,
            end_bonus: p.end_bonus,
            max_sw_mat: p.max_sw_mat,
            min_dp_max: p.min_dp_max,
            min_dp_len: p.min_dp_len,
            anchor_ext_len: p.anchor_ext_len,
            anchor_ext_shift: p.anchor_ext_shift,
            max_clip_ratio: p.max_clip_ratio,
        }
    }
}

/// Immutable alignment filtering parameters.
#[pyclass(
    module = "rammappy._rammappy",
    name = "FilteringParams",
    frozen,
    eq,
    from_py_object
)]
#[derive(Clone, Debug, PartialEq)]
pub struct PyFilteringParams {
    #[pyo3(get)]
    pub best_n: i32,
    #[pyo3(get)]
    pub pri_ratio: f32,
    #[pyo3(get)]
    pub mask_level: f32,
    #[pyo3(get)]
    pub mask_len: i32,
    #[pyo3(get)]
    pub is_splice: bool,
    #[pyo3(get)]
    pub alt_drop: f32,
    #[pyo3(get)]
    pub seed: i32,
    #[pyo3(get)]
    pub chain_skip_scale: f32,
    #[pyo3(get)]
    pub max_qlen: i32,
    #[pyo3(get)]
    pub jump_min_match: i32,
}

#[pymethods]
impl PyFilteringParams {
    #[new]
    #[pyo3(signature = (
        *,
        best_n=None,
        pri_ratio=None,
        mask_level=None,
        mask_len=None,
        is_splice=None,
        alt_drop=None,
        seed=None,
        chain_skip_scale=None,
        max_qlen=None,
        jump_min_match=None,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        best_n: Option<i32>,
        pri_ratio: Option<f32>,
        mask_level: Option<f32>,
        mask_len: Option<i32>,
        is_splice: Option<bool>,
        alt_drop: Option<f32>,
        seed: Option<i32>,
        chain_skip_scale: Option<f32>,
        max_qlen: Option<i32>,
        jump_min_match: Option<i32>,
    ) -> Self {
        let d: Self = MapOptions::default().filtering.into();
        d.replace(
            best_n,
            pri_ratio,
            mask_level,
            mask_len,
            is_splice,
            alt_drop,
            seed,
            chain_skip_scale,
            max_qlen,
            jump_min_match,
        )
    }

    #[pyo3(signature = (
        *,
        best_n=None,
        pri_ratio=None,
        mask_level=None,
        mask_len=None,
        is_splice=None,
        alt_drop=None,
        seed=None,
        chain_skip_scale=None,
        max_qlen=None,
        jump_min_match=None,
    ))]
    #[allow(clippy::too_many_arguments)]
    pub fn replace(
        &self,
        best_n: Option<i32>,
        pri_ratio: Option<f32>,
        mask_level: Option<f32>,
        mask_len: Option<i32>,
        is_splice: Option<bool>,
        alt_drop: Option<f32>,
        seed: Option<i32>,
        chain_skip_scale: Option<f32>,
        max_qlen: Option<i32>,
        jump_min_match: Option<i32>,
    ) -> Self {
        Self {
            best_n: best_n.unwrap_or(self.best_n),
            pri_ratio: pri_ratio.unwrap_or(self.pri_ratio),
            mask_level: mask_level.unwrap_or(self.mask_level),
            mask_len: mask_len.unwrap_or(self.mask_len),
            is_splice: is_splice.unwrap_or(self.is_splice),
            alt_drop: alt_drop.unwrap_or(self.alt_drop),
            seed: seed.unwrap_or(self.seed),
            chain_skip_scale: chain_skip_scale.unwrap_or(self.chain_skip_scale),
            max_qlen: max_qlen.unwrap_or(self.max_qlen),
            jump_min_match: jump_min_match.unwrap_or(self.jump_min_match),
        }
    }

    #[pyo3(signature = (
        *,
        best_n=None,
        pri_ratio=None,
        mask_level=None,
        mask_len=None,
        is_splice=None,
        alt_drop=None,
        seed=None,
        chain_skip_scale=None,
        max_qlen=None,
        jump_min_match=None,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn __replace__(
        &self,
        best_n: Option<i32>,
        pri_ratio: Option<f32>,
        mask_level: Option<f32>,
        mask_len: Option<i32>,
        is_splice: Option<bool>,
        alt_drop: Option<f32>,
        seed: Option<i32>,
        chain_skip_scale: Option<f32>,
        max_qlen: Option<i32>,
        jump_min_match: Option<i32>,
    ) -> Self {
        self.replace(
            best_n,
            pri_ratio,
            mask_level,
            mask_len,
            is_splice,
            alt_drop,
            seed,
            chain_skip_scale,
            max_qlen,
            jump_min_match,
        )
    }

    fn __repr__(&self) -> String {
        format!(
            "FilteringParams(best_n={}, pri_ratio={}, mask_level={}, mask_len={}, is_splice={}, max_qlen={})",
            self.best_n,
            self.pri_ratio,
            self.mask_level,
            self.mask_len,
            self.is_splice,
            self.max_qlen
        )
    }
}

impl From<FilteringParams> for PyFilteringParams {
    fn from(c: FilteringParams) -> Self {
        Self {
            best_n: c.best_n,
            pri_ratio: c.pri_ratio,
            mask_level: c.mask_level,
            mask_len: c.mask_len,
            is_splice: c.is_splice,
            alt_drop: c.alt_drop,
            seed: c.seed,
            chain_skip_scale: c.chain_skip_scale,
            max_qlen: c.max_qlen,
            jump_min_match: c.jump_min_match,
        }
    }
}

impl From<PyFilteringParams> for FilteringParams {
    fn from(p: PyFilteringParams) -> Self {
        Self {
            best_n: p.best_n,
            pri_ratio: p.pri_ratio,
            mask_level: p.mask_level,
            mask_len: p.mask_len,
            is_splice: p.is_splice,
            alt_drop: p.alt_drop,
            seed: p.seed,
            chain_skip_scale: p.chain_skip_scale,
            max_qlen: p.max_qlen,
            jump_min_match: p.jump_min_match,
        }
    }
}

/// Immutable paired-end parameters.
#[pyclass(
    module = "rammappy._rammappy",
    name = "PairedEndParams",
    frozen,
    eq,
    from_py_object
)]
#[derive(Clone, Debug, PartialEq)]
pub struct PyPairedEndParams {
    #[pyo3(get)]
    pub max_frag_len: i32,
    #[pyo3(get)]
    pub pe_ori: i32,
    #[pyo3(get)]
    pub pe_bonus: i32,
}

#[pymethods]
impl PyPairedEndParams {
    #[new]
    #[pyo3(signature = (*, max_frag_len=None, pe_ori=None, pe_bonus=None))]
    fn new(max_frag_len: Option<i32>, pe_ori: Option<i32>, pe_bonus: Option<i32>) -> Self {
        let d: Self = MapOptions::default().pairing.into();
        d.replace(max_frag_len, pe_ori, pe_bonus)
    }

    #[pyo3(signature = (*, max_frag_len=None, pe_ori=None, pe_bonus=None))]
    pub fn replace(
        &self,
        max_frag_len: Option<i32>,
        pe_ori: Option<i32>,
        pe_bonus: Option<i32>,
    ) -> Self {
        Self {
            max_frag_len: max_frag_len.unwrap_or(self.max_frag_len),
            pe_ori: pe_ori.unwrap_or(self.pe_ori),
            pe_bonus: pe_bonus.unwrap_or(self.pe_bonus),
        }
    }

    #[pyo3(signature = (*, max_frag_len=None, pe_ori=None, pe_bonus=None))]
    fn __replace__(
        &self,
        max_frag_len: Option<i32>,
        pe_ori: Option<i32>,
        pe_bonus: Option<i32>,
    ) -> Self {
        self.replace(max_frag_len, pe_ori, pe_bonus)
    }

    fn __repr__(&self) -> String {
        format!(
            "PairedEndParams(max_frag_len={}, pe_ori={}, pe_bonus={})",
            self.max_frag_len, self.pe_ori, self.pe_bonus
        )
    }
}

impl From<PairedEndParams> for PyPairedEndParams {
    fn from(c: PairedEndParams) -> Self {
        Self {
            max_frag_len: c.max_frag_len,
            pe_ori: c.pe_ori,
            pe_bonus: c.pe_bonus,
        }
    }
}

impl From<PyPairedEndParams> for PairedEndParams {
    fn from(p: PyPairedEndParams) -> Self {
        Self {
            max_frag_len: p.max_frag_len,
            pe_ori: p.pe_ori,
            pe_bonus: p.pe_bonus,
        }
    }
}

/// Immutable alignment configuration aggregating seeding, chaining, scoring,
/// DP alignment, filtering, paired-end parameters, and `AlignFlags`.
#[pyclass(
    module = "rammappy._rammappy",
    name = "MapOptions",
    frozen,
    eq,
    from_py_object
)]
#[derive(Clone, Debug, PartialEq)]
pub struct PyMapOptions {
    #[pyo3(get)]
    pub seeding: PySeedingParams,
    #[pyo3(get)]
    pub chaining: PyChainingParams,
    #[pyo3(get)]
    pub scoring: PyScoringParams,
    #[pyo3(get)]
    pub alignment: PyAlignmentParams,
    #[pyo3(get)]
    pub filtering: PyFilteringParams,
    #[pyo3(get)]
    pub pairing: PyPairedEndParams,
    pub flags_bits: u64,
    #[pyo3(get)]
    pub mini_batch_size: i64,
}

#[pymethods]
impl PyMapOptions {
    #[new]
    #[pyo3(signature = (
        *,
        seeding=None,
        chaining=None,
        scoring=None,
        alignment=None,
        filtering=None,
        pairing=None,
        flags=None,
        mini_batch_size=None,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        seeding: Option<PySeedingParams>,
        chaining: Option<PyChainingParams>,
        scoring: Option<PyScoringParams>,
        alignment: Option<PyAlignmentParams>,
        filtering: Option<PyFilteringParams>,
        pairing: Option<PyPairedEndParams>,
        flags: Option<u64>,
        mini_batch_size: Option<i64>,
    ) -> Self {
        let d: Self = MapOptions::default().into();
        d.replace(
            seeding,
            chaining,
            scoring,
            alignment,
            filtering,
            pairing,
            flags,
            mini_batch_size,
        )
    }

    /// Construct `MapOptions` initialized from a named `Preset` (or `None` for pure `minimap2` defaults).
    #[staticmethod]
    #[pyo3(signature = (preset=PresetArg::Preset(RustPreset::MapOnt), *, k=None, w=None))]
    pub fn from_preset(preset: PresetArg, k: Option<usize>, w: Option<usize>) -> Self {
        let mut opt = MapOptions::default();
        let mut eff_k = k.unwrap_or(15);
        let mut eff_w = w.unwrap_or(10);
        let mut is_hpc = false;
        if let Some(rust_preset) = preset.as_option() {
            apply_preset_str(
                &mut opt,
                &mut eff_k,
                &mut eff_w,
                &mut is_hpc,
                rust_preset.as_str(),
            )
            .expect("all Preset variants are valid");
        }
        if let Some(explicit_k) = k {
            finalize_options(&mut opt, explicit_k);
        } else if preset.as_option().is_none() {
            finalize_options(&mut opt, eff_k);
        }
        opt.flags.insert(AlignFlags::OUT_CIGAR);
        opt.into()
    }

    /// Behavioral bitflags as an `AlignFlags` `IntFlag` value.
    #[getter]
    fn flags<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        wrap_align_flags(py, self.flags_bits)
    }

    #[pyo3(signature = (
        *,
        seeding=None,
        chaining=None,
        scoring=None,
        alignment=None,
        filtering=None,
        pairing=None,
        flags=None,
        mini_batch_size=None,
    ))]
    #[allow(clippy::too_many_arguments)]
    pub fn replace(
        &self,
        seeding: Option<PySeedingParams>,
        chaining: Option<PyChainingParams>,
        scoring: Option<PyScoringParams>,
        alignment: Option<PyAlignmentParams>,
        filtering: Option<PyFilteringParams>,
        pairing: Option<PyPairedEndParams>,
        flags: Option<u64>,
        mini_batch_size: Option<i64>,
    ) -> Self {
        Self {
            seeding: seeding.unwrap_or_else(|| self.seeding.clone()),
            chaining: chaining.unwrap_or_else(|| self.chaining.clone()),
            scoring: scoring.unwrap_or_else(|| self.scoring.clone()),
            alignment: alignment.unwrap_or_else(|| self.alignment.clone()),
            filtering: filtering.unwrap_or_else(|| self.filtering.clone()),
            pairing: pairing.unwrap_or_else(|| self.pairing.clone()),
            flags_bits: flags.unwrap_or(self.flags_bits),
            mini_batch_size: mini_batch_size.unwrap_or(self.mini_batch_size),
        }
    }

    #[pyo3(signature = (
        *,
        seeding=None,
        chaining=None,
        scoring=None,
        alignment=None,
        filtering=None,
        pairing=None,
        flags=None,
        mini_batch_size=None,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn __replace__(
        &self,
        seeding: Option<PySeedingParams>,
        chaining: Option<PyChainingParams>,
        scoring: Option<PyScoringParams>,
        alignment: Option<PyAlignmentParams>,
        filtering: Option<PyFilteringParams>,
        pairing: Option<PyPairedEndParams>,
        flags: Option<u64>,
        mini_batch_size: Option<i64>,
    ) -> Self {
        self.replace(
            seeding,
            chaining,
            scoring,
            alignment,
            filtering,
            pairing,
            flags,
            mini_batch_size,
        )
    }

    fn __repr__(&self) -> String {
        format!(
            "MapOptions(seeding={:?}, scoring={:?}, flags=0x{:x}, mini_batch_size={})",
            self.seeding, self.scoring, self.flags_bits, self.mini_batch_size
        )
    }
}

impl From<MapOptions> for PyMapOptions {
    fn from(c: MapOptions) -> Self {
        Self {
            seeding: c.seeding.into(),
            chaining: c.chaining.into(),
            scoring: c.scoring.into(),
            alignment: c.alignment.into(),
            filtering: c.filtering.into(),
            pairing: c.pairing.into(),
            flags_bits: c.flags.bits(),
            mini_batch_size: c.mini_batch_size,
        }
    }
}

impl From<PyMapOptions> for MapOptions {
    fn from(p: PyMapOptions) -> Self {
        MapOptions {
            seeding: p.seeding.into(),
            chaining: p.chaining.into(),
            scoring: p.scoring.into(),
            alignment: p.alignment.into(),
            filtering: p.filtering.into(),
            pairing: p.pairing.into(),
            flags: AlignFlags::from_bits_retain(p.flags_bits),
            mini_batch_size: p.mini_batch_size,
        }
    }
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PySeedingParams>()?;
    m.add_class::<PyChainingParams>()?;
    m.add_class::<PyScoringParams>()?;
    m.add_class::<PyAlignmentParams>()?;
    m.add_class::<PyFilteringParams>()?;
    m.add_class::<PyPairedEndParams>()?;
    m.add_class::<PyMapOptions>()?;
    m.add_function(wrap_pyfunction!(_align_flag_bits, m)?)?;
    Ok(())
}
