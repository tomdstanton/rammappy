from enum import IntEnum

from ._rammappy import (
    DEFAULT_DP_CACHE_CAP_MB,
    DP_CACHE_UNBOUNDED,
    DpAlignment,
    DpAlignmentBatch,
    DpAlignmentBatchIterator,
    DpScoring,
    PairwiseAligner,
    set_dp_cache_cap_mb,
    set_simd_cap,
)


class DpMode(IntEnum):
    """Pairwise dynamic programming alignment mode."""

    Global = 0
    Local = 1
    SemiGlobal = 2
    Extension = 3


class SimdCap(IntEnum):
    """Process-level SIMD lane width cap for pairwise DP kernels."""

    Auto = 0
    Avx2 = 1
    Sse = 2
    Scalar = 3


__all__ = [
    "DEFAULT_DP_CACHE_CAP_MB",
    "DP_CACHE_UNBOUNDED",
    "DpAlignment",
    "DpAlignmentBatch",
    "DpAlignmentBatchIterator",
    "DpMode",
    "DpScoring",
    "PairwiseAligner",
    "SimdCap",
    "set_dp_cache_cap_mb",
    "set_simd_cap",
]
