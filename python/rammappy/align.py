from enum import IntEnum

from ._rammappy import (
    Aligner,
    CigarElement,
    FullCigar,
    Index,
    IndexBuilder,
    Mapping,
    MappingBatch,
    MappingBatchIterator,
    MappingIterator,
    PairedMappingBatch,
    PairedMappingBatchIterator,
    QueryMappings,
)
from .options import AlignFlags, MapOptions


class Preset(IntEnum):
    """Alignment presets matching `rammap` / `minimap2 -x`."""

    MapOnt = 0
    MapHifi = 1
    MapPb = 2
    LrHq = 3
    LrHqae = 4
    MapIclr = 5
    Sr = 6
    Splice = 7
    SpliceHq = 8
    SpliceSr = 9
    Cdna = 10
    Asm5 = 11
    Asm10 = 12
    Asm20 = 13
    AvaOnt = 14
    AvaPb = 15


class Strand(IntEnum):
    """Alignment or seed strand orientation (`+1` Forward, `-1` Reverse)."""

    Forward = 1
    Reverse = -1


class CigarOp(IntEnum):
    """BAM 4-bit CIGAR operation codes (`(op_len << 4) | op_code`)."""

    M = 0
    I = 1  # noqa: E741
    D = 2
    N = 3
    S = 4
    H = 5
    P = 6
    EQ = 7
    X = 8
    B = 9


__all__ = [
    "AlignFlags",
    "Aligner",
    "CigarElement",
    "CigarOp",
    "FullCigar",
    "Index",
    "IndexBuilder",
    "MapOptions",
    "Mapping",
    "MappingBatch",
    "MappingBatchIterator",
    "MappingIterator",
    "PairedMappingBatch",
    "PairedMappingBatchIterator",
    "Preset",
    "QueryMappings",
    "Strand",
]
