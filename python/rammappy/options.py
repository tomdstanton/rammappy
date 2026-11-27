from enum import IntFlag

from ._rammappy import (
    AlignmentParams,
    ChainingParams,
    FilteringParams,
    MapOptions,
    PairedEndParams,
    ScoringParams,
    SeedingParams,
)


class AlignFlags(IntFlag):
    """Bitflags controlling rammap / minimap2 seeding, chaining, splice, and output behavior."""

    NO_DIAG = 0x001
    NO_DUAL = 0x002
    NO_QUAL = 0x010
    OUT_CIGAR = 0x020
    SPLICE = 0x080
    SPLICE_FOR = 0x100
    SPLICE_REV = 0x200
    NO_LJOIN = 0x400
    INDEPEND_SEG = 0x800
    SHORT_READ = 0x1000
    FRAG_MODE = 0x2000
    NO_PRINT_2ND = 0x4000
    EQX = 0x8000
    LONG_CIGAR = 0x10000
    SOFTCLIP = 0x20000
    SPLICE_FLANK = 0x40000
    FOR_ONLY = 0x100000
    REV_ONLY = 0x200000
    HEAP_SORT = 0x400000
    ALL_CHAINS = 0x800000
    NO_END_FLT = 0x1000000
    HARD_MASK_LEVEL = 0x2000000
    SAM_HIT_ONLY = 0x4000000
    PAF_NO_HIT = 0x8000000
    NO_HASH_NAME = 0x40000000
    RMQ_CHAIN = 0x80000000
    QSTRAND = 0x100000000
    NO_INV = 0x200000000
    SPLICE_OLD = 0x400000000
    SECONDARY_SEQ = 0x800000000
    WEAK_PAIRING = 0x4000000000
    SR_RNA = 0x8000000000
    OUT_JUNC = 0x10000000000
    PAR_CHAIN = 0x20000000000


__all__ = [
    "AlignFlags",
    "AlignmentParams",
    "ChainingParams",
    "FilteringParams",
    "MapOptions",
    "PairedEndParams",
    "ScoringParams",
    "SeedingParams",
]
