import copy
import gc
import sys
from typing import Any, cast

import pytest
import rammappy
from rammappy.dp import (
    DEFAULT_DP_CACHE_CAP_MB,
    DP_CACHE_UNBOUNDED,
    DpMode,
    DpScoring,
    PairwiseAligner,
    SimdCap,
    set_dp_cache_cap_mb,
    set_simd_cap,
)


def test_dp_scoring_immutability_and_bounds():
    sc = DpScoring()
    assert sc.match_score == 2
    assert sc.mismatch_penalty == 4
    assert sc.gap_open == 4
    assert sc.gap_extend == 2
    assert sc.gap_open2 == 0
    assert sc.gap_extend2 == 0
    assert sc.ambig_penalty == 1

    sc2 = sc.replace(match_score=3, gap_open2=24, gap_extend2=1)
    assert sc2.match_score == 3
    assert sc2.gap_open2 == 24
    assert sc2.gap_extend2 == 1
    assert sc.match_score == 2
    assert sc != sc2
    assert sc2 == DpScoring(match_score=3, gap_open2=24, gap_extend2=1)

    if sys.version_info >= (3, 13):
        sc3 = copy.replace(sc2, ambig_penalty=2)
        assert sc3.ambig_penalty == 2

    with pytest.raises(AttributeError):
        sc_any: Any = sc
        sc_any.match_score = 5

    with pytest.raises(rammappy.FormatError):
        DpScoring(match_score=-1)

    with pytest.raises(rammappy.FormatError):
        sc.replace(gap_open=128)


def test_pairwise_aligner_modes():
    # 1. Global Needleman-Wunsch
    global_aln = PairwiseAligner(DpMode.Global)
    res = global_aln.align(b"ACGTACGT", b"ACGTACGT")
    assert res.score == 16
    assert res.cigar == b"8M"
    assert res.query_start == 0
    assert res.query_end == 8
    assert res.target_start == 0
    assert res.target_end == 8
    assert len(res.cigar_ops) == 1
    assert res.cigar_ops[0] == rammappy.CigarElement(8, rammappy.CigarOp.M)
    assert list(res.cigar_packed) == [(8 << 4) | 0]

    # Indel in global mode
    indel = global_aln.align(b"ACGTACGT", b"ACGTTTTACGT")
    assert b"D" in indel.cigar
    assert indel.query_end == 8
    assert indel.target_end == 11

    # 2. Local Smith-Waterman: conserved island flanked by high-penalty mismatches
    local_aln = global_aln.with_mode(DpMode.Local).with_scoring(
        DpScoring(match_score=2, mismatch_penalty=6, gap_open=6, gap_extend=2)
    )
    island = b"ACGTACGTACGTACGTACGT"
    q_local = b"TTTTTTTTTT" + island + b"TTTTTTTTTT"
    t_local = b"CCCCCCCCCC" + island + b"CCCCCCCCCC"
    lres = local_aln.align(q_local, t_local)
    assert lres.score == len(island) * 2
    assert lres.query_start == 10
    assert lres.query_end == 10 + len(island)
    assert lres.target_start == 10
    assert lres.target_end == 10 + len(island)
    assert lres.cigar == f"{len(island)}M".encode()

    # Zero-score local alignment when all bases mismatch
    zero_local = local_aln.align(b"AAAAAAAAAA", b"CCCCCCCCCC")
    assert zero_local.score == 0
    assert zero_local.cigar == b""

    # 3. SemiGlobal (single- and dual-affine)
    semi_dual = PairwiseAligner(
        DpMode.SemiGlobal,
        scoring=DpScoring(
            match_score=2,
            mismatch_penalty=4,
            gap_open=4,
            gap_extend=2,
            gap_open2=12,
            gap_extend2=1,
        ),
        bandwidth=64,
    )
    t_long = b"ACGTACGTACGT" + b"G" * 20 + b"TGCATGCATGCA"
    q_long = b"ACGTACGTACGT" + b"TGCATGCATGCA"
    sres = semi_dual.align(q_long, t_long)
    assert b"20D" in sres.cigar
    assert sres.query_end == len(q_long)
    assert sres.target_end == len(t_long)

    # 4. Z-drop Extension
    ext_aln = PairwiseAligner(
        DpMode.Extension,
        scoring=DpScoring(match_score=2, mismatch_penalty=4, gap_open=4, gap_extend=2),
        zdrop=10,
    )
    q_ext = b"ACGTACGTACGTACGT" + b"A" * 30
    t_ext = b"ACGTACGTACGTACGT" + b"C" * 30
    eres = ext_aln.align(q_ext, t_ext)
    assert eres.score == 32
    assert eres.query_end == 16
    assert eres.target_end == 16


def test_pairwise_aligner_buffers_batch_and_lifetime():
    aligner1 = PairwiseAligner(DpMode.Global, threads=1)
    aligner2 = PairwiseAligner(DpMode.Global, threads=2)
    aligner0 = PairwiseAligner(DpMode.Global, threads=0)

    rec = rammappy.Record(b"r1", b"ACGTACGT")
    buf = bytearray(b"QQACGTACGTQQ")
    mv = memoryview(buf)[2:10]

    pairs = [
        (rec, mv),
        (b"ACGTACGT", b"ACGTTCGT"),
        (bytearray(b"GGGGCCCC"), b"GGGGCCCC"),
    ]

    b1 = aligner1.align_batch(pairs)
    b2 = aligner2.align_batch(pairs)
    b0 = aligner0.align_batch(pairs)

    assert len(b1) == 3
    assert list(b1.scores) == [16, 10, 16]
    assert list(b1.scores) == list(b2.scores) == list(b0.scores)
    assert list(b1.query_ends) == [8, 8, 8]
    assert list(b1.target_ends) == [8, 8, 8]
    assert b1[-1].score == 16
    assert [a.score for a in b1] == [16, 10, 16]

    with pytest.raises(IndexError):
        _ = b1[3]

    # Zero-copy memoryview lifetime retention after dropping batch
    scores_mv = b1.scores
    cig_mv = b1.cigar_data
    del b1
    gc.collect()
    assert list(scores_mv) == [16, 10, 16]
    assert len(cig_mv) == 3

    # Strict str rejection
    with pytest.raises(TypeError):
        aligner1.align(cast(Any, "ACGT"), b"ACGT")

    with pytest.raises(TypeError):
        aligner1.align_batch(cast(Any, [(b"ACGT",)]))


def test_dp_cache_and_simd_controls():
    assert DEFAULT_DP_CACHE_CAP_MB == 128
    assert DP_CACHE_UNBOUNDED == 0

    set_dp_cache_cap_mb(64)
    set_dp_cache_cap_mb(DEFAULT_DP_CACHE_CAP_MB)

    aligner = PairwiseAligner(DpMode.Global)
    q = b"ACGTACGTACGTACGT"
    t = b"ACGTTCGTACGTACGT"

    try:
        set_simd_cap(SimdCap.Scalar)
        scalar_score = aligner.align(q, t).score
        set_simd_cap(SimdCap.Auto)
        auto_score = aligner.align(q, t).score
        assert scalar_score == auto_score
    finally:
        set_simd_cap(SimdCap.Auto)

    with pytest.raises(TypeError):
        set_simd_cap(cast(Any, 0))
