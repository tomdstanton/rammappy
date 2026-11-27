from typing import Any, cast

import pytest
import rammappy


def test_index_container_ops_and_without_sequences():
    target = b"ACGT" * 25
    idx = rammappy.Index.build([(b"target1", target)])
    aligner = rammappy.Aligner(idx, preset=rammappy.Preset.Sr)

    # Shared Arc<Index> exposed via aligner.index
    assert aligner.index.seq_names == [b"target1"]
    assert len(idx) == 1
    assert b"target1" in idx
    assert b"missing" not in idx
    assert idx[b"target1"] == target
    assert idx[0] == target
    assert idx.seq(b"target1", 0, 4) == b"ACGT"
    assert aligner.seq(b"target1", 4, 8) == b"ACGT"

    # Missing sequence raises SequenceNotFoundError (both RammappyError and KeyError)
    with pytest.raises(rammappy.SequenceNotFoundError) as exc_info:
        idx.seq(b"missing")
    assert isinstance(exc_info.value, KeyError)
    assert isinstance(exc_info.value, rammappy.RammappyError)

    # Passing str raises TypeError
    with pytest.raises(TypeError):
        idx.seq(cast(Any, "target1"))
    with pytest.raises(TypeError):
        aligner.seq(cast(Any, "target1"))

    # Copy-on-write without_sequences leaves original Index intact
    stripped = idx.without_sequences()
    assert idx.has_sequences is True
    assert stripped.has_sequences is False
    assert idx.seq(b"target1", 0, 4) == b"ACGT"
    with pytest.raises(rammappy.FormatError):
        stripped.seq(b"target1")


def test_cigar_operations():
    target = b"ACGT" * 100
    query = b"ACGT" * 20
    idx = rammappy.Index.build([(b"target", target)])
    aligner = rammappy.Aligner(idx, preset=rammappy.Preset.Sr, do_cigar=True)

    mappings = list(aligner.map(b"query", query))
    assert len(mappings) > 0
    first = mappings[0]
    assert first.cigar == b"80M"
    cigar_ops = first.cigar_ops
    assert cigar_ops == [rammappy.CigarElement(80, rammappy.CigarOp.M)]


def test_all_presets():
    from enum import IntEnum

    target = b"ACGT" * 100
    idx = rammappy.Index.build([(b"t", target)])
    assert len(list(rammappy.Preset)) == 16
    for preset in rammappy.Preset:
        assert isinstance(preset, IntEnum)
        aligner = rammappy.Aligner(idx, preset=preset)
        assert aligner.index.kmer_size == 15

    # preset=None applies pure minimap2 defaults (best_n=5, pri_ratio=0.8, end_bonus=-1)
    default_aligner = rammappy.Aligner(idx, preset=None)
    assert default_aligner.options.filtering.best_n == 5
    assert default_aligner.options.alignment.end_bonus == -1
