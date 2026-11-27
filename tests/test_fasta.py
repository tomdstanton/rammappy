from pathlib import Path
from typing import Any, cast

import pytest
import rammappy


def test_record_construction_and_views():
    r = rammappy.Record(b"seq1", b"ACGT", description=b"desc1", quality=b"IIII")
    assert r.name == b"seq1"
    assert r.description == b"desc1"
    assert r.sequence == b"ACGT"
    assert r.quality == b"IIII"
    assert len(r) == 4

    mv = memoryview(r)
    assert mv.readonly
    assert mv.format == "B"
    assert bytes(mv) == b"ACGT"
    assert bytes(r.sequence_view) == b"ACGT"
    assert r.quality_view is not None
    assert bytes(r.quality_view) == b"IIII"

    r_equal = rammappy.Record(
        bytearray(b"seq1"), memoryview(b"XXACGTYY")[2:6], description=b"desc1", quality=b"IIII"
    )
    assert r == r_equal


def test_record_rejects_str_and_mismatched_quality():
    with pytest.raises(TypeError):
        rammappy.Record(cast(Any, "seq1"), b"ACGT")

    with pytest.raises(TypeError):
        rammappy.Record(b"seq1", cast(Any, "ACGT"))

    with pytest.raises(rammappy.FormatError):
        rammappy.Record(b"seq1", b"ACGT", quality=b"II")


def test_fastx_reader_iteration_and_context_manager(tmp_path: Path):
    fa_file = tmp_path / "test.fa"
    fa_file.write_text(">seq1 first\nACGT\n>seq2\nGGGG\n")

    with rammappy.FastxReader(fa_file) as reader:
        assert not reader.closed
        records = list(reader)
        assert len(records) == 2
        assert records[0].name == b"seq1"
        assert records[0].description == b"first"
        assert records[0].sequence == b"ACGT"
        assert records[0].quality is None
        assert records[1].name == b"seq2"
        assert records[1].sequence == b"GGGG"

    assert reader.closed
    with pytest.raises(rammappy.FormatError):
        next(reader)


def test_fastx_reader_propagates_corrupt_format_error(tmp_path: Path):
    bad_file = tmp_path / "bad.fa"
    bad_file.write_bytes(b"not a fasta or fastq file\nsecond line\n")

    reader = rammappy.FastxReader(bad_file)
    with pytest.raises(rammappy.FormatError) as exc_info:
        next(reader)
    assert isinstance(exc_info.value, ValueError)
    assert isinstance(exc_info.value, rammappy.RammappyError)

    missing = tmp_path / "does_not_exist.fa"
    with pytest.raises(rammappy.IndexIOError) as io_exc:
        rammappy.FastxReader(missing)
    assert isinstance(io_exc.value, OSError)


def test_read_fasta_and_read_batch(tmp_path: Path):
    fa_file = tmp_path / "batch.fa"
    fa_file.write_text(">seq1\nACGTACGT\n>seq2\nGGGGCCCC\n")

    seqs = rammappy.read_fasta(fa_file)
    assert len(seqs) == 2
    assert isinstance(seqs[0], rammappy.Record)
    assert seqs[0] == rammappy.Record(b"seq1", b"ACGTACGT")
    assert seqs[1] == rammappy.Record(b"seq2", b"GGGGCCCC")

    # Record list feeds directly into Index.build with zero conversion
    idx = rammappy.Index.build(seqs)
    assert idx.seq_names == [b"seq1", b"seq2"]

    with rammappy.FastxReader(fa_file) as reader:
        batch, is_eof = reader.read_batch(4)
        assert len(batch) == 1
        assert batch[0].name == b"seq1"
        assert not is_eof
        rest, is_eof2 = reader.read_batch(100)
        assert len(rest) == 1
        assert rest[0].name == b"seq2"
        assert is_eof2


def test_streamers_inherit_sequence_streamer():
    fa = rammappy.FastaStreamer(rna_to_dna=True)
    fq = rammappy.FastqStreamer(rna_to_dna=False)
    assert isinstance(fa, rammappy.SequenceStreamer)
    assert isinstance(fq, rammappy.SequenceStreamer)
    assert fa.rna_to_dna is True
    assert fq.rna_to_dna is False

    # Abstract base cannot be instantiated directly
    with pytest.raises(TypeError):
        rammappy.SequenceStreamer()

    fa.push(memoryview(b">s1\nACGU\n>s2\n"))
    ready = list(fa)
    assert ready == [rammappy.Record(b"s1", b"ACGT")]

    fa.push(bytearray(b"UUUU\n"))
    fa.finalize()
    assert list(fa) == [rammappy.Record(b"s2", b"TTTT")]

    fq.push(b"@r1\nACGU\n+\nIIII\n")
    fq.finalize()
    assert list(fq) == [rammappy.Record(b"r1", b"ACGU")]
