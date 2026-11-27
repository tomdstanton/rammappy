import gc
import mmap
from pathlib import Path
from typing import Any, cast

import pytest
import rammappy


def test_pep3118_inputs_and_mmap_zero_copy(tmp_path: Path):
    fa_path = tmp_path / "mmap_ref.fa"
    seq_bytes = b"ACGTACGTACGTACGT" * 8
    fa_path.write_bytes(b">contig_a\n" + seq_bytes + b"\n>contig_b\n" + b"TGCA" * 32 + b"\n")

    with fa_path.open("rb") as fh, mmap.mmap(fh.fileno(), 0, access=mmap.ACCESS_READ) as mm:
        records = rammappy.parse_fasta_bytes(mm)
        assert len(records) == 2
        assert records[0].name == b"contig_a"
        assert records[0].sequence == seq_bytes

    # Build index from mixed Record, bytearray, and memoryview slices
    padded = bytearray(b"XXXX" + seq_bytes + b"YYYY")
    seq_slice = memoryview(padded)[4 : 4 + len(seq_bytes)]

    idx = rammappy.Index.build(
        [
            records[0],
            (bytearray(b"contig_slice"), seq_slice),
        ]
    )
    assert len(idx) == 2
    assert memoryview(b"__contig_slice__")[2:14] in idx
    assert idx[bytearray(b"contig_slice")] == seq_bytes
    assert idx[0] == seq_bytes
    assert idx[-1] == seq_bytes

    aligner = rammappy.Aligner(idx, preset=rammappy.Preset.Sr)

    # Single query via memoryview slice and via Record
    q_slice = memoryview(seq_bytes)[0:64]
    hits_buf = list(aligner.map(bytearray(b"q_mv"), q_slice))
    hits_rec = list(aligner.map(rammappy.Record(b"q_rec", q_slice)))
    assert len(hits_buf) > 0
    assert hits_buf[0].score == hits_rec[0].score

    # Non-contiguous strided memoryview must raise BufferError
    with pytest.raises(BufferError):
        aligner.map(b"q_strided", memoryview(seq_bytes)[::2])

    # Multi-byte itemsize buffer must raise TypeError
    import array

    int_arr = array.array("i", [1, 2, 3, 4])
    with pytest.raises(TypeError):
        aligner.map(b"q_ints", int_arr)

    # Strings must strictly raise TypeError
    with pytest.raises(TypeError):
        aligner.map(cast(Any, "q_str"), seq_bytes)


def test_mapping_batch_soa_columns_and_lifetime_retention():
    target = b"ACGTACGTACGTACGT" * 20
    queries = [
        rammappy.Record(b"q0", target[:80]),
        (b"q1", b"TTTTTTTTTTTTTTTT" * 5),  # unmapped
        (bytearray(b"q2"), memoryview(target)[16:96]),
    ]

    idx = rammappy.Index.build([(b"target0", target)])
    aligner = rammappy.Aligner(
        idx, preset=rammappy.Preset.Sr, do_cigar=True, do_cs=True, do_md=True
    )

    batch = aligner.map_batch(queries)
    assert len(batch) == 3

    offsets = batch.offsets
    assert offsets.format == "Q"
    assert offsets.readonly
    assert len(offsets) == 4
    assert offsets[0] == 0
    assert offsets[-1] == batch.total_mappings

    # Query 1 is unmapped -> empty slice
    assert len(batch[1]) == 0
    assert not batch[1]
    assert offsets[1] == offsets[2]

    # Verify every SoA column matches the corresponding Mapping object properties
    flat_mappings = list(batch.iter_mappings())
    assert len(flat_mappings) == batch.total_mappings
    assert batch.total_mappings >= 2

    cigar_offsets = batch.cigar_offsets
    cigar_data = batch.cigar_data
    assert len(cigar_offsets) == batch.total_mappings + 1
    assert cigar_data.format == "I"

    for row, m in enumerate(flat_mappings):
        assert batch.query_ids[row] == m.query_id
        assert batch.target_ids[row] == m.target_id
        assert batch.target_lens[row] == m.target_len
        assert batch.query_starts[row] == m.query_start
        assert batch.query_ends[row] == m.query_end
        assert batch.target_starts[row] == m.target_start
        assert batch.target_ends[row] == m.target_end
        assert batch.matches[row] == m.matches
        assert batch.block_lens[row] == m.block_len
        assert batch.edit_distances[row] == m.edit_distance
        assert batch.scores[row] == m.score
        assert batch.mapqs[row] == m.mapq
        assert batch.divergences[row] == pytest.approx(m.divergence)
        assert batch.strands[row] == int(m.strand)
        assert batch.is_primary[row] is m.is_primary
        assert batch.is_supplementary[row] is m.is_supplementary
        assert batch.is_spliced[row] is m.is_spliced

        # Verify CSR BAM u32 CIGAR matches CigarElement list
        c_start = cigar_offsets[row]
        c_end = cigar_offsets[row + 1]
        words = list(cigar_data[c_start:c_end])
        ops = m.cigar_ops
        assert ops is not None
        assert [(w >> 4, rammappy.CigarOp(w & 0xF)) for w in words] == [
            (op.len, op.op) for op in ops
        ]
        assert m.cigar_packed is not None
        assert list(m.cigar_packed) == words
        assert m.cs is not None
        assert m.md is not None

    # Keep a column memoryview alive, delete batch, force GC, and verify memory safety
    scores_view = batch.scores
    expected_scores = list(scores_view)
    del batch
    del flat_mappings
    gc.collect()
    assert list(scores_view) == expected_scores
