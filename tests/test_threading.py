from pathlib import Path

import rammappy


def test_index_build_threading():
    seqs = [rammappy.Record(f"seq_{i}".encode(), b"ACGT" * 50) for i in range(10)]

    idx1 = rammappy.Index.build(seqs, threads=1)
    idx2 = rammappy.Index.build(seqs, threads=2)
    idx4 = rammappy.Index.build(seqs, threads=4)
    idx_auto = rammappy.Index.build(seqs, threads=0)

    assert idx1.seq_names == idx2.seq_names == idx4.seq_names == idx_auto.seq_names
    assert len(idx1) == 10


def test_aligner_threading_consistency():
    target = b"ACGT" * 200
    queries = [(f"q_{i}".encode(), b"ACGT" * (10 + i % 15)) for i in range(30)]

    idx = rammappy.Index.build([(b"target", target)], threads=2)

    aligner1 = rammappy.Aligner(idx, preset=rammappy.Preset.Sr, threads=1)
    aligner2 = rammappy.Aligner(idx, preset=rammappy.Preset.Sr, threads=2)
    aligner4 = rammappy.Aligner(idx, preset=rammappy.Preset.Sr, threads=4)

    b1 = aligner1.map_batch(queries)
    b2 = aligner2.map_batch(queries)
    b4 = aligner4.map_batch(queries)

    assert len(b1) == len(b2) == len(b4) == len(queries)
    assert list(b1.offsets) == list(b2.offsets) == list(b4.offsets)
    assert list(b1.scores) == list(b2.scores) == list(b4.scores)
    assert list(b1.target_starts) == list(b2.target_starts) == list(b4.target_starts)
    assert list(b1.target_ends) == list(b2.target_ends) == list(b4.target_ends)


def test_from_fasta_and_index_threads(tmp_path: Path):
    fa_file = tmp_path / "ref.fa"
    fa_file.write_text(">ref\nACGTACGTACGTACGT\n")

    aligner = rammappy.Aligner.from_fasta(fa_file, preset=rammappy.Preset.Sr, threads=2)
    assert aligner.seq_names == [b"ref"]
    assert aligner.threads == 2

    idx_file = tmp_path / "ref.mmi"
    aligner.index.save(idx_file)

    aligner_idx = rammappy.Aligner.from_index(idx_file, preset=rammappy.Preset.Sr, threads=2)
    assert aligner_idx.seq_names == [b"ref"]
