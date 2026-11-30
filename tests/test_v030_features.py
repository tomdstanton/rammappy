from pathlib import Path

import pytest
from rammappy import (
    Aligner,
    AlignFlags,
    CigarOp,
    FormatError,
    Index,
    IndexBuilder,
    MapOptions,
    Preset,
    Record,
    Strand,
)

_BASES = b"ACGT"
_COMP = bytes.maketrans(b"ACGTacgt", b"TGCAtgca")


def _synth_seq(length: int, seed: int) -> bytes:
    """Deterministic high-complexity non-repetitive synthetic nucleotide sequence."""
    state = seed & 0xFFFFFFFFFFFFFFFF
    out = bytearray(length)
    for i in range(length):
        state = (state * 6364136223846793005 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        out[i] = _BASES[(state >> 33) & 3]
    return bytes(out)


def _revcomp(seq: bytes) -> bytes:
    return seq.translate(_COMP)[::-1]


def test_chimeric_supplementary_sa_tag_and_full_cigar():
    contig_a = _synth_seq(2500, seed=101)
    contig_b = _synth_seq(2500, seed=202)
    index = Index.build([(b"contigA", contig_a), (b"contigB", contig_b)], k=15, w=10)

    # 800 bp chimeric read: first 400 bp on contigA[300:700], last 400 bp on contigB[900:1300]
    chimeric = contig_a[300:700] + contig_b[900:1300]

    aligner = Aligner(index, preset=Preset.MapOnt)
    hits = list(aligner.map(b"chim1", chimeric))
    assert len(hits) == 2
    assert all(m.is_primary for m in hits)
    assert all(not m.is_zdrop_rescued for m in hits)
    assert all(m.query_len == 800 for m in hits)

    sam_primaries = [m for m in hits if not m.is_supplementary]
    sam_supps = [m for m in hits if m.is_supplementary]
    assert len(sam_primaries) == 1
    assert len(sam_supps) == 1

    pri = sam_primaries[0]
    sup = sam_supps[0]

    # Sibling SA:Z tags cross-reference the partner contig
    assert pri.sa_tag is not None and pri.sa_tag.endswith(b";")
    assert sup.sa_tag is not None and sup.sa_tag.endswith(b";")
    assert sup.target_name in pri.sa_tag
    assert pri.target_name in sup.sa_tag

    # FullCigar on SAM primary uses soft-clip (S) and full (0, 800) seq_range
    fc_pri = pri.full_cigar
    assert fc_pri is not None
    assert fc_pri.seq_range == (0, 800)
    assert any(el.op == CigarOp.S for el in fc_pri.ops)
    assert sum(el.len for el in fc_pri.ops if el.consumes_query) == 800
    assert len(fc_pri.packed) == len(fc_pri)

    # FullCigar on SAM supplementary without SOFTCLIP uses hard-clip (H) and trimmed seq_range
    fc_sup = sup.full_cigar
    assert fc_sup is not None
    assert fc_sup.seq_range == (sup.query_start, sup.query_end)
    assert any(el.op == CigarOp.H for el in fc_sup.ops)
    assert not any(el.consumes_query and el.op == CigarOp.H for el in fc_sup.ops)
    assert sum(el.len for el in fc_sup.ops if el.consumes_query) == sup.query_end - sup.query_start

    # With AlignFlags.SOFTCLIP (-Y), supplementary also uses soft-clip (S) and (0, 800)
    soft_opts = aligner.options.replace(flags=aligner.options.flags | AlignFlags.SOFTCLIP)
    soft_hits = list(aligner.with_options(soft_opts).map(b"chim1", chimeric))
    soft_sup = [m for m in soft_hits if m.is_supplementary][0]
    assert soft_sup.full_cigar is not None
    assert soft_sup.full_cigar.seq_range == (0, 800)
    assert any(el.op == CigarOp.S for el in soft_sup.full_cigar.ops)

    # Verify MappingBatch columns match per-hit flags
    batch = aligner.map_batch([(b"chim1", chimeric)])
    assert list(batch.query_lens) == [800, 800]
    assert sorted(list(batch.is_supplementary)) == [False, True]
    assert list(batch.is_zdrop_rescued) == [False, False]


def test_preset_sr_mid_occ_and_cs_long_ds_tags():
    contig = _synth_seq(2000, seed=303)
    index = Index.build([(b"chr1", contig)], k=21, w=11)

    sr_aligner = Aligner(index, preset=Preset.Sr)
    assert sr_aligner.options.seeding.mid_occ == 1000

    # Verify MapOptions.from_preset scales chn_pen_gap and chn_pen_skip with k
    opts_k20 = MapOptions.from_preset(Preset.MapOnt, k=20)
    opts_k15 = MapOptions.from_preset(Preset.MapOnt, k=15)
    assert opts_k20.chaining.chn_pen_gap > opts_k15.chaining.chn_pen_gap

    sr_k21 = MapOptions.from_preset(Preset.Sr, k=21)
    sr_k15 = MapOptions.from_preset(Preset.Sr, k=15)
    assert sr_k21.chaining.chn_pen_gap > sr_k15.chaining.chn_pen_gap

    # cs_long=True & do_ds=True
    q = bytearray(contig[200:400])
    # Introduce one substitution and a 3 bp deletion
    q[50] = ord("A") if q[50] != ord("A") else ord("C")
    del q[100:103]

    tag_aligner = Aligner(index, preset=Preset.Sr, cs_long=True, do_ds=True)
    m = next(tag_aligner.map(b"q_tags", bytes(q)))
    assert m.cs is not None and b"=" in m.cs
    assert m.ds is not None and len(m.ds) > 0


def test_jump_bed_short_exon_splice_recovery(tmp_path: Path):
    # Build synthetic chr1 with:
    # - 300 bp exon 1 at 500..800
    # - 700 bp canonical GT..AG intron at 800..1500
    # - 10 bp short exon 2 at 1500..1510 (shorter than k=15!)
    raw = bytearray(_synth_seq(2500, seed=404))
    raw[800:802] = b"GT"
    raw[1498:1500] = b"AG"
    chr1 = bytes(raw)

    exon1 = chr1[500:800]
    exon2 = chr1[1500:1510]
    cdna_read = exon1 + exon2

    bed12 = tmp_path / "transcripts.bed"
    line = "chr1\t500\t1510\ttx1\t1000\t+\t500\t1510\t0\t2\t300,10,\t0,1000,\n"
    # Duplicate line verifies JumpDb deduplication without error
    bed12.write_text(line + line, encoding="utf-8")

    index = Index.build([(b"chr1", chr1)], k=21, w=11)
    base_aligner = Aligner(index, preset=Preset.SpliceSr, do_cs=True, do_md=True)

    # Without jump_bed, the 10 bp second exon (< k=21) is clipped
    base_hits = list(base_aligner.map(b"tx_read", cdna_read))
    assert len(base_hits) == 1
    assert not base_hits[0].is_spliced
    assert base_hits[0].query_end < len(cdna_read)

    # With jump_bed, jump_split recovers the 10 bp second exon and refreshes tags
    aligner = base_aligner.with_jump_bed(bed12)
    hits = list(aligner.map(b"tx_read", cdna_read))
    assert len(hits) == 1
    top = hits[0]
    assert top.target_start == 500
    assert top.target_end == 1510
    assert top.query_end == len(cdna_read)
    assert top.is_spliced
    assert top.cigar is not None and b"700N" in top.cigar
    assert top.md is not None and top.cs is not None

    # JumpDb + AlignFlags.EQX is invalid and must raise FormatError
    eqx_opts = aligner.options.replace(flags=aligner.options.flags | AlignFlags.EQX)
    with pytest.raises(FormatError):
        aligner.with_options(eqx_opts)

    eqx_base = Aligner(
        index,
        options=MapOptions.from_preset(Preset.Splice).replace(
            flags=AlignFlags.SPLICE | AlignFlags.EQX | AlignFlags.OUT_CIGAR
        ),
    )
    with pytest.raises(FormatError):
        eqx_base.with_jump_bed(bed12)


def test_index_builder_bytes_io_and_from_reference(tmp_path: Path):
    c1 = _synth_seq(1200, seed=505)
    c2 = _synth_seq(1500, seed=606)

    builder = IndexBuilder(k=15, w=10, expected_bases=2700, threads=2)
    assert not builder.finished
    assert builder.num_sequences == 0
    builder.add(Record(b"c1", c1))
    builder.add(b"c2", memoryview(c2))
    assert builder.num_sequences == 2
    assert builder.total_bases == 2700

    idx = builder.finish()
    assert builder.finished
    assert idx.seq_names == [b"c1", b"c2"]
    assert idx[b"c1"] == c1

    with pytest.raises(FormatError):
        builder.add(b"c3", b"ACGT" * 20)
    with pytest.raises(FormatError):
        builder.finish()

    # In-memory serialization round-trip
    raw_bytes = idx.to_bytes()
    assert raw_bytes[:4] == b"RMMI"
    idx_mem = Index.load_bytes(memoryview(raw_bytes))
    assert idx_mem.seq_names == [b"c1", b"c2"]
    assert idx_mem[b"c2"] == c2

    # File magic sniffing & Aligner.from_reference with non-standard extension
    bin_path = tmp_path / "reference.bin"
    fa_path = tmp_path / "reference.fa"
    bin_path.write_bytes(raw_bytes)
    fa_path.write_bytes(b">c1\n" + c1 + b"\n>c2\n" + c2 + b"\n")

    assert Index.is_index_file(bin_path) is True
    assert Index.is_index_file(fa_path) is False

    aln_from_bin = Aligner.from_reference(bin_path, preset=Preset.Sr)
    assert aln_from_bin.seq_names == [b"c1", b"c2"]
    assert aln_from_bin.index.kmer_size == 15

    # Explicit mismatched k on pre-built index raises FormatError
    with pytest.raises(FormatError):
        Aligner.from_reference(bin_path, preset=Preset.Sr, k=21)

    # FASTA reference honors k/w overrides
    aln_from_fa = Aligner.from_reference(fa_path, preset=Preset.Sr, k=17, w=8)
    assert aln_from_fa.index.kmer_size == 17
    assert aln_from_fa.index.window_size == 8


def test_paired_end_mapping_and_batch():
    chr1 = _synth_seq(5000, seed=707)
    index = Index.build([(b"chr1", chr1)], k=21, w=11)

    aligner1 = Aligner(index, preset=Preset.Sr, threads=1)
    aligner2 = Aligner(index, preset=Preset.Sr, threads=2)
    aligner0 = Aligner(index, preset=Preset.Sr, threads=0)

    r1_seq = chr1[1000:1150]
    r2_seq = _revcomp(chr1[1300:1450])

    # Single-pair mapping via two Records and via 3-tuple (name, seq1, seq2)
    it1, it2 = aligner1.map_pair(
        Record(b"pair0/1", r1_seq),
        Record(b"pair0/2", r2_seq),
    )
    h1 = list(it1)
    h2 = list(it2)
    assert len(h1) == 1 and len(h2) == 1
    assert h1[0].strand == Strand.Forward
    assert h2[0].strand == Strand.Reverse
    assert h1[0].target_start == 1000 and h1[0].target_end == 1150
    assert h2[0].target_start == 1300 and h2[0].target_end == 1450
    assert h1[0].is_proper_pair is True
    assert h2[0].is_proper_pair is True
    assert h1[0].is_supplementary is False
    assert h2[0].is_supplementary is False
    assert h1[0].full_cigar is not None and h1[0].full_cigar.cigar == b"150M"

    it1_b, it2_b = aligner1.map_pair(b"pair0", r1_seq, r2_seq)
    assert next(it1_b).is_proper_pair and next(it2_b).is_proper_pair

    # Batched paired-end alignment across threads=1, threads=2, threads=0
    pairs = [
        (b"frag0", chr1[400:550], _revcomp(chr1[700:850])),
        (
            Record(b"frag1/1", chr1[2000:2150]),
            Record(b"frag1/2", _revcomp(chr1[2300:2450])),
        ),
        (
            (b"frag2", chr1[3200:3350]),
            (b"frag2", _revcomp(chr1[3500:3650])),
        ),
    ]

    pb1 = aligner1.map_pairs_batch(pairs)
    pb2 = aligner2.map_pairs_batch(pairs)
    pb0 = aligner0.map_pairs_batch(pairs)

    assert len(pb1) == 3
    assert pb1.total_mappings == 6
    assert list(pb1.read1.is_proper_pair) == [True, True, True]
    assert list(pb1.read2.is_proper_pair) == [True, True, True]
    assert list(pb1.read1.target_starts) == [400, 2000, 3200]
    assert list(pb1.read2.target_starts) == [700, 2300, 3500]
    assert list(pb1.read1.scores) == list(pb2.read1.scores) == list(pb0.read1.scores)
    assert list(pb1.read2.scores) == list(pb2.read2.scores) == list(pb0.read2.scores)

    qm1, qm2 = pb1[1]
    assert qm1[0].target_start == 2000
    assert qm2[0].target_start == 2300
    assert len(list(pb1)) == 3
