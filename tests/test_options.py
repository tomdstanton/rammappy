import copy
import sys
from typing import Any

import pytest
from rammappy import Aligner, AlignFlags, Index, MapOptions, Preset, ScoringParams, SeedingParams
from rammappy._rammappy import _align_flag_bits


def test_align_flags_intflag_parity_with_rust():
    rust_bits = _align_flag_bits()
    py_members = {member.name: int(member.value) for member in AlignFlags}
    assert py_members == rust_bits

    combined = AlignFlags.SHORT_READ | AlignFlags.ALL_CHAINS
    assert isinstance(combined, AlignFlags)
    assert isinstance(combined, int)
    assert AlignFlags.SHORT_READ in combined
    assert AlignFlags.SPLICE not in combined


def test_immutable_map_options_and_replace():
    opts = MapOptions.from_preset(Preset.Sr)
    assert isinstance(opts.flags, AlignFlags)
    assert AlignFlags.SHORT_READ in opts.flags

    # Direct mutation is impossible (frozen value objects)
    with pytest.raises(AttributeError):
        opts_any: Any = opts
        opts_any.mini_batch_size = 123
    with pytest.raises(AttributeError):
        scoring_any: Any = opts.scoring
        scoring_any.match_score = 99

    updated = opts.replace(
        seeding=opts.seeding.replace(min_mid_occ=42),
        chaining=opts.chaining.replace(min_cnt=5),
        scoring=ScoringParams(match_score=3),
        flags=opts.flags | AlignFlags.ALL_CHAINS,
    )
    assert updated != opts
    assert updated.seeding.min_mid_occ == 42
    assert updated.chaining.min_cnt == 5
    assert updated.scoring.match_score == 3
    assert AlignFlags.ALL_CHAINS in updated.flags

    # Python 3.13+ copy.replace support
    if sys.version_info >= (3, 13):
        copied = copy.replace(updated, mini_batch_size=1_000_000)
        assert copied.mini_batch_size == 1_000_000
        assert copied.seeding == SeedingParams().replace(
            mid_occ=updated.seeding.mid_occ,
            max_occ=updated.seeding.max_occ,
            max_max_occ=updated.seeding.max_max_occ,
            occ_dist=updated.seeding.occ_dist,
            q_occ_frac=updated.seeding.q_occ_frac,
            min_mid_occ=42,
            max_mid_occ=updated.seeding.max_mid_occ,
        )

    idx = Index.build([(b"seq1", b"ACGT" * 20)])
    aligner = Aligner(idx, preset=Preset.Sr).with_options(updated)
    assert aligner.options.seeding.min_mid_occ == 42
    assert aligner.options.chaining.min_cnt == 5
    assert AlignFlags.ALL_CHAINS in aligner.options.flags


def test_preset_none_uses_minimap2_defaults():
    idx = Index.build([(b"ref", b"ACGT" * 50)])
    aligner = Aligner(idx, preset=None)
    opts = aligner.options
    assert opts.filtering.best_n == 5
    assert pytest.approx(opts.filtering.pri_ratio, rel=1e-5) == 0.8
    assert opts.alignment.end_bonus == -1
    assert AlignFlags.OUT_CIGAR in opts.flags
    assert AlignFlags.SHORT_READ not in opts.flags

    raw_opts = MapOptions.from_preset(None)
    assert raw_opts.filtering.best_n == 5
    assert raw_opts.alignment.end_bonus == -1
