import gc

import pytest
import rammappy


def test_sketcher_hierarchy_and_sketch_views():
    seq = b"ATCGATCGATTAGCTAGCTAGCATGCATGCATCGATCGATTAGCTAATCGA"
    sketchers: list[rammappy.Sketcher] = [
        rammappy.MinimizerSketcher(k=5, w=5, is_hpc=False),
        rammappy.MinimizerSketcher(k=5, w=5, is_hpc=True),
        rammappy.SyncmerSketcher(k=7, s=3),
        rammappy.RandstrobeSketcher(k=5, w_min=5, w_max=10),
    ]

    # Abstract base cannot be instantiated directly
    with pytest.raises(TypeError):
        rammappy.Sketcher()

    for s in sketchers:
        assert isinstance(s, rammappy.Sketcher)
        sketch = s.sketch(memoryview(seq))
        assert isinstance(sketch, rammappy.Sketch)
        assert len(sketch) > 0
        assert bool(sketch)

        m0 = sketch[0]
        m_last = sketch[-1]
        assert m_last == list(sketch)[-1]
        assert m0.hash == sketch.hashes[0]
        assert m0.position == sketch.positions[0]
        assert m0.span == sketch.spans[0]
        assert int(m0.strand) == sketch.strands[0]
        assert m0.x == sketch.x[0]
        assert m0.y == sketch.y[0]

    # Lifetime safety of Sketch column memoryviews after dropping Sketch
    sketch = sketchers[0].sketch(seq)
    hashes_mv = sketch.hashes
    expected = list(hashes_mv)
    del sketch
    gc.collect()
    assert list(hashes_mv) == expected

    # Short sequence yields empty Sketch with valid zero-length memoryviews
    empty_sketch = sketchers[0].sketch(b"ACG")
    assert len(empty_sketch) == 0
    assert not empty_sketch
    assert len(empty_sketch.hashes) == 0


def test_sketcher_parameter_validation_prevents_panics():
    with pytest.raises(rammappy.FormatError):
        rammappy.MinimizerSketcher(k=0, w=5)
    with pytest.raises(rammappy.FormatError):
        rammappy.MinimizerSketcher(k=29, w=5)
    with pytest.raises(rammappy.FormatError):
        rammappy.MinimizerSketcher(k=15, w=256)

    with pytest.raises(rammappy.FormatError):
        rammappy.SyncmerSketcher(k=10, s=10)

    # Previously panicked in Rust doctest (k=15 > 14, w_min=10 < k=15)
    with pytest.raises(rammappy.FormatError):
        rammappy.RandstrobeSketcher(k=15, w_min=10, w_max=30)
    with pytest.raises(rammappy.FormatError):
        rammappy.RandstrobeSketcher(k=8, w_min=12, w_max=10)
