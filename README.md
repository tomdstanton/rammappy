# 🔗🐍🧬 rammappy [![Stars](https://img.shields.io/github/stars/tomdstanton/rammappy.svg?style=social&maxAge=3600&label=Star)](https://github.com/tomdstanton/rammappy/stargazers)

*[PyO3](https://pyo3.rs/) bindings and zero-copy Python interface to [`rammap`](https://github.com/jwanglab/rammap), the Rust implementation of [`minimap2`](https://lh3.github.io/minimap2).*

[![Release](https://img.shields.io/github/v/release/tomdstanton/rammappy)](https://img.shields.io/github/v/release/tomdstanton/rammappy)
[![PyPI](https://img.shields.io/pypi/v/rammappy.svg?logo=PyPI)](https://pypi.org/project/rammappy)
[![ruff](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ruff/main/assets/badge/v2.json)](https://github.com/astral-sh/ruff)
[![ty](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ty/main/assets/badge/v0.json)](https://github.com/astral-sh/ty)

<div class="markdown-alert markdown-alert-warning" style="padding: 1rem; margin-bottom: 1rem; border-left: 0.25rem solid #e3b341; background-color: rgba(227, 179, 65, 0.1); border-radius: 6px;">
  <p style="font-weight: 600; margin-top: 0; margin-bottom: 0.5rem; display: flex; align-items: center; color: #e3b341;">
    ⚠️ Warning
  </p>
  <p style="margin-bottom: 0; color: inherit;">
    This library is still in active development, with API refinements possible between minor versions.
  </p>
</div>

---

## 🗺️ Overview

`rammappy` provides a zero-dependency, immutable, thread-safe Python OOP interface over [`rammap-core`](https://crates.io/crates/rammap-core) (`Python >=3.12`, `abi3-py312` + free-threaded Python `3.14t`):

- **Zero third-party dependencies**: Pure Rust extension + Python standard library (`collections.abc.Buffer` & `memoryview`).
- **PEP 3118 zero-copy FFI in both directions**:
  - **Inputs**: Accept `bytes`, `bytearray`, `memoryview` slices, `mmap.mmap`, or `Record` instances directly without copying (strictly rejecting `str`).
  - **Outputs**: `MappingBatch` and `Sketch` expose contiguous Struct-of-Arrays `memoryview` columns (`offsets`, `scores`, `target_ids`, `cigar_data`, `cigar_offsets`, etc.) that work natively in Python stdlib *and* wrap in $O(1)$ zero-copy via `numpy.asarray(...)` or `pyarrow`.
- **Immutable & thread-safe (`#[pyclass(frozen)]`)**: `Index` and `Aligner` share `Arc<Index>` in $O(1)$ without serialization, and `map_batch` runs lock-free across an isolated Rayon thread pool with per-worker DP/chaining scratch reuse.

## 🔧 Installing

```bash
uv add rammappy
```

For local development:

```bash
just install
```

## 💡 Examples

### 🧬 Parsing FASTA/FASTQ Files & Zero-Copy `mmap`

All file readers, memory parsers, and chunk streamers yield immutable `Record` objects:

```python
import mmap
import rammappy

# Optional context manager deterministically closes the OS file descriptor
with rammappy.FastxReader("sequences.fq.gz") as reader:
    for record in reader:
        mv = memoryview(record)  # zero-copy PEP 3118 byte view of record.sequence
        assert len(mv) == len(record)

# Parse directly from an mmap or memoryview slice without copying
with open("reference.fa", "rb") as fh, mmap.mmap(fh.fileno(), 0, access=mmap.ACCESS_READ) as mm:
    records = rammappy.parse_fasta_bytes(mm)

# Chunk-fed streaming (subclasses SequenceStreamer)
streamer = rammappy.FastaStreamer(rna_to_dna=False)
streamer.push(b">seq1\nACGT\n>seq2\nGGGG\n")
streamer.finalize()
for record in streamer:
    assert isinstance(record, rammappy.Record)
```

### 🧠 Building an In-Memory `Index` & `Aligner`

`Index.build` accepts `Record` instances or `(name, sequence)` byte-buffer tuples:

```python
import rammappy

records = [
    rammappy.Record(b"chr1", b"ACGT" * 1000),
    rammappy.Record(b"chr2", b"TGCA" * 1000),
]

index = rammappy.Index.build(records, k=15, w=10, threads=4)
assert b"chr1" in index
assert index[b"chr1"][:4] == b"ACGT"

# Share Arc<Index> in O(1) across one or more immutable Aligners
# Pass preset=None for pure minimap2 -c defaults without preset overrides
aligner = rammappy.Aligner(index, preset=rammappy.Preset.Sr, threads=4)
```

### ⚙️ Immutable Configuration (`MapOptions` & `AlignFlags`)

Configuration objects are immutable (`frozen`) value objects supporting `.replace(...)` (and Python 3.13+ `copy.replace`), making accidental lost-mutation bugs impossible:

```python
from rammappy import AlignFlags, MapOptions, Preset, ScoringParams

opts = MapOptions.from_preset(Preset.Sr).replace(
    scoring=ScoringParams(match_score=3, mismatch_penalty=6),
    flags=AlignFlags.SHORT_READ | AlignFlags.ALL_CHAINS | AlignFlags.OUT_CIGAR,
)

custom_aligner = aligner.with_options(opts)
```

### 🔬 Parallel Batch Alignment (`MappingBatch`)

`Aligner.map_batch` returns a CSR `MappingBatch` supporting both lazy Python `Sequence` iteration (`batch[query_idx] -> QueryMappings -> Mapping`) and zero-copy PEP 3118 `memoryview` columns:

```python
queries = [
    (b"q1", b"ACGT" * 20),
    (b"q2", b"TGCA" * 20),
]

batch = aligner.map_batch(queries)

# 1. Idiomatic OOP Sequence access (preserves CIGAR, cs, md, target_name)
for q_idx, hits in enumerate(batch):
    if hits:
        top = hits[0]
        assert top.cigar is not None

# 2. Zero-copy stdlib memoryview column slicing (CSR offsets in record indices)
offsets = batch.offsets
scores = batch.scores
cigar_offsets = batch.cigar_offsets
cigar_data = batch.cigar_data  # BAM uint32 words: (op_len << 4) | op_code

q0_scores = scores[offsets[0] : offsets[1]]
```

### 📊 Polymorphic Sequence Sketchers (`Sketcher` -> `Sketch`)

`MinimizerSketcher`, `SyncmerSketcher`, and `RandstrobeSketcher` inherit from `Sketcher` and return a `Sketch` container with both `Minimizer` indexing and zero-copy `memoryview` columns:

```python
sketcher: rammappy.Sketcher = rammappy.MinimizerSketcher(k=15, w=10)
sketch = sketcher.sketch(b"ACTG" * 50)

first = sketch[0]
assert first.hash == sketch.hashes[0]
assert first.position == sketch.positions[0]
```

---

## 🔄 Upgrading from `0.1.x` (Breaking Changes)

The `0.2.0` architecture redesign introduces an immutable OOP model, strict zero-copy PEP 3118 byte buffers, and zero runtime dependencies. See [CHANGELOG.md](CHANGELOG.md) for full release notes.

| Area | `0.1.x` | `0.2.0` |
| :--- | :--- | :--- |
| **Python version** | `>=3.10` | `>=3.12` (`abi3-py312`, PEP 3118 `Buffer`) |
| **Sequence / name FFI** | Accepted `str` or `bytes` | Contiguous byte buffers (`bytes`, `bytearray`, `memoryview`, `mmap`) or `Record` (`str` raises `TypeError`) |
| **`Record` signature** | `Record(name, desc, seq, qual)` | `Record(name, seq, *, description=None, quality=None)` |
| **FASTA/FASTQ readers** | Returned `(name, seq)` tuples | All readers & streamers yield `Record` objects |
| **Options & mutability** | In-place mutation (`opts.scoring.match_score = 3`, `index.strip_sequences()`, `aligner.load_junctions_bed(...)`) | Immutable `frozen` types (`opts.replace(...)`, `index.without_sequences()`, `aligner.with_options(...)`, `aligner.with_junctions_bed(...)`) |
| **Batch alignment** | `list[MappingIterator]` / NumPy `map_batch_numpy` | Zero-dependency CSR `MappingBatch` (`Sequence[QueryMappings]` + zero-copy `memoryview` columns, `numpy.asarray`-ready) |
| **Sketchers** | `MinimizerSketcher(w, k)` -> `list[Minimizer]` | `MinimizerSketcher(k, w, *, is_hpc=False)` (subclass of `Sketcher`) -> `Sketch` (`Sequence[Minimizer]` + `memoryview` columns) |
| **Exceptions & `Strand`** | `ValueError` on missing contig; `FastxReader` swallowed I/O errors | Dual-inheritance `SequenceNotFoundError` (`KeyError`), `FormatError` (`ValueError`), `IndexIOError` (`OSError`); `Strand` `IntEnum` (`+1` / `-1`) |

---

## 👏 Acknowledgments

We thank the original authors of `rammap`, Jeremy R. Wang and Heng Li, for their high-performance Rust implementation of minimap2[^1].

## 📚 References

[^1]: Jeremy R. Wang and Heng Li. Memory-safe high-performance sequence mapping with rammap (2026). bioRxiv. [10.64898/2026.05.26.726289](https://doi.org/10.64898/2026.05.26.726289).
