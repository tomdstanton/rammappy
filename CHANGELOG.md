# Changelog

All notable changes to `rammappy` are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html)
(while pre-`1.0`, minor `0.y.0` releases may include breaking API changes).

## [0.2.0] - 2026-11-27

### Breaking Changes

- **Minimum Python raised to `>=3.12` (`abi3-py312`)**: Dropped Python 3.10 and 3.11 support to enable CPython Stable ABI PEP 3118 zero-copy buffer slots (`__buffer__`) and stdlib `collections.abc.Buffer`.
- **Strict byte-buffer FFI (`str` rejected)**: All sequence names, nucleotide sequences, and quality strings across readers, `Index`, `Aligner`, and `Sketcher` strictly require 1D contiguous byte buffers (`bytes`, `bytearray`, `memoryview`, `mmap.mmap`) or `Record` instances and return `bytes` / `memoryview`. Passing a Python `str` now raises `TypeError` (file system paths continue to accept `str | os.PathLike[str]`).
- **`Record` constructor & unified reader outputs**:
  - Changed `Record` constructor from `Record(name, description, sequence, quality=None)` to `Record(name, sequence, *, description=None, quality=None)`, validating `len(quality) == len(sequence)` (`FormatError` on mismatch).
  - `read_fasta()`, `parse_fasta_bytes()`, `FastxReader.read_batch()`, `FastaStreamer.next_record()`, and `FastqStreamer.next_record()` now yield immutable `Record` instances instead of raw `(name, sequence)` tuples.
- **Immutable (`frozen`) domain & configuration classes**:
  - `MapOptions` and all six `*Params` classes (`SeedingParams`, `ChainingParams`, `ScoringParams`, `AlignmentParams`, `FilteringParams`, `PairedEndParams`) are now immutable value objects. Replace in-place field assignments (`opts.scoring.match_score = 3`) with copy-update calls (`opts.replace(scoring=opts.scoring.replace(match_score=3))` or Python 3.13+ `copy.replace()`).
  - `Index` and `Aligner` are now immutable (`frozen`):
    - `index.strip_sequences()` → `index.without_sequences() -> Index`
    - `aligner.options = opts` → `aligner.with_options(opts) -> Aligner`
    - `aligner.load_junctions_bed(path)` → `aligner.with_junctions_bed(path) -> Aligner`
    - `aligner.load_junctions_spsc(path, scale)` → `aligner.with_junctions_spsc(path, scale) -> Aligner`
- **Zero-dependency `MappingBatch` replaces `numpy` & packed-bytes helpers**:
  - Removed `numpy` dependency along with `Aligner.map_batch_packed`, `Aligner.map_batch_numpy`, and `MAPPING_DTYPE`.
  - `Aligner.map_batch(queries)` now returns a CSR `MappingBatch` (`Sequence[QueryMappings]`) instead of `list[MappingIterator]`, combining lazy `Mapping` access (`batch[q_idx][hit_idx]`) with 17 zero-copy PEP 3118 `memoryview` Struct-of-Arrays columns (`offsets`, `scores`, `mapqs`, `strands`, `cigar_offsets`, `cigar_data`, etc.).
- **Polymorphic `Sketcher` hierarchy & `Sketch` container**:
  - `MinimizerSketcher(k, w, *, is_hpc=False)` (argument order standardized to `(k, w)`), `SyncmerSketcher(k, s)`, and `RandstrobeSketcher(k, w_min, w_max)` now subclass `Sketcher`, validate parameter bounds upfront raising `FormatError` instead of panicking, and return a `Sketch` container (`Sequence[Minimizer]` + zero-copy `memoryview` columns) rather than `list[Minimizer]`.
- **Structured dual-inheritance exception hierarchy**:
  - Missing contigs in `Index.seq(name)` / `Index[name]` / `Aligner.seq(name)` now raise `SequenceNotFoundError` (a subclass of both `RammappyError` and `KeyError`) instead of `ValueError`.
  - Invalid FASTA/FASTQ records and out-of-bounds sketch/index parameters raise `FormatError` (`RammappyError`, `ValueError`); index and file I/O errors raise `IndexIOError` (`RammappyError`, `OSError`).
  - Fixed `FastxReader.__next__` silently swallowing mid-stream I/O and format errors as `StopIteration`.
- **Genuine `IntEnum` types & `Strand` sign convention**:
  - `Preset`, `Strand`, and `CigarOp` are now standard Python `enum.IntEnum` classes.
  - `Strand` values are standardized to `Strand.Forward = 1` and `Strand.Reverse = -1`, matching the signed `int8` (`format='b'`) `MappingBatch.strands` and `Sketch.strands` column views.

### Added

- Upgraded core engine to official `rammap-core = "1.1.2"`, driving `rammap::align::pipeline::process_query` directly over a shared `Arc<Index>` (eliminating internal index serialize/deserialize round-trips) with Rayon `map_init` per-worker DP/chaining context reuse and isolated `threads` pools on `Index.build` and `Aligner`.
- Added all 16 `Preset` variants (`MapOnt`, `MapHifi`, `MapPb`, `LrHq`, `LrHqae`, `MapIclr`, `Sr`, `Splice`, `SpliceHq`, `SpliceSr`, `Cdna`, `Asm5`, `Asm10`, `Asm20`, `AvaOnt`, `AvaPb`) plus `preset=None` for pure `minimap2 -c` defaults.
- Added `AlignFlags` (`enum.IntFlag`) exposing all 34 alignment/seeding/splicing bitflags and `MapOptions.from_preset(preset, *, k=None, w=None)`.
- Added CSR BAM `uint32` CIGAR buffers (`MappingBatch.cigar_offsets`, `MappingBatch.cigar_data`, and `Mapping.cigar_packed`) encoding `(op_len << 4) | op_code`.
- Added PEP 3118 buffer support on `Record` (`memoryview(record)`, `record.sequence_view`, `record.quality_view`), optional context-manager deterministic cleanup on `FastxReader` (`with FastxReader(...) as r:`, `r.close()`, `r.closed`), and `SequenceStreamer` base class with `Iterator[Record]` support on `FastaStreamer` and `FastqStreamer`.
- Added `Index` container operations (`len(index)`, `name in index`, `index[idx]`, `index[name]`, `index.has_sequences`, `aligner.index`) and full Python 3.12 type stubs (`_rammappy.pyi` + `py.typed`).

## [0.1.6] — Previous Release

- Initial `0.1.x` prototype bindings over `rammap-core`.
