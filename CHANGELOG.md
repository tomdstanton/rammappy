# Changelog

All notable changes to `rammappy` are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html)
(while pre-`1.0`, minor `0.y.0` releases may include breaking API changes).

## [0.3.0] - 2026-11-30

### Added

- **Upgraded core engine to `rammap-core = "1.2.0"`**: Incorporates upstream `minimap2 .mmi` index reader compatibility, banded Suzuki-Kasahara SIMD global/local/extension DP kernels with bounded thread-local scratch caching, `JumpDb` (`-j`) short-exon splice recovery, `ds:Z` microhomology difference strings, and `Preset.Sr` `mid_occ` calibration fixes.
- **SIMD Pairwise Dynamic Programming (`rammappy.dp`)**:
  - Added `PairwiseAligner`, `DpMode` (`Global`, `Local`, `SemiGlobal`, `Extension`), `DpScoring` (supporting both single- and dual-affine gap penalties), `DpAlignment`, and CSR/SoA `DpAlignmentBatch` (`scores`, `query_starts`, `query_ends`, `target_starts`, `target_ends`, `cigar_offsets`, `cigar_data`).
  - Added process-level `set_dp_cache_cap_mb()`, `DEFAULT_DP_CACHE_CAP_MB` (`128`), `DP_CACHE_UNBOUNDED` (`0`), `SimdCap` (`Auto`, `Avx2`, `Sse`, `Scalar`), and `set_simd_cap()`.
- **Structured Paired-End Alignment (`map_pair` & `PairedMappingBatch`)**:
  - Added `Aligner.map_pair()` and `Aligner.map_pairs_batch()` driving `rammap`'s multi-segment seeding and `pair_alignments` directly without PAF-string round-tripping, returning structured `MappingIterator` pairs or a `PairedMappingBatch` (`.read1`, `.read2`, `total_mappings`, indexing/iteration over `(QueryMappings, QueryMappings)`).
- **SAM-faithful `FullCigar`, `sa_tag`, `ds:Z`, `cs_long`, and `JumpDb` (`-j`)**:
  - Added `FullCigar` (`cigar`, `ops`, `packed`, `seq_range`, `len()`) via `Mapping.full_cigar`, plus `CigarElement.consumes_query`.
  - Added `Mapping.sa_tag` (`SA:Z` chimeric sibling tag), `Mapping.ds` (`ds:Z` tag via `do_ds=True`), `Mapping.query_len`, `Mapping.is_zdrop_rescued`, and `Mapping.is_proper_pair`, plus `MappingBatch.query_lens`, `MappingBatch.is_zdrop_rescued`, and `MappingBatch.is_proper_pair` zero-copy `memoryview` columns.
  - Added `cs_long: bool = False`, `do_ds: bool = False`, `mid_occ_frac: float = 2e-4`, and `jump_bed: PathInput | None = None` on `Aligner` constructors plus `Aligner.with_jump_bed(path)`.
- **Streaming `IndexBuilder`, Buffer Index I/O, and Auto-Sniffing `from_reference`**:
  - Added `IndexBuilder` (`add()`, `finish()`, `num_sequences`, `total_bases`, `finished`) for low-RSS streaming index construction.
  - Added `Index.is_index_file(path)` (sniffing `RMMI` and `minimap2` `MMI\x02` magic bytes), `Index.load_bytes(buffer)`, and `Index.to_bytes()`.
  - Added `Aligner.from_reference(path, ...)` and `k`, `w`, `is_hpc`, `max_occ` overrides on `Aligner.from_fasta()`.

### Fixed

- **`Mapping.is_supplementary` & `MappingBatch.is_supplementary` SAM `0x800` semantics**: Fixed `is_supplementary` so independent chimeric multi-chain primary hits report `True` (`!is_secondary && !sam_pri`), while exposing z-drop split provenance separately on `is_zdrop_rescued`.
- **Smart / lazy Rayon thread-pool execution**:
  - `threads=1` (default) no longer spawns per-`Aligner` OS worker threads; `map`, `map_batch`, `map_pair`, `map_pairs_batch`, and `PairwiseAligner` execute sequentially on the GIL-detached calling thread reusing a single scratch state, and internal `rammap-core` `par_iter()` calls (`Index.build`, `IndexBuilder.finish`, `AlignFlags.PAR_CHAIN`) are bounded by a lazy process-wide 1-thread pool.
  - `threads=0` executes directly on Rayon's shared global pool (`num_cpus`) instead of allocating duplicate `num_cpus` thread pools per `Aligner`.
  - `threads>1` allocates its `ThreadPool` lazily on first parallel use and shares it across `Aligner.from_fasta()` and `.with_*()` builders (eliminating duplicate pool creation).
- **`MapOptions.from_preset()` `chn_pen_skip` scaling**: Fixed `MapOptions.from_preset()` to scale both `chn_pen_gap` and `chn_pen_skip` by `0.01 * k` via `rammap::api::finalize_options`.

## [0.2.0] - 2026-11-28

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

## [0.1.3] - 2026-07-23

- Previous `0.1.x` release over `rammap-core`.
