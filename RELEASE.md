# Release Guide for fragments-h5

This guide explains how to build and push Docker images and packages after making changes.

## Prerequisites

1. **Docker** installed and running
2. **GitHub CLI** (`gh`) installed and authenticated:
   ```bash
   gh auth login
   ```

Conda packaging was **retired 2026-10-07**. The `conda-build` / `conda` / `conda-login`
Makefile targets and this guide's conda sections are gone. Docker + git tag are the only
release artifacts.

## Current Version

The version is automatically read from `pyproject.toml` (currently **3.1.0**).

This line was stale at **2.12.1** through the v2.13.0–v2.14.0 releases. It is a hand-edited
duplicate of a value that `pyproject.toml` already owns, so it rots silently. Treat
`pyproject.toml` as the only source of truth and verify after tagging with
`git show v<VERSION>:pyproject.toml | grep '^version'`.

## Changelog

### v3.1.0 (2027-01-01)

**Added:**
- `migrate-fragments-h5-mapq` (`fragments_h5.repair:migrate_mapq_main`) and
  `fragments_h5.repair.classify_mapq`. The classifier returns `no_mapq`, `sentinel_only`
  or `real_mapq` by scanning every value of every `mapq` dataset. The tool writes a new
  file only for `sentinel_only`; the other two states are reported and skipped.
  ```bash
  migrate-fragments-h5-mapq a.h5 b.h5                               # dry run: one JSON line per file
  migrate-fragments-h5-mapq a.h5 b.h5 --apply --output-dir migrated/
  ```
- Behaviour of the tool:
  - **It copies; it does not delete in place.** The owner's ruling was to delete the
    all-255 dataset. The tool writes a new file without it and never modifies the
    source, for two reasons: an in-place `del` does not reclaim the dataset's space in
    an HDF5 file, and an interrupted in-place edit could damage the only copy. The cost
    is temporary double disk use and a manual replace step (see the S3 loop below).
  - The input is opened read-only and never modified. The output has the same basename
    in `--output-dir`, which must be local and must not be an input's directory. Two
    inputs with one basename are refused. An existing output is an error, never
    overwritten.
  - The copy is built in a hidden `.<basename>.<random>.partial` temp file beside the
    output, verified (root attrs, every object and attr, every dataset value, no `mapq`
    left), fsynced, hard-linked into place, and the directory is fsynced. No file
    appears at the output path unless it passed verification. A failed check, an
    exception, Ctrl-C, SIGTERM or SIGHUP (a closed terminal or dropped ssh session)
    removes the temp file. **SIGKILL cannot be caught and leaves the `.partial` file.**
    **The cleanup needs the signal to reach the Python process itself.** A signal sent
    only to a wrapper (`bash -c '...'`, `micromamba run`) kills the wrapper and leaves
    Python running on as an orphan; this was observed with `bash -c`. Batch runs its
    command under such wrappers, so a Spot reclaim's SIGTERM probably never reaches the
    handler, and the SIGKILL after the grace period then leaves the `.partial`. Start
    the tool with `exec migrate-fragments-h5-mapq ...` inside a wrapper script so it
    replaces the shell. Each later run over that directory reports `.partial` files for
    the same basename in a `stale_partials` field and a warning with the file's age. It
    cannot tell a killed run's file from one a concurrent run is still writing, so it
    deletes nothing; remove them by hand once no run is active.
  - The copy carries a `_repair_history` entry: tool, version, code revision, a
    SHA-256 of `repair.py` and `fragments_h5.py` (`code_sha256`), argv, timestamp, the
    removed dataset paths, and the source path and SHA-256. `version` comes from
    installed package metadata and `code_revision` from the `_build_code_revision`
    resolver. **Both can be stale**: a never-refreshed editable install reports 2.11.0
    (`biomarker_env` does), and `code_revision` falls back to that same metadata
    (`dist-editable:2.11.0`) when run from a `git archive` copy or when `git describe`
    exceeds its 5 s timeout, which was measured under host load. `code_sha256` names the
    code in every run mode.
  - **`--apply` refuses to run when the version cannot be verified**: `code_revision`
    is not `git:`, `baked:` or `dist:` (a `dist-editable:X` revision counts as verified
    only when the source tree's `pyproject.toml` says X), or the installed version
    differs from the source tree's `pyproject.toml`. It exits 2 before reading any
    input. The two causes have different fixes. A stale install (installed 2.11.0,
    source 3.0.0) is refused in every run mode, git checkout or `git archive` copy;
    reinstall from the tree you run (`pip install -e .`). A `dist-editable:` revision
    with no source tree beside the package cannot be confirmed by any reinstall; run
    from the source tree, or use a wheel or the container (`dist:`/`baked:`). The
    `ghcr.io/nboley/fragments-h5:3.1.0` container, built at the `v3.1.0` tag with
    `BUILD_CODE_REVISION`, is where production migrations run. Otherwise pass `--allow-unverified-version`; the entry then records
    `provenance_problem` and
    `provenance_override: true`. A dry run writes no record and is never refused. The
    refuse-or-warn choice is one constant, `UNVERIFIED_VERSION_POLICY` in `repair.py`.
  - A re-run on a migrated file reports `skipped_no_mapq` and writes nothing.
  - A `real_mapq` file whose other contigs are all 255 is skipped; the report names
    those contigs in `sentinel_only_contigs`.
  - A file that is not a fragments H5 (no `data` group) is reported as an error, and
    the rest of the batch still runs. The exit code is 1 if any file errored.
  - **Files built from unreleased `main` between `caddb89` (2025-11-19) and `778f4d1`
    (2025-12-17) need `repair-fragments-h5-gc` first.** Those carry a phantom trailing
    row with `mapq=[0,0]`, so a sentinel-only file reads as `real_mapq`. The tool
    refuses such a file with an error that says so, rather than skipping it. No tagged
    release carries the row (`docs/architecture/gc_repair_tool_design.md` §2.2.1).
    Unlike this tool, **the GC repair edits the file in place**, so run it on a copy:
    ```bash
    cp a.h5 work/a.h5
    repair-fragments-h5-gc --local-file work/a.h5 --apply \
        --fasta GRCh38.fa --expect-fasta-sha256 <sha256 of GRCh38.fa>   # both needed if the file has gc
    migrate-fragments-h5-mapq work/a.h5 --apply --output-dir migrated/
    ```
    `--max-files` defaults to 1, so several `--local-file` arguments process only the
    first unless `--max-files N` is given. Its `--local-file` help says "for testing";
    whether that is a sanctioned operator path is an open owner question. **The copy
    matters**: on a forged phantom-row file whose `fragment_length_counts[0]` did not
    count the row, the GC repair truncated the file, stamped its history, and only then
    reported ABORT with exit 1. Whether real phantom-row builds have that shape is not
    known. Treat an ABORT from it as a modified file.
  - S3 inputs and S3 `--output-dir` are refused. For files on S3, per file: download,
    run the dry run, `--apply` into a local directory, check the copy, then upload it
    over the original key. The tool does not do the upload, because that replaces the
    only original.

### v3.0.1 (2026-12-31)

**Performance, with no change to output:**
- `repair.recompute_gc_for_contig` no longer runs a per-fragment CPython `round(x, 5)` over
  every fragment. It rounds vectorised, then redoes with CPython semantics only the
  fragments where a 1e-5 Stage A disagreement could cross the Stage B `rint` boundary.
  **11.63x** measured on 2,000,000 fragments with a cfDNA-shaped length distribution;
  at-risk fraction 0.476% (9,513 fragments), so the Python loop shrinks ~210x.
  Output is **byte-identical** — bounded by the inequality
  `|q5*254 - nearest half-integer| > 1e-5 * 254`, not sampled.

**Why this is not a silent-correctness risk, and why the naive version is:**
- A plain `numpy.round(q, 5)` is faster still and **wrong**. It disagrees with CPython on
  exact 5th-decimal ties, and a 1e-5 shift moves `q5 * 254` by 0.00254, flipping the stored
  byte when the value sits that close to a half-integer.
- Fragment GC is never an arbitrary real — it is exactly `(C+G)/length`. An exhaustive sweep
  of every `q = n/L` for L in 1..65,535 (the `max_fragment_length` ceiling), enumerating ties
  in closed form, gives: **zero** byte disagreements for L <= 1024, the first at **L = 1600**,
  and 17 / 34 / 120 by L = 8,192 / 16,384 / 49,152. Fragments that long are real — one
  production library carries 286 chrM fragments >= 1600 bp (max 16,484) and 42 on chr21
  (max 60,257).
- `tests/test_gc_round_equivalence.py` ships as the disproof. Besides two equivalence tests
  against the pre-change CPython reference, it asserts that the **naive version disagrees**
  on the same fixture — a mutation check, because an equivalence test over a fixture holding
  no tie passes without proving anything. That test caught exactly this during development:
  a fixture of powers of two up to 1024 made both equivalence tests vacuous while green.
  A fourth test guards the at-risk fraction so widening the margin "to be safe" cannot
  quietly restore the full loop.

### v3.0.0 (2026-12-28)

**Breaking:**
- The `mapq` dataset is now written only when the input actually carries MAPQ. It was
  previously written unconditionally, so a TSV/BED build with fewer than 8 columns — which
  carries no MAPQ at all, since `tsv_to_fragments` records `mapq1=None` for every fragment —
  still produced a full dataset of the 255 "unknown" sentinel. A reader could not tell
  "no MAPQ" from "MAPQ present", which is what motivated this change.
- `FragmentsH5.fetch_array(return_mapqs=True)` against a file with no `mapq` dataset now
  raises `ValueError`, matching the existing behaviour for `return_gc` on a file with no
  `gc` dataset. Any caller that reaches into `h5.data[contig]["mapq"]` directly must guard
  on the new `has_mapq`.
- `FragmentsH5.fetch`'s `return_mapqs` default changed from `True` to `None`, meaning
  "follow `has_mapq`" — the same convention `return_methyl` and
  `return_fragment_end_clipped` already use. An explicit `return_mapqs=True` still raises
  on a file that has no MAPQ.

**Added:**
- `FragmentsH5.has_mapq`, a presence check over the per-contig groups, alongside
  `has_methyl` / `has_strand` / `has_gc` / `has_fragment_end_clipped`.
- `build_fragments_h5(..., *, read_mapq=True)`, forced to `False` with a warning for TSV/BED
  input with fewer than 8 columns. BAM input always carries MAPQ, so the default stands there.
  It is **keyword-only**, and that is part of the 3.0.0 API. A positional slot after
  `read_methyl` would shift `single_end` to 9th: a 2.x caller that passes `single_end` as the
  8th positional would set `read_mapq` instead and get a paired-end build of single-end input,
  with no error. Every positional parameter keeps its 2.16.0 position.

**Behaviour change — mixed-width TSV/BED (malformed input):**
- The column count comes from the first data line of the first contig only
  (`scan_tsv_contigs`). If that line has fewer than 8 columns, the whole build runs with
  `read_mapq=False`. A later contig with 8 columns then loses its MAPQ; 2.16.0 stored it.
  The warning names the first line's column count. Detection is unchanged: a correct
  check would scan every contig, and such files are malformed. Make the input uniform.

**Fixed:**
- `FragmentsH5.fetch(return_mapqs=False)` raised `KeyError` (it read `supp_data["mapq"]`
  unconditionally). It now yields `mapq1 = mapq2 = None`.

**Internal:**
- `SubBuildArgs` has a new required field, `read_mapq`. Code that constructs it directly
  (only `tests/test_worker_args.py` in this repo) must pass it.

**Known limitation — the bug this release fixes is still live in pre-3.0.0 files:**
- Every file built before 3.0.0 has a `mapq` dataset, so `has_mapq` is `True` for all of
  them. These hold only 255 sentinels (`sentinel_only`):
  - TSV/BED builds with fewer than 8 columns, at every pre-3.0.0 version;
  - **8-column TSV/BED builds with 2.13.3 or earlier.** The MAPQ parsing commit is not
    in their history. An 8-column TSV built with the real v2.13.3 builder (from
    `git archive v2.13.3`) has a `mapq` dataset holding only 255; the same TSV built
    with v2.16.0 holds the real values `[[30, 40], [60, 0]]`. The 3.0.0 notes first said
    "fewer than 8 columns" only, which is too narrow.

  These carry real MAPQ and are not affected: 8-column TSV/BED builds with 2.14.0 to
  2.16.0 (MAPQ parsing arrived in `0fc8ca9`, merged as `0b2178d`, the v2.14.0 tag;
  measured with a v2.16.0 build), and BAM builds. A consumer that guards a `min_mapq`
  filter with `has_mapq` still gets zero fragments from a `sentinel_only` file, because
  every value reads back as -1.
- Detect it: the file is TSV-built, has a `mapq` dataset, and every value is 255
  (`fetch_array(..., return_mapqs=True)` returns all -1). A file with real MAPQ has values
  other than 255. `fragments_h5.repair.classify_mapq` (released in 3.1.0) does the same check in
  blocks, without loading a whole dataset. The snippet separates three states:
  ```python
  import h5py
  with h5py.File(path, "r") as f:
      groups = [f["data"][c] for c in f["data"]]
      present = [g["mapq"][()] for g in groups if "mapq" in g]
      if not present:
          state = "no_mapq"        # 3.0.0 file without MAPQ: fine
      elif all((m == 255).all() for m in present):
          state = "sentinel_only"  # affected legacy file: migrate or rebuild
      else:
          state = "real_mapq"      # fine
  ```
  Check for `sentinel_only`, never for "not real": an empty generator under `all()` is
  `True`, so a test that skips absent datasets flags every correct 3.0.0 file.
- Remedy: `migrate-fragments-h5-mapq` (released in 3.1.0, see v3.1.0 above). It writes a copy of the
  file without its sentinel-only `mapq` datasets, so the copy reports
  `has_mapq == False`. The all-255 dataset carries no information, so the h5 file loses
  nothing. **Migrating and rebuilding are not equivalent for every file**: for an
  8-column TSV/BED source built with 2.13.3 or earlier, the source still holds real
  MAPQ, and a rebuild with 3.0.0 recovers it (`real_mapq`, measured) where the
  migration gives `no_mapq`. When that source TSV still exists, rebuild it. For sources
  with fewer than 8 columns the two remedies give the same `has_mapq == False` result.

**Known callers that raise on a 3.0.0 file without `mapq`** (found by grep, 2026-12-29;
they raise `ValueError`/`KeyError`, none returns a wrong answer silently):
- fragmentomics_tools: `fragment_array.py` (`min_mapq` path),
  `scripts/band_model/count_region_fragments.py`
- biomarker: `flgc/dup_counting.py` (`need_mapq`),
  `transcription_factor_binding/analysis/benchmark_filtered_fl_depth.py` (direct `['mapq']`)
- biomarker-projects: `me11.py` (2 copies), `methyl_qc.template.ipynb` (2),
  `CTCF_DHS_vs_chipseq.ipynb`, `xeno_cardiac/scripts/liftover_porcine_fragments.py`
  (direct `['mapq']`), `deprecated/score_prototype_sites.py`

**Unchanged:**
- Readers of pre-3.0.0 files keep working: the dataset is present (see the limitation above).
- For BAM input, every dataset is identical to a 2.16.0 build: same object set, same dtype,
  shape and values (`tests/data/small.chr6.bam`, compared per dataset on AWS Batch). The
  files are not byte-identical: the `_build_code_revision` attribute records the building
  revision, so it differs by design. 8-column TSV input was compared the same way.

### v2.16.0 (2026-10-08)

**Changed:**
- `build_fragments_h5` no longer reads the reference for chunks that hold no fragments. The
  three fragment generators (`bam_to_fragments`, `single_end_bam_to_fragments`,
  `tsv_to_fragments`) now build the GC cumsum on the first fragment instead of before
  iterating. **Output is byte-identical:** empty chunks already wrote nothing and were
  dropped before the merge. Verified on the RD-56804 simulator BED (7/7 datasets) and on
  `fragments.bam` chr21 (8/8 datasets, 1,626,404 fragments).
- **One observable behaviour change, and the reason this is a minor and not a patch bump:**
  a FASTA *fetch* error now surfaces only in a chunk that has a fragment. Opening the FASTA
  is still eager, so a missing or unreadable file still raises. This is a relaxation —
  nothing that previously succeeded now fails.

**Performance** (warm page cache; cold could not be measured without root):
- Sparse input (322 fragments, 1 occupied chunk of chr1's 25): **7.1 s → ~1 s**.
  `get_g_or_c_cumsum` calls **25 → 1**; it was 89% of the build.
- Dense input (chr21): no change expected — every chunk is occupied. Wall-clock runs were
  too noisy to resolve the per-fragment `is None` check (estimated <0.1%); outputs identical.
- A fragment reaching into the next chunk still makes that chunk load its FASTA (~0.3 s);
  the caller drops it afterwards.

**Testing:** +6 tests in `tests/test_empty_chunk_skip.py`. They fail on an eager revert, on a
`not gc_offset` sentinel (a missing FASTA contig returns `(None, 0)` and must count as
loaded), and on removing GC. Region queries across skipped chunks are checked too.

### v2.15.0 (2026-10-07)

**Changed:**
- `FragmentsH5.has_methyl`, `has_strand`, `has_gc` and `has_fragment_end_clipped` are now
  `functools.cached_property` instead of `property`. Each answer is computed at most once
  per open handle. The `any(...)` bodies are byte-identical, so **what every property
  returns for every file is unchanged**. Production diff is one import plus four decorator
  lines.
- **One observable behaviour change, and the reason this is a minor and not a patch
  bump:** on a *closed* handle, an answer that was already computed now returns instead of
  raising. Pre-change all four raised `ValueError: Invalid group (or file) id` (measured
  directly). An answer that was never computed still raises. This is a strict relaxation —
  nothing that previously succeeded now fails — and matches `contig_lengths`,
  `max_fragment_length` and `n_fragments`, which were already readable after `close()`.

**Performance** (measured on a 497 MB, 195-contig production h5; 300 per-region `chr1`
fetches; h5py call counts quoted because they do not depend on host load):
- 300 `fetch_array` calls: **5.49–5.98 s → 1.20–1.33 s**
- `has_methyl`: **300 calls / 6.369 s cumulative → 1 call / 0.231 s**
- `Group.__contains__`: **59,700 calls → 1,096**; `Group.__getitem__`: **61,500 → 2,896**
- `read_direct` (the actual data read) unchanged at 900 calls, 0.607 → 0.580 s, and is now
  the dominant cost, as it should be
- `fetch_array` consults `has_methyl` and `has_fragment_end_clipped` on every call, because
  their `return_*` arguments default to `None` meaning "ask the file" — that is why a caller
  doing per-region fetches previously paid a full per-contig scan per region.

**Rejected on measurement — do not reintroduce:** an eager single-pass scan in `__init__`.
It looks tidier and is slower. A combined pass must resolve the worst-case flag, which
destroys the per-flag short-circuit that `has_gc`/`has_strand`/`has_fragment_end_clipped`
rely on (true at contig #1), because `has_methyl` is typically false and walks every contig.
Measured: open cost **20 ms → 256 ms**, and `open + has_gc only` **41 ms → 256 ms**, on a
195-contig file. Lazy per-flag caching strictly dominates it in every scenario measured.

**Testing:** suite **191 → 212 passed** / 3 skipped. The implementation never changed after
the first commit; the tests were wrong three times. Five mutants survived successive
versions of the suite and were each found by *execution*, not review — `has_methyl` hardcoded
false; `has_strand` hardcoded true; dropping only the legacy `len(shape) == 1` strand guard;
`any()` → `all()` on all four; and `any(...)` → `any([...])`, which returns the identical
value for every file while visiting every contig and so silently removes the short-circuit.
Root cause each time was fixture coverage, not assertion logic: no fixture disagreed with
the mutant. Four fixtures were added to force disagreement (`methyl_h5_path` via the `YM`
tag, `no_strand_h5_path`, `two_bit_strand_h5_path` and `non_uniform_h5_path`, the last two
forged with raw h5py because the builder cannot emit those layouts), plus per-flag
`*_differs_between_fixtures` guards and a first-scan cost assertion.

**Known and unchanged:** the `any()` semantics remain a live hazard — a file carrying a
dataset on some contigs but not others reports `True`, and a consumer that then iterates
every contig gets a `KeyError` (see `AGENT_CONTEXT.md` §7.3). Caching did not cause or
worsen this; the answer is identical, merely computed once. The behaviour is now pinned by
`test_has_properties_use_any_not_all_semantics`, so changing it to `all()` requires a
deliberate test change rather than happening by accident.

### v2.11.0 (unreleased)

**Added:**
- `--se-max-fragment-length` CLI flag: maximum fragment length filter for single-end mode.
  Required with `--single-end` for BAM input. Range: 1–65535.
- `--min-mapq` CLI flag: minimum mapping quality filter (default: 0 = keep all).
- TSV/BED safety: `--single-end`, `--se-max-fragment-length`, and `--min-mapq` are each
  warned about and neutralized for TSV/BED input (BAM-only flags).
- CLI validation: range checks, mutual requirement of `--single-end` and
  `--se-max-fragment-length` (BAM only).
- First CLI-level tests; mutation-verified coverage for the SE filter gate.
- Build provenance: `_build_argv` and `_build_code_revision` h5 attributes record
  CLI arguments (JSON) and a self-labeling code revision string. Exposed as
  `FragmentsH5.build_argv`, `.build_code_revision`, and `.build_version` (legacy
  read-only). `_build_version` is no longer written to new files (see note below);
  `build_argv` is recorded only for CLI builds — library callers get
  `_build_code_revision` only.
- `numpy>=1.24` dependency floor in `pyproject.toml`, ensuring out-of-range
  uint16 assignment always raises (closes environment-dependent failure mode).

**Changed:**
- Secondary alignments (`is_secondary`) are now excluded in both paired-end
  and single-end filters. Unconditional, no flag. Measured impact on current
  data: zero — 0 secondary alignments in ~61k sampled reads, because
  `bwa-mem2`/`bowtie2` are not given `-a`/`-k`. Re-check trigger: if an
  aligner config ever gains those flags, this becomes material.
- Single-end over-length spans (>`65535`) now raise `ValueError` with contig,
  position, read name, and CIGAR when `se_max_fragment_length` is unset.
  Previously raised an opaque `OverflowError` from inside a multiprocessing
  worker. When `se_max_fragment_length` is set, over-long spans are still
  silently skipped (unchanged behavior).
- `num_mapped` (now `num_mapped_alignments`) no longer halves the BAM index
  alignment count with `// 2`. A single-end contig with exactly one mapped
  read is no longer silently dropped from the output.
- Remote URL detection now uses a generic scheme regex instead of a prefix
  list, covering `gs://`, `ftp://`, etc. in addition to `s3://` and `http(s)://`.

**Fixed:**
- `--read-methyl` help text: corrected "YN tag" to "YM tag" (code always read "YM").
- S3 input: `os.path.abspath` was mangling `s3://b/k.bam` into
  `/cwd/s3:/b/k.bam`. Remote URLs are now left untouched; local paths are
  still absolutized for worker CWD independence.

**Correction (added 2026-08-24):** The merge commit for this release (`aa753c7`)
stated that `build_se_fragment_h5s.nf`'s container "has neither" flag and that
`errorStrategy 'ignore'` made the resulting argparse failure silent, so "those
samples simply produced no h5." Both claims are false, per direct measurement:
the `ghcr.io/nboley/fragments-h5:2.10.1` *image* does have both flags (it was
built from a tree ahead of the `v2.10.1` git tag, which lacks them); and all 48
expected h5 files for the affected project exist in S3, built successfully.
Separately, `build_se_fragment_h5s.config`'s `standard` profile sets
`errorStrategy = 'terminate'` (loud); only the `remote` profile retries twice
then falls back to `'ignore'`. The recurring lesson: a git tag is not evidence
of what a container contains — verify a container by running it, not by
reading the tag it was built from. What the release did correctly: the CLI
flags genuinely were unreachable from `main.py` before this work, and exposing
them was the right fix.

**Tag `v2.10.1` deleted (2026-08-24), local and origin.** It pointed at commit
`dbed0ae` (a merge dated 2026-06-08), which declares `version = "2.10.0"` — no
`v2.10.0` tag ever existed — and whose source cannot build an h5 at all:
`total_bases = sum(a[3] - a[2] ...)` computed `chunk_start - output_contig`,
raising `TypeError: unsupported operand type(s) for -: 'int' and 'str'`. That
accessor drifted when `output_contig` was inserted at tuple index 2; the pack and
unpack sites were both updated correctly and this third reader, 390 lines away,
was not. Verified by execution at `num_processes` 1, 2 and 4.

The SHA is recorded here deliberately. The 48 h5 files referenced above were
built by the `ghcr.io/nboley/fragments-h5:2.10.1` **image**, which works and is
unaffected by the tag's removal; with the tag gone, this note is the only
remaining git-side anchor for that artifact. The tag was deleted because a label
that points at unbuildable source is worse than no label — but the information it
implied is preserved here rather than destroyed.

**Worker-args refactor: `SubBuildArgs` replaces the positional tuple (2026-08-25, branch
`worker-args-refactor`, merged `9430e40`).** `build_sub_fragments_h5` took a single positional
17-element tuple; it now takes a module-scope `@dataclass(frozen=True, slots=True)`,
`SubBuildArgs`, constructed with keyword arguments. Motivation: the tuple shipped a total
failure in the (deleted, see above) `v2.10.1` tag — inserting `output_contig` at index 2 was
correctly reflected at the pack and unpack sites, but not at a *third*, derived reader,
`total_bases = sum(a[3] - a[2] for a in args)`, ~370 lines away, which then computed
`chunk_start - output_contig` (`int - str`), raising `TypeError` on every build at
`num_processes` 1, 2, and 4. Restoring positional access now raises
`TypeError: 'SubBuildArgs' object is not subscriptable` — the defect class is structurally
unreachable, not merely absent. Shipped alongside: `--contig-name-map` test coverage (zero to
seven tests, including the multiprocessing path — it is the flag that makes `output_contig`
differ from `bam_contig`, the exact field whose insertion caused the defect); and the
`target_h5_path` CLI fixture switched from a bare `build-fragments-h5` under `shell=True` to
`sys.executable -m fragments_h5.main`, fixing six tests that had been silently erroring (exit
127) whenever pytest was launched by absolute interpreter path. Known and accepted, not
defects: keyword construction removes ordering errors but not wrong-value binding between six
adjacent booleans; 8 of the 17 fields are per-build invariants resent with every chunk (an
invariant/config split is deferred); `max_tlen=1000` in `single_end_bam_to_fragments` is dead
in the body but must not be removed (a shared call passes it unconditionally). No version bump
— internal-only change, no external callers. See `docs/architecture/worker_args_refactor.md`.
This changelog entry completes a documentation gate that was missed when `9430e40` merged; it
lands here, on `build-revision-provenance`, because that branch already edits this file and the
gap was found while doing so.

**`_build_version` no longer written (2026-08-25).** Decided by the user
after an EM critical review of the 2.12.0/2.12.1 build-provenance work above.
`_build_version` (from installed dist-info) and `_build_code_revision` (from
`git describe`, primarily) could disagree — measured on this machine, a
locally built h5 carried a stale `_build_version` next to a correct
`_build_code_revision`. `_build_code_revision` is now the sole authoritative
field for code identity; `_build_version` is retained read-only
(`FragmentsH5.build_version`) for backward compatibility with files written
by 2.12.0 and 2.12.1, but is no longer written to new files. No format
version bump. See
`docs/architecture/fragment_selection_and_build_provenance.md`'s 2026-08-25
addendum for the full rationale.

**`require-clean-tree` guards all artifact-producing targets (2026-08-25).**
`conda-build`, `docker-build`, and `tag` now all depend on a shared
`require-clean-tree` Makefile prerequisite. It refuses to proceed when the
working tree has tracked changes (staged or unstaged) or untracked files.
`tag` additionally keeps its `check-pyproject-clean` prerequisite (ordered
first for a tailored diagnostic). This closes the asymmetry where some
artifact types were gated and others were not — the root cause of the
v2.10.1 image/tag mismatch.

### v2.7.0 (2026-02-11)

**Fixed:**
- **Multiprocessing hang with small BAMs**: Switched from `forkserver` to `fork` start method
  - Previous implementation caused race conditions when workers completed before forkserver initialization
  - Fork is safe here because output HDF5 opened after all workers complete
  - Added stress tests with 8 workers on single-contig BAMs to prevent regression

**Added:**
- Multiprocessing stress tests with timeouts (`test_multiprocessing_with_small_bam`, `test_multiprocessing_stress_test`)
- pytest-timeout dependency for catching hangs in tests
- Default 300-second timeout for all tests

**Changed:**
- Multiprocessing start method: `forkserver` → `fork`
- Updated documentation to explain fork safety

## Complete Release Workflow

**Tag first, then build the image. The order is not cosmetic.**

```bash
# 1. Commit the version bump in pyproject.toml (nothing below will run otherwise)
# 2. Create and push the git tag
make tag

# 3. Build and push the Docker image
make docker-push

# 4. Verify by RUNNING the image -- see Verification below
```

Or in one step, which orders this correctly for you:
```bash
make all   # = login tag docker clean
```

### Why tag before build

`docker-build` bakes `BUILD_CODE_REVISION` from
`git describe --tags --always --dirty`. If you build *before* tagging, the newest tag
reachable is the *previous* release, so an image labelled `2.15.0` self-reports
`v2.14.0-7-gcb6be7a`. The artifact then disagrees with its own label — which is exactly
how `v2.10.1` went wrong (see the correction note in the changelog above).

Tag first and `git describe` returns `v2.15.0`, so the image reports precisely the release
it is. Verified on the v2.15.0 release: baked revision `v2.15.0`.

Earlier revisions of this guide instructed docker-then-tag. That was wrong, and the
Makefile's own `all` target always disagreed with it.

## Building and Pushing the Docker Image

Images are pushed to `ghcr.io/$(GITHUB_USER)/fragments-h5:$(VERSION)` and `:latest`, where
`VERSION` comes from `pyproject.toml`.

```bash
make docker-build   # build locally only
make docker-push    # build, authenticate to GHCR via `gh auth token`, tag, push
make docker         # both of the above
```

There is **no `make push` target**. Earlier versions of this guide told you to run it;
it never existed.

### Custom Configuration

```bash
GITHUB_USER=your-org make docker-push   # different GitHub org/user
VERSION=2.6.0 make docker-push          # override version (default: pyproject.toml)
```

## Creating the Git Tag

```bash
make tag
```

Creates and pushes `v$(VERSION)`. It refuses to run if the tag already exists, if
`pyproject.toml` is uncommitted (`check-pyproject-clean`), or if the tree has any tracked
change or untracked file (`require-clean-tree`). Those guards are what stop a tag from
pointing at a commit that declares a different version — the `v2.10.1` failure.

An untracked file from an unrelated session is enough to block this. Commit it, stash it,
or gitignore it; do not work around the gate.

## Verification

After pushing, verify the Docker image:
```bash
VERSION=$(grep 'version = ' pyproject.toml | head -1 | sed 's/.*"\(.*\)".*/\1/')

# pull FRESH, so you test what is in the registry and not your local build cache
docker rmi ghcr.io/nboley/fragments-h5:$VERSION 2>/dev/null
docker pull ghcr.io/nboley/fragments-h5:$VERSION
docker run --rm ghcr.io/nboley/fragments-h5:$VERSION build-fragments-h5 --help

# and confirm the image contains the code it claims to:
docker run --rm ghcr.io/nboley/fragments-h5:$VERSION python -c "
import importlib.metadata as md
import fragments_h5._build_revision as br
print('dist version  :', md.version('fragments_h5'))
print('baked revision:', br.REVISION)"
```

This is not optional flourish: an image can be built from a tree ahead of its
git tag (see the v2.11.0 correction note above). Treat the tag as a label, not
evidence — confirm what a container contains by running it.

## Troubleshooting

- **Docker push fails**: Ensure `gh auth login` is completed
- **Version mismatch**: `pyproject.toml` is the single source of truth. Both
  artifact-producing targets (`docker-build`, `tag`) depend on `require-clean-tree`, which
  refuses to proceed when the tree has tracked changes or untracked files. `tag`
  additionally has `check-pyproject-clean` with a tailored diagnostic. Verify after
  tagging: `git show v<VERSION>:pyproject.toml | grep '^version'`.
- **Version appears in more than one place**: `pyproject.toml` owns it, but
  `AGENT_CONTEXT.md` carries two hand-copied `**Version:**` lines and this guide's
  "Current Version" line is a third copy. They rot — that line sat at `2.12.1` from before
  v2.13.0 until v2.15.0. Update all of them, or trust only `pyproject.toml`.
- **`require-clean-tree` blocks on a file you did not create**: on a shared host another
  session may leave an untracked file in the tree. Commit it, stash it, or gitignore it.
  Do not bypass the gate — it is the only thing preventing an artifact from disagreeing
  with the commit it claims to be built from.
