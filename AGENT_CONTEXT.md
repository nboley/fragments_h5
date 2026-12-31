# fragments-h5 Agent Context Document

**Last Updated:** 2026-12-29
**Version:** 3.0.1
**Project Location:** `/home/nathanboley/src/fragments_h5`  
**Repository:** https://github.com/nboley/fragments_h5

---

## 1. Project Overview

### 1.1 Purpose and Domain

**fragments-h5** (PyPI: `fragments-h5`) is a Python library for storing and querying DNA sequencing fragments in HDF5 format. It was developed for the analysis of cell-free DNA (cfDNA) fragments using fragmentomics approaches.

**Key Features:**
- Fast and memory-efficient fragment storage (~10× faster retrieval than BED files)
- Interval query support with bisection algorithm
- Multiprocessing build pipeline (using fork for HDF5 safety)
- tqdm progress bar during build (weighted by contig length)
- S3/GS/HTTP streaming support for BAM and FASTA files (any htslib-supported scheme)
- Optional metadata: GC content, strand, mapping quality, methylation, fragment clipping status
- Build provenance: `_build_argv` (CLI invocations) and `_build_code_revision` (self-labeling revision string) recorded in the h5. `_build_version` is read-only (no longer written to new files)

**Target Use Cases:**
- Cell-free DNA analysis and fragmentomics research
- Fragment-level genomic analysis requiring fast interval queries
- Large-scale genomic pipelines with S3 integration

**Related Paper:** https://www.nature.com/articles/s41416-021-01635-z

### 1.2 Current Status

- **Version:** 3.0.1
- **License:** GPL-3.0-or-later
- **Python Support:** 3.10+
- **Build System:** pip (setuptools + Cython), Docker
- **Deployment:** GHCR (Docker) + git tag. **Conda packaging retired 2026-10-07**

---

## 2. Architecture and Design

### 2.1 Core Data Model

**Storage Strategy:**
- **Starts + Lengths:** Fragment starts stored as `int32`, lengths as `uint16` (not starts + stops)
- **Stops Computed:** `stops = starts + lengths` (calculated on-the-fly)
- **Sorted Starts:** Enables bisection algorithm for fast interval overlap queries
- **Index Structure:** Block-based index (INDEX_BLOCK_SIZE = 5000) for efficient disk access

**HDF5 Layout:**
```
/
├── attrs:
│   ├── index_block_size          [int]
│   ├── max_fragment_length       [int, always 65535]
│   ├── _bam_header               [str, "" for TSV input]
│   ├── _source_format            [str, "BAM" or "TSV"]
│   ├── _contig_lengths_str       [str, Python dict literal]
│   ├── _build_argv               [str, JSON array] (optional, CLI builds only)
│   ├── _build_code_revision      [str] (optional, self-labeling: "git:...", "baked:...", "dist:...", "dist-editable:...")
│   └── _build_version            [str] (legacy, read-only; written only by 2.12.0/2.12.1, no longer written to new files)
├── data/
│   └── {contig}/
│       ├── starts          [int32, sorted]
│       ├── lengths         [uint16]
│       ├── mapq            [uint8, 2 columns] (optional)
│       ├── gc              [uint8] (optional, if FASTA provided)
│       ├── strand          [char] (optional)
│       ├── methyl_*        [uint8] (optional, if --read-methyl)
│       └── fragment_end_clipped [uint8] (optional, 0/1/255)
├── index/
│   └── {contig}            [uint32, genomic_pos -> array_index mapping]
└── fragment_length_counts  [uint16 histogram, 0 to 65535]
```

**Compression:** HDF5 datasets use gzip level 4

### 2.2 Interval Overlap Algorithm

**Bisection Search:**
```
Goal: Find all fragments overlapping [region_start, region_stop)
Criteria: f_stop > region_start AND f_start < region_stop

With max_frag_len known:
  (q1) Lower bound: searchsorted(starts, region_start - max_frag_len - 1, 'left')
  (q2) Upper bound: searchsorted(starts, region_stop - 1, 'right')

Optimization: Use block index to reduce searchsorted range
  index_lb = INDEX[search_pos // INDEX_BLOCK_SIZE]
  index_ub = INDEX[1 + search_pos // INDEX_BLOCK_SIZE]
  searchsorted(starts[index_lb:index_ub], search_pos, side)
```

**Performance Notes:**
- Majority of time spent in HDF5 array access (not algorithm)
- Uses `h5py.read_direct()` for efficient reads
- Potential 2× speedup with memory-mapped arrays (not implemented due to maintenance cost)

### 2.3 Multiprocessing Architecture

**Build Pipeline (Chunk-Based Parallelization, since v2.8.0):**
1. **Fork:** Uses `fork` start method for minimal overhead (safe because output HDF5 opened after workers complete)
2. **Per-Worker Temp Dirs:** Each worker gets isolated temp directory for S3 index caching
3. **Chunk-Based Workers:** Each contig is split into fixed-size genomic chunks (GENOMIC_CHUNK_SIZE = 10M bases). Each chunk is a work unit processed independently. Fragments are assigned to the chunk containing their start position. Workers fetch only the relevant BAM/FASTA region (with MAX_FRAGMENT_LENGTH buffer for GC). Since v2.16.0 the FASTA region is fetched and cumsummed lazily, on the chunk's first fragment, so a chunk with no fragments never touches the FASTA. Empty chunks write no sub-h5 and are absent from the merge.
4. **Main Process Merge:** Chunks are grouped by contig, sorted by chunk_start, and arrays are concatenated to produce the final per-contig datasets.
5. **Signal Handling:** Workers ignore SIGINT/SIGTERM; main process handles cleanup
6. **Skip Chunking:** `--skip-chunking` flag reverts to whole-contig processing (each contig = one work unit)
7. **Single Process:** When num_processes=1, work is executed directly in the main process (no fork overhead)

**Why Fork is Safe Here:**
- Output HDF5 file opened AFTER all workers complete (no open file handles at fork)
- Workers open independent BAM/FASTA file handles
- No shared locks or state during fork
- Each worker writes to isolated temp files

**Previous Implementation Note:**
- Originally used `forkserver` for extra safety
- Caused race conditions and hangs with small BAMs (workers completed before server initialization)
- Switched to `fork` in v2.7.0

**Worker Workflow:**
```python
@dataclass(frozen=True, slots=True)
class SubBuildArgs:
    input_fname: str
    bam_contig: str
    output_contig: str
    chunk_start: int
    chunk_stop: int
    contig_length: int
    fasta_filename: Optional[str]
    single_end: bool
    se_max_fragment_length: Optional[int]
    read_gc: bool
    read_strand: bool
    read_methyl: bool
    read_mapq: bool
    set_mapq_255_to_none: bool
    include_duplicates: bool
    store_fragment_end_clipped: bool
    tmp_dir_name: str
    min_mapq: Optional[int]

def build_sub_fragments_h5(args: SubBuildArgs):
    # Worker fetches BAM region [chunk_start, chunk_stop) and filters fragments by start position
    # FASTA fetched for region [chunk_start, chunk_stop + MAX_FRAG_LENGTH) for GC calculation
    # Returns (output_contig, chunk_start, chunk_stop, temp_h5_path_or_None)
```

**`SubBuildArgs` (added in the worker-args refactor, `9430e40`):** replaces a 17-element
positional tuple that shipped a released defect (see changelog below and
`docs/architecture/worker_args_refactor.md`). Constructed with keywords only at the single
pack site inside `build_fragments_h5`'s contig × chunk loop; unpacked via 17 one-to-one
`args.<field>` rebinds at the top of `build_sub_fragments_h5`. `args[i]`-style access now
raises `TypeError: 'SubBuildArgs' object is not subscriptable` — the class of bug that broke
every build in the deleted `v2.10.1` tag is structurally unreachable. The 4-element return
tuple above is a separate, still-positional shape, deliberately out of scope for that refactor
(no defect history, unpacked immediately at both consumers).

---

## 3. Codebase Structure

### 3.1 Directory Layout

```
fragments_h5/
├── src/fragments_h5/           # Main package
│   ├── __init__.py             # Exports FragmentsH5
│   ├── main.py                 # CLI entry point (build-fragments-h5)
│   ├── fragments_h5.py         # Core: FragmentsH5 class, build logic
│   ├── fragment.py             # Fragment dataclass, BAM parsing
│   ├── sequence.pyx            # Cython: GC calculation, one-hot encoding
│   ├── repair.py               # CLI entry points (repair-fragments-h5-gc, migrate-fragments-h5-mapq)
│   └── _logging.py             # Logging configuration
├── tests/                      # pytest test suite
│   ├── data/                   # Test BAMs, FASTA files
│   ├── test_fragments_h5.py    # Core library tests
│   ├── test_fragment.py        # Fragment dataclass tests
│   ├── test_fragment_selection.py  # Secondary alignment exclusion, SE bounds, contig skip
│   ├── test_build_provenance.py    # _build_argv / _build_version round-trip
│   ├── test_cli_validation.py      # CLI argument validation
│   ├── test_contig_name_map.py     # --contig-name-map tests
│   ├── test_worker_args.py         # SubBuildArgs dataclass tests
│   ├── test_gc_cumsum_overflow.py  # Regression test for float32 saturation bug
│   ├── test_gc_repair.py           # Repair tool tests (54 tests)
│   ├── test_mapq_migration.py      # Sentinel-only mapq migration tests
│   ├── test_s3_bam.py          # S3 streaming tests (conditional)
│   ├── test_create_duplicate_sam.py
│   ├── test_docker_build.py    # Manual Docker test
│   └── specialized/            # Standalone comparison/integration tests
│       └── compare_chunked_vs_unchunked.py  # Chunked vs unchunked + Docker comparison
├── docs/
│   ├── architecture/
│   │   ├── build_version_provenance_correctness.md
│   │   ├── fragment_selection_and_build_provenance.md
│   │   ├── gc_repair_tool.md            # short summary, points at design doc below
│   │   ├── gc_repair_tool_design.md     # full design document
│   │   └── worker_args_refactor.md
│   ├── archive/
│   │   ├── build_provenance_metadata.md  # REJECTED, superseded
│   │   └── mutation_harness.md           # WON'T DO; working impl parked on a branch
│   ├── pending/                          # empty; nothing currently queued
│   └── plan_chunk_based_parallelization.md
├── pyproject.toml              # pip package metadata
├── setup.py                    # Cython extension build
├── Makefile                    # Build/release automation
├── Dockerfile
├── environment.yml
├── pytest.ini
├── README.md
└── RELEASE.md
```

### 3.2 Core Modules

#### `fragments_h5.py` (Core Logic)

**FragmentsH5 Class:**
```python
class FragmentsH5:
    def __init__(self, fname, mode='r', cache_pointers=False):
        # cache_pointers currently disabled (no-op)
        
    def fetch_array(self, contig, region_start=None, region_stop=None,
                   max_frag_len=None, return_mapqs=False, return_gc=False,
                   return_strand=False, return_methyl=False,
                   return_fragment_end_clipped=None,
                   filter_to_midpoint_frags=False):
        """Returns (starts, stops, supp_data) tuples"""
        
    def fetch(self, ..., return_mapqs=None, ...):
        """Iterator over Fragment objects (slow, for inspection).
        return_mapqs=None follows has_mapq (since 3.0.0)"""
        
    def fetch_counts(self, contig, region_start, region_stop):
        """Count fragments in region"""
        
    # Properties: filename, name, max_fragment_length,
    #            fragment_length_counts, n_fragments,
    #            build_argv, build_version, build_code_revision, source_format
    # Cached properties (functools.cached_property — computed at most once per handle):
    #            has_methyl, has_strand, has_gc, has_mapq, has_fragment_end_clipped
    # has_mapq (3.0.0) is a presence check: pre-3.0.0 files always carry a mapq
    # dataset, all-255 for TSV input without MAPQ columns, and still report True.
```

**Build Functions:**
```python
def build_fragments_h5(input_fname, ofname, fasta_filename=None,
                      allowed_contigs=None, set_mapq_255_to_none=False,
                      read_strand=True, read_methyl=False, read_mapq=True,
                      single_end=False,
                      se_max_fragment_length=None, num_processes=None,
                      include_duplicates=False, store_fragment_end_clipped=True,
                      skip_chunking=False, contig_name_map=None, min_mapq=None,
                      *, build_argv=None):
    """Main entry point for building fragment H5 from BAM or TSV/BED"""

def build_sub_fragments_h5(args: SubBuildArgs):
    """Worker function — processes one chunk (contig, chunk_start, chunk_stop).
    `args` is a module-scope `SubBuildArgs` dataclass (§2.3), not a positional tuple."""
```

#### `fragment.py` (Data Classes and BAM Parsing)

**Fragment Dataclass:**
```python
@dataclass(frozen=True, slots=True)
class Fragment:
    chrom: str
    start: int
    stop: int
    mapq1: int | None  # -1 for None
    mapq2: int | None  # -1 for None
    gc: float | None = None
    strand: str | None = None
    cell_barcode: str | None = None
    methyl_counts: MethylCounts | None = None
    fragment_end_clipped: int | None = None  # 0/1/255
    
    @property
    def length(self) -> int:
        return self.stop - self.start
    
    @property
    def tlen(self) -> int:
        """Template length (signed)"""
    
    @property
    def midpoint(self) -> int:
        return (self.start + self.stop) // 2
```

**BAM Parsing:**
```python
def bam_to_fragments(bam, contig, start, stop, fasta_file, max_tlen,
                     min_mapq, include_duplicates, ...):
    """Paired-end BAM → Fragment iterator
    Filters: is_qcfail, is_secondary, is_supplementary, is_duplicate (unless included),
             is_unmapped, mate_is_unmapped, tlen==0, abs(tlen)>max_tlen, mapq<min_mapq"""

def single_end_bam_to_fragments(bam, ..., se_max_fragment_length=None):
    """Single-end BAM → Fragment iterator
    Filters: is_qcfail, is_secondary, is_supplementary, is_duplicate (unless included),
             is_unmapped, mapq<min_mapq
    Over-length: if se_max_fragment_length is None and span > 65535, raises ValueError;
                 if set, the skip happens at the chunk level in build_sub_fragments_h5"""
```

#### `sequence.pyx` (Cython Performance-Critical Code)

```python
def one_hot_encode_sequences(sequences: list[str]) -> np.ndarray:
    """One-hot encode DNA sequences for GC calculation
    Returns: [N, 4, L] array (A, C, G, T)"""
    
# Used by fragment.py to calculate GC content efficiently
```

#### `main.py` (CLI Entry Point)

**CLI Arguments:**
- **Required:** `input_bam`, `output_frags_h5`
- **Optional:**
  - `--fasta`: Reference FASTA (local or S3, required for GC content)
  - `--contigs`: Restrict to specific contigs
  - `--set-mapq-255-to-none`: Map MAPQ 255 to None
  - `--exclude-strand`: Don't store strand info
  - `--read-methyl`: Parse methylation from YM tag
  - `--single-end`: Single-end sequencing mode
  - `--se-max-fragment-length`: Max fragment length for single-end mode (required with `--single-end` for BAM input, range 1–65535)
  - `--min-mapq`: Minimum mapping quality filter (default: 0 = keep all, must be >= 0)
  - `--contig-name-map`: TSV file mapping input contig names to output names
  - `--include-duplicates`: Include duplicate-marked reads (default: exclude)
  - `--no-store-fragment-end-clipped`: Don't store clipping info
  - `--num-processes`: Number of workers (default: 1, use 'all' for all cores)
  - `--skip-chunking`: Disable chunk-based parallelization, process each contig as a whole
  - Logging: `--quiet`, `--verbose`, `--debug`, `--log-filename`, etc.

**Validation:**
- Checks if output file already exists (fails early with error)
- Range validation: `--se-max-fragment-length` must be 1–65535; `--min-mapq` must be >= 0
- For BAM input: `--se-max-fragment-length` required with `--single-end`, rejected without it
- For TSV/BED input: `--single-end`, `--se-max-fragment-length`, and `--min-mapq` are warned about and neutralized (these flags are BAM-only)
- For TSV/BED input: 7-column files are rejected (ambiguous single MAPQ column); 8+ column files parse mapq1/mapq2 from columns 7-8; files with fewer than 8 columns force `read_mapq=False` and get no `mapq` dataset (since 3.0.0; before that a 255-filled one); `--set-mapq-255-to-none` is neutralized for files without MAPQ columns
- Checks BAM index exists (runs `samtools index` if local, fails if remote)
- Validates FASTA accessibility for S3 URLs (requires `.fai`, `.gzi` for compressed)

---

## 4. Dependencies and Build System

### 4.1 Dependencies

**Runtime:**
- `numpy >= 1.24` - Array operations (floor ensures out-of-range integer assignment raises rather than wraps)
- `h5py` - HDF5 file I/O
- `pysam` - BAM/FASTA reading (requires htslib with S3 support for S3 URLs)
- `tqdm` - Progress bars

**Build-time:**
- `setuptools >= 61.0`
- `Cython >= 3.0`
- `numpy` (for Cython extension compilation)

**Development:**
- `pytest`, `pytest-timeout` - Testing framework
- (`rattler-build` was listed here for conda package builds; conda retired 2026-10-07, and
  it was never installed on the dev host)

### 4.2 Build Systems

#### Pip (PyPI)

```bash
# Install from PyPI
pip install fragments-h5

# Build from source
python -m build
pip install dist/fragments_h5-*.whl
```

**Build Process:**
1. `setup.py` builds Cython extension `fragments_h5.sequence` from `sequence.pyx`
2. `setuptools` packages wheel with compiled extension

#### Conda — RETIRED 2026-10-07

Conda packaging is no longer used. The `conda-build` / `conda` / `conda-login` Makefile
targets are deleted, and the conda sections of `RELEASE.md` are gone. Docker + git tag are
the only release artifacts.

`conda-recipe/` (3 files) and `scripts/{build,publish}_conda_package.sh` were **deleted**
2026-10-07; `scripts/` is gone entirely, as it held nothing else. Recoverable from git
history if conda packaging is ever revived. `rattler-build` is not installed on the dev
host, so these could not run even before retirement — the v2.14.0 release skipped conda for
that reason.

**Not affected, do not confuse the two:** the `Dockerfile` uses **micromamba/conda as the
runtime environment manager inside the image** (`COPY --from=builder /opt/conda /opt/conda`).
That is unrelated to conda *packaging* and must stay. Retiring conda meant retiring
publishing, not the container's environment.

Two defects were found in the release machinery while retiring this (both now fixed):
`login` depended on a `conda-login` target that **never existed**, and because make treats
an unimplemented `.PHONY` prerequisite as satisfied, `make login` skipped the conda check
and still printed "✓ All credentials verified successfully!". Separately, `RELEASE.md`
instructed `make push`, which is not a target.

#### Docker (GHCR)

```bash
# Build Docker image
make docker-build

# Push to GitHub Container Registry
make docker-push

# Both
make docker
```

**Image:** `ghcr.io/nboley/fragments-h5:2.11.0` and `:latest`

**Dockerfile Highlights:**
- Base: Python 3.10+
- Installs pysam with S3 support
- Compiles Cython extensions
- Entry point: `build-fragments-h5` CLI

### 4.3 Makefile Targets

| Target | Description |
|--------|-------------|
| `require-clean-tree` | Whole-tree cleanliness gate (tracked + untracked); prerequisite of `docker-build` and `tag` |
| `docker-build` | Build Docker image (requires clean tree; bakes `git describe` via `--build-arg`) |
| `docker-push` | Push to GHCR (requires gh auth) |
| `docker` | Build + push Docker |
| `tag` | Create and push git tag v$(VERSION) (requires clean tree + uncommitted pyproject.toml check) |
| `all` | `login tag docker clean` — **tag precedes docker deliberately**; building first bakes `v<prev>-N-g<sha>` into an image labelled with the new version |
| `login` | Verify GHCR auth (was `conda-login docker-login`; `conda-login` never existed) |
| `clean` | Remove build artifacts |

---

## 5. Testing Infrastructure

### 5.1 Test Framework

**Framework:** pytest  
**Config:** `pytest.ini` (log_level=INFO)  
**Location:** `tests/`

- `pytest.ini`'s `timeout = 300` needs `pytest-timeout`. It is declared in
  `environment.yml` and the `dev` extra, but `biomarker_env` (used for the Batch runs)
  lacks it, so the limit is inert there and pytest warns "Unknown config option:
  timeout". No test relies on it to pass (slowest call 22.09 s, review r1).
- Run from a `git archive` copy (the Batch method), the suite reports **1 skip**:
  `test_build_provenance.py::test_revision_git_branch`, which needs the package file
  tracked by git. In a git checkout it runs. The skip is expected, not a regression.

### 5.2 Test Files

| File | Focus |
|------|-------|
| `test_fragments_h5.py` | Core library: build, fetch, fetch_array, counts, cache, regions, pickle, include_duplicates, fragment_end_clipped, output-exists check, multiprocessing stress tests |
| `test_fragment.py` | Fragment dataclass: equality, length, midpoint, mapq, strand normalization |
| `test_fragment_selection.py` | Secondary alignment exclusion, SE oversized span handling, single-mapped-read contig inclusion |
| `test_build_provenance.py` | `_build_argv` / `_build_version` round-trip and backward compat |
| `test_cli_validation.py` | CLI argument validation (SE flags, min-mapq, output-exists) |
| `test_contig_name_map.py` | `--contig-name-map` / `contig_name_map` parameter |
| `test_worker_args.py` | `SubBuildArgs` dataclass (replaced positional tuple) |
| `test_gc_cumsum_overflow.py` | Regression test for float32 cumsum saturation (~676 MB RSS) |
| `test_gc_repair.py` | Repair tool: truncation, GC recompute, rounding, region classification, e2e (54 tests, some marked `slow`) |
| `test_mapq_migration.py` | mapq migration: three-state classifier, phantom row, multi-contig, copy safety (SIGTERM subprocess), CLI batch contract |
| `test_s3_bam.py` | S3 BAM/FASTA streaming (skipped when S3 not available) |
| `test_create_duplicate_sam.py` | Generate test data for duplicate tests |
| `test_docker_build.py` | Manual Docker vs local build comparison (not run via pytest) |

### 5.3 Test Data

**Location:** `tests/data/`

| File | Description |
|------|-------------|
| `small.chr6.bam` | Basic test BAM |
| `scATAC_breast_v1_chr6_*.bam` | scATAC test data |
| `test_duplicates.bam` | Duplicate-marked reads |
| `GRCh38.p12.genome.chr6_99110000_99130000.fa.gz` | Reference FASTA segment |
| `.fai`, `.gzi` | FASTA index files |

### 5.4 Key Test Scenarios

**Core Functionality:**
- Build from BAM (with/without FASTA)
- Fetch fragments by region
- Fetch with filters (max_frag_len, midpoint filtering)
- Return supplementary data (mapqs, gc, strand, methyl, fragment_end_clipped)
- Count fragments in region

**Edge Cases:**
- Empty regions
- Single-fragment regions
- Overlapping vs midpoint filtering
- MAPQ 255 handling
- Duplicate read handling (include vs exclude)

**S3 Integration:**
- S3 BAM streaming
- S3 FASTA streaming (gzipped)
- Index file requirements

---

## 6. S3 Integration and Remote Files

### 6.1 S3 Support

**Supported URLs (any scheme htslib recognizes):**
- `s3://bucket/path/to/file.bam`
- `gs://bucket/path/to/file.bam`
- `http(s)://url/to/file.bam`
- `ftp://url/to/file.bam`

The remote URL predicate uses a generic scheme regex (`^[a-z][a-z0-9+.\-]*://`), so any scheme htslib supports now or gains later is handled without code changes.

**Requirements:**
- pysam/htslib built with S3 support (libcurl)
- AWS credentials configured (for non-public buckets)
- Index files must exist at same S3 path:
  - BAM: `.bai` file (e.g., `s3://bucket/sample.bam.bai`)
  - FASTA: `.fai` file (e.g., `s3://bucket/ref.fa.gz.fai`)
  - Compressed FASTA: `.gzi` file (e.g., `s3://bucket/ref.fa.gz.gzi`)

### 6.2 Multiprocessing with S3

**Challenge:** pysam downloads S3 indexes to local temp files, causing conflicts when multiple processes access the same S3 URL.

**Solution:** Per-worker temporary working directories (`docs/plan_chunk_based_parallelization.md`)

```python
@contextmanager
def _temporary_working_directory():
    """Create isolated temp dir for worker to avoid S3 index conflicts"""
    orig_cwd = os.getcwd()
    temp_dir = tempfile.mkdtemp(prefix='fragments_h5_worker_')
    try:
        os.chdir(temp_dir)
        yield temp_dir
    finally:
        os.chdir(orig_cwd)
        shutil.rmtree(temp_dir)
```

**Performance Note:** For genome-wide BAMs, the tool fetches complete chromosome sequences from FASTA, which is efficient (minimizes S3 requests).

---

## 7. Known Issues and Limitations

### 7.1 Disabled Features

**cache_pointers Parameter:**
- **Status:** Currently disabled (no-op)
- **Original Purpose:** Load entire index into memory for faster queries
- **Reason for Disabling:** Memory overhead concerns
- **TODO:** Re-implement with more memory-efficient approach

### 7.2 Current Limitations

**Fragment Length:**
- Maximum: 65535 (uint16 limit)
- In single-end mode without `--se-max-fragment-length`: over-long spans raise `ValueError` naming the contig, position, read, and CIGAR
- In single-end mode with `--se-max-fragment-length`: over-long spans are silently skipped
- In paired-end mode: `max_tlen` filter silently skips reads with `abs(tlen) > MAX_FRAG_LENGTH`

**Mapping Quality:**
- Stored as uint8 (0-255)
- MAPQ 255 can be mapped to None via `--set-mapq-255-to-none`
- Unknown MAPQ stored as -1 in fetch results

**Methylation:**
- Only supports YM tag format
- Limited to uint8 counts (0-255 CpGs per fragment)

**S3 Performance:**
- S3 index files downloaded per worker (temp dir overhead)
- No streaming for index data (entire contig index loaded)

### 7.3 Known GC Defects and Repair Tool

**GC float32 cumsum saturation** (introduced `1c550f0`, fixed `95c76f5`):
- Affected tags: v2.2.1–v2.6.0. Fixed from v2.7.2.
- The per-contig G/C cumsum was accumulated in float32, which saturates at 2\*\*24.
  All `gc` values past ~40 Mb per contig are stored as 0.
- 218 production files under `s3://fragmentomics.kariusdx.com/nboley/ibd_v2/` are affected.

**Phantom trailing fragment** (introduced `caddb89`, fixed `778f4d1`):
- No tagged release carries this. Only affects files built from unreleased `main`
  between 2025-11-19 and 2025-12-17.
- Every per-contig dataset has one extra zero-filled row. `n_fragments` is over-reported.
- The same 218 production files carry this defect.

**Repair tool:** `repair-fragments-h5-gc` (`src/fragments_h5/repair.py`) exists to fix
both defects. It is `--dry-run` by default and has **not been run against production**.
See `docs/architecture/gc_repair_tool.md` for details and
`docs/architecture/gc_repair_tool_design.md` for the full design document.

**mapq migration tool:** `migrate-fragments-h5-mapq` (`repair.migrate_mapq_main`, same
module) handles pre-3.0.0 files whose `mapq` datasets hold only the 255 sentinel
(TSV/BED with < 8 columns at any pre-3.0.0 version, and 8-column TSV/BED built with
<= 2.13.3). `repair.classify_mapq` returns `no_mapq` / `sentinel_only` / `real_mapq`.
Contract, in brief (RELEASE.md "Unreleased" is the full one):
- Dry run by default, one JSON line per input; any error makes the exit code 1 but the
  batch continues.
- It **copies rather than deleting in place**, though the owner's ruling said "delete":
  an in-place `del` does not reclaim HDF5 space and an interrupted in-place edit could
  damage the only copy. The copy goes to a hidden `.partial` beside the output, is
  verified, fsynced and hard-linked into place. SIGTERM and SIGHUP are turned into
  `SystemExit` so the temp is removed; SIGKILL leaves it, and so does a signal that
  reaches only a `bash -c` / `micromamba run` wrapper (use `exec`). The next run
  reports it as `stale_partials`, with its age, without deleting it.
- **Provenance:** history records `version`, `code_revision` and `code_sha256` (SHA-256
  of `repair.py` and `fragments_h5.py`, true in every run mode). `--apply` refuses
  (exit 2) when `code_revision` is not `git:`/`baked:`/`dist:` or the installed version
  differs from `pyproject.toml`, unless `--allow-unverified-version`, which the entry
  records. Policy constant: `repair.UNVERIFIED_VERSION_POLICY` (owner may set "warn").
  Tests in `test_mapq_migration.py` patch only the verdict (`_provenance_problem`)
  through an autouse fixture, because the suite env's editable install is stale.
- **Order relative to the GC repair:** run `repair-fragments-h5-gc` first, on a copy
  (it edits in place), on builds from 2025-11-19..2025-12-17. The phantom row's
  `mapq=[0,0]` would otherwise make a sentinel-only file read `real_mapq`;
  `classify_mapq` raises `RepairAbort` instead of letting it be skipped silently.
- Local files only. For S3: download, migrate into a local dir, check, upload over the
  key yourself.
- For an 8-column TSV source built with <= 2.13.3, a 3.0.0 rebuild recovers real MAPQ;
  migration does not. Prefer the rebuild when the source exists.

**All five `has_*` properties use `any()` semantics** (`FragmentsH5.has_gc`,
`has_strand`, `has_methyl`, `has_mapq`, `has_fragment_end_clipped`): a file with a dataset on some
contigs but not others reports `True`, and a consumer iterating all contigs gets a
`KeyError`. `fetch_array` consults `has_methyl` and `has_fragment_end_clipped` on every
call (their `return_*` arguments default to `None`, meaning "ask the file"), so this is
precisely the affected path. This is **live and unfixed**. Caching (`cached_property`,
commit `7e13b47`) did not change the semantics — the answer is identical, merely computed
once. The behaviour is now **pinned by `test_has_properties_use_any_not_all_semantics`**
(using a forged non-uniform fixture), so switching to `all()` requires a deliberate test
change.

### 7.4 Resolved Issues

**Multiprocessing Test Hang (Fixed in v2.7.0):**
- **Previous Issue:** Tests hung when num_processes > 1 with small BAMs
- **Root Cause:** forkserver initialization race with fast job completion
- **Resolution:** Switched to fork method, added timeout tests
- **Validation:** Stress tests with 8 workers on 1-contig BAM

### 7.5 Build System Quirks

**rattler-build Cleanup (no longer applicable — conda retired 2026-10-07):**
- rattler-build could exit non-zero during cleanup even when the build succeeded, so the
  Makefile checked for `.conda` files to decide success. Both the target and that
  workaround are deleted. Kept here only so the behaviour is recognisable if anyone
  revives conda packaging.

**Cython Compilation:**
- `sequence.c` generated from `sequence.pyx` during build
- Not checked into git (excluded in .gitignore)
- Requires Cython 3+ at build time

---

## 8. Usage Examples

### 8.1 CLI Usage

**Basic Build:**
```bash
build-fragments-h5 input.bam output.fragments.h5
```

**With GC Content (requires FASTA):**
```bash
build-fragments-h5 input.bam output.fragments.h5 \
    --fasta reference.fa.gz
```

**S3 Inputs:**
```bash
build-fragments-h5 \
    s3://bucket/sample.bam \
    ./output.fragments.h5 \
    --fasta s3://bucket/reference.fa.gz
```

**Multiprocessing:**
```bash
build-fragments-h5 input.bam output.fragments.h5 \
    --fasta reference.fa.gz \
    --num-processes all
```

**Include Duplicates:**
```bash
build-fragments-h5 input.bam output.fragments.h5 \
    --include-duplicates
```

**Repair Tool (dry-run on a local file):**
```bash
repair-fragments-h5-gc \
    --fasta reference.fa.gz \
    --local-file damaged.fragments.h5
```

### 8.2 Python API Usage

**Load and Query:**
```python
from fragments_h5 import FragmentsH5

# Open file
fh5 = FragmentsH5("sample.fragments.h5")

# Fetch all fragments in region (fast)
starts, stops, supp_data = fh5.fetch_array('chr6', 1000000, 2000000)

# With supplementary data
starts, stops, supp = fh5.fetch_array(
    'chr6', 1000000, 2000000,
    max_frag_len=500,
    return_mapqs=True,
    return_gc=True,
    return_strand=True,
    filter_to_midpoint_frags=True
)

# Access supplementary data
mapqs = supp['mapq']  # [N, 2] array of (mapq1, mapq2)
gc = supp['gc']       # [N] array of GC fractions
strand = supp['strand']  # [N] array of '+'/'-'

# Iterate over Fragment objects (slow, for inspection)
for frag in fh5.fetch('chr6', 1000000, 2000000):
    print(f"{frag.chrom}:{frag.start}-{frag.stop} "
          f"mapq={frag.mapq1},{frag.mapq2} gc={frag.gc}")

# Count fragments
n = fh5.fetch_counts('chr6', 1000000, 2000000)

# Properties
print(fh5.filename)
print(fh5.max_fragment_length)
print(fh5.n_fragments)
print(fh5.has_gc)
print(fh5.has_strand)
print(fh5.has_methyl)

# Build provenance (None for files built before this feature)
print(fh5.build_argv)            # list of CLI args, or None
print(fh5.build_code_revision)   # self-labeling revision string (e.g. "git:v2.12.1-2-g704a630"), or None
print(fh5.build_version)         # package version string, or None (legacy; no longer written to new files)
```

**Build Programmatically:**
```python
from fragments_h5.fragments_h5 import build_fragments_h5

build_fragments_h5(
    'input.bam',
    'output.fragments.h5',
    fasta_filename='reference.fa.gz',
    allowed_contigs=['chr1', 'chr2'],
    set_mapq_255_to_none=False,
    read_strand=True,
    read_methyl=False,
    single_end=True,
    se_max_fragment_length=120,
    num_processes=8,
    include_duplicates=False,
    store_fragment_end_clipped=True,
    min_mapq=30,
    # build_argv is keyword-only; omit for library callers (records _build_code_revision only)
    # CLI passes build_argv=sys.argv automatically
)
```

---

## 9. Integration with Fragmentomics Pipeline

### 9.1 Nextflow Integration

**Related Files:**
- `omni/pipeline/fragmentomics/workflow.nf` - Defines `build_fragments_h5` process
- `omni/pipeline/fragmentomics/specialized_workflows/rebuild_all_frag_h5s.nf` - Batch rebuild workflow
- `omni/pipeline/fragmentomics/tests/functional/test_build_fragments_h5.nf` - Integration tests

**Nextflow Process Example:**
```groovy
process build_fragments_h5 {
    container "ghcr.io/nboley/fragments-h5:2.11.0"
    
    input:
    tuple val(sample_id), path(bam), path(bai), 
          path(fasta), path(fasta_gzi), path(fasta_fai)
    
    output:
    tuple val(sample_id), path("${sample_id}.fragments.h5")
    
    script:
    """
    build-fragments-h5 \\
        ${bam} \\
        ${sample_id}.fragments.h5 \\
        --fasta ${fasta} \\
        --num-processes ${task.cpus}
    """
}
```

### 9.2 Known Integration Issues

**BAM Naming Convention:**
- Original prompt specified `human.mapped.bam`
- Actual implementation uses `mapped.sorted.bam`
- See: `omni/pipeline/fragmentomics/docs/plans/REBUILD_FRAG_H5S_FROM_BAMS_PROMPT.md`

**Index Type:**
- CSI indexes (`.csi`) used instead of BAI (`.bai`)
- Path: `bam_path + '.csi'`

**Output Path:**
- Hardcoded in `rebuild_all_frag_h5s.nf`
- Cannot be overridden by `-profile remote`

---

## 10. Release Process

### 10.1 Version Management

**Version Location:** `pyproject.toml`
```toml
[project]
version = "2.7.1"
```

**Version source:** `pyproject.toml` only. The conda recipe carries no version
literal — it receives one at build time via `--variant pkg_version=$(VERSION)`,
and the Makefile derives `VERSION` from `pyproject.toml`. The git tag is the one
remaining value that must be set to match.

### 10.2 Release Workflow

**Standard Release:**
```bash
# 1. Update version in pyproject.toml, and COMMIT it
vim pyproject.toml && git commit -m "Bump version to X.Y.Z" pyproject.toml

# 2. Verify credentials
make login

# 3. Create and push the git tag -- BEFORE the image, see below
make tag

# 4. Build and push the Docker image
make docker

# 5. VERIFY the image by RUNNING it (not optional)
#    docker run --rm ghcr.io/nboley/fragments-h5:X.Y.Z build-fragments-h5 --help

# 6. Clean up
make clean
```

**Tag before docker.** `docker-build` bakes `BUILD_CODE_REVISION` from
`git describe --tags --always --dirty`. Build first and an image labelled `X.Y.Z`
self-reports `v<prev>-N-g<sha>` — the artifact disagrees with its own label, which is the
v2.10.1 failure. `make all` orders this correctly. `RELEASE.md` instructed the wrong order
until 2026-10-07.

**Or use all-in-one** (`login tag docker clean`):
```bash
make all
```

### 10.3 Publishing Targets

**Conda:** retired 2026-10-07. Was JFrog Artifactory
(`karius.jfrog.io/artifactory/karius-conda`) via `scripts/publish_conda_package.sh`. No
longer published; the Makefile targets, the recipe and that script are all deleted.

**Docker:**
- **Target:** GitHub Container Registry (`ghcr.io/nboley/fragments-h5`)
- **Auth:** GitHub CLI (`gh auth login`); `docker-push` pipes `gh auth token` to
  `docker login`
- **Tags:** `$(VERSION)` from `pyproject.toml`, plus `latest`

**Git:**
- **Tag Format:** `v$(VERSION)`, e.g. `v2.15.0`
- **Remote:** `origin`

---

## 11. Performance Characteristics

### 11.1 Profiling Results (from README.md)

**Test Setup:**
- Benchmark: chr10 from two BAMs (capture and WGS)
- Cache: Data cached in OS (disk I/O not bottleneck)
- Iterations: 2500 queries over multiple regions

**Best Configuration:**
```
Data Model: int32 starts + uint16 lengths + uint8 mapqs/gc
INDEX_BLOCK_SIZE: 5000
CHUNK_SIZE: 50000
Optimization: read_direct + contiguous arrays
```

**Results:**

| Scenario | WGS Time | Capture Time | WGS Size | Capture Size |
|----------|----------|--------------|----------|--------------|
| max_frag_len=511 | 1.45s | 1.71s | 68M | 9.8M |
| max_frag_len=511 + return mapqs + gc | 3.13s | 5.18s | 68M | 9.8M |

**Key Insights:**
- ~10× faster than iterating BED files
- Majority of time in HDF5 array access (not algorithm)
- Potential 2× speedup with memory-mapped arrays (not implemented)
- Smaller max_frag_len improves query speed (~40% faster for 511 vs 65535)

### 11.2 `has_*` Property Caching (commit `7e13b47`)

The `has_*` properties (`has_methyl`, `has_strand`, `has_gc`,
`has_fragment_end_clipped`, and since 3.0.0 `has_mapq`) are `functools.cached_property`. On first access each walks
contigs via `any(...)` and the result is stored in the instance `__dict__`.

**`any()` short-circuits, so the four do not cost the same.** On a typical production file
`has_gc` / `has_strand` / `has_fragment_end_clipped` are true at the *first* contig and stop
there (measured: 1 `Group.__contains__` + 3 `Group.__getitem__`), while `has_methyl` is
typically false and therefore walks all 195 contigs (195 + 195). That asymmetry is the whole
reason per-flag laziness beat an eager combined scan — see the end of this section.

**Measured on a 497 MB / 195-contig production h5, 300 per-region chr1 fetches:**

| | before | after |
|---|---|---|
| wall, 300 fetches | 5.49–5.98 s | 1.20–1.33 s |
| profiled total | 7.743 s / 3,074,102 calls | 1.420 s / 252,742 calls |
| `has_methyl` | 300 calls, 6.369 s cumulative | 1 call, 0.231 s |
| `h5py Group.__contains__` | 59,700 calls, 1.614 s tottime | 1,096 calls, 0.127 s |
| `h5py Group.__getitem__` | 61,500 calls | 2,896 calls |
| `read_direct` (actual data read) | 900 calls, 0.607 s | 900 calls, 0.580 s |

**Scenario sweep (median):**

| Scenario | before | after |
|---|---|---|
| open only | 20.0 ms | 21.0 ms |
| open + `has_gc` only | 41 ms | 41.5 ms |
| open + 1 fetch | 254 ms | 260 ms |
| open + 10 fetches | 406 ms | 288 ms |
| open + 300 fetches | 5360 ms | 1232 ms |

No scenario regresses. The cost is dominated by `read_direct` after caching.

An eager single-pass scan in `__init__` was tried first and **discarded as a measured
regression** (open 20 → 256 ms; open + `has_gc` only 41 → 256 ms): a combined pass must
resolve the worst-case flag and loses the per-flag short-circuit that `has_gc` /
`has_strand` / `has_fragment_end_clipped` rely on (they are true at contig #1, while
`has_methyl` is typically false and walks all 195).

### 11.3 File Size Comparison

**WGS BAM (chr10):**
- Original BAM: ~1-5 GB (estimated)
- Fragment H5: 68M (with mapqs + GC)

**Capture BAM (chr10):**
- Original BAM: ~100-500 MB (estimated)
- Fragment H5: 9.8M (with mapqs + GC)

**Space Efficiency:**
- ~10-20× smaller than BAM
- Stores only fragment-level information (no full reads)

---

## 12. Debugging and Development

### 12.1 Common Debug Workflows

**Run Tests:**
```bash
cd fragments_h5
pytest tests/
pytest tests/test_fragments_h5.py::test_fetch_array -v
```

**Test S3 Support:**
```bash
pytest tests/test_s3_bam.py -v -s
# Skipped if S3 not configured
```

**Manual Testing:**
```bash
# Build test fragment H5
build-fragments-h5 \
    tests/data/small.chr6.bam \
    test_output.fragments.h5 \
    --fasta tests/data/GRCh38.p12.genome.chr6_99110000_99130000.fa.gz \
    --verbose

# Inspect with h5ls
h5ls -r test_output.fragments.h5

# Test in Python
python -c "
from fragments_h5 import FragmentsH5
fh5 = FragmentsH5('test_output.fragments.h5')
print(fh5.fetch_array('chr6'))
"
```

**Debug Multiprocessing:**
```bash
# Single process (easier to debug)
build-fragments-h5 input.bam output.h5 --num-processes 1 --debug

# Multi-process with logging
build-fragments-h5 input.bam output.h5 --num-processes all \
    --debug --log-filename build.log
```

### 12.2 Common Issues

**Issue: "BAM has no index"**
- **Cause:** BAM file not indexed
- **Fix (local):** Tool auto-runs `samtools index`
- **Fix (S3):** Ensure `.bai` exists at same S3 path

**Issue: "Failed to open remote FASTA"**
- **Cause:** Missing FASTA index files
- **Fix:** Ensure `.fai` and `.gzi` (for compressed) exist at same S3 path

**Issue: Multiprocess S3 conflicts**
- **Cause:** Workers sharing S3 index temp files
- **Status:** Fixed via per-worker temp dirs
- **Check:** `docs/plan_chunk_based_parallelization.md`

**Issue: ImportError for `fragments_h5.sequence`**
- **Cause:** Cython extension not compiled
- **Fix:** `python setup.py build_ext --inplace`

**Issue: MAPQ values appear as -1**
- **Cause:** MAPQ 255 stored as None (represented as -1 in fetch results)
- **Fix:** Use `--set-mapq-255-to-none` to explicitly map 255 → None

### 12.3 Logging Configuration

**CLI Verbosity:**
```bash
--quiet    # ERROR and above
--verbose  # INFO and above (default)
--debug    # DEBUG and above
```

**File Logging:**
```bash
--log-filename build.log
--log-file-verbosity-level DEBUG
--log-file-format "%(asctime)s - %(name)s - %(levelname)s - %(message)s"
```

**Python API:**
```python
import fragments_h5._logging as logging
import argparse

parser = argparse.ArgumentParser(parents=[logging.build_log_parser()])
args = parser.parse_args()
logging.configure_root_logger_from_args(args)
```

---

## 13. Development Environment

### 13.1 Setup

**Create Conda Environment:**
```bash
cd fragments_h5
conda env create -f environment.yml
conda activate fragments_h5
```

**Or with pip:**
```bash
python -m venv venv
source venv/bin/activate
pip install -e .[dev]
```

### 13.2 Development Workflow

**Edit Cython Code:**
```bash
vim src/fragments_h5/sequence.pyx
python setup.py build_ext --inplace
pytest tests/
```

**Edit Python Code:**
```bash
vim src/fragments_h5/fragments_h5.py
pytest tests/test_fragments_h5.py -v
```

**Update Tests:**
```bash
vim tests/test_fragments_h5.py
pytest tests/test_fragments_h5.py::test_new_feature -v
```

### 13.3 Pre-Release Checklist

- [ ] Update version in `pyproject.toml` (the only place that *owns* it) **and** the two
      hand-copied `**Version:**` lines in this file and `RELEASE.md`'s "Current Version"
      line. Those three copies rot — `RELEASE.md` sat at `2.12.1` from before v2.13.0
      until v2.15.0
- [ ] Add a `RELEASE.md` changelog entry
- [ ] Run full test suite: `PYTHONPATH=$PWD/src python -m pytest tests/ -q --timeout=1200`
      (`pytest.ini`'s 300 s default is too low on a loaded shared host, and a timeout kill
      destroys the pass/fail summary)
- [ ] Commit the version bump — `tag` refuses to run while `pyproject.toml` is dirty
- [ ] `make tag` **before** `make docker`, so the baked revision matches the tag
- [ ] Test Docker build: `make docker-build`
- [ ] Test CLI: `build-fragments-h5 tests/data/small.chr6.bam test.h5`
- [ ] **Verify the released image by RUNNING a fresh pull**, not by reading the tag
- [ ] Update `AGENT_CONTEXT.md` (this file) if architecture changed

---

## 14. Related Projects and Context

### 14.1 Fragmentomics Pipeline

**Location:** `/home/nathanboley/src/omni/pipeline/fragmentomics/`

**Relationship:**
- Nextflow pipeline uses `fragments-h5` as a process
- Outputs used by downstream fragmentomics analysis
- Integration tests in `omni/pipeline/fragmentomics/tests/functional/`

**Key Documents:**
- `omni/pipeline/fragmentomics/agent_context/RebuildFragH5sAndRetry.2026-01-29.projectcontext.md`
- `omni/pipeline/fragmentomics/docs/plans/REBUILD_FRAG_H5S_FROM_BAMS_PROMPT.md`

### 14.2 Test Installation Copy

**Location:** `/home/nathanboley/src/test_fragmentomics_tools_install/fragments_h5/`

**Purpose:** Snapshot of fragments_h5 for integration testing with fragmentomics pipeline

---

## 15. Quick Reference

### 15.1 File Locations

| What | Path |
|------|------|
| Main code | `src/fragments_h5/` |
| Tests | `tests/` |
| CLI entry point | `src/fragments_h5/main.py` |
| Core logic | `src/fragments_h5/fragments_h5.py` |
| Fragment class | `src/fragments_h5/fragment.py` |
| Cython extension | `src/fragments_h5/sequence.pyx` |
| Docker | `Dockerfile` |
| Build automation | `Makefile` |
| Package metadata | `pyproject.toml` |
| Documentation | `README.md`, `RELEASE.md` |

### 15.2 Key Commands

```bash
# Create + push the git tag (do this BEFORE building the image)
make tag

# Build Docker image
make docker-build

# Push Docker image
make docker-push

# Run tests (300s default in pytest.ini is too low on a loaded shared host)
PYTHONPATH=$PWD/src python -m pytest tests/ -q --timeout=1200

# Build from source
python setup.py build_ext --inplace
pip install -e .

# Use CLI
build-fragments-h5 input.bam output.h5 --fasta ref.fa.gz --num-processes all
```

### 15.3 Key Constants

```python
INDEX_BLOCK_SIZE = 5000       # Genomic positions per index block
CHUNK_SIZE = 1000000          # Array resize chunk size
MAX_FRAGMENT_LENGTH = 65535   # uint16 limit
GENOMIC_CHUNK_SIZE = 10000000 # 10M bases per parallelization chunk
```

### 15.4 Key Classes and Functions

**Public API:**
- `FragmentsH5` class
- `Fragment` dataclass
- `build_fragments_h5()` function

**Internal:**
- `bam_to_fragments()` - BAM → Fragment iterator
- `single_end_bam_to_fragments()` - Single-end BAM → Fragment iterator
- `one_hot_encode_sequences()` - Cython GC calculation

---

## 16. Next Steps and TODOs

### 16.1 Known TODOs (from code comments)

**cache_pointers:**
- Re-implement with memory-efficient approach
- Original version disabled due to memory overhead

**num_processes validation:**
- Add user-friendly error message for invalid values
- Current: converts to int without validation

**Test Coverage Gaps:**
- MethylCounts and YM tag parsing (fragment.py)
- Single-end BAM processing end-to-end (basic SE filter gating is now tested)

### 16.2 Potential Improvements

**Performance:**
- Investigate memory-mapped arrays for 2× speedup
- Optimize S3 index caching across workers
- Reduce HDF5 read overhead

**Features:**
- Support CSI indexes (in addition to BAI)
- Support alternative methylation tag formats

**`has_*` as root-level h5 attributes (deferred):**
- Write four boolean attributes at build time (`_has_gc`, `_has_methyl`, `_has_strand`,
  `_has_fragment_end_clipped`), falling back to the current per-contig scan when absent.
  This would make the eager-vs-lazy question, the pickle question, the post-close question,
  and the 195-contig hot-path walk all moot, and would force the `any()`/`all()`
  non-uniformity question to be answered explicitly at write time. Not pursued because it
  changes the file format, touches the builder, and needs a migration path for existing
  files.

**Usability:**
- Validate FASTA/BAM compatibility (contig names)
- Add dry-run mode to estimate output size

**Testing:**
- Expand S3 test coverage
- Add performance regression tests
- Test with real-world large BAMs

---

## 17. Contact and Support

**Maintainer:** Nathan Boley (npboley@gmail.com)  
**Repository:** https://github.com/nboley/fragments_h5  
**Issues:** https://github.com/nboley/fragments_h5/issues

---

### Unreleased (main, `7e13b47`..`1345661`)
- **`has_*` property caching:** `has_methyl`, `has_strand`, `has_gc`, and
  `has_fragment_end_clipped` changed from `@property` to `functools.cached_property`. The
  `any(...)` bodies are byte-identical; each answer is now computed at most once per open
  handle. Measured on a 497 MB / 195-contig production h5, 300 per-region chr1 fetches:
  wall time 5.49–5.98 s → 1.20–1.33 s. `read_direct` (the actual data read) is unchanged
  and now dominant.
- **Pickle:** a computed answer survives a pickle round trip. `__getstate__` copies
  `__dict__` and drops only `_f`/`index`/`data`, so a forked worker inherits the answer
  instead of rescanning. Consistent with `contig_lengths` and `fragment_length_counts`.
- **After `close()`:** an already-computed answer stays readable (describes file structure,
  not handle liveness). An answer never computed still raises `ValueError`. This is a strict
  relaxation — nothing that used to succeed now fails.
- **`any()` semantics test-pinned:** `test_has_properties_use_any_not_all_semantics` (using
  a forged non-uniform fixture) now pins the `any()` behaviour. Switching to `all()` requires
  a deliberate test change. The `any()` hazard remains live and unfixed (see §7.3).
- **Test coverage:** 20 new tests across the three commits (191 → 211 passed). Includes
  mutation-derived fixtures (`no_strand_h5_path`, `two_bit_strand_h5_path`, `methyl_h5_path`,
  `many_contig_h5_path`, `non_uniform_h5_path`), h5py access counting, pickle round-trip
  verification, and fixture-diversity guards.
- **Eager `__init__` scan discarded:** a single-pass scan over all contigs in `__init__` was
  implemented and rejected as a measured regression (open 20 → 256 ms) because it loses the
  per-flag short-circuit.

### Unreleased (worker-args-refactor branch, merged `9430e40`)
- **`SubBuildArgs` replaces the 17-element positional worker-args tuple:** `build_sub_fragments_h5`
  now takes a module-scope `@dataclass(frozen=True, slots=True)`, constructed with keywords only
  at the pack site in `build_fragments_h5`. Motivation: the positional tuple shipped a total
  failure in the (since-deleted) `v2.10.1` tag — inserting `output_contig` at index 2 left a
  *third*, derived reader (`total_bases = sum(a[3] - a[2] for a in args)`, ~370 lines from the
  pack/unpack sites) computing `chunk_start - output_contig` (`int - str`), raising `TypeError`
  on every build at `num_processes` 1, 2, and 4. Pack and unpack were kept in sync at every
  historical insertion; this third accessor was not. Under `SubBuildArgs`, `args[i]` raises
  `TypeError: 'SubBuildArgs' object is not subscriptable` — the defect class is now structurally
  unreachable, not merely absent. See `docs/architecture/worker_args_refactor.md`.
- **`--contig-name-map` test coverage:** went from zero test references to seven
  (`tests/test_contig_name_map.py`), including the multiprocessing path — the flag that makes
  `output_contig` differ from `bam_contig`, the exact field whose insertion caused the defect
  above.
- **`target_h5_path` test fixture** now invokes `sys.executable -m fragments_h5.main` instead of
  a bare `build-fragments-h5` under `shell=True`. Six CLI integration tests had been erroring at
  setup (exit 127) whenever pytest was launched by absolute interpreter path.
- **Known and accepted, not defects:** keyword construction removes *ordering* errors but not
  wrong-*value* binding — six adjacent booleans (`read_gc`, `read_strand`, `read_methyl`,
  `set_mapq_255_to_none`, `include_duplicates`, `store_fragment_end_clipped`) remain mutually
  substitutable. 8 of the 17 fields are per-build invariants resent with every chunk; only 4 vary
  per task — an invariant/config split would address it and is deliberately deferred.
  `max_tlen=1000` in `single_end_bam_to_fragments` (`fragment.py:559`) is dead in the function
  body but must not be removed: a shared call passes it unconditionally, and removing it raises
  `TypeError` on every single-end build.

### Unreleased (fragment-selection-and-provenance branch)
- **Secondary alignment exclusion:** `is_secondary` now excluded in both paired-end (`bam_to_align`) and single-end (`single_end_bam_to_fragments`) filters. Unconditional, no flag. Measured impact on current data: zero (0 secondary alignments in ~61k sampled reads across fixtures and two production BAMs, because `bwa-mem2`/`bowtie2` are not given `-a`/`-k`). If an aligner config ever gains `-a`/`-k`, this becomes material.
- **SE over-length span raises `ValueError`:** When `se_max_fragment_length` is unset, a single-end read whose reference span exceeds 65535 now raises `ValueError` with contig, position, read name, and CIGAR — instead of an opaque `OverflowError` from inside a multiprocessing worker. When `se_max_fragment_length` is set, over-long spans are still silently skipped.
- **`num_mapped` fix:** `num_mapped_alignments` (formerly `num_mapped`) no longer halves the alignment count with `// 2`. A single-end contig with exactly one mapped read is no longer silently dropped.
- **S3 input fix:** `os.path.abspath` was mangling `s3://b/k.bam` into `/cwd/s3:/b/k.bam`. Remote URLs are now detected by a generic scheme regex and left untouched. Also covers `gs://`, `https://`, `ftp://`, etc.
- **Build provenance:** New h5 attributes `_build_argv` (JSON array, CLI builds only) and `_build_code_revision` (self-labeling revision string). Exposed as `FragmentsH5.build_argv`, `FragmentsH5.build_code_revision`, and `FragmentsH5.build_version` (legacy read-only). `_build_version` is no longer written to new files; `build_version` returns `None` except for files built by 2.12.0/2.12.1. `build_argv` is keyword-only in `build_fragments_h5()`; library callers get `_build_code_revision` only.
- **`numpy>=1.24` floor:** Added to `pyproject.toml` dependencies. Ensures out-of-range uint16 assignment always raises, closing the last environment-dependent failure mode.

### Unreleased (tsv-mapq-support branch)
- **TSV/BED MAPQ parsing:** 8-column TSV/BED files (BED6 + mapq1 + mapq2) now have MAPQ values parsed from columns 7-8 and stored in the H5. Files with 3-6 columns continue as before (no MAPQ). 7-column files are rejected as ambiguous.
- **`--set-mapq-255-to-none` for TSV:** Now works correctly with 8-column TSV input (applies the 255→None mapping). For files without MAPQ columns, the flag is warned and neutralized.
- **Test coverage:** 6 new tests in `test_cli_validation.py::TestTsvMapqSupport` covering round-trip values, 255 assertion, 7-column rejection, 6-column regression, and warning behavior.

### v2.11.0 Changelog
- **`--se-max-fragment-length` CLI flag:** Maximum fragment length filter for single-end mode. Required with `--single-end` for BAM input. Range: 1–65535 (uint16 `lengths_arr` limit). Fragments with alignment span exceeding this value are excluded.
- **`--min-mapq` CLI flag:** Minimum mapping quality filter. Fragments below this threshold are excluded at build time. Default: 0 (no filtering). Range: >= 0.
- **TSV/BED input safety:** `--single-end`, `--se-max-fragment-length`, and `--min-mapq` are each individually warned about and neutralized when input is TSV/BED, since these flags are BAM-only concepts.
- **CLI validation:** Range checks for both new flags; `--se-max-fragment-length` requires `--single-end` and vice versa (BAM only).
- **Test coverage:** First CLI-level tests in this repo; SE filter gate at `fragments_h5.py:782` now has mutation-verified test coverage.
- **Pre-existing fix:** `--read-methyl` help text corrected from "YN tag" to "YM tag" (code always read "YM").

**Correction (added 2026-08-24):** The merge commit for this release (`aa753c7`)
claimed the `build_se_fragment_h5s.nf` container "has neither" flag and that
`errorStrategy 'ignore'` made the resulting argparse failure silent, so
"those samples simply produced no h5." Both claims are false, per direct
measurement: `ghcr.io/nboley/fragments-h5:2.10.1` (the image) has both flags —
it was built from a tree ahead of the `v2.10.1` git tag, which lacks them —
and all 48 expected h5 files for the affected project exist in S3, built
successfully. Also, `build_se_fragment_h5s.config`'s `standard` profile sets
`errorStrategy = 'terminate'` (loud); only the `remote` profile retries twice
then falls back to `'ignore'`. Recurring lesson for this repo: a git tag is
not evidence of what a container contains — verify by running the image, not
by reading the tag it was built from. What was correct: the CLI flags were
genuinely unreachable from `main.py` before this release, and exposing them
was the right fix.

### v2.8.0 Changelog
- **Chunk-based parallelization:** Contigs split into 10M-base chunks for balanced multiprocessing load. Eliminates bottleneck where large contigs (e.g., chr1 ~249M) serialize work.
- **Float64 GC cumsum:** GC content cumulative sum uses float64 instead of float32, fixing precision loss on large chromosomes.
- **`--skip-chunking` flag:** CLI option to disable chunking and revert to whole-contig processing.
- **Single-process optimization:** When num_processes=1, work runs in-process without forking.
- **Bug fix:** `contig_lengths` computation with `--contigs` filter was pairing contig names with wrong lengths.

**Document Version:** 1.6
**Last Updated:** 2026-10-06
**Generated for:** Debugging and development assistance
