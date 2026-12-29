# Fragments H5

Fragments h5 is a python library that implements a fast and memory efficient method for storing DNA sequencing fragments. It was developed for the analysis of cell-free-DNA fragments using fragmentomics approaches. See this paper for a brief overview of the field: https://www.nature.com/articles/s41416-021-01635-z

## Building the Docker image

Conda packaging was retired 2026-10-07. Docker and the git tag are the only release
artifacts. See `RELEASE.md` for the full release procedure.

From the repository root (version is read from `pyproject.toml`):

```bash
make docker-build   # build locally
make docker-push    # build, then push to GHCR
make docker         # both
```

This produces `fragments-h5:$(VERSION)` and `fragments-h5:latest`. To override the version:

```bash
VERSION=2.4.0 make docker-build
```

**Tag before you build.** `docker-build` bakes `BUILD_CODE_REVISION` from
`git describe --tags --always --dirty`, so building before `make tag` stamps the *previous*
release into an image labelled with the new one. `make all` orders this correctly. After
releasing, verify by **running** the image rather than trusting its tag — see the
Verification section of `RELEASE.md`.

There is no `make push` target; earlier versions of this file said there was.

## Quick Start

First, convert your bam to a fragment h5 using the build-fragments-h5 command. 
```
build-fragments-h5 test/data/small.chr6.bam ./small.chr6.fragments.h5
```

### Using S3 URLs

Both BAM and FASTA files can be read directly from S3 without downloading:

```bash
build-fragments-h5 \
    s3://bucket/sample.bam \
    ./output.fragments.h5 \
    --fasta s3://bucket/reference.fa.gz
```

**Requirements for S3 streaming:**
- pysam/htslib built with S3 support (libcurl)
- AWS credentials configured (for non-public buckets)
- Index files must exist at the same S3 path:
  - BAM: `.bai` file (e.g., `s3://bucket/sample.bam.bai`)
  - FASTA: `.fai` file (e.g., `s3://bucket/reference.fa.gz.fai`)
  - Compressed FASTA: `.gzi` file also required (e.g., `s3://bucket/reference.fa.gz.gzi`)

**Note:** When processing BAMs that cover entire genomes, the tool fetches complete chromosome sequences from the FASTA file, which is efficient as it minimizes the number of S3 requests.

We can use h5ls to inspect the h5 file.

```
> user@machine: ~/src/fragments_h5/$ h5ls -r ./small.chr6.fragments.h5
/                        Group
/data                    Group
/data/chr6               Group
/data/chr6/fragment_end_clipped  Dataset {677}   (optional; present when built with default options)
/data/chr6/lengths       Dataset {677}
/data/chr6/mapq          Dataset {677, 2}
/data/chr6/starts        Dataset {677}
/data/chr6/strand        Dataset {677}
/fragment_length_counts  Dataset {65536}
/index                   Group
/index/chr6              Dataset {34163}
```

Next, open up your favorite python interface to load the fragments h5.
```
Python 3.10+ required

In [1]: from fragments_h5 import FragmentsH5                                                                                                                                                                                                                                              
In [2]: fh5 = FragmentsH5("./small.chr6.fragments.h5")                                                                                                                                                                                                                                    
```

FragmentsH5 implements a fetch method which returns an iterator over Fragment objects. This is a very slow interface, but can be useful for testing and inspection. Here's an example of grabbing a single fragment:
```
In [3]: next(fh5.fetch())                                                                                                                                                                                                                                                  
Out[3]: Fragment(chrom='chr6',start=634343,stop=634501,mapq1=60,mapq2=60,strand='+')
```

The better way to load fragments is through the fetch_array method. This returns a tuple containing 3 elements: a numpy array of starts, a numpy array of stops, and a dictionary containing supplemental data.
```
In [19]: x = fh5.fetch_array('chr6')                                                                                                                                                                                                                                                      

In [20]: x[0].shape                                                                                                                                                                                                                                                                       
Out[20]: (676,)

In [21]: x[1].shape                                                                                                                                                                                                                                                                       
Out[21]: (676,)

In [22]: x[2]                                                                                                                                                                                                                                                                             
Out[22]: {}
```
The returned starts and ends can then be used to construct an array of midpoints, look at raw starts and ends, or similar. 


## Interface

### FragmentsH5 Class

#### Attributes

```
filename               : return an absolute path to the h5 filename
name                   : alias for filename
has_methyl             : whether or not the fragment h5 contains cpg and converted cpg counts
has_strand             : whether or not the fragment h5 contains strand information
has_gc                 : whether or not the fragment h5 contains gc content
has_fragment_end_clipped : whether or not the fragment h5 contains the fragment_end_clipped flag (0/1/255 per fragment)
max_fragment_length    : the maximum fragment length stored
fragment_length_counts : an array of fragment counts for each fragment length from 0 to max_fragment_length
n_fragments            : total number of fragments (sum of fragment_length_counts)
source_format          : "BAM" or "TSV" (the input format used to build the h5)
build_argv             : list of CLI arguments used to build the h5, or None (library callers / pre-provenance files)
build_code_revision    : self-labeling revision string (e.g. "git:v2.12.1-2-g704a630"), or None
build_version          : package version string of the builder, or None (legacy; no longer written to new files)
```

#### FragmentsH5.init(...)

```
Args:
    fname (str)             : path to fragment h5 file.
    mode (str)              : mode to load the h5 file in. (defaults to 'r')
    cache_pointers (bool)   : Whether or not to load the index into memory. (defaults to False)
        NOTE: This feature is currently disabled (no-op).
        TODO: Re-implement cache_pointers with a more memory-efficient approach.

Returns:
    FragmentsH5 instance
```

#### FragmentsH5.fetch_array(...)

```
Fetch all fragments that overlap contig:[region_start, region_stop)

Args:
    contig (str): contig or chromosome to fetch fragments from
    region_start (int, optional) : inclusive start of region to fetch fragments from (defaults to whole contig)
    region_stop (int, optional): exclusive stop of region to fetch fragments from (defaults to whole contig)
    max_frag_len (int, optional): max length of fragments to fetch (defaults to no filtering)
    return_mapqs (bool, optional): return fragments' mapq scores (defaults to False). Raises
                                   ValueError if the file has no mapq dataset (see has_mapq)
                                   and the region contains fragments; an empty region or a
                                   contig absent from the file returns an empty array instead.
    return_gc (bool, optional): return fragments' gc content (defaults to False)
    return_strand (bool, optional): return fragments' strand (defaults to False)
    return_methyl (bool, optional): return fragments' cpg and converted cpg counts (defaults to False)
    return_fragment_end_clipped (bool, optional): return fragment_end_clipped flag; 0=False, 1=True, 255=unknown (defaults to has_fragment_end_clipped)
    filter_to_midpoint_frags (bool, optional): only return fragments whose midpoints are contained in
                                               the filter region (defaults to returning all overlapping
                                               fragments)


Returns:
    starts -> numpy.int32 array containing fragment starts
    stops -> numpy.int32 array containing fragment stops
    supp_data -> {
        (only set if return_mapqs is set to True)
        mapq          -> numpy.int32 array with two columns containing mapq1, mapq2
                         unknown mapqs are set to -1

        (only set if return_gc is set to True)
        gc            -> numpy.float32 array containing fraction of fragment that is a g or c
                         unknown GC's are set to NaN
                         Note: GC is stored in a uint8 so there are only two significant digits

        (only set if return_strand is set to True)
        strand        -> numpy.char1 array containing '+' or '-' for the fragment strand

        (only set if return_methyl is set to True)
        num_cpgs          -> numpy.uint8 array containing number of cpgs in the fragment
        num_converted_cpgs -> numpy.uint8 array containing number of converted cpgs in the fragment

        (only set if return_fragment_end_clipped is set to True)
        fragment_end_clipped -> numpy.uint8 array; 0=not clipped, 1=clipped at fragment end (cigar/MC), 255=unknown
    }
```

### build-fragments-h5
```
build-fragments-h5 --help
usage: build-fragments-h5 [-h] [--quiet | --verbose | --debug]
                          [--log-format LOG_FORMAT]
                          [--log-filename LOG_FILENAME]
                          [--log-file-verbosity-level {CRITICAL,ERROR,WARNING,INFO,DEBUG,NOTSET}]
                          [--log-file-format LOG_FILE_FORMAT] [--fasta FASTA]
                          [--contigs CONTIGS [CONTIGS ...]]
                          [--contig-name-map CONTIG_NAME_MAP]
                          [--set-mapq-255-to-none] [--exclude-strand]
                          [--read-methyl] [--single-end]
                          [--se-max-fragment-length SE_MAX_FRAGMENT_LENGTH]
                          [--min-mapq MIN_MAPQ] [--include-duplicates]
                          [--num-processes NUM_PROCESSES]
                          [--no-store-fragment-end-clipped] [--skip-chunking]
                          INPUT_FILE output_frags_h5

positional arguments:
  INPUT_FILE            Input BAM or bgzipped TSV/BED fragment file
  output_frags_h5       where to write the new fragments h5

options:
  -h, --help            show this help message and exit
  --quiet, -q           Only output error log messages (and above) to the
                        output stream.
  --verbose, -v         Output info level log messages (and above) to the
                        output stream.
  --debug               Output debug level log messages (and above) to the
                        output stream.
  --fasta FASTA         Path to a fasta file containing the reference genome.
  --contigs CONTIGS [CONTIGS ...]
                        Restrict building the fragment h5 over these contigs.
  --contig-name-map CONTIG_NAME_MAP
                        TSV file mapping input contig names to output names
                        (two columns: input_name, output_name). Contigs not in
                        the map are kept as-is. FASTA contig names must match
                        the OUTPUT names.
  --set-mapq-255-to-none
                        set mapqs of 255 to None
  --exclude-strand      Exclude strand info
  --read-methyl         Parse cpg's and converted cpg's from YM tag
  --single-end          Sequencing is single ended (useful for long read
                        technologies)
  --se-max-fragment-length SE_MAX_FRAGMENT_LENGTH
                        Maximum fragment length to include in single-end mode
                        (required with --single-end for BAM input). Fragments
                        longer than this are excluded. Must be between 1 and
                        65535.
  --min-mapq MIN_MAPQ   Minimum mapping quality to include a fragment
                        (default: 0, i.e. keep all). Must be >= 0.
  --include-duplicates  Include duplicate-marked fragments in the output
                        (default: exclude duplicates)
  --num-processes NUM_PROCESSES
                        Num of processes to use (defaults to 1 -- use 'all'
                        for all cores)
  --no-store-fragment-end-clipped
                        Do not store fragment_end_clipped flag (default: store
                        it)
  --skip-chunking       Disable chunk-based parallelization and process each
                        contig as a whole

logging:
  --log-format LOG_FORMAT
                        Format string to use for log messages.
  --log-filename LOG_FILENAME
                        Write log messages to both the default handler and
                        --log-filename. (default: do not write messages to a
                        log file)
  --log-file-verbosity-level {CRITICAL,ERROR,WARNING,INFO,DEBUG,NOTSET}
                        Logging level to use for the log file handler.
                        (default: log all messages)
  --log-file-format LOG_FILE_FORMAT
                        Format string to use for log messages written to file
                        (see LogRecord in the logging module docs).
```

## Derived data: use sidecar files, not the H5

Per-sample summaries computed *from* an H5 — duplicate-multiplicity histograms, fragment
length distributions, and the like — belong in a **sidecar file stored beside the H5**, one
file per derived-data type, named by appending to the H5's own filename:

```
<h5 filename>.<type>.json.gz

RD-12345.hg38.fragments.h5              <- the immutable input
RD-12345.hg38.fragments.h5.duphist.json.gz   <- derived, regenerable
```

The suffix makes the sidecar sort next to its source and self-describe its type, so no
separate registry of "what derived data exists" is needed.

**Why not store it in the H5.** An H5's identity is its content hash, and content-addressed
stores pin that hash. A derived summary is a function of *code version and parameters*, which
change far more often than the fragments do. Recomputing a summary held inside the H5 either
changes the file's hash — invalidating every downstream pin — or mutates it in place so the
recorded hash no longer matches. A sidecar decouples a small, frequently recomputed artifact
from a large, never-changing one.

Two rules that follow from experience:

- **One file per derived-data type, not one file holding all types.** A shared file means
  read-modify-write, and object stores have no partial update, so a concurrent producer
  silently loses another's keys.
- **Record the source H5's hash inside the sidecar.** Data embedded in an H5 cannot drift
  from it; a sidecar can. That binding is what makes the separation safe, and without it a
  sidecar is strictly more dangerous than embedding.

Note that the per-fragment `lengths` array is raw data and stays in the H5 — it is the
*distribution* over those lengths that is derived and does not belong there.

## Algorithm Description:
This data structure is designed for quickly finding all fragments that overlap an interval.

The fragments are stored in two arrays: a sorted array of starts, and then the fragment lengths associated
with each start. The stops can then be calculated as starts + frag_lens.

BISECTION ALGORITHM DESCRIPTION:

```
The starts array (f['data/{contig}/starts/]) contains a sorted list of all fragment starts. We wish to find
all fragments that overlap an interval [i_start, i_stop). This corresponds to finding all fragments [f_start, f_stop)
such that f_stop > i_start and f_start < i_stop. If we know that the maximum fragment length is <= max_frag_len,
then the search criteria become f_start > i_start - max_frag_len and f_start < i_stop (of course we'll need to do
a check at the end to filter out any fragments that don't actually overlap).

This reduces to two queries:
(q1) We want to find the smallest fragment start >= i_start - max_frag_len - 1. Since the fragment starts are
     sorted, we can use a bisection algorithm to find this start. With numpy, we can run:
        numpy.searchsorted(starts, i_start - max_frag_len - 1, side='left')

(q2) We want to find the largest fragment start <= i_stop - 1. Since the fragment starts are sorted, we
     can use a bisection algorithm to find this start. With numpy, we can run:
        numpy.searchsorted(starts, i_stop - 1, side='right')

INDEX DESCRIPTION:

The above is algorithmically fast, but can be slow in practice because it requires that we access the
entire starts array, which essentially means loading it all from disk.  We can improve on this by storing a mapping
from genomic positions to index locations. For each genomic location that is evenly divisible by the index block size
we store the index to the first fragment that is greater than or equal to each genomic location.

For example, if we set the block size to 10000, INDEX[5] will return the index of the first fragment with genomic
location >= 5*10000. We can modify the above queries as follows:
(q1)
        search_pos = i_start - max_frag_len - 1
(q2)
        search_pos = i_stop - 1
(shared)
        index_lb = INDEX[search_pos//10000]
        index_ub = INDEX[1 + search_pos//10000]
        res = numpy.searchsorted(starts[index_lb:index_ub], search_pos, side=('left' for q1, 'right' for q2))
        # correct for the slice offset
        res += index_lb

ADDITIONAL PERFORMANCE IMPROVEMENT FROM THE ABOVE DESCRIPTION:

The above algorithm performs two index searches, but it actually appears to be faster to perform an to-memory
copy of the index chosen regions and then do all of the region tuning in the numpy array. That's what we actually
implement in the the class.
```

## Notes on Profiling:

```
During development we did some careful profiling of this code path. I think that it would be possible to squeeze another 10% out of this code, but the majority of the time is spent accessing the h5 arrays. h5 isn't particularly fast and mem-mapped arrays could probably give another 2x speedup or so, but it's probably not worth the maintenance cost.

I'm profiling using chr10 from two bams:
BO_4_1.capture.bam
BO_4_1.wgs.bam

This benchmark is a little un-realistic because a lot of the time is loading the data from disk, and I re-run these tests so that the data is cached. However, it still provides something so long as we are aware that, everything else considered, small files can be significantly better.

Test code:
    regions = [args for args in GREATEST_HITS if args[0] == 'chr10']
    frag_h5 = FragmentsH5(sys.argv[1])
    for i in range(2500):
        for region in regions:
            _ = frag_h5.fetch_array(*region, max_frag_len=frag_len)

Interleaved starts and stops:
int64 start & stop size
CHUNK_SIZE = 50000
INDEX_BLOCK_SIZE = 10000
MIN_MAPQ = 20
MAX_FRAG_LENGTH = 65535

Filesizes:
wgs: 121M
cap: 14M

max frag len is default (65k):
WGS: Execution time: 3.1765377521514893
Capture: Execution time: 7.31060004234314

max frag len is 511:
WGS: Execution time: 1.7233939170837402
Capture: Execution time: 7.120009183883667

Interleaved starts and stops:
int32 start & stop size
CHUNK_SIZE = 50000
INDEX_BLOCK_SIZE = 10000
MIN_MAPQ = 20
MAX_FRAG_LENGTH = 65535

Filesizes:
wgs: 61M
cap: 7.3M

max frag len is default (65k):
WGS: Execution time: 3.1670446395874023
Capture: Execution time: 6.935131549835205

max frag len is 511:
WGS: Execution time: 1.7471604347229004
Capture: Execution time: 6.849348068237305

Decreasing the block and index size didn't produce a significant performance change

Separate starts and stops:
int32 start & unit16 length
CHUNK_SIZE = 50000
INDEX_BLOCK_SIZE = 10000
MIN_MAPQ = 20
MAX_FRAG_LENGTH = 65535

Filesizes:
wgs: 46M
cap: 5.7M

max frag len is default (65k):
WGS: Execution time: 3.6290781497955322
Capture: Execution time: 4.345688343048096

max frag len is 511:
WGS: Execution time: 3.2602548599243164
Capture: Execution time: 4.274357318878174


Separate starts and stops and mapqs and gc:
int32 start & uint16 length & uint8 mapqs and gcs

Also optimized the fetches, which would have improved the prev benchmark as well

CHUNK_SIZE = 50000
INDEX_BLOCK_SIZE = 10000
MIN_MAPQ = 20
MAX_FRAG_LENGTH = 65535

Filesizes:
wgs: 70M
cap: 8.3M

max frag len is default (65k):
WGS: Execution time: 2.004547119140625
Capture: Execution time: 2.5716748237609863

max frag len is 511:
WGS: Execution time: 1.7754967212677002
Capture: Execution time: 2.5291435718536377

max frag len is 511 and return mapqs and gc:
WGS: Execution time: 4.104072332382202
Capture: Execution time: 6.2343056201934814


After converting to use read_direct

max frag len is 511:
WGS: Execution time: 1.4718513488769531
Capture: Execution time: 2.2286031246185303

max frag len is 511 and return mapqs and gc:
WGS: Execution time: 3.755711555480957
Capture: Execution time: 5.995445013046265

Index block size change to 5000, and using contiguous arrays
Filesizes:
wgs: 68M
cap: 9.8M

max frag len is 511:
WGS: Execution time: 1.45387601852417
Capture: Execution time: 1.7130119800567627

max frag len is 511 and return mapqs and gc:
WGS: Execution time: 3.130281925201416
Capture: Execution time: 5.176678895950317
```

## Future work

Two related open items, both concerning the four `has_*` properties
(`has_methyl`, `has_strand`, `has_gc`, `has_fragment_end_clipped`). Recorded here because
the second is a live correctness hazard, not merely a wish.

### 1. Write the `has_*` answers as h5 attributes at build time

**Today** these answers are derived at read time by walking every `data/{contig}/` group and
testing dataset membership. As of v2.15.0 each is a `functools.cached_property`, so the walk
happens at most once per open handle instead of once per access — but it still happens. On a
195-contig file, resolving `has_methyl` costs 195 group lookups plus 195 membership tests.

**Proposal:** have the builder write four root-level attributes (e.g. `_has_methyl`). It
already knows the answers: `read_gc`, `read_strand`, `read_methyl` and
`store_fragment_end_clipped` are global flags applied uniformly to every contig via
`SubBuildArgs`. Reading would become an attribute lookup — no walk, and no caching needed,
so the properties could revert to plain `property`.

**The speedup is the lesser benefit.** The real gain is that it forces the question in item 2
to be answered at *write* time, by the component that knows what it did, instead of being
guessed at read time.

**Why this is not done yet.** It is a format change, and this repo's experience is that h5
files outlive and outnumber assumptions about them — a past audit found ~4,540 files across
two buckets with 1,689 still carrying a known defect. Specifically:

- Files written before the change have no attributes, so the read-time walk must remain as a
  permanent second code path.
- The `has_strand` legacy check (`len(shape) == 1`, for files that stored strand in two bits)
  describes a layout the builder can no longer produce. An attribute cannot describe those
  files retroactively.
- An attribute can disagree with the datasets it claims to describe. Any tool that adds or
  removes a per-contig dataset — `repair-fragments-h5-gc` does both — must update it, or the
  file will lie about its own contents. A file that misreports itself is worse than a slow
  but truthful scan.

Needs a design doc covering the migration path and the attribute/dataset consistency
guarantee before implementation.

### 2. Decide what `has_*` should mean for a non-uniform file — LIVE HAZARD

All four properties use `any()` across contigs. A file carrying a dataset on *some* contigs
but not others therefore reports `True`, and a consumer that then iterates every contig gets
a `KeyError`. See `AGENT_CONTEXT.md` §7.3. **This is live and unfixed.**

It is reachable from ordinary use, not a theoretical edge: `fetch_array` defaults
`return_methyl=self.has_methyl` and `return_fragment_end_clipped=self.has_fragment_end_clipped`,
and at least one downstream consumer defaults `return_gc` to `fragments_h5.has_gc`. No caller
has to opt in for this to fire.

The v2.15.0 caching work neither caused nor worsened this — the answer is identical, merely
computed once — and the current behaviour is now pinned by
`test_has_properties_use_any_not_all_semantics` against a deliberately non-uniform fixture.
That test pins the behaviour; it does not endorse it. Changing the semantics now requires a
deliberate test change rather than happening by accident.

**There are three candidate semantics, not two:**

| Option | Behaviour | Cost |
|--------|-----------|------|
| `any()` (today) | optimistic | a consumer iterating all contigs hits `KeyError` |
| `all()` | conservative | silently drops data that is present on most contigs |
| raise on non-uniformity | refuses to answer | callers must handle a new error |

Both booleans hide the actual condition from the caller, which argues for the third.

**Answer this first:** does a non-uniform file actually exist in production? No test fixture
had one until `non_uniform_h5_path` was forged with raw h5py specifically to test this. The
builder cannot produce one, so such a file could only arise from partial repair, manual
surgery, or an interrupted write. Probing the fleet for per-contig dataset presence decides
whether this is urgent or merely latent — and that determines which option above is worth
the migration.
