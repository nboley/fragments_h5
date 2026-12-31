"""Code to store fragment info in an h5 file.

This is a fast replacement for fragment beds. It gives retrieval times 10x that of a fragment bed.

During development we did some careful profiling of this code path. I think that it would be possible
to squeeze another 10% out of this code, but the majority of the time is spent accessing the h5 arrays.
h5 isn't particularly fast and mem-mapped arrays could probably give another 2x speedup or so, but it's
probably not worth the maintenance cost.


PROFILE NOTES:

I'm profiling using chr10 from two bams:
BO_4_1.capture.bam
BO_4_1.wgs.bam

the benchmark is a little un-realistic because a lot of the time is loading the data from
disk, and I re-run these tests so that the data is cached. However, it still provides something
so long as we are aware that, everything else considered, small files can be significantly better.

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

# Decreasing the block and index size didn't produce a significant
# performance change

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


## After converting to use read_direct

max frag len is 511:
WGS: Execution time: 1.4718513488769531
Capture: Execution time: 2.2286031246185303

max frag len is 511 and return mapqs and gc:
WGS: Execution time: 3.755711555480957
Capture: Execution time: 5.995445013046265

## Index block size change to 5000, and using contiguous arrays
Filesizes:
wgs: 68M
cap: 9.8M

max frag len is 511:
WGS: Execution time: 1.45387601852417
Capture: Execution time: 1.7130119800567627

max frag len is 511 and return mapqs and gc:
WGS: Execution time: 3.130281925201416
Capture: Execution time: 5.176678895950317

"""
import importlib.metadata
import json
import os
import re
import subprocess
import tempfile
import multiprocessing
import signal
from collections import defaultdict
from contextlib import contextmanager
from dataclasses import dataclass
from functools import cached_property
from typing import Optional

import h5py
import numpy
import pysam
from tqdm import tqdm

import fragments_h5._logging as logging
from fragments_h5.fragment import (
    bam_to_fragments, single_end_bam_to_fragments, Fragment,
    is_fragment_file, tsv_to_fragments, scan_tsv_contigs,
    DEFAULT_MIN_MAPQ, MAX_FRAG_LENGTH,
)


logger = logging.getLogger(__name__)

# TODO: Address naming inconsistency - methyl_keys uses 'num_cpgs', 'num_converted_cpgs' 
# while MethylCounts dataclass uses 'unconverted_cpgs', 'converted_cpgs'. 
# This inconsistency could lead to confusion and bugs.
methyl_keys = ['num_cpgs', 'num_converted_cpgs', 'num_cytosines', 'num_converted_cytosines']

MIN_NUM_READS_FOR_INDEX = 100

INDEX_BLOCK_SIZE = 5000

# Size of genomic chunks for parallelization (10M bases)
GENOMIC_CHUNK_SIZE = 10_000_000

# this parameter is for dynamically resizing the array as it grows
CHUNK_SIZE = 1000000

_REMOTE_URL_RE = re.compile(r"^[a-z][a-z0-9+.\-]*://", re.IGNORECASE)

def _is_remote_url(path):
    """True for anything htslib will treat as a URL (s3://, gs://, http(s)://, ftp://)."""
    return bool(_REMOTE_URL_RE.match(str(path)))

def _resolve_input_path(path):
    """Absolutize local paths so workers can chdir; leave remote URLs untouched."""
    if path is None or _is_remote_url(path):
        return path
    return os.path.abspath(path)


def _read_pyproject_version():
    """Read the version from pyproject.toml adjacent to this source tree.

    Returns the version string, or None if the file cannot be read or parsed.
    """
    pkg_dir = os.path.dirname(__file__)
    pyproject = os.path.join(pkg_dir, os.pardir, os.pardir, "pyproject.toml")
    try:
        with open(pyproject) as fh:
            for line in fh:
                stripped = line.strip()
                if stripped.startswith("version"):
                    # version = "3.0.1"
                    _, _, val = stripped.partition("=")
                    return val.strip().strip('"').strip("'")
    except Exception:
        pass
    return None


def _resolve_build_code_revision():
    """Determine a self-labeling build code revision string.

    Resolution order:
    1. git describe (if running from a git-tracked file) -> "git:..."
    2. Baked revision from _build_revision.py (container builds) -> "baked:..."
    3. Non-editable install dist-info -> "dist:..."
    4. Editable install: pyproject.toml version -> "dist-editable:..."
    5. All fail -> None
    """
    pkg_dir = os.path.dirname(__file__)

    # Step 1: Try git — needs its own try/except so a missing git binary
    # doesn't unwind past steps 2-4.
    try:
        # Gate: the running file must be tracked in whatever repo git finds.
        gate = subprocess.run(
            ["git", "-C", pkg_dir, "ls-files", "--error-unmatch",
             os.path.basename(__file__)],
            capture_output=True, timeout=5, text=True,
        )
        if gate.returncode == 0:
            describe = subprocess.run(
                ["git", "-C", pkg_dir, "describe", "--tags", "--always", "--dirty"],
                capture_output=True, timeout=5, text=True,
            )
            if describe.returncode == 0 and describe.stdout.strip():
                revision = describe.stdout.strip()
                # Check for untracked files anywhere in the repo.
                untracked = subprocess.run(
                    ["git", "-C", pkg_dir, "ls-files", "--others",
                     "--exclude-standard", ":/"],
                    capture_output=True, timeout=5, text=True,
                )
                if untracked.returncode == 0 and untracked.stdout.strip():
                    revision += "-untracked"
                return "git:" + revision
    except Exception:
        pass

    # Step 2: Baked revision (written at docker image build time).
    try:
        from ._build_revision import REVISION
        if REVISION:
            return "baked:" + REVISION
    except ImportError:
        pass

    # Step 3 / Step 4: dist-info fallback.
    try:
        dist_version = importlib.metadata.version("fragments-h5")
        editable = False
        try:
            dist = importlib.metadata.distribution("fragments-h5")
            raw = dist.read_text("direct_url.json")
            if raw is not None:
                editable = json.loads(raw).get("dir_info", {}).get("editable", False)
        except Exception:
            pass
        if editable:
            # Editable dist-info goes stale on version bumps.  Prefer
            # the version from pyproject.toml in the source tree.
            source_version = _read_pyproject_version()
            return "dist-editable:" + (source_version or dist_version)
        return "dist:" + dist_version
    except Exception:
        pass

    # Step 5: All fail.
    return None


class FragmentsH5:
    """This data structure is designed for quickly finding all fragments that overlap an interval.

    The fragments are stored in two arrays: a sorted array of starts, and then the fragment lengths associated
    with each start. The stops can then be calculated as starts + frag_lens.

    BISECTION ALGORITHM DESCRIPTION:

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

    The above algorithm is algorithmically fast, but can be slow in practice because it requires that we access the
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

    ADDITIONAL PERFORMANCE IMPROVEMENTS:

    The above algorithm performs two index searches, but it actually appears to be faster to perform an to-memory
    copy of the index chosen regions and then do all of the region tuning in the numpy array. That's what we actually
    implement in "fetch" below.
    """

    def __enter__(self) -> "FragmentsH5":
        return self

    def __exit__(self, *args, **kwargs):
        self.close()

    def close(self):
        self._f.close()

    @property
    def name(self):
        """Return the underlying filename's file path"""
        return os.path.abspath(self._f.filename)

    @property
    def filename(self):
        return self.name

    def cache_pointers(self):
        # TODO: Implement cache_pointers with a more memory-efficient approach
        # or remove if no longer needed. Currently a no-op.
        return
        # load the index into memory
        self.index = {}
        for key in self._f["index"]:
            self.index[key] = self._f["index"][key][:]

        # cache all of the keys into python dictionaries. Accessing this info from the h5 is
        # actually pretty expensive, so we cache it all to speed up subsequent lookups
        self.data = {}
        for key in self._f["data"]:
            self.data[key] = {}
            for i_key in self._f["data"][key]:
                self.data[key][i_key] = self._f["data"][key][i_key]

    def __init__(
        self,
        fname,
        mode="r",
        cache_pointers=False,
    ):
        """Load a fragments h5.

        Args:
            fname (str)             : path to fragment h5 file.
            mode (str)              : mode to load the h5 file in. (defaults to 'r')
            cache_pointers (bool)   : Whether or not to load the index into memory. (defaults to False)
                This is a memory-intensive operation but doubles the fetch speed. This is usually worth
                it when you're analyzing a single fragment h5 and want to look across lots of regions,
                but can quickly lead to memory issue.

        Returns:
            FragmentsH5 instance

        """


        self._f_fname = fname
        self._f_mode = mode
        self._f = h5py.File(self._f_fname, self._f_mode)

        # set the metadata as attributes
        self.contig_lengths = eval(self._f.attrs["_contig_lengths_str"])
        self.index_block_size = self._f.attrs["index_block_size"]
        self.max_fragment_length = self._f.attrs["max_fragment_length"]
        self.source_format = self._f.attrs.get("_source_format", "BAM")
        _argv = self._f.attrs.get("_build_argv")
        self.build_argv = json.loads(_argv) if _argv is not None else None
        self.build_version = self._f.attrs.get("_build_version")
        self.build_code_revision = self._f.attrs.get("_build_code_revision")
        if "fragment_length_counts" in self._f:
            self.fragment_length_counts = self._f["fragment_length_counts"][:]

        self.index = self._f["index"]
        self.data = self._f["data"]

        if cache_pointers:
            self.cache_pointers()

    @property
    def n_fragments(self):
        return self.fragment_length_counts.sum()

    @property
    def n_frags(self):
        return self.n_fragments

    def __getstate__(self):
        state = self.__dict__.copy()
        del state['_f']
        del state['index']
        del state['data']
        return state

    def __setstate__(self, state):
        self.__dict__ = state
        self.__dict__['_f'] = h5py.File(state['_f_fname'], state['_f_mode'])
        self.__dict__['index'] = self.__dict__['_f']["index"]
        self.__dict__['data'] = self.__dict__['_f']["data"]

    # The four has_* answers below are pure functions of the file's structure, but
    # scanning for them is not free: on a 195-contig production file, one has_methyl
    # access cost 195 h5py group lookups plus 195 membership tests, and fetch_array
    # consults has_methyl and has_fragment_end_clipped on every call. So they are
    # cached_property rather than property: computed at most once per handle.
    #
    # Why this is safe to cache for the life of the handle: nothing adds or removes a
    # per-contig dataset while a FragmentsH5 is open. The only writers are the repair
    # tool and the builder's fragment-length-counts step, and both do their structural
    # work on a raw h5py handle, constructing a FragmentsH5 only afterwards; the one
    # dataset either of them mutates through an instance is the root-level
    # fragment_length_counts, which none of these properties look at.
    #
    # Pickling: cached_property stores into the instance __dict__, which __getstate__
    # copies wholesale (it drops only _f/index/data). So a computed answer rides
    # through the pickle, and that is what we want -- __setstate__ reopens the same
    # _f_fname, so the structure is identical and a forked worker inherits the answer
    # instead of rescanning. This matches contig_lengths and fragment_length_counts,
    # which are already snapshotted in __init__ and already survive the round trip.
    #
    # After close(): an answer already computed stays readable, because it describes
    # the file's structure rather than the liveness of the handle. An answer never
    # computed still raises on a dead handle, exactly as all four did before. That is
    # a strict relaxation -- nothing that used to succeed now fails.

    @cached_property
    def has_methyl(self):
        return any(
            "num_cpgs" in self.data[contig] for contig in self.data.keys()
        )

    @cached_property
    def has_strand(self):
        # A long time ago, Artur (@beyondtheproof) messed up and made fragment h5s for the "small frag" assay
        # with strand taking up two bits. The thought was that one bit would signify "+", the other "-", and if
        # neither were set, it would be a None strand. This was changed to a single bit, that was None if the data
        # didn't exist. Artur never remade the fragment h5s and probably never will. He will forever live in shame.
        return any(
            ("strand" in self.data[contig])
            and (len(self.data[contig]["strand"].shape) == 1)
            for contig in self.data.keys()
        )

    @cached_property
    def has_mapq(self):
        """True if any contig carries a `mapq` dataset (any(), like the other has_*).

        False for a 3.0.0+ build from input without MAPQ (TSV/BED < 8 columns, or
        read_mapq=False). Then fetch() yields mapq1 = mapq2 = None by default, and
        fetch_array(return_mapqs=True) raises ValueError.
        """
        # Before 3.0.0 the mapq dataset was written unconditionally, filled with
        # the 255 "unknown" sentinel even for input that carries no MAPQ at all
        # (TSV/BED with fewer than 8 columns). Such a file reports True here, so
        # this answers "is the dataset present", not "are the values real".
        return any(
            "mapq" in self.data[contig] for contig in self.data.keys()
        )

    @cached_property
    def has_gc(self):
        return any(
            "gc" in self.data[contig] for contig in self.data.keys()
        )

    @cached_property
    def has_fragment_end_clipped(self):
        return any(
            "fragment_end_clipped" in self.data[contig]
            for contig in self.data.keys()
        )

    def fetch_array(
        self,
        contig,
        region_start=None,
        region_stop=None,
        max_frag_len=None,
        return_mapqs=False,
        return_gc=False,
        return_strand=False,
        return_methyl=None,
        return_fragment_end_clipped=None,
        filter_to_midpoint_frags=False,
    ):
        """Fetch all fragments that overlap contig:[region_start, region_stop)

        Args:
            contig (str): contig or chromosome to fetch fragments from
            region_start (int, optional) : start of region to fetch fragments from (defaults to whole contig)
            region_stop (int, optional): stop of region to fetch fragments from (defaults to whole contig)
            max_frag_len (int, optional): max length of fragments to fetch (defaults to no filtering)
            return_mapqs (bool, optional): return fragments' mapq scores (defaults to False). Raises
                                           ValueError if the file has no mapq dataset (see has_mapq)
                                           and the region contains fragments; an empty region or a
                                           contig absent from the file returns an empty array instead.
                                           return_gc behaves the same way.
            return_gc (bool, optional): return fragments' gc content (defaults to False)
            return_strand (bool, optional): return fragments' strand (defaults to False)
            return_methyl (bool, optional): return fragments' cpg and converted cpg counts (defaults to False)
            return_fragment_end_clipped (bool, optional): return fragment_end_clipped flag, 0=False 1=True 255=unknown (defaults to False)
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
                num_cpgs      -> numpy.uint8 array containing number of cpgs in the fragment
                num_meth_cpgs -> numpy.uint8 array containing number of unconverted cpgs in the fragmnet

                (only set if return_fragment_end_clipped is set to True)
                fragment_end_clipped -> numpy.uint8 array, 0=False 1=True 255=unknown
            }

        See the class docstring for details about the datastructure and search algorithm.
        """
        if region_start is None:
            region_start = 0

        if region_stop is None:
            region_stop = self.contig_lengths[contig]

        if return_methyl is None:
            return_methyl = self.has_methyl

        if return_fragment_end_clipped is None:
            return_fragment_end_clipped = self.has_fragment_end_clipped

        if region_start >= self.contig_lengths[contig]:
            raise ValueError("Can not query for a region that begins beyond the contig end.")

        def empty():
            rv = [numpy.empty(0, "int32"), numpy.empty(0, "int32"), {}]
            if return_mapqs:
                rv[2]["mapq"] = numpy.empty((0, 2), "int32")
            if return_gc:
                rv[2]["gc"] = numpy.empty(0, "float32")
            if return_strand:
                # "+" denotes positive strand
                # "-" denotes negative strand
                rv[2]["strand"] = numpy.empty(0, "|S1")
            if return_methyl:
                rv[2]["num_cpgs"] = numpy.empty(0, "uint8")
                rv[2]["num_converted_cpgs"] = numpy.empty(0, "uint8")
                rv[2]["num_cytosines"] = numpy.empty(0, "uint8")
                rv[2]["num_converted_cytosines"] = numpy.empty(0, "uint8")
            if return_fragment_end_clipped:
                rv[2]["fragment_end_clipped"] = numpy.empty(0, "uint8")
            return rv

        if max_frag_len is None:
            max_frag_len = self.max_fragment_length

        if contig not in self.data:
            return empty()

        # find the lower bound position that needs to be included, accounting for the
        # maximum fragment length. The -1 accounts for the fact that the fragments
        # positions are [closed, open)
        lower_bound_inclusive = max(0, region_start - max_frag_len - 1)

        # find the upper bound position that needs to be included. The -1 accounts
        # for the fact that the region bounds are [closed, open)
        upper_bound_inclusive = max(0, region_stop - 1)

        if contig in self.index:
            # find a lower bound for the index of the fragment, using the index
            fragment_lower_bound_index = self.index[contig][
                lower_bound_inclusive // self.index_block_size
            ]
            # find a upper bound for the index of the fragment, using the index
            fragment_upper_bound_index = self.index[contig][
                upper_bound_inclusive // self.index_block_size + 1
            ]

            # if there are no matching fragments
            if fragment_upper_bound_index == fragment_lower_bound_index:
                return empty()

            # find the subset of the array that is known from the index to contain all of the fragments
            sub_array = numpy.empty(
                fragment_upper_bound_index - fragment_lower_bound_index, dtype="int32"
            )

            # read the subset of starts that meet the filter criteria into subarray
            self.data[contig]["starts"].read_direct(
                sub_array,
                source_sel=numpy.s_[fragment_lower_bound_index:fragment_upper_bound_index],
            )
        else:
            # if this contig isn't indexed for some reason then read the entire starts array
            fragment_lower_bound_index = 0
            fragment_upper_bound_index = len(self.data[contig]["starts"])
            sub_array = self.data[contig]["starts"][:]


        start_index = numpy.searchsorted(sub_array, lower_bound_inclusive, side="left")
        stop_index = numpy.searchsorted(sub_array, upper_bound_inclusive, side="right")

        # if there are no matching fragments
        if stop_index == start_index:
            return empty()

        # find all potentially overlapping fragments
        # because we searched over the max_fragment_length, it's likely that we
        # included fragments that don't actually overlap.
        indices_slice = numpy.s_[
            fragment_lower_bound_index
            + start_index : fragment_lower_bound_index
            + stop_index
        ]
        slice_len = stop_index - start_index
        # special case the starts array so that we don't need to do another fetch
        starts = sub_array[start_index:stop_index]

        # use numpy empty and read_direct b/c it's about 10% faster
        lengths = numpy.empty(slice_len, dtype="uint16")
        self.data[contig]["lengths"].read_direct(lengths, source_sel=indices_slice)

        # # there may be fragments that don't overlap in this group b/c we searched on start - max_fragment_length.
        # # filter these out. Note that a fragment doesn't overlap if the fragment stop is <= the region start
        # # or the fragment start is >= than the region stop (b/c regions are (closed, open). This implies that a region
        # # overlaps if (fragment_start < region_stop and fragment_stop > region_start)
        # first build the stops array, whihc we need for the mask
        stops = starts + lengths
        mask = (
            (starts < region_stop) & (stops > region_start) & (lengths <= max_frag_len)
        )

        if filter_to_midpoint_frags:
            lengths = stops - starts
            midpoints = starts - region_start + lengths // 2
            mask &= (midpoints >= 0) & (midpoints < region_stop - region_start)

        starts = starts[mask]
        stops = stops[mask]

        supp_data = {}

        if return_mapqs:
            if "mapq" not in self.data[contig]:
                raise ValueError("The referenced h5 file does not contain mapq info.")
            supp_data["mapq"] = numpy.empty((slice_len, 2))
            self.data[contig]["mapq"].read_direct(
                supp_data["mapq"], source_sel=indices_slice
            )
            # filter out non-overlapping fragments, and cast to an int32
            supp_data["mapq"] = supp_data["mapq"][mask].astype("int32")
            # set the empty mapqs to -1
            supp_data["mapq"][supp_data["mapq"] == 255] = -1

        if return_gc:
            if "gc" not in self.data[contig]:
                raise ValueError("The referenced h5 file does not contain gc info.")
            _tmp_gc = numpy.empty(slice_len, dtype="uint8")
            self.data[contig]["gc"].read_direct(_tmp_gc, indices_slice)
            _tmp_gc = _tmp_gc[mask]
            # find all of the 'None' gc's. We need to do this before the float
            # case to avoid any rounding errors
            gc_none_mask = _tmp_gc == 255
            # cast to a float, and re-scale
            _tmp_gc = _tmp_gc.astype("float32", copy=False) / 254.0
            # set all of the "None's" to NaN
            _tmp_gc[gc_none_mask] = numpy.nan
            supp_data["gc"] = _tmp_gc

        if return_strand:
            if "strand" not in self.data[contig]:
                raise ValueError("The referenced h5 file does not contain strand info.")
            supp_data["strand"] = numpy.empty(slice_len, dtype="|S1")
            self.data[contig]["strand"].read_direct(
                supp_data["strand"], source_sel=indices_slice
            )
            supp_data["strand"] = supp_data["strand"][mask]

        if return_methyl:
            for key in methyl_keys:
                if key not in self.data[contig]:
                    raise ValueError(
                        f"The referenced h5 file does not contain methylation info. Hint: missing {key}"
                    )

                supp_data[key] = numpy.empty(slice_len, dtype="uint8")
                self.data[contig][key].read_direct(
                    supp_data[key], source_sel=indices_slice
                )
                supp_data[key] = supp_data[key][mask]

        if return_fragment_end_clipped:
            if "fragment_end_clipped" not in self.data[contig]:
                raise ValueError(
                    "The referenced h5 file does not contain fragment_end_clipped info."
                )
            supp_data["fragment_end_clipped"] = numpy.empty(slice_len, dtype="uint8")
            self.data[contig]["fragment_end_clipped"].read_direct(
                supp_data["fragment_end_clipped"], source_sel=indices_slice
            )
            supp_data["fragment_end_clipped"] = supp_data["fragment_end_clipped"][mask]

        return starts, stops, supp_data

    def fetch(
        self,
        contig=None,
        start=None,
        stop=None,
        max_frag_len=None,
        return_mapqs=None,
        return_gc=False,
        return_strand=True,
        return_methyl=None,
        return_fragment_end_clipped=None,
    ):
        """Iterate over all fragments that overlap contig:start-stop.

        If contig is None, then iterate over all contigs. If start or stop are None then
        iterate from chrom start and/or chrom end.

        Note: max_frag_len is set to 65000 by default. Decreasing that value can lead to
        a significant performance improvement.

        return_mapqs defaults to None, which means follow has_mapq: a file without a mapq
        dataset yields mapq1 = mapq2 = None. An explicit True on such a file raises
        ValueError.

        .. warning:: this is MUCH slower than using .fetch_array()
        """
        if return_mapqs is None:
            return_mapqs = self.has_mapq
        if contig is None:
            assert start is None and stop is None
            contigs = list(self.contig_lengths.keys())
        else:
            contigs = [contig]
        del contig  # make sure that we don't re-use this

        def _negative_1_to_none(x):
            # used for cleaning up mapq scores
            # we store "None" as -1 b/c ints don't support Nones
            if x == -1:
                return None
            return x

        def _nan_to_none(x):
            # used for cleaning up GC scores
            # we store "None" as NaN b/c floats don't support Nones
            if x is None or numpy.isnan(x):
                return None
            return x

        def _optional_binary_to_strand(x):
            if x == b"-":
                return x
            if x == b"+":
                return x
            if x is True:
                return b"-"
            elif x is False:
                return b"+"
            elif x is None:
                return None
            else:
                raise ValueError(f"Unrecognized stand value '{x}'")

        for contig in contigs:
            contig_stop = self.contig_lengths[contig] if stop is None else stop
            contig_start = 0 if start is None else start

            frag_starts, frag_stops, supp_data = self.fetch_array(
                contig,
                contig_start,
                contig_stop,
                max_frag_len=max_frag_len,
                return_mapqs=return_mapqs,
                return_gc=return_gc,
                return_strand=return_strand,
                return_methyl=return_methyl,
                return_fragment_end_clipped=return_fragment_end_clipped,
            )

            for frag_start, frag_stop, mapq, gc, strand, num_cpgs, num_meth_cpgs, fec in zip(
                frag_starts,
                frag_stops,
                supp_data.get("mapq", [(-1, -1)] * len(frag_starts)),
                supp_data.get("gc", [None] * len(frag_starts)),
                supp_data.get("strand", [None] * len(frag_starts)),
                supp_data.get("num_cpgs", [None] * len(frag_starts)),
                supp_data.get("num_meth_cpgs", [None] * len(frag_starts)),
                supp_data.get(
                    "fragment_end_clipped",
                    numpy.full(len(frag_starts), 255, dtype="uint8"),
                ),
            ):
                yield Fragment(
                    chrom=contig,
                    start=frag_start,
                    stop=frag_stop,
                    mapq1=_negative_1_to_none(mapq[0]),
                    mapq2=_negative_1_to_none(mapq[1]),
                    gc=_nan_to_none(gc),
                    strand=_optional_binary_to_strand(strand),
                    fragment_end_clipped=None if fec == 255 else bool(fec),
                    #num_cpgs=num_cpgs,
                    #num_meth_cpgs=num_meth_cpgs,
                )

    def fetch_counts(self, *args, **kwargs):
        """
        Returns the total number of fragments that overlap contig:[region_start, region_stop)
        :param args: Same input as fetch_array
        :param kwargs: Same input as fetch_array
        :return: The number of counts in a region
        """
        # FIXME: This returns the number of fragments that overlap the region, but not necessarily
        #  have a midpoint in the region. Some fragments may be considered outside the region.
        starts, _, _ = self.fetch_array(*args, **kwargs)
        return len(starts)

    def _add_fragment_length_counts(self):
        """Calculate the fragment length distribution and save it in the h5 file.

        """
        logger.info("Adding fragment length counts")
        fragment_lengths = numpy.zeros(self.max_fragment_length + 1)
        for contig in self._f["data"]:
            fls, counts = numpy.unique(
                self._f["data"][contig]["lengths"], return_counts=True
            )
            for fl, count in zip(fls, counts):
                fragment_lengths[fl] += count
        self._f["fragment_length_counts"] = fragment_lengths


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


def build_sub_fragments_h5(args):
    """Collect, assemble, and compress fragment data for a genomic chunk.

    Each chunk is a region [chunk_start, chunk_stop) within a contig. Fragments
    are assigned to the chunk containing their start position. When chunk_start=0
    and chunk_stop=contig_length, this processes the entire contig (same as before).

    Runs inside a temporary working directory so S3/remote BAM index/cache files
    do not overlap when multiple workers run (each task gets its own CWD; cleanup on exit).

    TODO: Pass methylation data into Fragment in fetch() or remove dead code (lines 650-673).
    """
    input_fname = args.input_fname
    bam_contig = args.bam_contig
    output_contig = args.output_contig
    chunk_start = args.chunk_start
    chunk_stop = args.chunk_stop
    contig_length = args.contig_length
    fasta_filename = args.fasta_filename
    single_end = args.single_end
    se_max_fragment_length = args.se_max_fragment_length
    read_gc = args.read_gc
    read_strand = args.read_strand
    read_methyl = args.read_methyl
    read_mapq = args.read_mapq
    set_mapq_255_to_none = args.set_mapq_255_to_none
    include_duplicates = args.include_duplicates
    store_fragment_end_clipped = args.store_fragment_end_clipped
    tmp_dir_name = args.tmp_dir_name
    min_mapq = args.min_mapq

    if is_fragment_file(input_fname):
        input_to_fragments = tsv_to_fragments
    elif single_end:
        input_to_fragments = single_end_bam_to_fragments
    else:
        input_to_fragments = bam_to_fragments

    with _temporary_working_directory():
        # For GC calculation, fetch FASTA region with buffer for fragments near chunk_stop
        fasta_file = pysam.FastaFile(fasta_filename) if fasta_filename is not None else None

        # initialize all of the storage arrays
        # we do this in numpy arrays that we copy into the h5 for performance reasons
        starts_arr = numpy.zeros(0, dtype="int32")
        lengths_arr = numpy.zeros(0, dtype="uint16")
        mapq_arr = numpy.zeros((0, 2), dtype="uint8")
        gc_arr = numpy.zeros(0, dtype="uint8")
        strand_arr = numpy.zeros(0, dtype="|S1")

        # We record the number of CpGs not in the whole fragment, but the overlap of the pair of sequenced reads
        # Each read has a maximum length of 150, for a total of 300. CpGs take 2 bp, so max number is 150 < 256
        methyl_arrays = {key: numpy.zeros(0, dtype="uint8") for key in methyl_keys}

        fragment_end_clipped_arr = numpy.zeros(0, dtype="uint8") if store_fragment_end_clipped else None

        # Compute the FASTA region needed for GC calculation:
        # fragments starting near chunk_stop can extend up to MAX_FRAG_LENGTH beyond it
        fasta_region_start = chunk_start
        fasta_region_stop = min(chunk_stop + MAX_FRAG_LENGTH, contig_length)

        # if there aren't any fragments then ff is never set. This fixes that edge case.
        ff = 0
        # Use bam_contig for reading from BAM; output_contig for FASTA lookup (when names differ)
        fasta_chrom = output_contig if output_contig != bam_contig else None
        _min_mapq = min_mapq if min_mapq is not None else DEFAULT_MIN_MAPQ
        _se_kwargs = {"se_max_fragment_length": se_max_fragment_length} if single_end else {}
        for fragment in input_to_fragments(
            input_fname, chrom=bam_contig, start=chunk_start, stop=chunk_stop,
            max_tlen=MAX_FRAG_LENGTH, fasta_file=fasta_file, include_duplicates=include_duplicates,
            fasta_region_start=fasta_region_start, fasta_region_stop=fasta_region_stop,
            fasta_chrom=fasta_chrom, min_mapq=_min_mapq, **_se_kwargs,
        ):
            # Only include fragments whose start position falls within this chunk
            if fragment.start < chunk_start or fragment.start >= chunk_stop:
                continue
            # In SE mode, filter out fragments longer than the max
            if single_end and se_max_fragment_length is not None and (fragment.stop - fragment.start) > se_max_fragment_length:
                continue
            # if we have filled this chunk then resize the array
            if ff % CHUNK_SIZE == 0:
                starts_arr.resize(starts_arr.shape[0] + CHUNK_SIZE)
                lengths_arr.resize(lengths_arr.shape[0] + CHUNK_SIZE)
                if read_mapq:
                    mapq_arr.resize((mapq_arr.shape[0] + CHUNK_SIZE, 2))
                if read_gc:
                    gc_arr.resize(gc_arr.shape[0] + CHUNK_SIZE)
                if read_strand:
                    strand_arr.resize(strand_arr.shape[0] + CHUNK_SIZE)
                if read_methyl:
                    for key in list(methyl_arrays.keys()):
                        methyl_arrays[key] = numpy.resize(methyl_arrays[key], methyl_arrays[key].shape[0] + CHUNK_SIZE)
                if store_fragment_end_clipped:
                    fragment_end_clipped_arr.resize(fragment_end_clipped_arr.shape[0] + CHUNK_SIZE)

            # set all of the data
            starts_arr[ff] = fragment.start
            lengths_arr[ff] = fragment.length

            # TODO: Explore if mutating Fragment objects (which use __slots__ and are dataclasses)
            # violates the immutability design pattern and should be refactored.
            if read_mapq:
                if fragment.mapq1 == 255:
                    if set_mapq_255_to_none:
                        fragment.mapq1 = None
                    else:
                        assert False, (
                            f"{fragment} has MAPQ1 of 255. Make sure this is as intended, "
                            f"and retry with set_mapq_255_to_none=True"
                        )
                if fragment.mapq2 == 255:
                    if set_mapq_255_to_none:
                        fragment.mapq2 = None
                    else:
                        assert False, (
                            f"{fragment} has MAPQ2 of 255. Make sure this is as intended,"
                            f" and retry with set_mapq_255_to_none=True"
                        )

                mapq_arr[ff, 0] = 255 if fragment.mapq1 is None else fragment.mapq1
                mapq_arr[ff, 1] = 255 if fragment.mapq2 is None else fragment.mapq2

            if read_gc:
                if not ((fragment.gc is None or numpy.isnan(fragment.gc)) or 0 <= fragment.gc <= 1):
                    raise ValueError(f"{fragment.gc} is invalid for {fragment}")
                gc_arr[ff] = (
                    255 if (fragment.gc is None or numpy.isnan(fragment.gc)) else int(round(fragment.gc * 254))
                )

            if read_strand:
                strand_arr[ff] = fragment.strand

            if read_methyl:
                methyl_arrays['num_cpgs'][ff] = (
                    fragment.methyl_counts.unconverted_cpgs + fragment.methyl_counts.converted_cpgs
                )
                methyl_arrays['num_converted_cpgs'][ff] = fragment.methyl_counts.converted_cpgs
                methyl_arrays['num_cytosines'][ff] = (
                    fragment.methyl_counts.unconverted_cytosines + fragment.methyl_counts.converted_cytosines
                )
                methyl_arrays['num_converted_cytosines'][ff] = fragment.methyl_counts.converted_cytosines

            if store_fragment_end_clipped:
                if fragment.fragment_end_clipped is None:
                    fragment_end_clipped_arr[ff] = 255
                else:
                    fragment_end_clipped_arr[ff] = 1 if fragment.fragment_end_clipped else 0

            # Increment number of fragments once the fragment is processed
            ff += 1

        if fasta_file is not None:
            fasta_file.close()

        # if there are no fragments then there's nothing left to do
        if ff == 0:
            return output_contig, chunk_start, chunk_stop, None

        # write the data into the h5 file (tmp_dir_name is absolute path from main process)
        ofname = os.path.join(tmp_dir_name, f"tmp.fragment_h5.{output_contig}.{chunk_start}.h5")
        f = h5py.File(ofname, "x")

        # create the h5 storing all of this data
        def mk_dataset(key, data, dtype):
            f.create_dataset(
                key, data=data[:ff], dtype=dtype,
                compression="gzip", compression_opts=4, chunks=True
            )

        mk_dataset(f"data/{output_contig}/starts", data=starts_arr, dtype="int32")
        assert MAX_FRAG_LENGTH <= 2 ** 16 - 1

        mk_dataset(f"data/{output_contig}/lengths", lengths_arr, "uint16")
        if read_mapq:
            mk_dataset(f"data/{output_contig}/mapq", mapq_arr, "uint8")
        if read_gc:
            mk_dataset(f"data/{output_contig}/gc", gc_arr, "uint8")
        if read_strand:
            mk_dataset(f"data/{output_contig}/strand", strand_arr, "|S1")
        if read_methyl:
            for key, val in methyl_arrays.items():
                mk_dataset(f"data/{output_contig}/{key}", val, "uint8")
        if store_fragment_end_clipped:
            mk_dataset(f"data/{output_contig}/fragment_end_clipped", fragment_end_clipped_arr, "uint8")

        f.close()

        return output_contig, chunk_start, chunk_stop, ofname


@contextmanager
def _temporary_working_directory(prefix="fragments_h5_worker_"):
    """Context manager: run in a temporary directory, then restore CWD and remove it.
    Used so each worker task (e.g. S3 BAM reads) has its own CWD for index/cache files.
    Uses tempfile.TemporaryDirectory for creation and cleanup; we only add chdir/restore.
    """
    prev = os.getcwd()
    with tempfile.TemporaryDirectory(prefix=prefix) as tmpdir:
        os.chdir(tmpdir)
        try:
            yield tmpdir
        finally:
            os.chdir(prev)


def _pool_worker_init():
    """Initialize worker processes to ignore SIGINT.
    
    This allows the main process to handle Ctrl+C (SIGINT) gracefully,
    rather than having workers raise KeyboardInterrupt independently.
    """
    signal.signal(signal.SIGINT, signal.SIG_IGN)


def build_fragments_h5(
    input_fname,
    ofname,
    fasta_filename=None,
    allowed_contigs=None,
    set_mapq_255_to_none=False,
    # file containing information about the cell barcodes
    read_strand=True,
    read_methyl=False,
    # treat the bam as single ended reads
    single_end=False,
    se_max_fragment_length=None,
    num_processes=None,
    include_duplicates=False,
    store_fragment_end_clipped=True,
    skip_chunking=False,
    contig_name_map=None,
    min_mapq=None,
    *,
    read_mapq=True,
    build_argv=None,
):
    """Write a fragments h5 from the fragments in input_fname to ofname'
    input_fname can be either a bam file or a fragments tsv / bed

    set_mapq_255_to_none:
    By the SAM spec mapq 255 is to be reserved for unknown MAPQs, but not all of
    aligners follow this so we raise an error by default when we encounter a MAPQ of
    255. This setting overrides that.

    read_mapq:
    Write the per-fragment `mapq` dataset (default True). Since 3.0.0 it is forced
    to False for TSV/BED input with fewer than 8 columns, which carries no MAPQ;
    such a file has no `mapq` dataset and reports has_mapq == False. Passing False
    for BAM or 8-column input drops the dataset on purpose. Keyword-only: it is
    new in 3.0.0, and a positional slot before single_end would silently rebind
    a caller's 8th positional argument.

    Note on multiprocessing:
        This function uses multiprocessing.Pool to parallelize fragment extraction.
        To avoid fork-safety issues with HDF5 and pysam, the output HDF5 file is 
        opened AFTER all worker processes complete. Each worker writes to a separate
        temp file, which is then merged into the final output.
        
        When running inside Nextflow or other workflow managers, consider setting
        num_processes=1 to avoid resource conflicts, or ensure the CPU allocation
        matches the num_processes setting.
    """

    if single_end and read_methyl:
        raise NotImplementedError("Methylation tag parsing is not currently implemented for single ended reads")

    if fasta_filename is not None:
        fasta_filename = _resolve_input_path(fasta_filename)
        read_gc = True
    else:
        read_gc = False

    input_fname = _resolve_input_path(input_fname)

    # save metadata about the bam into the h5.
    # In particular, find the contigs and lengths, and save them into the h5.
    # h5s dont support dictionaries natively, so
    # we save the dictionary as a string and then use python's eval to load it.
    is_tsv_input = is_fragment_file(input_fname)

    if is_tsv_input:
        if fasta_filename is None:
            raise ValueError("--fasta is required for TSV/BED input (needed for contig lengths and GC computation)")
        if read_methyl:
            raise ValueError("--read-methyl is not supported for TSV/BED input (methylation data unavailable)")
        if single_end:
            logger.warning("--single-end flag is meaningless for TSV/BED input; ignoring")
            single_end = False
        # Checked independently of single_end: a caller passing only
        # se_max_fragment_length must still be told it is being ignored.
        if se_max_fragment_length is not None:
            logger.warning("--se-max-fragment-length is meaningless for TSV/BED input; ignoring")
            se_max_fragment_length = None
        if min_mapq is not None:
            logger.warning("--min-mapq flag is meaningless for TSV/BED input (filtering is a BAM-only operation); ignoring")
            min_mapq = None
        if include_duplicates:
            logger.warning("--include-duplicates flag is meaningless for TSV/BED input (no duplicate marking); ignoring")
        if store_fragment_end_clipped:
            logger.warning("fragment_end_clipped is unavailable in TSV/BED input; forcing store_fragment_end_clipped=False")
            store_fragment_end_clipped = False

        logger.info("Extracting contig names from tabix index")
        tsv_contigs, num_columns = scan_tsv_contigs(input_fname)

        if num_columns == 7:
            raise ValueError(
                "7-column TSV/BED files are not supported. "
                "MAPQ requires exactly two columns (mapq1, mapq2) after BED6. "
                "Use 3-6 columns for no MAPQ, or 8 columns to include both mapq1 and mapq2."
            )

        if num_columns < 6 and read_strand:
            logger.warning(
                f"TSV/BED file has {num_columns} columns (strand requires 6 columns); forcing read_strand=False"
            )
            read_strand = False

        if num_columns >= 8:
            if read_mapq:
                logger.info(f"TSV/BED file has {num_columns} columns; parsing MAPQ from columns 7-8")
            else:
                logger.info(
                    f"TSV/BED file has {num_columns} columns, but read_mapq=False; "
                    "not storing MAPQ"
                )
        else:
            # The input carries no MAPQ at all: tsv_to_fragments records mapq1=None
            # for every fragment. Before 3.0.0 that was still written out as a full
            # dataset of the 255 "unknown" sentinel, which made it impossible for a
            # reader to tell "no MAPQ" from "MAPQ present".
            if read_mapq:
                logger.warning(
                    f"TSV/BED file has {num_columns} columns (MAPQ requires 8); "
                    "forcing read_mapq=False"
                )
                read_mapq = False
            if set_mapq_255_to_none:
                logger.warning("--set-mapq-255-to-none flag is meaningless for TSV/BED input without MAPQ columns; ignoring")
                set_mapq_255_to_none = False

        bam_header_str = ""
        with pysam.FastaFile(fasta_filename) as fasta_fp:
            fasta_contig_lengths = dict(zip(fasta_fp.references, fasta_fp.lengths))

        if allowed_contigs is None:
            allowed_contigs = tsv_contigs

        missing_contigs = [c for c in allowed_contigs if c not in fasta_contig_lengths]
        if missing_contigs:
            raise ValueError(
                f"Contigs from TSV not found in FASTA: {missing_contigs[:5]}"
                + ("..." if len(missing_contigs) > 5 else "")
            )

        contig_lengths = {c: fasta_contig_lengths[c] for c in allowed_contigs}
        contig_lengths_str = str(contig_lengths)

    else:
        logger.info("Extracting contig lengths from bam")
        with pysam.AlignmentFile(input_fname) as bam_fp:
            bam_header_str = str(bam_fp.header)
            all_contig_lengths = dict(zip(bam_fp.references, bam_fp.lengths))
            if allowed_contigs is None:
                allowed_contigs = bam_fp.references
            contig_lengths_str = str({c: all_contig_lengths[c] for c in allowed_contigs})
            # For single-end input, each mapped alignment is a fragment, so a lone
            # mapped read is a real fragment and must be kept.
            # For paired-end input, a fragment requires two alignments (the read pair);
            # a contig with exactly one mapped read cannot have its mate on the same
            # contig (mapped would then be >= 2), so that lone alignment can never
            # form a fragment and the contig is safely skippable.
            num_mapped_fragments = {
                x.contig: (x.mapped if single_end else x.mapped // 2)
                for x in bam_fp.get_index_statistics()
                if allowed_contigs is None or x.contig in allowed_contigs
            }

        contig_lengths = eval(contig_lengths_str)

    # Build bam_contig -> output_contig mapping
    # contig_name_map maps BAM names to output names; unmapped contigs keep their BAM name
    if contig_name_map is None:
        contig_name_map = {}
    _map_name = lambda c: contig_name_map.get(c, c)

    # Rebuild contig_lengths with output names for the H5
    contig_lengths_output = {_map_name(c): length for c, length in contig_lengths.items()}
    contig_lengths_str = str(contig_lengths_output)
    if contig_name_map:
        logger.info(f"Contig name mapping applied: {len(contig_name_map)} entries "
                     f"(e.g. {list(contig_name_map.items())[:3]})")

    logger.debug(f"Processing contigs: '{contig_lengths_output.keys()}'")

    logger.info("Loading fragments for insertion into h5")

    # Collect results from workers BEFORE opening the output HDF5 file.
    # This avoids fork-safety issues with HDF5 (forking with open HDF5 files
    # can cause deadlocks or data corruption).
    completed_results = []

    with tempfile.TemporaryDirectory() as tmp_dir:
        args = []

        skipped_contigs = []
        for bam_contig in contig_lengths.keys():
            # skip contigs with zero mapped fragments (BAM only; TSV tabix only lists contigs with data)
            if not is_tsv_input and num_mapped_fragments[bam_contig] == 0:
                skipped_contigs.append(bam_contig)
                continue

            output_contig = _map_name(bam_contig)
            contig_len = contig_lengths[bam_contig]

            # Split contig into fixed-size genomic chunks for balanced parallelization.
            # Small contigs (< GENOMIC_CHUNK_SIZE) remain as a single chunk.
            # When skip_chunking is True, process each contig as a whole.
            chunk_size = contig_len if skip_chunking else GENOMIC_CHUNK_SIZE
            for chunk_start in range(0, contig_len, chunk_size):
                chunk_stop = min(chunk_start + chunk_size, contig_len)
                args.append(SubBuildArgs(
                    input_fname=input_fname,
                    bam_contig=bam_contig,
                    output_contig=output_contig,
                    chunk_start=chunk_start,
                    chunk_stop=chunk_stop,
                    contig_length=contig_len,
                    fasta_filename=fasta_filename,
                    single_end=single_end,
                    se_max_fragment_length=se_max_fragment_length,
                    read_gc=read_gc,
                    read_strand=read_strand,
                    read_methyl=read_methyl,
                    read_mapq=read_mapq,
                    set_mapq_255_to_none=set_mapq_255_to_none,
                    include_duplicates=include_duplicates,
                    store_fragment_end_clipped=store_fragment_end_clipped,
                    tmp_dir_name=tmp_dir,
                    min_mapq=min_mapq,
                ))

        if skipped_contigs:
            examples = ", ".join(skipped_contigs[:3])
            suffix = ", ..." if len(skipped_contigs) > 3 else ""
            logger.info(
                f"skipping {len(skipped_contigs)} contigs with zero mapped "
                f"fragments (e.g. {examples}{suffix})"
            )

        # Total genomic bases to process, for progress tracking
        total_bases = sum(a.chunk_stop - a.chunk_start for a in args)

        if num_processes is not None and num_processes != 1:
            # Use 'fork' for fast startup with minimal overhead.
            # Fork is safe here because:
            # - Output HDF5 file is opened AFTER all workers complete
            # - Workers open their own independent BAM/FASTA file handles
            # - No shared locks or file handles exist at fork time
            # - Each worker writes to isolated temp files
            # Previous 'forkserver' implementation caused race conditions and hangs
            # when workers completed before server initialization (common with small BAMs).
            logger.info(f"Using multiprocessing with {num_processes} workers (fork context)")
            ctx = multiprocessing.get_context('fork')

            try:
                with ctx.Pool(
                    processes=num_processes,
                    initializer=_pool_worker_init,
                ) as pool:
                    results_iter = pool.imap_unordered(build_sub_fragments_h5, args)

                    with tqdm(total=total_bases, unit="bp", desc="Extracting fragments") as pbar:
                        for result in results_iter:
                            contig, chunk_start, chunk_stop, sub_h5_path = result
                            pbar.update(chunk_stop - chunk_start)
                            if sub_h5_path is not None:
                                completed_results.append((contig, chunk_start, sub_h5_path))

            except KeyboardInterrupt:
                logger.warning("Received interrupt signal, terminating workers...")
                raise
        else:
            # Single-process path: call worker function directly to avoid
            # any potential hangs from the multiprocessing machinery.
            logger.info("Using single-process path")
            with tqdm(total=total_bases, unit="bp", desc="Extracting fragments") as pbar:
                for arg in args:
                    contig, chunk_start, chunk_stop, sub_h5_path = build_sub_fragments_h5(arg)
                    pbar.update(chunk_stop - chunk_start)
                    if sub_h5_path is not None:
                        completed_results.append((contig, chunk_start, sub_h5_path))

        # Check that we actually found some fragments
        if len(completed_results) == 0:
            raise ValueError(
                f"No fragments were extracted from '{input_fname}'. "
                f"This may indicate: (1) the input file is empty, (2) all reads were filtered out, "
                f"or (3) contig names don't match between --contigs and the input file. "
                f"Contigs processed: {list(contig_lengths.keys())[:5]}{'...' if len(contig_lengths) > 5 else ''}"
            )

        # Now that all workers are done, open the output HDF5 file and merge results
        logger.info("Merging fragment data into output file")
        f = h5py.File(ofname, "x")

        try:
            # create groups to store the fragments and index
            f.create_group('data')
            f.create_group('index')

            # Add the attributes
            f.attrs["index_block_size"] = INDEX_BLOCK_SIZE
            f.attrs["max_fragment_length"] = MAX_FRAG_LENGTH
            f.attrs["_bam_header"] = bam_header_str
            f.attrs["_source_format"] = "TSV" if is_tsv_input else "BAM"
            f.attrs["_contig_lengths_str"] = contig_lengths_str
            if build_argv is not None:
                f.attrs["_build_argv"] = json.dumps(build_argv)
            _code_rev = _resolve_build_code_revision()
            if _code_rev is not None:
                f.attrs["_build_code_revision"] = _code_rev

            # Group chunk results by contig, sorted by chunk_start
            chunks_by_contig = defaultdict(list)
            for contig, chunk_start, sub_h5_path in completed_results:
                chunks_by_contig[contig].append((chunk_start, sub_h5_path))
            for contig in chunks_by_contig:
                chunks_by_contig[contig].sort(key=lambda x: x[0])

            # Merge chunks: concatenate arrays from all chunks per contig
            for contig, chunks in chunks_by_contig.items():
                if len(chunks) == 1:
                    # Single chunk — use fast h5py copy (same as old per-contig path)
                    _, sub_h5_path = chunks[0]
                    with h5py.File(sub_h5_path, "r") as sub_h5:
                        f.copy(sub_h5['data'][contig], f['data'])
                else:
                    # Multiple chunks — concatenate arrays in chunk order
                    contig_grp = f.create_group(f'data/{contig}')
                    # Read the first chunk to discover which datasets exist
                    with h5py.File(chunks[0][1], "r") as first_h5:
                        dataset_names = list(first_h5[f'data/{contig}'].keys())

                    for ds_name in dataset_names:
                        # Concatenate this dataset across all chunks
                        arrays = []
                        for _, sub_h5_path in chunks:
                            with h5py.File(sub_h5_path, "r") as sub_h5:
                                arrays.append(sub_h5[f'data/{contig}/{ds_name}'][:])
                        merged = numpy.concatenate(arrays)
                        contig_grp.create_dataset(
                            ds_name, data=merged, dtype=merged.dtype,
                            compression="gzip", compression_opts=4, chunks=True
                        )

                logger.debug(f"Merged {contig} ({len(chunks)} chunk(s))")

            logger.info("Creating index")
            # Build the index
            # See the class notes for a description of the index
            for contig in f["data"]:
                # skip contigs that are shorter than the index block length
                # the indexing doesn't do anything if we're always still reading the full contig
                if contig_lengths_output[contig] <= INDEX_BLOCK_SIZE:
                    continue
                # skip contigs with too few reads.
                if len(f[f"data/{contig}/starts"]) < MIN_NUM_READS_FOR_INDEX:
                    continue

                block_indices = numpy.array(list(range(0, contig_lengths_output[contig], INDEX_BLOCK_SIZE)))
                index_poss = numpy.searchsorted(
                    f[f"data/{contig}/starts"][:], block_indices, side="left"
                )
                # add a final entry so that the index lookup still works even if we're at the end of the contig.
                # (e.g. index_ub = INDEX[1 + search_pos//10000] could be out of bounds)
                index_poss = numpy.append(index_poss, len(f[f"data/{contig}/starts"]))
                f[f"index/{contig}"] = index_poss

        finally:
            f.close()

    # open an h5 using the class interface in r/w mode so that we can
    # add the fragment length information
    fm_h5 = FragmentsH5(ofname, "r+")
    fm_h5._add_fragment_length_counts()
    fm_h5.close()
       