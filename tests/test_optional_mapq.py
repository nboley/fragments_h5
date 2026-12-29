"""The mapq dataset is written only when the input carries MAPQ (3.0.0).

Before 3.0.0 `mk_dataset(.../mapq)` ran unconditionally, so a TSV/BED build with
fewer than 8 columns -- which carries no MAPQ at all, because `tsv_to_fragments`
records `mapq1=None` for every fragment -- still produced a full dataset of the
255 "unknown" sentinel. A reader could not tell "no MAPQ" from "MAPQ present",
which is what `has_mapq` now answers.

The fixtures mirror `test_cli_validation.py`'s: a 6-column TSV (BED6, no MAPQ)
and an 8-column one (BED6 + mapq1 + mapq2), both inside the FASTA test region
chr6:99110000-99130000.
"""

import os
import tempfile

import pytest

from fragments_h5 import FragmentsH5
from fragments_h5.fragments_h5 import build_fragments_h5

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def _bgzip_tabix(tmpdir, name, rows):
    import pysam

    plain_path = os.path.join(tmpdir, name)
    with open(plain_path, "w") as f:
        for row in rows:
            f.write(row + "\n")
    pysam.tabix_compress(plain_path, plain_path + ".gz", force=True)
    bgz_path = plain_path + ".gz"
    pysam.tabix_index(bgz_path, preset="bed", force=True)
    return bgz_path


@pytest.fixture(scope="module")
def fasta_file_path():
    return os.path.join(DATA_DIR, "GRCh38.p12.genome.chr6_99110000_99130000.fa.gz")


@pytest.fixture(scope="module")
def bam_path():
    return os.path.join(DATA_DIR, "small.chr6.bam")


@pytest.fixture(scope="module")
def tsv_6col():
    """BED6: chrom, start, stop, name, score, strand. No MAPQ columns."""
    with tempfile.TemporaryDirectory() as tmpdir:
        yield _bgzip_tabix(tmpdir, "frags_6col.tsv", [
            "chr6\t99115000\t99115200\tfrag1\t0\t+",
            "chr6\t99115300\t99115500\tfrag2\t0\t+",
            "chr6\t99115600\t99115700\tfrag3\t0\t-",
        ])


@pytest.fixture(scope="module")
def tsv_8col():
    """BED6 + mapq1 + mapq2."""
    with tempfile.TemporaryDirectory() as tmpdir:
        yield _bgzip_tabix(tmpdir, "frags_8col.tsv", [
            "chr6\t99115000\t99115200\tfrag1\t0\t+\t30\t40",
            "chr6\t99115300\t99115500\tfrag2\t0\t+\t60\t0",
        ])


def _build(input_fname, fasta, tmpdir, **kwargs):
    output = os.path.join(tmpdir, "out.h5")
    build_fragments_h5(
        input_fname, output, fasta_filename=fasta, num_processes=1, **kwargs
    )
    return output


class TestDatasetPresence:
    def test_input_without_mapq_omits_the_dataset(self, tsv_6col, fasta_file_path):
        """A 6-column TSV carries no MAPQ, so no dataset is written."""
        with tempfile.TemporaryDirectory() as tmpdir:
            output = _build(tsv_6col, fasta_file_path, tmpdir)
            with FragmentsH5(output) as fh5:
                assert fh5.has_mapq is False
                assert "mapq" not in fh5.data["chr6"]
                # The fragments themselves are unaffected.
                assert fh5.n_fragments == 3

    def test_input_with_mapq_keeps_the_dataset(self, tsv_8col, fasta_file_path):
        with tempfile.TemporaryDirectory() as tmpdir:
            output = _build(tsv_8col, fasta_file_path, tmpdir)
            with FragmentsH5(output) as fh5:
                assert fh5.has_mapq is True
                assert "mapq" in fh5.data["chr6"]
                _, _, supp = fh5.fetch_array("chr6", return_mapqs=True)
                assert supp["mapq"][0, 0] == 30
                assert supp["mapq"][0, 1] == 40

    def test_bam_always_carries_mapq(self, bam_path, fasta_file_path):
        """BAM input always has MAPQ, so the default read_mapq=True stands."""
        with tempfile.TemporaryDirectory() as tmpdir:
            output = _build(bam_path, fasta_file_path, tmpdir)
            with FragmentsH5(output) as fh5:
                assert fh5.has_mapq is True

    def test_read_mapq_false_is_honoured_for_bam(self, bam_path, fasta_file_path):
        """An explicit read_mapq=False drops the dataset even for BAM input."""
        with tempfile.TemporaryDirectory() as tmpdir:
            output = _build(bam_path, fasta_file_path, tmpdir, read_mapq=False)
            with FragmentsH5(output) as fh5:
                assert fh5.has_mapq is False
                assert "mapq" not in fh5.data["chr6"]

    def test_read_mapq_false_is_honoured_for_8_column_tsv(
        self, tsv_8col, fasta_file_path, caplog
    ):
        """An explicit read_mapq=False drops the dataset, and the log does not claim
        that MAPQ is being parsed."""
        import logging

        caplog.set_level(logging.INFO)
        with tempfile.TemporaryDirectory() as tmpdir:
            output = _build(tsv_8col, fasta_file_path, tmpdir, read_mapq=False)
            with FragmentsH5(output) as fh5:
                assert fh5.has_mapq is False
                assert "mapq" not in fh5.data["chr6"]
        assert "parsing MAPQ" not in caplog.text
        assert "read_mapq=False; not storing MAPQ" in caplog.text

    def test_a_warning_names_the_column_count(self, tsv_6col, fasta_file_path, caplog):
        with tempfile.TemporaryDirectory() as tmpdir:
            _build(tsv_6col, fasta_file_path, tmpdir)
        assert "forcing read_mapq=False" in caplog.text


class TestReadersAgainstAFileWithoutMapq:
    def test_fetch_array_refuses_an_explicit_request(self, tsv_6col, fasta_file_path):
        """Mirrors the existing behaviour of return_gc on a file with no gc."""
        with tempfile.TemporaryDirectory() as tmpdir:
            output = _build(tsv_6col, fasta_file_path, tmpdir)
            with FragmentsH5(output) as fh5:
                with pytest.raises(ValueError, match="does not contain mapq info"):
                    fh5.fetch_array("chr6", return_mapqs=True)

    def test_fetch_array_without_mapqs_still_works(self, tsv_6col, fasta_file_path):
        with tempfile.TemporaryDirectory() as tmpdir:
            output = _build(tsv_6col, fasta_file_path, tmpdir)
            with FragmentsH5(output) as fh5:
                starts, stops, supp = fh5.fetch_array("chr6")
                assert len(starts) == 3
                assert "mapq" not in supp

    def test_fetch_follows_has_mapq_by_default(
        self, tsv_6col, tsv_8col, fasta_file_path
    ):
        """`fetch`'s default is None -- follow has_mapq -- as return_methyl and
        return_fragment_end_clipped already do.

        Both halves are needed. The positive half (8 columns, real MAPQ by default)
        is what fails if the None -> has_mapq lookup is removed: a bare None is
        falsy, so fetch would silently drop MAPQ from every file. The negative half
        pins that a file without mapq yields None rather than raising, which an
        unconditional `return_mapqs = True` default would do.
        """
        with tempfile.TemporaryDirectory() as tmpdir:
            output = _build(tsv_8col, fasta_file_path, tmpdir)
            with FragmentsH5(output) as fh5:
                assert fh5.has_mapq is True
                frags = list(fh5.fetch("chr6"))
                assert [(f.mapq1, f.mapq2) for f in frags] == [(30, 40), (60, 0)]

        with tempfile.TemporaryDirectory() as tmpdir:
            output = _build(tsv_6col, fasta_file_path, tmpdir)
            with FragmentsH5(output) as fh5:
                assert fh5.has_mapq is False
                frags = list(fh5.fetch("chr6"))
                assert len(frags) == 3
                assert all(f.mapq1 is None and f.mapq2 is None for f in frags)

    def test_fetch_without_mapqs_works(self, tsv_6col, fasta_file_path):
        """Before 3.0.0, fetch(return_mapqs=False) raised KeyError on supp_data["mapq"]."""
        with tempfile.TemporaryDirectory() as tmpdir:
            output = _build(tsv_6col, fasta_file_path, tmpdir)
            with FragmentsH5(output) as fh5:
                frags = list(fh5.fetch("chr6", return_mapqs=False))
                assert len(frags) == 3
                assert all(f.mapq1 is None for f in frags)

    def test_fetch_array_empty_region_returns_empty_mapq(
        self, tsv_6col, fasta_file_path
    ):
        """The documented asymmetry, shared with return_gc: an empty region returns
        an empty mapq array, while a populated one raises (tested above)."""
        with tempfile.TemporaryDirectory() as tmpdir:
            output = _build(tsv_6col, fasta_file_path, tmpdir)
            with FragmentsH5(output) as fh5:
                starts, _, supp = fh5.fetch_array(
                    "chr6", 0, 1000, return_mapqs=True
                )
                assert len(starts) == 0
                assert supp["mapq"].shape == (0, 2)

    def test_fetch_still_refuses_an_explicit_request(self, tsv_6col, fasta_file_path):
        with tempfile.TemporaryDirectory() as tmpdir:
            output = _build(tsv_6col, fasta_file_path, tmpdir)
            with FragmentsH5(output) as fh5:
                with pytest.raises(ValueError, match="does not contain mapq info"):
                    list(fh5.fetch("chr6", return_mapqs=True))


class TestPre300SentinelFile:
    """Every file built before 3.0.0 has a `mapq` dataset, and a TSV-built one is
    all 255 sentinels. 3.0.0 still reads such a file; pin how."""

    def test_sentinel_only_dataset_reads_back_as_unknown(
        self, tsv_6col, fasta_file_path
    ):
        import h5py
        import numpy

        with tempfile.TemporaryDirectory() as tmpdir:
            output = _build(tsv_6col, fasta_file_path, tmpdir)
            # Forge the pre-3.0.0 layout: the builder no longer writes this.
            with h5py.File(output, "r+") as f:
                grp = f["data"]["chr6"]
                n = grp["starts"].shape[0]
                grp.create_dataset(
                    "mapq", data=numpy.full((n, 2), 255, dtype="uint8"), dtype="uint8"
                )
            with FragmentsH5(output) as fh5:
                # Present, so True -- even though no value is real. This is the
                # known limitation recorded in RELEASE.md.
                assert fh5.has_mapq is True
                _, _, supp = fh5.fetch_array("chr6", return_mapqs=True)
                assert supp["mapq"].shape == (3, 2)
                assert (supp["mapq"] == -1).all()
                frags = list(fh5.fetch("chr6"))
                assert all(f.mapq1 is None and f.mapq2 is None for f in frags)


class TestReadMapqSignature:
    def test_read_mapq_is_keyword_only_and_single_end_keeps_its_slot(self):
        """A positional read_mapq before single_end would silently rebind a 2.x
        caller's 8th positional argument (single_end) to read_mapq."""
        import inspect

        params = list(inspect.signature(build_fragments_h5).parameters.values())
        assert params[7].name == "single_end"
        by_name = {p.name: p for p in params}
        assert by_name["read_mapq"].kind is inspect.Parameter.KEYWORD_ONLY


def _bam_with_mapq_255(tmpdir, src_bam):
    """Copy src_bam with every read's MAPQ set to 255 (SAM 'unknown')."""
    import pysam

    out = os.path.join(tmpdir, "mapq255.bam")
    with pysam.AlignmentFile(src_bam) as inp, pysam.AlignmentFile(
        out, "wb", template=inp
    ) as outp:
        for read in inp:
            read.mapping_quality = 255
            outp.write(read)
    pysam.index(out)
    return out


class TestBuildPathsWithoutMapq:
    def test_255_guard_is_skipped_when_read_mapq_false(self, bam_path, fasta_file_path):
        """The MAPQ-255 assert only applies when MAPQ is stored."""
        with tempfile.TemporaryDirectory() as tmpdir:
            bam255 = _bam_with_mapq_255(tmpdir, bam_path)
            with pytest.raises(AssertionError, match="MAPQ1 of 255"):
                _build(bam255, fasta_file_path, tmpdir)
            output = _build(bam255, fasta_file_path, tmpdir, read_mapq=False)
            with FragmentsH5(output) as fh5:
                assert fh5.has_mapq is False
                assert fh5.n_fragments > 0

    @pytest.mark.timeout(120)
    def test_pool_and_multi_chunk_merge_without_mapq(self, bam_path, fasta_file_path):
        """read_mapq=False through the worker Pool, with chr6 cut into 1 Mb chunks
        (reads span 0.6-170 Mb, so ~170 chunks), matches a single-process build
        dataset for dataset."""
        import unittest.mock

        import numpy

        import fragments_h5.fragments_h5 as module

        with tempfile.TemporaryDirectory() as tmpdir:
            ref = os.path.join(tmpdir, "ref.h5")
            build_fragments_h5(
                bam_path, ref, fasta_filename=fasta_file_path,
                num_processes=1, read_mapq=False,
            )
            chunked = os.path.join(tmpdir, "chunked.h5")
            with unittest.mock.patch.object(module, "GENOMIC_CHUNK_SIZE", 1_000_000):
                build_fragments_h5(
                    bam_path, chunked, fasta_filename=fasta_file_path,
                    num_processes=2, read_mapq=False,
                )
            with FragmentsH5(ref) as a, FragmentsH5(chunked) as b:
                assert a.has_mapq is False and b.has_mapq is False
                assert a.n_fragments == b.n_fragments > 0
                assert set(a._f["data"]) == set(b._f["data"])
                for contig in a._f["data"]:
                    ga, gb = a._f["data"][contig], b._f["data"][contig]
                    assert set(ga) == set(gb)
                    assert "mapq" not in gb
                    for name in ga:
                        numpy.testing.assert_array_equal(ga[name][()], gb[name][()])
