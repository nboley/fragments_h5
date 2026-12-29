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

    def test_fetch_follows_has_mapq_by_default(self, tsv_6col, fasta_file_path):
        """`fetch`'s default is None -- follow has_mapq -- as return_methyl and
        return_fragment_end_clipped already do. Each Fragment reports no MAPQ
        rather than the 255 sentinel decoded as a score."""
        with tempfile.TemporaryDirectory() as tmpdir:
            output = _build(tsv_6col, fasta_file_path, tmpdir)
            with FragmentsH5(output) as fh5:
                frags = list(fh5.fetch("chr6"))
                assert len(frags) == 3
                assert all(f.mapq1 is None and f.mapq2 is None for f in frags)

    def test_fetch_still_refuses_an_explicit_request(self, tsv_6col, fasta_file_path):
        with tempfile.TemporaryDirectory() as tmpdir:
            output = _build(tsv_6col, fasta_file_path, tmpdir)
            with FragmentsH5(output) as fh5:
                with pytest.raises(ValueError, match="does not contain mapq info"):
                    list(fh5.fetch("chr6", return_mapqs=True))
