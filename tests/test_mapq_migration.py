"""Tests for the sentinel-only mapq migration (migrate-fragments-h5-mapq).

Before 3.0.0 every file got a `mapq` dataset; a TSV/BED build without MAPQ got
one full of the 255 sentinel, so `has_mapq` is True for it. The migration writes
a copy without that dataset. The three states are built as real files: a 6-column
TSV (no_mapq), an 8-column TSV (real_mapq), and the 6-column build with the
pre-3.0.0 sentinel dataset forged back in (sentinel_only), as
`test_optional_mapq.TestPre300SentinelFile` does.
"""

import json
import os
import stat
import subprocess
import sys

import h5py
import numpy
import pytest

from fragments_h5 import FragmentsH5
from fragments_h5.fragments_h5 import build_fragments_h5
from fragments_h5 import repair
from fragments_h5.repair import (
    RepairAbort,
    classify_mapq,
    compute_file_sha256,
    migrate_mapq_file,
    migrate_mapq_main,
)

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
FASTA = os.path.join(DATA_DIR, "GRCh38.p12.genome.chr6_99110000_99130000.fa.gz")

ROWS_6COL = [
    "chr6\t99115000\t99115200\tfrag1\t0\t+",
    "chr6\t99115300\t99115500\tfrag2\t0\t+",
    "chr6\t99115600\t99115700\tfrag3\t0\t-",
]
ROWS_8COL = [
    "chr6\t99115000\t99115200\tfrag1\t0\t+\t30\t40",
    "chr6\t99115300\t99115500\tfrag2\t0\t+\t60\t0",
]


def _bgzip_tabix(tmpdir, name, rows):
    import pysam

    plain = os.path.join(tmpdir, name)
    with open(plain, "w") as f:
        for row in rows:
            f.write(row + "\n")
    pysam.tabix_compress(plain, plain + ".gz", force=True)
    pysam.tabix_index(plain + ".gz", preset="bed", force=True)
    return plain + ".gz"


def _build(tmpdir, name, rows):
    src = _bgzip_tabix(str(tmpdir), name + ".tsv", rows)
    out = os.path.join(str(tmpdir), name + ".h5")
    build_fragments_h5(src, out, fasta_filename=FASTA, num_processes=1)
    return out


def _forge_sentinel(path, fill=None):
    """Add the pre-3.0.0 all-255 mapq dataset the old builder wrote."""
    with h5py.File(path, "r+") as f:
        grp = f["data"]["chr6"]
        n = grp["starts"].shape[0]
        arr = numpy.full((n, 2), 255, dtype="uint8") if fill is None else fill
        grp.create_dataset("mapq", data=arr, dtype="uint8")
    return path


@pytest.fixture
def no_mapq(tmp_path):
    return _build(tmp_path, "no_mapq", ROWS_6COL)


@pytest.fixture
def real_mapq(tmp_path):
    return _build(tmp_path, "real_mapq", ROWS_8COL)


@pytest.fixture
def sentinel(tmp_path):
    return _forge_sentinel(_build(tmp_path, "sentinel", ROWS_6COL))


@pytest.fixture
def out_dir(tmp_path):
    d = tmp_path / "out"
    d.mkdir()
    return str(d)


def _classify(path):
    with h5py.File(path, "r") as f:
        return classify_mapq(f)


def _dir_listing(d):
    return sorted(os.listdir(d))


class TestClassify:
    def test_three_states_on_built_files(self, no_mapq, real_mapq, sentinel):
        assert _classify(no_mapq) == "no_mapq"
        assert _classify(real_mapq) == "real_mapq"
        assert _classify(sentinel) == "sentinel_only"

    def test_has_mapq_cannot_tell_sentinel_from_real(self, sentinel, real_mapq):
        """The reason the classifier exists: has_mapq is True for both."""
        for p in (sentinel, real_mapq):
            with FragmentsH5(p) as fh5:
                assert fh5.has_mapq is True

    def test_one_real_value_among_sentinels_is_real(self, tmp_path):
        p = _build(tmp_path, "one_real", ROWS_6COL)
        arr = numpy.full((3, 2), 255, dtype="uint8")
        arr[2, 1] = 0
        _forge_sentinel(p, fill=arr)
        assert _classify(p) == "real_mapq"

    def test_scan_crosses_chunk_boundary(self, tmp_path, monkeypatch):
        """A non-255 value past the first scan block is still found."""
        monkeypatch.setattr(repair, "_MAPQ_SCAN_ROWS", 2)
        p = _build(tmp_path, "late_real", ROWS_6COL)
        arr = numpy.full((3, 2), 255, dtype="uint8")
        arr[2, 0] = 7
        _forge_sentinel(p, fill=arr)
        assert _classify(p) == "real_mapq"

    def test_zero_length_dataset_is_sentinel_only(self, tmp_path):
        p = _build(tmp_path, "empty", ROWS_6COL)
        with h5py.File(p, "r+") as f:
            f["data"]["chr6"].create_dataset("mapq", shape=(0, 2), dtype="uint8")
        assert _classify(p) == "sentinel_only"


class TestDryRun:
    def test_dry_run_writes_nothing(self, sentinel, out_dir):
        before = compute_file_sha256(sentinel)
        out = os.path.join(out_dir, "x.h5")
        report = migrate_mapq_file(sentinel, out, apply=False)
        assert report["status"] == "dry_run_would_migrate"
        assert report["state"] == "sentinel_only"
        assert report["mapq_contigs"] == 1
        assert _dir_listing(out_dir) == []
        assert compute_file_sha256(sentinel) == before

    def test_dry_run_without_output(self, sentinel):
        report = migrate_mapq_file(sentinel, None, apply=False)
        assert report["status"] == "dry_run_would_migrate"


class TestApply:
    def test_migrated_copy(self, sentinel, out_dir):
        before = compute_file_sha256(sentinel)
        out = os.path.join(out_dir, "m.h5")
        report = migrate_mapq_file(sentinel, out, apply=True, argv=["prog", "x"])
        assert report["status"] == "migrated"
        assert report["datasets_removed"] == ["data/chr6/mapq"]
        # The source is untouched.
        assert compute_file_sha256(sentinel) == before
        assert _dir_listing(out_dir) == ["m.h5"]

        with FragmentsH5(out) as new, FragmentsH5(sentinel) as old:
            assert new.has_mapq is False
            assert new.n_fragments == old.n_fragments
            a, b = list(new.fetch("chr6")), list(old.fetch("chr6"))
            assert [(f.start, f.stop, f.strand, f.gc) for f in a] == [
                (f.start, f.stop, f.strand, f.gc) for f in b
            ]
        with h5py.File(out, "r") as f, h5py.File(sentinel, "r") as g:
            assert classify_mapq(f) == "no_mapq"
            for key in g.attrs:
                assert numpy.array_equal(f.attrs[key], g.attrs[key])
            for name in g["data"]["chr6"]:
                if name == "mapq":
                    continue
                d, s = f["data"]["chr6"][name], g["data"]["chr6"][name]
                assert numpy.array_equal(d[()], s[()])
                assert d.compression == s.compression
                assert d.chunks == s.chunks
            hist = json.loads(f.attrs["_repair_history"])
        assert len(hist) == 1
        entry = hist[0]
        assert entry["tool"] == "migrate-fragments-h5-mapq"
        assert entry["datasets_removed"] == ["data/chr6/mapq"]
        assert entry["source_sha256"] == before
        assert entry["source_path"] == os.path.abspath(sentinel)
        assert entry["argv"] == ["prog", "x"]

    def test_output_mode_follows_umask(self, sentinel, out_dir):
        """Not the 0600 that the temp file is created with."""
        old = os.umask(0o022)
        try:
            out = os.path.join(out_dir, "m.h5")
            migrate_mapq_file(sentinel, out, apply=True)
        finally:
            os.umask(old)
        assert stat.S_IMODE(os.stat(out).st_mode) == 0o644

    def test_existing_history_is_appended(self, sentinel, out_dir):
        with h5py.File(sentinel, "r+") as f:
            f.attrs["_repair_history"] = json.dumps([{"tool": "earlier"}])
        out = os.path.join(out_dir, "m.h5")
        migrate_mapq_file(sentinel, out, apply=True)
        with h5py.File(out, "r") as f:
            tools = [e["tool"] for e in json.loads(f.attrs["_repair_history"])]
        assert tools == ["earlier", "migrate-fragments-h5-mapq"]

    def test_rerun_on_migrated_file_is_a_noop(self, sentinel, out_dir, tmp_path):
        out = os.path.join(out_dir, "m.h5")
        migrate_mapq_file(sentinel, out, apply=True)
        sha = compute_file_sha256(out)
        again = tmp_path / "again"
        again.mkdir()
        report = migrate_mapq_file(out, str(again / "m.h5"), apply=True)
        assert report["status"] == "skipped_no_mapq"
        assert _dir_listing(str(again)) == []
        assert compute_file_sha256(out) == sha

    @pytest.mark.parametrize("which", ["no_mapq", "real_mapq"])
    def test_other_states_are_never_written(self, which, request, out_dir):
        src = request.getfixturevalue(which)
        before = compute_file_sha256(src)
        report = migrate_mapq_file(src, os.path.join(out_dir, "m.h5"), apply=True)
        assert report["status"] == f"skipped_{which}"
        assert _dir_listing(out_dir) == []
        assert compute_file_sha256(src) == before


class TestSafety:
    def test_existing_output_is_refused(self, sentinel, out_dir):
        out = os.path.join(out_dir, "m.h5")
        with open(out, "w") as f:
            f.write("keep me")
        with pytest.raises(RepairAbort, match="already exists"):
            migrate_mapq_file(sentinel, out, apply=True)
        with open(out) as f:
            assert f.read() == "keep me"

    def test_output_equal_to_input_is_refused(self, sentinel):
        before = compute_file_sha256(sentinel)
        with pytest.raises(RepairAbort, match="differ from input"):
            migrate_mapq_file(sentinel, sentinel, apply=True)
        assert compute_file_sha256(sentinel) == before

    def test_interrupted_run_leaves_nothing(self, sentinel, out_dir, monkeypatch):
        def boom(*a, **k):
            raise KeyboardInterrupt

        monkeypatch.setattr(repair, "write_repair_history", boom)
        before = compute_file_sha256(sentinel)
        with pytest.raises(KeyboardInterrupt):
            migrate_mapq_file(sentinel, os.path.join(out_dir, "m.h5"), apply=True)
        assert _dir_listing(out_dir) == []
        assert compute_file_sha256(sentinel) == before

    def test_failed_verification_leaves_nothing(self, sentinel, out_dir, monkeypatch):
        real_copy = repair._copy_without_mapq

        def lossy(src, dst):
            removed = real_copy(src, dst)
            del dst["data"]["chr6"]["lengths"]
            return removed

        monkeypatch.setattr(repair, "_copy_without_mapq", lossy)
        with pytest.raises(RepairAbort, match="object set differs"):
            migrate_mapq_file(sentinel, os.path.join(out_dir, "m.h5"), apply=True)
        assert _dir_listing(out_dir) == []

    def test_corrupted_dataset_fails_verification(self, sentinel, out_dir, monkeypatch):
        real_copy = repair._copy_without_mapq

        def corrupt(src, dst):
            removed = real_copy(src, dst)
            dst["data"]["chr6"]["starts"][0] += 1
            return removed

        monkeypatch.setattr(repair, "_copy_without_mapq", corrupt)
        with pytest.raises(RepairAbort, match="differs after copy"):
            migrate_mapq_file(sentinel, os.path.join(out_dir, "m.h5"), apply=True)
        assert _dir_listing(out_dir) == []

    def test_read_only_input_is_migrated(self, sentinel, out_dir):
        os.chmod(sentinel, stat.S_IRUSR | stat.S_IRGRP)
        try:
            report = migrate_mapq_file(sentinel, os.path.join(out_dir, "m.h5"), apply=True)
        finally:
            os.chmod(sentinel, stat.S_IRUSR | stat.S_IWUSR)
        assert report["status"] == "migrated"

    @pytest.mark.skipif(os.geteuid() == 0, reason="root ignores directory permissions")
    def test_read_only_output_dir_fails_cleanly(self, sentinel, out_dir):
        os.chmod(out_dir, stat.S_IRUSR | stat.S_IXUSR)
        try:
            with pytest.raises(PermissionError):
                migrate_mapq_file(sentinel, os.path.join(out_dir, "m.h5"), apply=True)
        finally:
            os.chmod(out_dir, stat.S_IRWXU)
        assert _dir_listing(out_dir) == []

    def test_s3_input_is_refused(self):
        with pytest.raises(RepairAbort, match="S3"):
            migrate_mapq_file("s3://bucket/key.h5", None)


class TestCli:
    def test_apply_requires_output_dir(self, sentinel):
        with pytest.raises(SystemExit):
            migrate_mapq_main([sentinel, "--apply"])

    def test_output_dir_may_not_be_an_input_dir(self, sentinel):
        with pytest.raises(SystemExit):
            migrate_mapq_main([sentinel, "--apply", "--output-dir", os.path.dirname(sentinel)])

    def test_mixed_batch_reports_each_file(
        self, sentinel, no_mapq, real_mapq, out_dir, capsys
    ):
        migrate_mapq_main([sentinel, no_mapq, real_mapq, "--apply", "--output-dir", out_dir])
        lines = [json.loads(l) for l in capsys.readouterr().out.splitlines()]
        assert [l["status"] for l in lines] == [
            "migrated", "skipped_no_mapq", "skipped_real_mapq",
        ]
        assert _dir_listing(out_dir) == [os.path.basename(sentinel)]

    def test_error_exits_nonzero_and_continues(self, sentinel, out_dir, capsys):
        open(os.path.join(out_dir, os.path.basename(sentinel)), "w").close()
        with pytest.raises(SystemExit) as exc:
            migrate_mapq_main([sentinel, "--apply", "--output-dir", out_dir])
        assert exc.value.code == 1
        line = json.loads(capsys.readouterr().out)
        assert line["status"] == "error"

    def test_dry_run_cli_subprocess(self, sentinel):
        r = subprocess.run(
            [sys.executable, "-c",
             "import sys; from fragments_h5.repair import migrate_mapq_main; "
             "migrate_mapq_main(sys.argv[1:])", sentinel],
            capture_output=True, text=True, check=True,
        )
        report = json.loads(r.stdout)
        assert report["status"] == "dry_run_would_migrate"
