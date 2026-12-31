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
import re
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


_REAL_PROVENANCE_PROBLEM = repair._provenance_problem


@pytest.fixture(autouse=True)
def verified_provenance(monkeypatch):
    """Treat the version as verified, so --apply tests run in any env.

    The suite env's editable install is stale (2.11.0), and the Batch suite runs
    from a `git archive` copy, so the real check refuses --apply there. Only the
    verdict is patched: version, code_revision and code_sha256 are still the real
    values. TestProvenance restores the real check.
    """
    monkeypatch.setattr(repair, "_provenance_problem", lambda *a: None)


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


def _append_phantom(path, contig="chr6"):
    """Append the caddb89..778f4d1 phantom row: a zero final element everywhere."""
    with h5py.File(path, "r+") as f:
        grp = f["data"][contig]
        for name in list(grp):
            arr = grp[name][()]
            arr = numpy.concatenate([arr, numpy.zeros_like(arr[:1])])
            del grp[name]
            grp.create_dataset(name, data=arr, dtype=arr.dtype)
    return path


def _add_contig(path, new="chr6b", mapq=None):
    """Copy chr6 to a second contig; mapq: None keeps it, "drop" removes it, or an array."""
    with h5py.File(path, "r+") as f:
        data = f["data"]
        data.copy(data["chr6"], data, name=new)
        grp = data[new]
        if mapq is not None and "mapq" in grp:
            del grp["mapq"]
        if mapq is not None and not isinstance(mapq, str):
            grp.create_dataset("mapq", data=mapq, dtype="uint8")
    return path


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
        monkeypatch.setattr(repair, "_SCAN_ROWS", 2)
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


    def test_phantom_row_on_sentinel_file_is_refused(self, sentinel):
        """F1: [255.., [0,0]] must not classify real_mapq and be skipped silently."""
        _append_phantom(sentinel)
        with pytest.raises(
            RepairAbort,
            match=r"repair-fragments-h5-gc --local-file FILE --apply.*IN PLACE",
        ):
            _classify(sentinel)

    def test_phantom_row_after_gc_truncation_is_sentinel_only(self, sentinel):
        """The documented order: GC repair truncates the row, then migrate."""
        _append_phantom(sentinel)
        with h5py.File(sentinel, "r+") as f:
            assert repair.detect_padding_row(f, "chr6") == "truncate"
            repair.truncate_contig_datasets(f, "chr6")
        assert _classify(sentinel) == "sentinel_only"

    def test_phantom_row_on_real_file_is_real(self, real_mapq):
        _append_phantom(real_mapq)
        assert _classify(real_mapq) == "real_mapq"

    def test_non_fragments_h5_is_refused(self, tmp_path):
        p = str(tmp_path / "other.h5")
        with h5py.File(p, "w") as f:
            f.create_dataset("x", data=[1, 2])
        with pytest.raises(RepairAbort, match="no 'data' group"):
            _classify(p)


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


    def test_multi_contig_removes_every_dataset(self, sentinel, out_dir):
        _add_contig(sentinel)
        out = os.path.join(out_dir, "m.h5")
        report = migrate_mapq_file(sentinel, out, apply=True)
        assert report["status"] == "migrated"
        assert report["datasets_removed"] == ["data/chr6/mapq", "data/chr6b/mapq"]
        assert _classify(out) == "no_mapq"

    def test_mixed_file_is_skipped_and_names_sentinel_contigs(self, real_mapq, out_dir):
        _add_contig(real_mapq, mapq=numpy.full((2, 2), 255, dtype="uint8"))
        report = migrate_mapq_file(real_mapq, os.path.join(out_dir, "m.h5"), apply=True)
        assert report["status"] == "skipped_real_mapq"
        assert report["sentinel_only_contigs"] == ["chr6b"]
        assert _dir_listing(out_dir) == []

    def test_partial_file_keeps_mapq_less_contig(self, sentinel, out_dir):
        _add_contig(sentinel, mapq="drop")
        out = os.path.join(out_dir, "m.h5")
        report = migrate_mapq_file(sentinel, out, apply=True)
        assert report["datasets_removed"] == ["data/chr6/mapq"]
        with h5py.File(out, "r") as f, h5py.File(sentinel, "r") as g:
            assert sorted(f["data"]["chr6b"]) == sorted(g["data"]["chr6b"])
            for name in g["data"]["chr6b"]:
                assert numpy.array_equal(
                    f["data"]["chr6b"][name][()], g["data"]["chr6b"][name][()]
                )

    def test_history_records_code_sha256(self, sentinel, out_dir):
        """R2-1/R2-2: the entry names the code that ran by content, in any run mode."""
        out = os.path.join(out_dir, "m.h5")
        migrate_mapq_file(sentinel, out, apply=True)
        with h5py.File(out, "r") as f:
            entry = json.loads(f.attrs["_repair_history"])[-1]
        import hashlib
        from fragments_h5 import fragments_h5 as fh5_module
        expected = {}
        for path in (repair.__file__, fh5_module.__file__):
            with open(path, "rb") as f:
                expected[os.path.basename(path)] = hashlib.sha256(f.read()).hexdigest()
        assert entry["code_sha256"] == expected
        assert set(expected) == {"repair.py", "fragments_h5.py"}
        assert "provenance_problem" not in entry
        assert "provenance_override" not in entry

    def test_output_directory_is_fsynced(self, sentinel, out_dir, monkeypatch):
        synced = []
        monkeypatch.setattr(repair, "_fsync_dir", synced.append)
        migrate_mapq_file(sentinel, os.path.join(out_dir, "m.h5"), apply=True)
        assert synced == [out_dir]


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

    def test_keyboard_interrupt_leaves_nothing(self, sentinel, out_dir, monkeypatch):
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

    def test_verification_reads_past_the_first_block(self, sentinel, out_dir, monkeypatch):
        """R2-5: a corrupt row beyond the first _SCAN_ROWS block is still caught."""
        monkeypatch.setattr(repair, "_SCAN_ROWS", 2)
        real_copy = repair._copy_without_mapq

        def corrupt_tail(src, dst):
            removed = real_copy(src, dst)
            assert dst["data"]["chr6"]["starts"].shape[0] > 2
            dst["data"]["chr6"]["starts"][2] += 1
            return removed

        monkeypatch.setattr(repair, "_copy_without_mapq", corrupt_tail)
        with pytest.raises(RepairAbort, match="differs after copy"):
            migrate_mapq_file(sentinel, os.path.join(out_dir, "m.h5"), apply=True)
        assert _dir_listing(out_dir) == []

    def test_input_changed_during_copy_is_refused(self, sentinel, out_dir, monkeypatch):
        """R2-5: the post-copy SHA-256 re-check of the input."""
        real_copy = repair._copy_without_mapq

        def copy_then_touch_input(src, dst):
            removed = real_copy(src, dst)
            with open(sentinel, "ab") as f:
                f.write(b"\0")
            return removed

        monkeypatch.setattr(repair, "_copy_without_mapq", copy_then_touch_input)
        with pytest.raises(RepairAbort, match="input changed"):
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

    def test_input_replaced_after_classification_is_refused(
        self, sentinel, out_dir, monkeypatch
    ):
        """L4: real MAPQ written between the first classify and the hash."""
        real_sha = repair.compute_file_sha256
        calls = []

        def swap_then_hash(path):
            if not calls and path == sentinel:
                with h5py.File(sentinel, "r+") as f:
                    f["data"]["chr6"]["mapq"][0, 0] = 30
            calls.append(path)
            return real_sha(path)

        monkeypatch.setattr(repair, "compute_file_sha256", swap_then_hash)
        with pytest.raises(RepairAbort, match="input changed"):
            migrate_mapq_file(sentinel, os.path.join(out_dir, "m.h5"), apply=True)
        assert _dir_listing(out_dir) == []

    @pytest.mark.parametrize("signame", ["SIGTERM", "SIGHUP"])
    def test_signal_leaves_no_partial(self, sentinel, out_dir, signame):
        """F2, R2-6: the CLI turns SIGTERM and SIGHUP into SystemExit, so the temp
        file is removed."""
        script = (
            "import os, signal, sys, time\n"
            "from fragments_h5 import repair\n"
            "repair._provenance_problem = lambda *a: None\n"
            "def stall(*a, **k):\n"
            f"    os.kill(os.getpid(), signal.{signame})\n"
            "    time.sleep(30)\n"
            "repair.write_repair_history = stall\n"
            "repair.migrate_mapq_main(sys.argv[1:])\n"
        )
        r = subprocess.run(
            [sys.executable, "-c", script, sentinel, "--apply", "--output-dir", out_dir],
            capture_output=True, text=True, timeout=60,
        )
        import signal
        assert r.returncode == 128 + getattr(signal, signame), r.stderr
        assert _dir_listing(out_dir) == []

    def test_signal_handlers_are_restored(self, sentinel, out_dir):
        import signal
        before = {s: signal.getsignal(s) for s in (signal.SIGTERM, signal.SIGHUP)}
        migrate_mapq_main([sentinel, "--apply", "--output-dir", out_dir])
        assert {s: signal.getsignal(s) for s in before} == before

    def test_s3_input_is_refused(self):
        with pytest.raises(RepairAbort, match="S3"):
            migrate_mapq_file("s3://bucket/key.h5", None)


class TestCli:
    # Parser refusals exit 2 with the parser's message. A bare SystemExit assertion
    # would also pass on the runtime fallbacks and the per-file except (exit 1),
    # which is how mutants R23, R25 and R26 survived review r2.
    def test_apply_requires_output_dir(self, sentinel, capsys):
        with pytest.raises(SystemExit) as exc:
            migrate_mapq_main([sentinel, "--apply"])
        assert exc.value.code == 2
        assert "--output-dir is required with --apply" in capsys.readouterr().err

    def test_output_dir_may_not_be_an_input_dir(self, sentinel, capsys):
        with pytest.raises(SystemExit) as exc:
            migrate_mapq_main([sentinel, "--apply", "--output-dir", os.path.dirname(sentinel)])
        assert exc.value.code == 2
        assert "--output-dir is the directory of input" in capsys.readouterr().err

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

    def test_non_fragments_file_does_not_stop_the_batch(
        self, sentinel, no_mapq, out_dir, tmp_path, capsys
    ):
        """F5: one line per file, the bad one reported as an error, exit 1."""
        bad = str(tmp_path / "other.h5")
        with h5py.File(bad, "w") as f:
            f.create_dataset("x", data=[1])
        with pytest.raises(SystemExit) as exc:
            migrate_mapq_main([sentinel, bad, no_mapq, "--apply", "--output-dir", out_dir])
        assert exc.value.code == 1
        lines = [json.loads(l) for l in capsys.readouterr().out.splitlines()]
        assert [l["status"] for l in lines] == ["migrated", "error", "skipped_no_mapq"]
        assert "no 'data' group" in lines[1]["error"]

    def test_s3_output_dir_is_refused(self, sentinel, capsys):
        with pytest.raises(SystemExit) as exc:
            migrate_mapq_main([sentinel, "--apply", "--output-dir", "s3://bucket/prefix"])
        assert exc.value.code == 2
        assert "S3 output is not supported" in capsys.readouterr().err

    def test_unexpected_exception_does_not_stop_the_batch(
        self, sentinel, no_mapq, monkeypatch, capsys
    ):
        real = repair.migrate_mapq_file

        def flaky(path, *a, **k):
            if path == sentinel:
                raise ValueError("boom")
            return real(path, *a, **k)

        monkeypatch.setattr(repair, "migrate_mapq_file", flaky)
        with pytest.raises(SystemExit) as exc:
            migrate_mapq_main([sentinel, no_mapq])
        assert exc.value.code == 1
        lines = [json.loads(l) for l in capsys.readouterr().out.splitlines()]
        assert [l["status"] for l in lines] == ["error", "skipped_no_mapq"]
        assert lines[0]["error"] == "ValueError: boom"

    def test_duplicate_basenames_are_refused(self, sentinel, tmp_path, out_dir, capsys):
        other = tmp_path / "elsewhere"
        other.mkdir()
        twin = str(other / os.path.basename(sentinel))
        with open(sentinel, "rb") as a, open(twin, "wb") as b:
            b.write(a.read())
        with pytest.raises(SystemExit) as exc:
            migrate_mapq_main([sentinel, twin, "--output-dir", out_dir])
        assert exc.value.code == 2
        assert "share a basename" in capsys.readouterr().err

    def test_explicit_argv_is_recorded(self, sentinel, out_dir, capsys):
        """L2: history records the argv given, not the process's sys.argv."""
        argv = [sentinel, "--apply", "--output-dir", out_dir]
        migrate_mapq_main(argv)
        out = os.path.join(out_dir, os.path.basename(sentinel))
        with h5py.File(out, "r") as f:
            entry = json.loads(f.attrs["_repair_history"])[-1]
        assert entry["argv"] == ["migrate-fragments-h5-mapq", *argv]

    def test_stale_partial_is_reported_not_removed(
        self, sentinel, out_dir, capsys, caplog
    ):
        stale = os.path.join(out_dir, "." + os.path.basename(sentinel) + ".abc.partial")
        open(stale, "w").close()
        other = os.path.join(out_dir, ".other.h5.abc.partial")
        open(other, "w").close()
        migrate_mapq_main([sentinel, "--output-dir", out_dir])
        line = json.loads(capsys.readouterr().out)
        assert line["stale_partials"] == [stale]
        assert os.path.exists(stale)
        # R2-3: the file may belong to a run that is still going.
        assert "interrupted or still running" in caplog.text
        assert re.search(r"modified \d+s ago", caplog.text)


class TestProvenance:
    """R2-1: --apply refuses to write a version it cannot verify."""

    @pytest.fixture(autouse=True)
    def real_check(self, monkeypatch):
        monkeypatch.setattr(repair, "_provenance_problem", _REAL_PROVENANCE_PROBLEM)

    @pytest.mark.parametrize("version,revision,source,verified", [
        ("2.11.0", "dist-editable:2.11.0", None, False),
        ("2.11.0", None, None, False),
        ("3.0.0", "git:v3.0.0-3-gc9a1b6b", "3.0.0", True),
        ("2.11.0", "git:v3.0.0-3-gc9a1b6b", "3.0.0", False),
        ("3.0.0", "dist:3.0.0", "3.0.0", True),
        ("3.0.0", "baked:abc1234", None, True),
        ("3.0.0", "git:x", "3.1.0", False),
        # R3-1 Option A: dist-editable:X is verified only when the source tree says X
        ("3.0.0", "dist-editable:3.0.0", "3.0.0", True),
        ("3.0.0", "dist-editable:3.0.0", None, False),
        ("3.0.0", "dist-editable:2.11.0", "3.0.0", False),
        ("2.11.0", "dist-editable:2.11.0", "3.0.0", False),
        ("3.0.0", "dist-editable:", "3.0.0", False),
    ])
    def test_problem_rules(self, version, revision, source, verified):
        assert (repair._provenance_problem(version, revision, source) is None) == verified

    def test_source_tree_version_reads_this_tree(self):
        """R3-2: the real lookup finds this checkout's pyproject.toml version."""
        path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                            "pyproject.toml")
        with open(path) as f:
            expected = re.search(r'^version\s*=\s*"([^"]+)"', f.read(), re.M).group(1)
        assert repair._source_tree_version() == expected

    def test_source_tree_version_ignores_foreign_pyproject(self, tmp_path, monkeypatch):
        """R3-3: a pyproject.toml for another project three levels up is not ours."""
        pkg = tmp_path / "src" / "fragments_h5"
        pkg.mkdir(parents=True)
        monkeypatch.setattr(repair, "__file__", str(pkg / "repair.py"))
        (tmp_path / "pyproject.toml").write_text('[project]\nname = "other"\nversion = "9.9.9"\n')
        assert repair._source_tree_version() is None
        (tmp_path / "pyproject.toml").write_text(
            '[project]\nname = "fragments-h5"\nversion = "9.9.9"\n')
        assert repair._source_tree_version() == "9.9.9"

    def test_stale_install_refused_from_git_checkout(self, sentinel, out_dir, monkeypatch, capsys):
        """R3-2: git resolves (git: prefix passes) but the installed metadata is stale.
        Only the version-mismatch rule, fed by the real source-tree lookup, refuses."""
        from fragments_h5 import fragments_h5 as fh5_module
        import importlib.metadata
        monkeypatch.setattr(fh5_module, "_resolve_build_code_revision",
                            lambda: "git:v3.0.0-0-gabc1234")
        monkeypatch.setattr(importlib.metadata, "version", lambda name: "2.11.0")
        assert repair._source_tree_version() not in (None, "2.11.0")
        with pytest.raises(SystemExit) as exc:
            migrate_mapq_main([sentinel, "--apply", "--output-dir", out_dir])
        assert exc.value.code == 2
        assert "pyproject.toml says" in capsys.readouterr().err
        assert _dir_listing(out_dir) == []

    def _as_archive_copy(self, monkeypatch, installed):
        """A `git archive` copy: no git, so the resolver falls back to dist-editable."""
        from fragments_h5 import fragments_h5 as fh5_module
        import importlib.metadata
        monkeypatch.setattr(fh5_module, "_resolve_build_code_revision",
                            lambda: f"dist-editable:{installed}")
        monkeypatch.setattr(importlib.metadata, "version", lambda name: installed)

    def test_refreshed_editable_archive_copy_migrates(self, sentinel, out_dir, monkeypatch,
                                                      capsys):
        """R3-1 Option A: the source tree confirms dist-editable:X, so --apply writes."""
        source = repair._source_tree_version()
        assert source is not None
        self._as_archive_copy(monkeypatch, source)
        migrate_mapq_main([sentinel, "--apply", "--output-dir", out_dir])
        assert json.loads(capsys.readouterr().out)["status"] == "migrated"
        entry = self._entry(out_dir, sentinel)
        assert entry["code_revision"] == f"dist-editable:{source}"
        assert entry["version"] == source
        assert "provenance_problem" not in entry or entry["provenance_problem"] is None

    def test_stale_editable_archive_copy_refused(self, sentinel, out_dir, monkeypatch,
                                                 capsys):
        self._as_archive_copy(monkeypatch, "2.11.0")
        with pytest.raises(SystemExit) as exc:
            migrate_mapq_main([sentinel, "--apply", "--output-dir", out_dir])
        assert exc.value.code == 2
        err = capsys.readouterr().err
        assert "pyproject.toml says" in err and "wrong code" not in err
        assert _dir_listing(out_dir) == []

    def test_editable_without_source_tree_refused(self, sentinel, out_dir, monkeypatch,
                                                  capsys):
        self._as_archive_copy(monkeypatch, "3.0.0")
        monkeypatch.setattr(repair, "_source_tree_version", lambda: None)
        with pytest.raises(SystemExit) as exc:
            migrate_mapq_main([sentinel, "--apply", "--output-dir", out_dir])
        assert exc.value.code == 2
        assert "no source-tree pyproject.toml confirms" in capsys.readouterr().err
        assert _dir_listing(out_dir) == []

    def test_apply_refused_when_git_fails(self, sentinel, out_dir, monkeypatch, capsys):
        """The git step times out (as measured at 5.01 s under load) and the
        installed metadata disagrees with the source tree: --apply writes nothing."""
        from fragments_h5 import fragments_h5 as fh5_module

        def git_times_out(cmd, *a, **k):
            raise subprocess.TimeoutExpired(cmd, 5)

        monkeypatch.setattr(fh5_module.subprocess, "run", git_times_out)
        import importlib.metadata
        monkeypatch.setattr(importlib.metadata, "version", lambda name: "2.11.0")
        monkeypatch.setattr(repair, "_source_tree_version", lambda: "3.0.0")
        assert not (fh5_module._resolve_build_code_revision() or "").startswith("git:")
        before = compute_file_sha256(sentinel)
        with pytest.raises(SystemExit) as exc:
            migrate_mapq_main([sentinel, "--apply", "--output-dir", out_dir])
        assert exc.value.code == 2
        err = capsys.readouterr().err
        assert "refusing --apply" in err and "--allow-unverified-version" in err
        assert _dir_listing(out_dir) == []
        assert compute_file_sha256(sentinel) == before

    def test_library_apply_refused(self, sentinel, out_dir, monkeypatch):
        monkeypatch.setattr(repair, "_provenance_problem", lambda *a: "forced")
        with pytest.raises(repair.UnverifiedVersion, match="forced"):
            migrate_mapq_file(sentinel, os.path.join(out_dir, "m.h5"), apply=True)
        assert _dir_listing(out_dir) == []

    def test_dry_run_needs_no_provenance(self, sentinel, out_dir, monkeypatch, capsys):
        monkeypatch.setattr(repair, "_provenance_problem", lambda *a: "forced")
        migrate_mapq_main([sentinel, "--output-dir", out_dir])
        assert json.loads(capsys.readouterr().out)["status"] == "dry_run_would_migrate"

    def _entry(self, out_dir, sentinel):
        with h5py.File(os.path.join(out_dir, os.path.basename(sentinel)), "r") as f:
            return json.loads(f.attrs["_repair_history"])[-1]

    def test_override_is_recorded(self, sentinel, out_dir, monkeypatch, capsys):
        monkeypatch.setattr(repair, "_provenance_problem", lambda *a: "forced")
        migrate_mapq_main(
            [sentinel, "--apply", "--output-dir", out_dir, "--allow-unverified-version"]
        )
        assert json.loads(capsys.readouterr().out)["status"] == "migrated"
        entry = self._entry(out_dir, sentinel)
        assert entry["provenance_problem"] == "forced"
        assert entry["provenance_override"] is True

    def test_warn_policy_writes_and_records(self, sentinel, out_dir, monkeypatch, capsys):
        """The owner may soften the refusal to a warning by this one constant."""
        monkeypatch.setattr(repair, "_provenance_problem", lambda *a: "forced")
        monkeypatch.setattr(repair, "UNVERIFIED_VERSION_POLICY", "warn")
        migrate_mapq_main([sentinel, "--apply", "--output-dir", out_dir])
        entry = self._entry(out_dir, sentinel)
        assert entry["provenance_problem"] == "forced"
        assert entry["provenance_override"] is False

    def test_console_script_resolves(self):
        """pyproject's entry point names migrate_mapq_main.

        Read from pyproject.toml, not importlib.metadata: an editable install that was
        never refreshed (biomarker_env reports 2.11.0) has no such entry point.
        """
        root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        with open(os.path.join(root, "pyproject.toml")) as f:
            text = f.read()
        m = re.search(r'^migrate-fragments-h5-mapq\s*=\s*"([\w.]+):(\w+)"', text, re.M)
        assert m, "migrate-fragments-h5-mapq missing from [project.scripts]"
        import importlib
        target = getattr(importlib.import_module(m.group(1)), m.group(2))
        assert target is migrate_mapq_main

    def test_dry_run_cli_subprocess(self, sentinel):
        r = subprocess.run(
            [sys.executable, "-c",
             "import sys; from fragments_h5.repair import migrate_mapq_main; "
             "migrate_mapq_main(sys.argv[1:])", sentinel],
            capture_output=True, text=True, check=True,
        )
        report = json.loads(r.stdout)
        assert report["status"] == "dry_run_would_migrate"
