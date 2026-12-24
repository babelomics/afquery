"""An interrupted update must leave a database that answers right or not at all."""
import errno
import json
import os
import shutil
import sqlite3
import subprocess
import sys
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from click.testing import CliRunner
from pyroaring import BitMap

import afquery.preprocess.transaction as transaction
import afquery.preprocess.update as update
from afquery import storage
from afquery.bitmaps import deserialize, serialize
from afquery.cli import cli
from afquery.database import Database
from afquery.preprocess import run_preprocess
from afquery.preprocess.update import (
    UpdateError, add_samples, check_database, recover_update, remove_samples,
)

DRIVER = Path(__file__).parent / "interrupt_driver.py"

BITMAPS = ("het_bitmap", "hom_bitmap", "fail_bitmap", "filtered_bitmap", "quality_pass_bitmap")

SHARED = [("chr1", 1500, "0/1"), ("chr1", 2_500_000, "1/1"), ("chr2", 1500, "0/1")]


def _vcf(path, calls):
    lines = ["##fileformat=VCFv4.2",
             '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS"]
    lines += [f"{c}\t{p}\t.\tA\tT\t.\tPASS\t.\tGT\t{gt}" for c, p, gt in calls]
    path.write_text("\n".join(lines) + "\n")


def _manifest(work, name, samples):
    lines = ["sample_name\tsex\ttech_name\tvcf_path\tphenotype_codes\tpadding_bp"]
    for sample, tech, padding, calls in samples:
        _vcf(work / f"{sample}.vcf", calls)
        lines.append(f"{sample}\tfemale\t{tech}\t{sample}.vcf\tP\t{padding}")
    (work / name).write_text("\n".join(lines) + "\n")


@pytest.fixture(scope="module")
def work(tmp_path_factory):
    work = tmp_path_factory.mktemp("interrupted")
    (work / "beds").mkdir()
    for kit in ("kit", "kit2"):
        (work / "beds" / f"{kit}.bed").write_text(
            "chr1\t999\t2000\nchr1\t2499000\t2501000\nchr2\t999\t2000\nchr3\t999\t2000\n")
    _manifest(work, "db.tsv", [
        ("w", "WGS", "", SHARED + [("chr1", 990, "0/1")]),
        ("w2", "WGS", "", [("chr2", 1700, "0/1")]),
        ("a", "kit", "", SHARED[:2] + [("chr2", 1600, "0/1")]),
        ("b", "kit", "", SHARED[1:]),
    ])
    # An existing kit, with the first padded sample, a new kit and a new chromosome
    _manifest(work, "add.tsv", [
        ("c", "kit", 50, SHARED + [("chr1", 990, "1/1"), ("chr1", 1800, "0/1")]),
        ("d", "kit2", "", [("chr1", 1500, "0/1"), ("chr3", 1500, "0/1")]),
    ])
    # It carries nothing else, so any other call it shows was somebody else's
    _manifest(work, "next.tsv", [("n", "kit", "", [("chr2", 1900, "0/1")])])
    # A WGS sample does not make other chromosomes be read again
    _manifest(work, "wgs.tsv", [("n2", "WGS", "", [("chr2", 1900, "0/1")])])
    run_preprocess(str(work / "db.tsv"), str(work / "db"), "GRCh38",
                   bed_dir=str(work / "beds"), threads=1, min_covered=2)
    # A database with bits to clear, as releases before 0.9.0 could leave them
    shutil.copytree(work / "db", work / "db_dirty")
    for path in storage.iter_variant_parquets(work / "db_dirty" / "variants"):
        _set_bit(path, 77)
    manifest = json.loads((work / "db_dirty" / "manifest.json").read_text())
    manifest["next_sample_id"] = 100
    (work / "db_dirty" / "manifest.json").write_text(json.dumps(manifest))
    return work


def _set_bit(path, sample_id, *columns, clear=False, intersect=False):
    ids = sample_id if isinstance(sample_id, BitMap) else BitMap([sample_id])
    table = pq.read_table(path)
    for name in columns or ("het_bitmap",):
        old = [deserialize(b) for b in table[name].to_pylist()]
        new = [bm & ids if intersect else bm - ids if clear else bm | ids for bm in old]
        index = table.schema.get_field_index(name)
        table = table.set_column(index, table.schema.field(index),
                                 pa.array([serialize(bm) for bm in new], type=pa.large_binary()))
    pq.write_table(table, path)


@pytest.fixture
def db(work, tmp_path):
    shutil.copytree(work / "db", tmp_path / "db")
    return str(tmp_path / "db")


def _add(work, db, manifest="add.tsv", **kwargs):
    kwargs = {"threads": 1, "bed_dir": str(work / "beds"), **kwargs}
    return add_samples(db, str(work / manifest), **kwargs)


def _contents(db):
    return {str(p.relative_to(db)): p.read_bytes() for p in sorted(Path(db).rglob("*"))
            if p.is_file()}


@pytest.mark.parametrize("mode", ["kill", "error"])
@pytest.mark.parametrize("operation", ["add", "remove", "compact", "metadata"])
def test_interrupted_at_every_step(work, operation, mode):
    # The steps are shared out among several processes, only to save time
    n = max(1, min(8, len(os.sched_getaffinity(0))))
    drivers = [
        subprocess.Popen(
            [sys.executable, str(DRIVER), str(work), operation, mode, str(first), str(n)],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        for first in range(1, n + 1)
    ]
    outputs = [d.communicate() for d in drivers]
    assert not any(d.returncode for d in drivers), outputs
    reports = [json.loads(out.splitlines()[-1]) for out, _ in outputs]
    assert [p for r in reports for p in r["problems"]] == []
    assert sum(r["steps"] for r in reports) > 3
    if operation in ("add", "remove"):
        for state in ("before", "refused"):
            assert sum(r["seen"][state] for r in reports) > 5


@pytest.fixture
def interrupted_db(work, db, monkeypatch):
    """Killed after the commit, with some files already in place."""
    original = os.replace

    def replace(source, target):
        if "chr2" in str(target):    # after those of chr1
            raise KeyboardInterrupt
        original(source, target)

    with monkeypatch.context() as m:
        m.setattr(transaction.os, "replace", replace)
        with pytest.raises(KeyboardInterrupt):
            _add(work, db)
    assert storage.update_pending(db)
    return db


@pytest.mark.parametrize("args", [
    ["query", "--locus", "chr1:1500"],
    ["dump"],
    ["info"],
    ["variant-info", "--locus", "chr1:1500"],
])
def test_cli_refuses_a_half_applied_database(interrupted_db, args):
    result = CliRunner().invoke(cli, [args[0], "--db", interrupted_db, *args[1:]])
    assert result.exit_code == 1
    assert "Error: An update of" in result.output and "--recover" in result.output


def test_check_reports_a_half_applied_database(interrupted_db):
    results = check_database(interrupted_db)
    assert [r.severity for r in results] == ["error"] and "--recover" in results[0].message


def test_older_releases_cannot_open_a_half_applied_database(interrupted_db):
    # They read this file first and know nothing about the marker
    assert not Path(interrupted_db, "manifest.json").exists()


def test_cli_recover(work, interrupted_db):
    run = lambda: CliRunner().invoke(cli, ["update-db", "--db", interrupted_db, "--recover"])  # noqa: E731
    result = run()
    assert result.exit_code == 0 and "Completed the interrupted update." in result.output
    assert {s["sample_name"] for s in Database(interrupted_db).list_samples()} == set("wabcd") | {"w2"}
    assert "No interrupted update found." in run().output


def test_create_db_does_not_mix_with_an_interrupted_update(work, interrupted_db):
    def create(force):
        run_preprocess(str(work / "next.tsv"), interrupted_db, "GRCh38",
                       bed_dir=str(work / "beds"), threads=1, force=force)

    with pytest.raises(storage.InterruptedUpdateError, match="--force"):
        create(False)
    create(True)
    assert not recover_update(interrupted_db)
    assert [s["sample_name"] for s in Database(interrupted_db).list_samples()] == ["n"]


def test_failed_update_leaves_every_file_as_it_was(work, db, monkeypatch):
    before = _contents(db)
    monkeypatch.setattr("afquery.preprocess.update._regenerate_precomputed_bitmaps",
                        lambda con: 1 / 0)
    with pytest.raises(ZeroDivisionError):
        _add(work, db)
    with pytest.raises(ZeroDivisionError):
        remove_samples(db, ["a"])
    assert _contents(db) == before


@pytest.mark.skipif(os.geteuid() == 0, reason="root can write anywhere")
@pytest.mark.parametrize("directory", ["capture", "variants", "variants/chr2", "."])
def test_unwritable_directory_is_reported_before_changing_anything(
        work, db, monkeypatch, directory):
    before = _contents(db)
    ingested = []
    original = update.ingest_all
    monkeypatch.setattr(update, "ingest_all", lambda *a, **k: (ingested.append(1), original(*a, **k)))
    path = Path(db, directory)
    path.chmod(0o555)
    try:
        with pytest.raises(UpdateError, match="Cannot write"):
            _add(work, db)
        # Every chromosome is only known after reading the VCFs
        assert bool(ingested) == (directory == "variants/chr2")
        with pytest.raises(UpdateError, match="Cannot write"):
            remove_samples(db, ["a"])
    finally:
        path.chmod(0o755)
    assert _contents(db) == before
    _add(work, db)


OPERATIONS = {
    "remove": ["update-db", "--remove-samples", "a"],
    "metadata": ["update-db", "--update-sample", "a", "--set-sex", "male"],
    "compact": ["update-db", "--compact"],
    "version": ["version", "set", "7"],
}


def _fails_cleanly(db, args, expected=""):
    before = Database(db).query_region("chr1", 1, 3_000_000)
    result = CliRunner().invoke(cli, [*args, "--db", db])
    assert result.exit_code == 1 and isinstance(result.exception, SystemExit), result
    assert result.output.splitlines()[-1].startswith("Error: ") and expected in result.output
    return before


@pytest.mark.parametrize("operation", OPERATIONS)
def test_full_disk_is_reported(work, tmp_path, monkeypatch, operation):
    db = str(tmp_path / "db")
    shutil.copytree(work / "db_dirty", db)
    names = {p for p in _contents(db)}

    def fail(*args, **kwargs):
        raise OSError(errno.ENOSPC, "No space left on device")

    with monkeypatch.context() as m:
        m.setattr(transaction.os, "fsync", fail)
        before = _fails_cleanly(db, OPERATIONS[operation], "No space left on device")
    assert set(_contents(db)) == names    # no temporary files
    assert Database(db).query_region("chr1", 1, 3_000_000) == before


@pytest.mark.skipif(os.geteuid() == 0, reason="root can write anywhere")
@pytest.mark.parametrize("operation", OPERATIONS)
def test_read_only_database_is_reported(work, tmp_path, operation):
    db = tmp_path / "db"
    shutil.copytree(work / "db_dirty", db)
    paths = [db, *db.rglob("*")]
    try:
        for writable in ((), (db / "metadata.sqlite", db)):    # all, or only variants/
            if writable and operation in ("metadata", "version"):
                continue
            for p in paths:
                p.chmod((0o755 if p.is_dir() else 0o644) if p in writable
                        else (0o555 if p.is_dir() else 0o444))
            _fails_cleanly(str(db), OPERATIONS[operation])
    finally:
        for p in paths:
            p.chmod(0o755 if p.is_dir() else 0o644)


def test_full_disk_while_recovering(work, interrupted_db, monkeypatch):
    def fail(*args):
        raise sqlite3.OperationalError("database or disk is full")

    with monkeypatch.context() as m:
        m.setattr(transaction, "_apply", fail)
        result = CliRunner().invoke(cli, ["update-db", "--db", interrupted_db, "--recover"])
    assert result.exit_code == 1 and isinstance(result.exception, SystemExit)
    assert "disk is full" in result.output and "--recover" in result.output
    assert recover_update(interrupted_db)


def test_compact_deletes_files_left_by_another(db):
    leftover = Path(db, "variants", "chr1", "bucket_0.parquet.tmp")
    leftover.write_text("")
    Database(db).compact()
    assert not leftover.exists()


def test_updates_exclude_each_other(work, db, monkeypatch):
    original = sqlite3.connect
    monkeypatch.setattr(transaction.sqlite3, "connect", lambda p: original(p, timeout=0.1))
    with transaction.exclusive_access(db):
        assert Database(db).query("chr1", 1500)    # queries are not blocked
        with pytest.raises(UpdateError, match="Another update is running"):
            _add(work, db)
    _add(work, db)


@pytest.mark.parametrize("parallel", [False, True])
@pytest.mark.parametrize("chrom", ["chr1", "chr2"])    # wgs.tsv only touches chr2
def test_calls_left_by_an_older_release_are_not_inherited(work, db, monkeypatch, chrom, parallel):
    if parallel:
        monkeypatch.setattr(update, "_PARALLEL_SCAN_BYTES", 0)
    # What 0.8.0 left when killed between merging and registering the samples
    next_id = len(Database(db).list_samples())
    _set_bit(storage.bucket_path(Path(db, "variants"), chrom, 0), next_id)
    before = _contents(db)
    with pytest.raises(UpdateError, match="--compact"):
        _add(work, db, "wgs.tsv", threads=2)
    assert _contents(db) == before
    Database(db).compact()
    _add(work, db, "wgs.tsv")
    calls = [(c, r.variant.pos) for c in ("chr1", "chr2")
             for r in Database(db).query_region(c, 1, 3_000_000)
             if any(s.sample_name == "n2" and s.genotype != "no_coverage"
                    for s in Database(db).variant_info(c, r.variant.pos))]
    assert calls == [("chr2", 1900)]


def _messages(db):
    return [(r.severity, r.message) for r in check_database(db) if r.severity != "info"]


@pytest.mark.parametrize("column", ["het_bitmap", "fail_bitmap", "filtered_bitmap"])
def test_check_reports_unregistered_calls(db, column):
    assert _messages(db) == []
    next_id = len(Database(db).list_samples())
    _set_bit(storage.bucket_path(Path(db, "variants"), "chr2", 0), next_id, column)
    [(severity, message)] = _messages(db)
    assert severity == "error" and "calls of 1 sample(s)" in message and "--compact" in message
    Database(db).compact()
    assert _messages(db) == []


def test_check_warns_about_unregistered_calls_that_nobody_can_inherit(work, tmp_path):
    shutil.copytree(work / "db_dirty", tmp_path / "db")
    [(severity, message)] = _messages(str(tmp_path / "db"))
    assert severity == "warning" and "--compact" in message


def test_check_warns_about_samples_without_calls(db):
    # What 0.8.0 left when killed while removing a sample
    for path in storage.iter_variant_parquets(Path(db, "variants")):
        _set_bit(path, 1, *BITMAPS, clear=True)
    [(severity, message)] = _messages(db)
    assert severity == "warning" and message.startswith("1 sample(s) have no calls at all: w2.")


def test_compact_of_an_older_release_does_no_harm(work, interrupted_db, tmp_path):
    """0.8.0 rewrites the files before failing for lack of a manifest."""
    con = sqlite3.connect(Path(interrupted_db, "metadata.sqlite"))
    active = BitMap(r[0] for r in con.execute("SELECT sample_id FROM samples"))
    con.close()
    for path in storage.iter_variant_parquets(Path(interrupted_db, "variants")):
        _set_bit(path, active, *BITMAPS, intersect=True)
    recover_update(interrupted_db)
    whole = tmp_path / "whole"
    shutil.copytree(work / "db", whole)
    _add(work, str(whole))
    for chrom in ("chr1", "chr2", "chr3"):
        assert Database(interrupted_db).query_region(chrom, 1, 3_000_000) == Database(
            str(whole)).query_region(chrom, 1, 3_000_000)


def _reads(database, tmp_path):
    vcf = tmp_path / "in.vcf"
    _vcf(vcf, SHARED)
    return {
        "query": lambda: database.query("chr1", 1500),
        "query_batch": lambda: database.query_batch("chr1", [(1500, "A", "T")]),
        "query_batch_multi": lambda: database.query_batch_multi([("chr1", 1500, "A", "T")]),
        "query_region": lambda: database.query_region("chr1", 1, 2000),
        "query_region_multi": lambda: database.query_region_multi([("chr1", 1, 2000)]),
        "variant_info": lambda: database.variant_info("chr1", 1500),
        "dump": lambda: database.dump(str(tmp_path / "out.csv"), n_workers=1),
        "annotate_vcf": lambda: database.annotate_vcf(str(vcf), str(tmp_path / "out.vcf"),
                                                      n_workers=1),
        "info": database.info,
    }


@pytest.mark.parametrize("change", ["add", "remove", "metadata"])
def test_open_database_refuses_after_an_update(work, db, tmp_path, change):
    reads = _reads(Database(db), tmp_path)
    for read in reads.values():
        read()
    if change == "add":
        _add(work, db, "next.tsv")
    elif change == "remove":
        remove_samples(db, ["a"])
    else:
        update.update_sample_metadata(
            db, [{"sample_name": "a", "field": "sex", "new_value": "male"}])
    for name, read in reads.items():
        with pytest.raises(storage.InterruptedUpdateError, match="Open it again"):
            pytest.fail(f"{name}: {read()}")
    for read in _reads(Database(db), tmp_path).values():
        read()


def test_open_database_works_after_compact(work, tmp_path):
    db = tmp_path / "db"
    shutil.copytree(work / "db_dirty", db)
    database = Database(str(db))
    before = database.query_region("chr1", 1, 3_000_000)
    Database(str(db)).compact()
    assert database.query_region("chr1", 1, 3_000_000) == before


def test_update_during_a_query(work, db, monkeypatch):
    from afquery.query import QueryEngine
    database = Database(db)
    original = QueryEngine.query_region

    def query_region(self, *args):
        remove_samples(db, ["a"])
        return original(self, *args)

    monkeypatch.setattr(QueryEngine, "query_region", query_region)
    with pytest.raises(storage.InterruptedUpdateError, match="Open it again"):
        database.query_region("chr1", 1, 3_000_000)


def test_opening_a_database_during_an_update(work, db, monkeypatch):
    """The old manifest and the new samples must not be combined."""
    from afquery import query
    original = query.load_sample_padding

    def load(con):
        monkeypatch.undo()
        _add(work, db, "next.tsv")
        return original(con)

    monkeypatch.setattr(query, "load_sample_padding", load)
    with pytest.raises(storage.InterruptedUpdateError, match="Try again"):
        Database(db)
    assert Database(db).info()["sample_count"] == 5


def test_update_of_something_else(work, tmp_path):
    with pytest.raises(UpdateError, match="is not an afquery database"):
        _add(work, str(tmp_path))
    assert list(tmp_path.iterdir()) == []


def test_metadata_is_copied_exactly(work, db):
    _add(work, db)
    copies = []
    for path in (Path(db, "metadata.sqlite"), Path(db, "again.sqlite")):
        if path.name == "again.sqlite":
            con = sqlite3.connect(path)
            con.execute("BEGIN")
            transaction._copy_contents(Path(db, "metadata.sqlite"), con)
            con.commit()
            con.close()
        con = sqlite3.connect(path)
        copies.append(sorted(con.iterdump()))
        con.close()
    assert copies[0] == copies[1]


def test_databases_keep_their_format(work, db):
    _add(work, db)
    remove_samples(db, ["d"])
    names = {p.split("/")[0] for p in _contents(db)}
    assert names == {"manifest.json", "metadata.sqlite", "capture", "variants"}
    assert {r[0] for r in sqlite3.connect(f"{db}/metadata.sqlite").execute(
        "SELECT name FROM sqlite_master WHERE type = 'table'")} == {
        "samples", "technologies", "sample_phenotype", "precomputed_bitmaps", "changelog",
        "sqlite_sequence"}


def test_tmp_dir_is_created(work, db, tmp_path):
    tmp_dir = tmp_path / "not" / "there"
    _add(work, db, tmp_dir=str(tmp_dir))
    assert Database(db).info()["sample_count"] == 6
    assert list(tmp_dir.iterdir()) == []


def test_tmp_dir_that_cannot_be_used(work, db, tmp_path):
    (tmp_path / "file").write_text("")
    before = _contents(db)
    with pytest.raises(UpdateError, match="Cannot use .*file for temporary files"):
        _add(work, db, tmp_dir=str(tmp_path / "file"))
    assert _contents(db) == before


def test_tmp_dir_with_files_of_another_update(work, db, tmp_path):
    """They used to be merged too, under sample_ids that nobody had yet."""
    other = tmp_path / "other"
    shutil.copytree(db, other)
    tmp_dir = tmp_path / "tmp"
    tmp_dir.mkdir()
    from afquery.preprocess.ingest import _ingest_worker
    for sample_id in (4, 5):    # as left by an update of two samples that failed
        _ingest_worker((sample_id, str(work / "c.vcf"), str(tmp_dir), "female", "GRCh38"))
    _add(work, db, "next.tsv", tmp_dir=str(tmp_dir))
    _add(work, str(other), "next.tsv")
    for chrom in ("chr1", "chr2"):
        assert Database(db).query_region(chrom, 1, 3_000_000) == Database(
            str(other)).query_region(chrom, 1, 3_000_000)
