"""create-db never mixes its files with those of another database or of other input."""
import contextlib
import os
import shutil
import threading

import duckdb
import pytest
from click.testing import CliRunner

from afquery import Database, preprocess
from afquery.cli import cli
from afquery.preprocess import ExistingDatabaseError, run_preprocess
from afquery.preprocess.ingest import IngestError
from afquery.preprocess.resume import Workspace

from test_variant_info import _write_vcf

CARRIED = {"a": 1000, "b": 2000, "c": 3000}


def _vcf(root, name, gt="0/1"):
    _write_vcf(root / f"{name}.vcf", name, [("chr1", CARRIED[name], "A", "C", gt)])


@pytest.fixture
def make(tmp_path):
    for name in CARRIED:
        _vcf(tmp_path, name)

    def make(names="abc", sex="female", out="db", **kwargs):
        manifest = tmp_path / "manifest.tsv"
        rows = [f"{n}\t{sex}\tWGS\t{tmp_path / n}.vcf\tx" for n in names]
        manifest.write_text("\n".join(["sample_name\tsex\ttech_name\tvcf_path\tphenotype_codes", *rows]) + "\n")
        run_preprocess(str(manifest), str(tmp_path / out), "GRCh38", threads=1, build_threads=1, **kwargs)
    make.root = tmp_path
    return make


def _carriers(root):
    db = Database(str(root / "db"))
    return {n: [c.sample_name for c in db.variant_info("chr1", pos)] for n, pos in CARRIED.items()}


def _die(monkeypatch, step):
    """Make create-db die at `step`, as if killed there."""
    def dead(*args, **kwargs):
        raise KeyboardInterrupt
    monkeypatch.setattr(preprocess, step, dead)


RIGHT = {n: [n] for n in CARRIED}


def test_finished_database_is_only_replaced_with_force(make):
    make()
    before = {p: p.read_bytes() for p in (make.root / "db").rglob("*") if p.is_file()}
    with pytest.raises(ExistingDatabaseError, match="--force"):
        make("cba")
    assert {p: p.read_bytes() for p in (make.root / "db").rglob("*") if p.is_file()} == before
    make("cba", force=True)
    assert _carriers(make.root) == RIGHT


def test_cli_reports_it_without_a_traceback(make):
    make()
    result = CliRunner().invoke(cli, [
        "create-db", "--manifest", str(make.root / "manifest.tsv"),
        "--output-dir", str(make.root / "db"), "--genome-build", "GRCh38"])
    assert result.exit_code == 1 and "already holds a database" in result.output


@pytest.mark.parametrize("step", ["consolidate_temp_files", "build_all_parquets", "_write_manifest"])
def test_same_input_resumes_and_other_input_does_not(make, monkeypatch, step):
    with monkeypatch.context() as m:
        _die(m, step)
        with pytest.raises(KeyboardInterrupt):
            make()
    for other in (dict(names="cba"), dict(names="ab"), dict(sex="male"), dict(min_dp=5)):
        with pytest.raises(ExistingDatabaseError, match="--force"):
            make(**other)
    make()
    assert _carriers(make.root) == RIGHT
    assert not (make.root / "db" / ".create_run.json").exists()


def test_vcf_that_was_read_cannot_change(make, monkeypatch):
    with monkeypatch.context() as m:
        _die(m, "consolidate_temp_files")
        with pytest.raises(KeyboardInterrupt):
            make()
    _vcf(make.root, "b", "1/1")
    os.utime(make.root / "b.vcf", ns=(1, 1))
    with pytest.raises(ExistingDatabaseError, match="sample b has changed"):
        make()


def test_vcf_that_failed_can_be_corrected(make):
    (make.root / "b.vcf").write_text("not a VCF\n")
    with pytest.raises(IngestError):
        make()
    _vcf(make.root, "b")
    make()
    assert _carriers(make.root) == RIGHT


def test_databases_can_share_a_temporary_directory(make):
    tmp = make.root / "tmp"
    tmp.mkdir()
    (tmp / "sample_0.parquet").write_text("of the user")
    make(tmp_dir=str(tmp), out="other")
    make("cba", tmp_dir=str(tmp))
    make("abc", tmp_dir=str(tmp), force=True)
    assert _carriers(make.root) == RIGHT
    assert [p.name for p in tmp.iterdir()] == ["sample_0.parquet"]


def test_resuming_needs_the_same_temporary_directory(make, monkeypatch):
    with monkeypatch.context() as m:
        _die(m, "consolidate_temp_files")
        with pytest.raises(KeyboardInterrupt):
            make(tmp_dir=str(make.root / "tmp"))
    with pytest.raises(ExistingDatabaseError, match="same --tmp-dir"):
        make()
    make(tmp_dir=str(make.root / "tmp"))
    assert _carriers(make.root) == RIGHT


@pytest.mark.parametrize("force", [True, False])
@pytest.mark.parametrize("step", ["ingest_all", "build_all_parquets"])
def test_workers_of_a_killed_run_cannot_write_into_the_next(make, monkeypatch, step, force):
    """They outlive a parent that gets SIGKILL and finish what they were doing."""
    late = []

    def dead(*args, **kwargs):
        late.append((args, kwargs))
        raise KeyboardInterrupt

    original = getattr(preprocess, step)
    with monkeypatch.context() as m:
        m.setattr(preprocess, step, dead)
        with pytest.raises(KeyboardInterrupt):
            make("abc")
    [(args, kwargs)] = late

    consolidate = preprocess.consolidate_temp_files

    def meanwhile(*a, **k):
        with contextlib.suppress(OSError, IngestError, duckdb.Error):
            original(*args, **kwargs)
        return consolidate(*a, **k)

    # Without --force a run that got past the ingestion does not consolidate again
    again = force or step == "ingest_all"
    if again:
        monkeypatch.setattr(preprocess, "consolidate_temp_files", meanwhile)
    make("cba" if force else "abc", force=force)
    assert _carriers(make.root) == RIGHT
    if not again:
        with contextlib.suppress(OSError, duckdb.Error):
            original(*args, **kwargs)
        assert _carriers(make.root) == RIGHT


def test_repeated_record_with_three_copies_in_any_order(make):
    for records in (["1/1/1", "1"], ["1", "1/1/1"]):
        _write_vcf(make.root / "a.vcf", "a", [("chrX", 50_000_000, "A", "C", gt) for gt in records])
        _write_vcf(make.root / "b.vcf", "b", [("chrX", 50_000_000, "A", "C", "1")])
        make("ab", sex="male", force=True)
        [r] = Database(str(make.root / "db")).query("chrX", 50_000_000)
        assert (r.AC, r.AN, r.N_FAIL) == (1, 1, 1)


def test_unfinished_database_of_an_older_version_is_not_continued(make):
    bucket = make.root / "db" / "variants" / "chr1" / "bucket_0.parquet"
    bucket.parent.mkdir(parents=True)
    bucket.write_text("")
    with pytest.raises(ExistingDatabaseError, match="cannot continue"):
        make()


@pytest.mark.parametrize("last", ["variants", "capture", "metadata.sqlite", "manifest.json"])
def test_killed_while_publishing(make, monkeypatch, last):
    put = Workspace._put

    def dies_after(self, name):
        put(self, name)
        if name == last:
            raise KeyboardInterrupt

    with monkeypatch.context() as m:
        m.setattr(Workspace, "_put", dies_after)
        with pytest.raises(KeyboardInterrupt):
            make()
    if last == "manifest.json":
        assert _carriers(make.root) == RIGHT  # complete, only not cleaned up
        # What is left of that run must not be continued after replacing the database
        with monkeypatch.context() as m:
            m.setattr(shutil, "rmtree", lambda *a, **k: (_ for _ in ()).throw(KeyboardInterrupt))
            with pytest.raises(KeyboardInterrupt):
                make("cba", force=True)
        with pytest.raises(ExistingDatabaseError):
            make()
        make(force=True)
    else:
        with pytest.raises(ExistingDatabaseError, match="another manifest"):
            make("cba")
        make()
    assert _carriers(make.root) == RIGHT


@pytest.mark.parametrize("force", [True, False])
def test_two_at_the_same_time(make, monkeypatch, force):
    """The second starts when the first is about to publish."""
    publish = Workspace.publish

    def overtaken(self):
        monkeypatch.setattr(Workspace, "publish", publish)
        make("cba" if force else "abc", force=force)
        publish(self)

    monkeypatch.setattr(Workspace, "publish", overtaken)
    with pytest.raises((ExistingDatabaseError, OSError)):
        make("abc")
    assert _carriers(make.root) == RIGHT


PUBLISHED = ["variants", "capture", "metadata.sqlite", "manifest.json"]


@pytest.mark.parametrize("name", PUBLISHED)
def test_replaced_while_publishing(make, monkeypatch, name):
    """The second runs from start to end while the first is putting files in place."""
    put = Workspace._put

    def overtaken(self, current):
        if current == name:
            monkeypatch.setattr(Workspace, "_put", put)
            make("cba", force=True)
        put(self, current)

    monkeypatch.setattr(Workspace, "_put", overtaken)
    with pytest.raises((ExistingDatabaseError, OSError)):
        make("abc")
    assert _carriers(make.root) == RIGHT


@pytest.mark.parametrize("name", PUBLISHED)
def test_publishing_while_the_next_run_discards(make, monkeypatch, name):
    """The first goes on publishing while the second is deleting what it finds."""
    put, rmtree = Workspace._put, shutil.rmtree
    waiting, go_on, finished = (threading.Event() for _ in range(3))
    errors = []

    def slow_put(self, current):
        if threading.current_thread() is first and current == name:
            waiting.set()
            assert go_on.wait(60)
        put(self, current)

    def slow_rmtree(*args, **kwargs):
        if threading.current_thread() is not first and not go_on.is_set():
            go_on.set()
            assert finished.wait(60)
        rmtree(*args, **kwargs)

    def run_first():
        try:
            make("abc")
        except (ExistingDatabaseError, OSError) as e:
            errors.append(e)
        finally:
            finished.set()

    first = threading.Thread(target=run_first)
    monkeypatch.setattr(Workspace, "_put", slow_put)
    monkeypatch.setattr(shutil, "rmtree", slow_rmtree)
    first.start()
    assert waiting.wait(60)
    try:
        make("cba", force=True)
    except (ExistingDatabaseError, OSError) as e:
        errors.append(e)
    first.join()
    try:
        carriers = _carriers(make.root)
    except FileNotFoundError:
        assert errors  # no database at all, and it was reported
    else:
        assert carriers == RIGHT


def test_force_that_dies_leaves_no_readable_database(make, monkeypatch):
    make()
    with monkeypatch.context() as m:
        _die(m, "build_all_parquets")
        with pytest.raises(KeyboardInterrupt):
            make("cba", force=True)
    with pytest.raises(FileNotFoundError):
        Database(str(make.root / "db"))
    make("cba")
    assert _carriers(make.root) == RIGHT
