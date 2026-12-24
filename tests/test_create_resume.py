"""create-db never mixes its files with those of another database or of other input."""
import os

import pytest
from click.testing import CliRunner

from afquery import Database, preprocess
from afquery.cli import cli
from afquery.preprocess import ExistingDatabaseError, run_preprocess
from afquery.preprocess.ingest import IngestError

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


def test_temporary_files_of_another_database_are_not_used(make):
    make(tmp_dir=str(make.root / "tmp"), out="other")
    with pytest.raises(ExistingDatabaseError):
        make("cba", tmp_dir=str(make.root / "tmp"))


def test_unfinished_database_without_its_input_is_not_continued(make, monkeypatch):
    with monkeypatch.context() as m:
        _die(m, "_write_manifest")
        with pytest.raises(KeyboardInterrupt):
            make()
    (make.root / "db" / ".create_run.json").unlink()  # as left by afquery 0.8.0
    with pytest.raises(ExistingDatabaseError, match="another version"):
        make()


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
