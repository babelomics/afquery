"""DuckDB is opened with the threads each command may use, never with one per core."""
import os
from pathlib import Path

import duckdb
import pytest

from afquery import storage
from afquery.database import Database
from afquery.preprocess.build import build_all_parquets, consolidate_temp_files, get_chroms_in_temp_files

from test_preprocess import _write_parquet
from test_variant_info import _build_db, _write_vcf

REAL_CONNECT = duckdb.connect
RECORDS = [("chr1", 5000, "G", "A", "0/1"), ("chr2", 7000, "C", "T", "0/1")]


@pytest.fixture(scope="module")
def db_path(tmp_path_factory):
    db = _build_db(tmp_path_factory.mktemp("threads"), [("S0", "female", "WGS", RECORDS)])
    return str(db._path)


@pytest.fixture
def opened(monkeypatch):
    """Threads of every connection opened in this process, as given when connecting."""
    seen = []

    def connect(*args, config=None, **kwargs):
        seen.append((config or {}).get("threads"))
        return REAL_CONNECT(*args, config=config or {}, **kwargs)

    monkeypatch.setattr(duckdb, "connect", connect)
    return seen


def test_connect_sets_the_threads():
    for threads in (1, 3):
        con = storage.connect(threads)
        assert con.execute("SELECT current_setting('threads')").fetchone() == (threads,)
        con.close()


@pytest.mark.skipif(not Path("/proc/self/task").is_dir(), reason="needs /proc")
def test_connect_starts_no_other_threads():
    before = len(os.listdir("/proc/self/task"))
    con = storage.connect(1)
    con.execute("SELECT 1").fetchall()
    assert len(os.listdir("/proc/self/task")) <= before + 1
    con.close()


def test_single_position_uses_one_thread(db_path, opened):
    db = Database(db_path)
    assert len(db.query(chrom="chr1", pos=5000)) == 1
    assert len(db.variant_info(chrom="chr1", pos=5000)) == 1
    assert opened == [1, 1]


def test_scans_use_a_few_threads(db_path, opened):
    db = Database(db_path)
    assert len(db.query_region("chr1", 1, 10_000)) == 1
    assert len(db.query_batch("chr1", [(5000, "G", "A")])) == 1
    assert opened == [storage.SCAN_THREADS] * 2
    assert storage.SCAN_THREADS <= 8


def test_annotate_and_dump_use_one_thread_per_worker(db_path, opened, tmp_path):
    vcf = tmp_path / "in.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1>\n##contig=<ID=chr2>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t5000\t.\tG\tA\t.\tPASS\t.\nchr2\t7000\t.\tC\tT\t.\tPASS\t.\n")
    db = Database(db_path)
    db.annotate_vcf(str(vcf), str(tmp_path / "out.vcf"), n_workers=1)
    db.dump(output=str(tmp_path / "out.csv"), n_workers=1)
    assert opened == [1] * 4


def test_build_is_limited_when_connecting(opened, tmp_path):
    _write_parquet(tmp_path / "sample_0.parquet", [("chr1", 5, "A", "T", 1, 0)])
    assert get_chroms_in_temp_files(str(tmp_path)) == ["chr1"]
    assert opened == [storage.SCAN_THREADS]
    consolidated = consolidate_temp_files(str(tmp_path), threads=3)
    assert opened[1:] == [3]
    (tmp_path / "variants").mkdir()
    # The buckets are listed here and built in other processes
    build_all_parquets(str(tmp_path), str(tmp_path / "variants"), n_workers=1,
                       consolidated_path=consolidated)
    assert opened[2:] == [1]


def test_update_is_limited_when_connecting(opened, tmp_path):
    from afquery.preprocess.update import add_samples

    db = _build_db(tmp_path, [("S0", "female", "WGS", RECORDS)])
    _write_vcf(tmp_path / "S1.vcf", "S1", RECORDS)
    manifest = tmp_path / "add.tsv"
    manifest.write_text("sample_name\tsex\ttech_name\tvcf_path\tphenotype_codes\n"
                        f"S1\tmale\tWGS\t{tmp_path / 'S1.vcf'}\tE11.9\n")
    del opened[:]
    add_samples(str(db._path), str(manifest), threads=2)
    assert opened == [2, 2, 2]  # the chromosomes found, then one merge for each
    [r] = Database(str(db._path)).query("chr1", 5000)
    assert (r.AC, r.AN) == (2, 4)
