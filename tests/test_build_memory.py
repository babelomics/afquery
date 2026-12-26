"""The genotypes are split to fit in memory, without changing the database."""
import random
import shutil

import duckdb
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from pyroaring import BitMap

from afquery.bitmaps import serialize
from afquery.preprocess import build, run_preprocess
from afquery.preprocess.build import (
    build_all_parquets, build_chromosome_parquet, consolidate_temp_files,
)
from afquery.preprocess.ingest import INGEST_SCHEMA
from afquery.preprocess.update import add_samples

from test_variant_info import _write_vcf

N_SAMPLES = 40
CHROMS = ("chr1", "chrX", "chrY", "chrM")
FILTERS = {
    "none": {},
    "quality": {"min_dp": 20, "min_gq": 30, "min_qual": 40.5},
    "all": {"min_dp": 10, "min_gq": 10, "min_qual": 20.0, "min_covered": 2},
}


def _calls(seed: int) -> list[tuple]:
    """Random calls. Alleles that share a position and ALT are not repeated with another
    REF, because DuckDB leaves the order of such rows open."""
    rng = random.Random(seed)
    maybe = lambda value: None if rng.random() < 0.2 else value
    rows = []
    for chrom in CHROMS:
        for pos in rng.sample(range(1, 3000), 25) + rng.sample(range(999_990, 1_000_010), 8):
            for alt in rng.sample(["A", "C", "G", "T", "AT", "ATTG"], rng.randint(1, 5)):
                carriers = rng.sample(range(N_SAMPLES), rng.choice([1, 2, 5, N_SAMPLES]))
                rows += [
                    (chrom, pos, "N", alt, rng.choice([0, 1, 1, 2]), sample, rng.random() < 0.9,
                     maybe(rng.randint(0, 60)), maybe(rng.randint(0, 99)), maybe(rng.uniform(0, 99)))
                    for sample in carriers
                ]
    rng.shuffle(rows)
    return rows


@pytest.fixture
def ingested(tmp_path):
    rows = _calls(1)
    work = tmp_path / "work"
    work.mkdir()
    for i in range(3):
        columns = zip(*rows[i::3])
        table = pa.table([pa.array(c, f.type) for c, f in zip(columns, INGEST_SCHEMA)], schema=INGEST_SCHEMA)
        pq.write_table(table, work / f"sample_{i}.parquet")
    return work


def _files(directory) -> dict[str, bytes]:
    return {str(p.relative_to(directory)): p.read_bytes() for p in directory.rglob("*") if p.is_file()}


@pytest.fixture
def copies(monkeypatch):
    """Number of parts of each set of calls that was split."""
    from afquery.preprocess import genotypes
    seen = []
    split = genotypes._split_positions

    def spy(*args):
        parts = split(*args)
        seen.append(len(parts))
        return parts
    monkeypatch.setattr(genotypes, "_split_positions", spy)
    return seen


def _set_part(monkeypatch, calls):
    monkeypatch.setattr("afquery.preprocess.genotypes.MAX_PART_CALLS", calls)


@pytest.mark.parametrize("filters", FILTERS.values(), ids=FILTERS)
@pytest.mark.parametrize("source", ["hive", "samples"])
@pytest.mark.parametrize("partitioned", [True, False])
def test_same_bytes_whatever_the_size_of_the_parts(
    ingested, tmp_path, monkeypatch, copies, filters, source, partitioned,
):
    consolidated = consolidate_temp_files(str(ingested), threads=1) if source == "hive" else None
    techs = {0: serialize(BitMap(range(0, 15))), 1: serialize(BitMap(range(15, 30)))}

    def built(name):
        for chrom in CHROMS:
            build_chromosome_parquet(
                chrom, str(ingested), str(tmp_path / name), row_group_size=30, partitioned=partitioned,
                consolidated_path=consolidated, wes_tech_bitmaps_bytes=techs, **filters)
        return _files(tmp_path / name)

    (tmp_path / "whole").mkdir()
    whole = built("whole")
    assert len(whole) == len(CHROMS) * (2 if partitioned else 1) and not copies
    for part in (1, 200):  # 1 is less than the calls of any position
        _set_part(monkeypatch, part)
        assert built(f"parts_{part}") == whole
    assert max(copies) > 20 and min(copies) < 10
    assert not list(tmp_path.rglob("calls.parquet"))


def test_positions_are_never_divided():
    from afquery.preprocess.genotypes import _split_positions
    positions, calls = np.array([1, 2, 5, 9, 10]), np.array([3, 3, 50, 1, 9])
    assert _split_positions(positions, calls, 10) == [(1, 2), (5, 5), (9, 10)]
    assert _split_positions(positions, calls, 6) == [(1, 2), (5, 5), (9, 9), (10, 10)]
    assert _split_positions(positions, calls, 1000) == [(1, 10)]
    assert _split_positions(positions[:0], calls[:0], 10) == []


def test_parts_shrink_with_the_memory_limit():
    from afquery.preprocess.genotypes import MAX_PART_CALLS, _part_calls
    con = duckdb.connect()
    sizes = []
    for limit in ("100MB", "1GB", "2GB", "64GB"):
        con.execute(f"SET memory_limit='{limit}'")
        sizes.append(_part_calls(con))
    assert sizes[0] == pytest.approx(500_000, rel=0.01)
    assert sizes[1] == pytest.approx(5_000_000, rel=0.1)
    assert sizes[2:] == [pytest.approx(MAX_PART_CALLS, rel=0.05), MAX_PART_CALLS]


def test_more_calls_than_fit_in_the_memory_limit(tmp_path):
    """3 million calls in one bucket, which together need about 300 MB."""
    source = tmp_path / "consolidated" / "chrom=chr1"
    source.mkdir(parents=True)
    duckdb.execute(f"""
        COPY (SELECT v::UINTEGER AS pos, 'A' AS ref, 'C' AS alt, 1::UTINYINT AS gt_ac,
                     s::UINTEGER AS sample_id, true AS filter_pass, 30::INTEGER AS dp,
                     40::INTEGER AS gq, 50::FLOAT AS qual
              FROM range(1000) t(v), range(3000) u(s) ORDER BY s, v)
        TO '{source}/data_0.parquet' (FORMAT PARQUET)""")
    counts = build_all_parquets(str(tmp_path), str(tmp_path / "variants"), n_workers=1, memory_limit="100MB",
                                consolidated_path=str(tmp_path / "consolidated"))
    assert counts == {"chr1": 1000}
    table = pq.read_table(tmp_path / "variants" / "chr1" / "bucket_0.parquet")
    assert table["pos"].to_pylist() == list(range(1000))
    assert set(table["het_bitmap"].to_pylist()) == {serialize(BitMap(list(range(3000))))}


def test_what_does_not_fit_in_memory_goes_to_the_working_directory(tmp_path, monkeypatch):
    duckdb.execute(f"""
        COPY (SELECT 'chr' || (1 + v % 22) AS chrom, v::UINTEGER AS pos, md5(v::VARCHAR) AS alt
              FROM range(1000000) t(v)) TO '{tmp_path}/sample_0.parquet' (FORMAT PARQUET)""")
    current = tmp_path / "current"
    current.mkdir()
    monkeypatch.chdir(current)
    current.chmod(0o500)
    consolidated = consolidate_temp_files(str(tmp_path), memory_limit="60MB", threads=2)
    assert duckdb.execute(f"SELECT count(*) FROM '{consolidated}/*/*.parquet'").fetchone() == (1_000_000,)
    assert not list((tmp_path / build.SCRATCH).iterdir())


def test_out_of_memory_says_which_option_to_change(ingested, tmp_path):
    consolidated = consolidate_temp_files(str(ingested), threads=1)
    with pytest.raises(RuntimeError, match="--build-memory 1KB"):
        build_all_parquets(str(ingested), str(tmp_path / "variants"), n_workers=1, memory_limit="1KB",
                           consolidated_path=consolidated)


def test_temporary_files_are_always_removed(ingested, tmp_path, monkeypatch):
    before = set(ingested.iterdir())
    _set_part(monkeypatch, 10)

    def fail(*args):
        assert list((ingested / build.SCRATCH).rglob("calls.parquet"))
        raise MemoryError
    for step in ("genotypes._split_positions", "build._compute_phase2_bitmaps"):
        with monkeypatch.context() as m:
            m.setattr(f"afquery.preprocess.{step}", fail)
            with pytest.raises(MemoryError) as error:  # which keeps the frames that failed
                build_chromosome_parquet("chr1", str(ingested), str(tmp_path / "variants"))
            assert error and not list(ingested.rglob("calls.parquet"))
    assert not (tmp_path / "variants").exists()

    # Those of a run that was killed are removed by the next one
    left = ingested / build.SCRATCH / "chr1_7"
    left.mkdir(parents=True)
    (left / "calls.parquet").write_bytes(b"half")
    build_all_parquets(str(ingested), str(tmp_path / "variants"), n_workers=1)
    assert set(ingested.iterdir()) - before <= {ingested / build.SCRATCH}
    assert not list(ingested.rglob("calls.parquet"))


@pytest.mark.parametrize("filters", [{}, FILTERS["all"]], ids=["none", "all"])
def test_update_is_the_same_whatever_the_size_of_the_parts(tmp_path, monkeypatch, copies, filters):
    rng = random.Random(3)
    (tmp_path / "beds").mkdir()
    (tmp_path / "beds" / "kit.bed").write_text("chr1\t0\t3000000\n")

    def manifest(name, samples):
        lines = ["sample_name\tsex\ttech_name\tvcf_path\tphenotype_codes"]
        for sample, tech in samples:
            positions = sorted(rng.sample(range(1, 60), 25) + rng.sample(range(1_000_001, 1_000_060), 9))
            _write_vcf(tmp_path / f"{sample}.vcf", sample, [
                ("chr1", pos, "A", rng.choice("CGT"), rng.choice(["0/1", "1/1"])) for pos in positions])
            lines.append(f"{sample}\tfemale\t{tech}\t{tmp_path / sample}.vcf\tx")
        (tmp_path / name).write_text("\n".join(lines) + "\n")
        return str(tmp_path / name)

    first = manifest("first.tsv", [(f"a{i}", "kit" if i % 2 else "WGS") for i in range(6)])
    second = manifest("second.tsv", [(f"b{i}", "kit" if i % 2 else "WGS") for i in range(6)])
    run_preprocess(first, str(tmp_path / "db"), "GRCh38", threads=1, bed_dir=str(tmp_path / "beds"), **filters)

    results = []
    for part in (10_000, 1, 20):
        _set_part(monkeypatch, part)
        db = tmp_path / f"db_{part}"
        shutil.copytree(tmp_path / "db", db)
        (tmp_path / "tmp").mkdir(exist_ok=True)
        stats = add_samples(str(db), second, threads=1, tmp_dir=str(tmp_path / "tmp"), bed_dir=str(tmp_path / "beds"))
        assert not list((tmp_path / "tmp").iterdir())
        results.append((stats, _files(db / "variants")))
    assert len(copies) == 2 and results[0][0]["updated_variants"] > 0
    assert results[1] == results[0] and results[2] == results[0]
