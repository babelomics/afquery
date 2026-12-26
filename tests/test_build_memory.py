"""The genotypes are split to fit in memory, without changing the database."""
import random
import shutil
import tracemalloc

import duckdb
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from click.testing import CliRunner
from pyroaring import BitMap

from afquery.bitmaps import serialize
from afquery.cli import cli
from afquery.preprocess import build, genotypes, run_preprocess
from afquery.preprocess.build import (
    build_all_parquets, build_chromosome_parquet, consolidate_temp_files,
)
from afquery.preprocess.columns import VariantColumns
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
        for pos in rng.sample(range(1, 3000), 25) + [999_998, 999_999, 1_000_000, 1_000_001, 1_999_999]:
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


def _check_content(variants_dir, ingested, techs, filters) -> None:
    """Compare a database with the calls it was made from, gathered here in plain Python."""
    expected: dict[tuple, list[set]] = {}
    for path in ingested.glob("sample_*.parquet"):
        for call in pq.read_table(path).to_pylist():
            sets = expected.setdefault((call["chrom"], call["pos"], call["alt"]), [set() for _ in range(5)])
            het, hom, fail, _, quality = sets
            if not call["filter_pass"]:
                fail.add(call["sample_id"])
            elif call["gt_ac"]:
                (het if call["gt_ac"] == 1 else hom).add(call["sample_id"])
                limits = {f: filters[f"min_{f}"] for f in ("dp", "gq", "qual") if f"min_{f}" in filters}
                if all(call[f] is not None and call[f] >= limit for f, limit in limits.items()):
                    quality.add(call["sample_id"])
    expected = {key: sets for key, sets in expected.items() if any(sets)}
    for het, hom, fail, filtered, quality in expected.values():
        for tech in techs.values():
            tech = set(BitMap.deserialize(tech))
            if len(quality & tech) < filters.get("min_covered", 0):
                filtered |= tech - het - hom - fail

    found = {}
    for path in variants_dir.rglob("*.parquet"):
        rows = pq.read_table(path).to_pylist()
        assert [(r["pos"], r["alt"]) for r in rows] == sorted((r["pos"], r["alt"]) for r in rows)
        chrom, bucket = path.stem, None
        if path.parent != variants_dir:
            chrom, bucket = path.parent.name, int(path.stem.removeprefix("bucket_"))
        for row in rows:
            assert row["ref"] == "N" and bucket in (None, row["pos"] // 1_000_000)
            found[chrom, row["pos"], row["alt"]] = [
                set(BitMap.deserialize(row[f"{name}_bitmap"]))
                for name in ("het", "hom", "fail", "filtered", "quality_pass")]
    assert found == expected
    # The first and the last position of a bucket
    for chrom in CHROMS:
        assert {999_999, 1_000_000, 1_999_999} <= {pos for c, pos, _ in found if c == chrom}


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
    _check_content(tmp_path / "whole", ingested, techs, filters)
    for part in (1, 200):  # 1 is less than the calls of any position
        _set_part(monkeypatch, part)
        assert built(f"parts_{part}") == whole
    monkeypatch.setattr("afquery.preprocess.columns.SPILL_BYTES", 100)
    assert built("spilled") == whole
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


@pytest.mark.parametrize("n_variants, n_samples", [(1000, 3000), (15_000, 200), (150_000, 20)])
def test_more_calls_than_fit_in_the_memory_limit(tmp_path, n_variants, n_samples):
    """3 million calls in one bucket, which together need about 300 MB."""
    source = tmp_path / "consolidated" / "chrom=chr1"
    source.mkdir(parents=True)
    duckdb.execute(f"""
        COPY (SELECT v::UINTEGER AS pos, 'A' AS ref, 'C' AS alt, 1::UTINYINT AS gt_ac,
                     s::UINTEGER AS sample_id, true AS filter_pass, 30::INTEGER AS dp,
                     40::INTEGER AS gq, 50::FLOAT AS qual
              FROM range({n_variants}) t(v), range({n_samples}) u(s) ORDER BY s, v)
        TO '{source}/data_0.parquet' (FORMAT PARQUET)""")
    counts = build_all_parquets(str(tmp_path), str(tmp_path / "variants"), n_workers=1, memory_limit="100MB",
                                consolidated_path=str(tmp_path / "consolidated"))
    assert counts == {"chr1": n_variants}
    table = pq.read_table(tmp_path / "variants" / "chr1" / "bucket_0.parquet")
    assert table["pos"].to_pylist() == list(range(n_variants))
    assert set(table["het_bitmap"].to_pylist()) == {serialize(BitMap(list(range(n_samples))))}


@pytest.mark.parametrize("threads", [1, 4])
@pytest.mark.parametrize("part", [10**9, 300_000])
def test_the_lists_of_a_variant_have_the_samples_in_the_same_order(tmp_path, monkeypatch, threads, part):
    for i in range(8):
        duckdb.execute(f"""
            COPY (SELECT v::UINTEGER AS pos, 'A' AS ref, 'C' AS alt, (1 + (s + v) % 2)::UTINYINT AS gt_ac,
                         s::UINTEGER AS sample_id, (s + v) % 5 > 0 AS filter_pass,
                         CASE WHEN (s + v) % 3 > 0 THEN s + v END::INTEGER AS dp,
                         (s + 2 * v)::INTEGER AS gq, (s + 3 * v)::FLOAT AS qual
                  FROM range(1000) t(v), range({i * 100}, {i * 100 + 100}) u(s)
                  WHERE hash(s, v) % 4 > 0 ORDER BY hash(s, v))
            TO '{tmp_path}/{i}.parquet' (FORMAT PARQUET)""")
    monkeypatch.setattr(genotypes, "MAX_PART_CALLS", part)
    (tmp_path / "work").mkdir()
    n_calls = 0
    for pos, _, _, samples, *lists in genotypes.iter_variants(
            f"{tmp_path}/*.parquet", "", [], str(tmp_path / "work"), threads=threads):
        assert len(set(samples)) == len(samples)
        assert list(zip(*lists, strict=True)) == [
            (1 + (s + pos) % 2, (s + pos) % 5 > 0, s + pos if (s + pos) % 3 else None, s + 2 * pos, s + 3 * pos)
            for s in samples]
        n_calls += len(samples)
    assert n_calls == duckdb.execute(f"SELECT count(*) FROM '{tmp_path}/*.parquet'").fetchone()[0]


def test_duckdb_does_not_keep_the_files_it_reads(tmp_path, monkeypatch):
    """DuckDB 1.3 to 1.5 would fill the memory limit with them."""
    duckdb.execute(f"""
        COPY (SELECT v::UINTEGER AS pos, 'A' AS ref, 'C' AS alt, 1::UTINYINT AS gt_ac,
                     (hash(v) % 100000)::UINTEGER AS sample_id, true AS filter_pass
              FROM range(1000000) t(v)) TO '{tmp_path}/calls.parquet' (FORMAT PARQUET)""")
    (tmp_path / "work").mkdir()
    connections = []
    connect = genotypes.storage.connect
    monkeypatch.setattr(genotypes.storage, "connect", lambda *args: connections.append(connect(*args)) or connections[-1])
    monkeypatch.setattr(genotypes, "MAX_PART_CALLS", 300_000)
    variants = genotypes.iter_variants(f"{tmp_path}/calls.parquet", "", [], str(tmp_path / "work"), quality=False)
    next(variants)
    cached = connections[0].cursor().execute(
        "SELECT sum(memory_usage_bytes) FROM duckdb_memory() WHERE tag = 'EXTERNAL_FILE_CACHE'").fetchone()[0]
    variants.close()
    assert not cached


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


@pytest.mark.parametrize("split", [False, True])
def test_duckdb_uses_the_directory_of_the_task(ingested, tmp_path, monkeypatch, split):
    """Not the current directory, which may not be writable or have no space."""
    from afquery import storage
    from afquery.preprocess.genotypes import iter_variants
    connections = []
    connect = storage.connect
    monkeypatch.setattr(storage, "connect", lambda *a, **kw: connections.append(connect(*a, **kw)) or connections[-1])
    if split:
        _set_part(monkeypatch, 10)
    variants = iter_variants(f"{ingested}/sample_*.parquet", "", [], str(tmp_path / "it's"))
    (tmp_path / "it's").mkdir()
    next(variants)
    used = connections[0].cursor().execute("SELECT current_setting('temp_directory')").fetchone()[0]
    assert used == str(tmp_path / "it's" / "duckdb")
    variants.close()


def test_long_columns_are_not_held_in_memory(tmp_path):
    """300 MB of bitmaps, as with thousands of samples without coverage in every row."""
    rng = np.random.default_rng(0)
    bitmaps = [rng.bytes(10_000) for _ in range(50)]
    columns = [list(range(30_000)), ["A"] * 30_000, ["C"] * 30_000]
    columns += [[b""] * 30_000 for _ in range(3)] + [[bitmaps[i % 50] for i in range(30_000)], [b""] * 30_000]
    expected = tmp_path / "expected.parquet"
    pq.write_table(build._make_table(*columns), expected, row_group_size=20_000)

    (tmp_path / "work").mkdir()
    tracemalloc.start()
    before = pa.total_allocated_bytes()
    with VariantColumns(str(tmp_path / "work")) as new:
        for pos, ref, alt, *row in zip(*columns):
            new.append(pos, ref, alt, row)
        assert pa.total_allocated_bytes() - before < 1_000_000
        new.write(tmp_path / "new.parquet", 20_000)
    assert tracemalloc.get_traced_memory()[1] < 60_000_000
    tracemalloc.stop()
    assert (tmp_path / "new.parquet").read_bytes() == expected.read_bytes()
    assert not list((tmp_path / "work").iterdir())


def test_a_worker_left_alive_does_not_create_directories_again(ingested, tmp_path):
    (tmp_path / "variants" / "chr1").mkdir(parents=True)
    args = (f"{ingested}/sample_*.parquet", "WHERE chrom = ?", ["chr1"], 0, 1)
    out = str(tmp_path / "variants" / "chr1" / "bucket_0.parquet")
    with pytest.raises(FileNotFoundError):
        build._build_one_bucket_worker(*args, out, str(tmp_path / "gone" / build.SCRATCH / "x"), 100, "1GB")
    assert not (tmp_path / "gone").exists()
    work = str(tmp_path / "work" / "x")
    with pytest.raises(OSError):
        build._build_one_bucket_worker(*args, str(tmp_path / "gone" / "chr1" / "b.parquet"), work, 100, "1GB")
    assert not (tmp_path / "gone").exists() and not (tmp_path / "work" / "x").exists()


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
    assert not _files(tmp_path / "variants")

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


@pytest.mark.parametrize("value", ["abc", "0", "2", "0.5", "2 XB", "150%"])
def test_invalid_memory_limit_stops_before_reading_anything(tmp_path, value):
    with pytest.raises(ValueError, match="512MB"):
        run_preprocess(str(tmp_path / "manifest.tsv"), str(tmp_path / "db"), "GRCh38", build_memory=value)
    result = CliRunner().invoke(cli, [
        "create-db", "--manifest", str(tmp_path / "manifest.tsv"), "--output-dir", str(tmp_path / "db"),
        "--genome-build", "GRCh38", "--build-memory", value])
    assert result.exit_code == 2
    assert "--build-memory" in result.output and f"'{value}'" in result.output
    assert not (tmp_path / "db").exists()


@pytest.mark.parametrize("value", ["2GB", "2gb", "1.5 GiB", "512MB", "2G", "none", "-1", ""])
def test_valid_memory_limits(tmp_path, value):
    _write_vcf(tmp_path / "a.vcf", "a", [("chr1", 1000, "A", "C", "0/1")])
    (tmp_path / "manifest.tsv").write_text(
        f"sample_name\tsex\ttech_name\tvcf_path\tphenotype_codes\na\tmale\tWGS\t{tmp_path}/a.vcf\tx\n")
    run_preprocess(str(tmp_path / "manifest.tsv"), str(tmp_path / "db"), "GRCh38", threads=1, build_memory=value)
    assert (tmp_path / "db" / "variants" / "chr1" / "bucket_0.parquet").exists()


def test_percentages_are_as_valid_as_in_duckdb():
    """DuckDB accepts them from version 2, so the message must not suggest them."""
    try:
        duckdb.connect().execute("SET memory_limit='50%'")
    except duckdb.Error:
        with pytest.raises(ValueError, match="'50%'"):
            genotypes.check_memory_limit("50%")
    else:
        genotypes.check_memory_limit("50%")
    with pytest.raises(ValueError, match="such as 512MB or 2GB") as error:
        genotypes.check_memory_limit("abc")
    assert "percent" not in str(error.value) and "%" not in str(error.value)
