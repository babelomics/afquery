"""A directory named like a column (chrom=chr9) does not change what is read from its files."""
import shutil

import pytest

from afquery import Database, query, storage
from afquery.preprocess import run_preprocess
from afquery.preprocess.build import _get_chroms_from_file, build_all_parquets, build_chromosome_parquet
from afquery.preprocess.update import add_samples, check_database

from test_preprocess import _write_parquet
from test_variant_info import _write_vcf

# Every column of the ingested samples and of the database, with values of its type
TRAP = "chrom=chr9/pos=5/ref=T/alt=TT/gt_ac=2/sample_id=0/filter_pass=false/dp=1/gq=1/qual=1/het_bitmap=a's"
CALLS = [("chr1", 1000, "A", "C"), ("chr1", 1_000_000, "G", "T"), ("chrX", 4_000_000, "C", "A")]


def _files(directory):
    return {str(p.relative_to(directory)): p.read_bytes() for p in directory.rglob("*") if p.is_file()}


def _manifest(root, name, samples):
    lines = ["sample_name\tsex\ttech_name\tvcf_path\tphenotype_codes"]
    for sample, gt in samples.items():
        _write_vcf(root / f"{sample}.vcf", sample, [(*call, gt) for call in CALLS])
        lines.append(f"{sample}\tfemale\tWGS\t{root / sample}.vcf\tx")
    (root / name).write_text("\n".join(lines) + "\n")
    return str(root / name)


@pytest.fixture(scope="module")
def built(tmp_path_factory):
    """The same database made and updated in a plain directory and in the other."""
    root = tmp_path_factory.mktemp("paths")
    first = _manifest(root, "first.tsv", {"a": "0/1", "b": "1/1"})
    second = _manifest(root, "second.tsv", {"c": "0/1"})
    dirs = {"plain": root / "plain", "trap": root / TRAP}
    states = {}
    for name, base in dirs.items():
        base.mkdir(parents=True)
        run_preprocess(first, str(base / "db"), "GRCh38", threads=1)
        created = _files(base / "db" / "variants")
        add_samples(str(base / "db"), second, threads=1, tmp_dir=str(base / "tmp"))
        states[name] = (created, _files(base / "db" / "variants"))
    return states, dirs["plain"] / "db"


@pytest.mark.parametrize("step", [0, 1], ids=["create", "update"])
def test_written_files_are_the_same(built, step):
    states, _ = built
    assert set(states["plain"][step]) == {
        "chr1/bucket_0.parquet", "chr1/bucket_1.parquet", "chrX/bucket_4.parquet"}
    assert states["trap"][step] == states["plain"][step]


def _annotate(db, tmp_path):
    vcf = tmp_path / "in.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1>\n##contig=<ID=chrX>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        + "".join(f"{c}\t{p}\t.\t{r}\t{a}\t.\tPASS\t.\n" for c, p, r, a in CALLS))
    db.annotate_vcf(str(vcf), str(tmp_path / "out.vcf"), n_workers=1)
    return [line for line in (tmp_path / "out.vcf").read_text().splitlines() if not line.startswith("##")]


def _dump(db, tmp_path):
    db.dump(output=str(tmp_path / "out.csv"), n_workers=1)
    return (tmp_path / "out.csv").read_text()


READERS = {
    "query": lambda db, tmp: db.query(chrom="chr1", pos=1000),
    "region": lambda db, tmp: db.query_region("chr1", 1, 2_000_000),
    "batch": lambda db, tmp: db.query_batch("chr1", [c[1:] for c in CALLS[:2]]),
    "variant_info": lambda db, tmp: db.variant_info("chr1", 1000),
    "annotate": _annotate,
    "dump": _dump,
    "check": lambda db, tmp: check_database(str(db._path)),
}


@pytest.mark.parametrize("flat", [False, True], ids=["buckets", "flat"])
@pytest.mark.parametrize("reader", [*READERS, "large batch"])
def test_readers_give_the_same(built, tmp_path, monkeypatch, reader, flat):
    if reader == "large batch":
        monkeypatch.setattr(query, "BATCH_IN_THRESHOLD", 0)
        reader = "batch"
    plain, trap = tmp_path / "plain", tmp_path / TRAP / "db"
    shutil.copytree(built[1], plain)
    if flat:
        shutil.rmtree(plain / "variants")
        (plain / "variants").mkdir()
        for chrom, pos, ref, alt in CALLS[1:]:
            _write_parquet(tmp_path / f"sample_{chrom}.parquet", [(chrom, pos, ref, alt, 1, 0), (chrom, 1000, "A", "C", 1, 1)])
            build_chromosome_parquet(chrom, str(tmp_path), str(plain / "variants"))
        assert storage.detect_layout(plain / "variants") == storage.FLAT
    trap.parent.mkdir(parents=True)
    shutil.copytree(plain, trap)
    expected = READERS[reader](Database(str(plain)), tmp_path)
    assert expected or reader == "check"
    assert READERS[reader](Database(str(trap)), tmp_path) == expected


@pytest.mark.parametrize("consolidated", [False, True])
def test_samples_not_split_by_chromosome(tmp_path, consolidated):
    trap = tmp_path / TRAP
    trap.mkdir(parents=True)
    _write_parquet(trap / "sample_0.parquet", [("chr1", 1000, "A", "C", 1, 3)])
    single = str(trap / "sample_0.parquet") if consolidated else None
    assert _get_chroms_from_file(str(trap / "sample_0.parquet")) == ["chr1"]
    assert build_all_parquets(str(trap), str(tmp_path / "variants"), n_workers=1,
                              consolidated_path=single) == {"chr1": 1}
