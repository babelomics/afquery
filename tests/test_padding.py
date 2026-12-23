"""Optional padding_bp manifest column: per-sample padding of the capture regions."""
import csv
import hashlib
import io
import itertools
import random
import shutil
import sqlite3
import subprocess
import warnings
from pathlib import Path

import pytest

import afquery.capture as capture_module
import afquery.preprocess.update as update_module
from afquery.capture import CaptureIndex, load_sample_padding
from afquery.database import Database
from afquery.models import AfqueryWarning
from afquery.preprocess import run_preprocess
from afquery.preprocess.ingest import IngestError
from afquery.preprocess.manifest import MAX_PADDING_BP, ManifestError, parse_manifest
from afquery.preprocess.update import UpdateError, add_samples, check_database, remove_samples

BED = "chr1\t999\t2000\nchr1\t5000\t5100\nchr22\t30\t200\n"
COLUMNS = ["sample_name", "sex", "tech_name", "vcf_path", "phenotype_codes"]
SAMPLE_COLUMNS = ["sample_id", "sample_name", "sex", "tech_id", "vcf_path", "ingested_at"]

# The WGS samples carry a variant at each, so every position has a row reporting AN
PROBES = (899, 900, 949, 950, 999, 1000, 2000, 2001, 2050, 2051, 2100, 2101)


def _vcf(path: Path, calls, sample="S") -> None:
    lines = [
        "##fileformat=VCFv4.2",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}",
    ]
    lines += [f"{c}\t{p}\t.\tA\tT\t.\tPASS\t.\tGT\t{gt}" for c, p, gt in calls]
    path.write_text("\n".join(lines) + "\n")


class Workdir:
    """Manifests, VCFs and a BED directory under one temporary directory."""

    def __init__(self, root: Path):
        self.root = root
        self.beds = root / "beds"
        self.beds.mkdir()
        (self.beds / "kit.bed").write_text(BED)
        (self.beds / "kit2.bed").write_text(BED)

    def manifest(self, rows, padding=None, name="manifest.tsv", header="padding_bp", calls=None):
        """rows: (sample, tech); padding: one cell per row, or None for no column."""
        lines = ["\t".join(COLUMNS + ([header] if padding is not None else []))]
        for i, (sample, tech) in enumerate(rows):
            vcf = self.root / f"{sample}.vcf"
            default = [("chr1", p, "0/1") for p in PROBES] if tech.upper() == "WGS" else []
            _vcf(vcf, (calls or {}).get(sample, default), sample)
            cells = [sample, "female", tech, str(vcf), "E11"]
            if padding is not None:
                cells.append(str(padding[i]))
            lines.append("\t".join(cells))
        path = self.root / name
        path.write_text("\n".join(lines) + "\n")
        return str(path)

    def create(self, manifest, name="db", **kwargs):
        db = self.root / name
        run_preprocess(manifest, str(db), "GRCh37", bed_dir=str(self.beds), threads=1, **kwargs)
        return str(db)

    def add(self, db, manifest, bed_dir=None):
        return add_samples(db, manifest, threads=1, bed_dir=str(bed_dir or self.beds))


@pytest.fixture
def work(tmp_path):
    return Workdir(tmp_path)


def _an(db: str) -> list[int]:
    """AN at each of PROBES."""
    database = Database(db)
    return [database.query("chr1", p)[0].AN for p in PROBES]


def _sql(db: str, query: str) -> list[tuple]:
    con = sqlite3.connect(f"{db}/metadata.sqlite")
    try:
        return con.execute(query).fetchall()
    finally:
        con.close()


def _columns(db: str) -> list[str]:
    return [r[1] for r in _sql(db, "PRAGMA table_info(samples)")]


def _stored(db: str) -> dict[str, int]:
    return dict(_sql(db, "SELECT sample_name, padding_bp FROM samples"))


def _digest(db: str) -> dict[str, str]:
    return {
        str(p.relative_to(db)): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted(Path(db).rglob("*")) if p.is_file()
    }


# ---------------------------------------------------------------------------
# Manifest
# ---------------------------------------------------------------------------

def _paddings(work, rows, padding, **kwargs):
    samples, techs = parse_manifest(work.manifest(rows, padding, **kwargs), str(work.beds))
    assert len(techs) == len({tech for _, tech in rows})
    return [s.padding_bp for s in samples]


def test_manifest_without_column(work):
    assert _paddings(work, [("a", "kit"), ("b", "WGS")], None) == [0, 0]


def test_manifest_values_belong_to_each_sample(work):
    rows = [("a", "kit"), ("b", "WGS"), ("c", "kit"), ("d", "kit"), ("e", "kit2")]
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert _paddings(work, rows, ["100", "", " 50 ", "", "0100"]) == [100, 0, 50, 0, 100]


def test_manifest_missing_trailing_cell_is_zero(work):
    path = Path(work.manifest([("a", "kit")], [""]))
    path.write_text(path.read_text().replace("E11\t\n", "E11\n"))
    samples, _ = parse_manifest(str(path), str(work.beds))
    assert samples[0].padding_bp == 0


@pytest.mark.parametrize("value", ["-1", "1.5", "100.0", "+5", "1_000", "1e2", "abc", "NA", "²"])
def test_manifest_rejects_non_integers(work, value):
    with pytest.raises(ManifestError, match="Line 3: invalid padding_bp"):
        _paddings(work, [("a", "kit"), ("b", "kit")], ["0", value])


def test_manifest_padding_limit(work):
    assert _paddings(work, [("a", "kit")], [MAX_PADDING_BP]) == [MAX_PADDING_BP]
    for value in (MAX_PADDING_BP + 1, "9" * 5000):
        with pytest.raises(ManifestError, match="Line 2: .* exceeds the maximum"):
            _paddings(work, [("a", "kit")], [value])


@pytest.mark.parametrize("name", ["WGS", "wgs"])
def test_manifest_wgs_padding(work, name):
    assert _paddings(work, [("a", name)], ["0"]) == [0]
    with pytest.raises(ManifestError, match="Line 2: padding_bp 10 is not valid"):
        _paddings(work, [("a", name)], ["10"])


@pytest.mark.parametrize("header", ["Padding_bp", "padding_bp ", "padding_bp\tpadding_bp"])
def test_manifest_rejects_misnamed_or_repeated_column(work, header):
    with pytest.raises(ManifestError, match="named exactly 'padding_bp'"):
        _paddings(work, [("a", "kit")], ["10"], header=header)


def test_manifest_with_byte_order_mark(work):
    path = Path(work.manifest([("a", "kit")], ["10"]))
    header, row = (line.split("\t") for line in path.read_text().splitlines())
    # Last column first: the mark would hide the name of an optional column
    lines = ["\t".join([cells[-1], *cells[:-1]]) for cells in (header, row)]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8-sig")
    samples, _ = parse_manifest(str(path), str(work.beds))
    assert samples[0].padding_bp == 10


@pytest.mark.parametrize("header", ["padding", "Padding (bp)", "pad_bp", "padding-bp"])
def test_manifest_warns_about_a_similar_column(work, header):
    with pytest.warns(AfqueryWarning, match="is not recognised and is ignored.*'padding_bp'"):
        assert _paddings(work, [("a", "kit")], ["10"], header=header) == [0]


def test_manifest_does_not_warn_about_other_columns(work):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert _paddings(work, [("a", "kit")], ["x"], header="batch") == [0]


# ---------------------------------------------------------------------------
# CaptureIndex.covers with padding
# ---------------------------------------------------------------------------

def _index(tmp_path, intervals) -> CaptureIndex:
    bed = tmp_path / "k.bed"
    bed.write_text("".join(f"{c}\t{s}\t{e}\n" for c, s, e in intervals))
    return CaptureIndex.from_bed(str(bed))


def test_covers_exact_boundaries(tmp_path):
    idx = _index(tmp_path, [("chr1", 999, 2000)])
    for padding, first, last in ((0, 1000, 2000), (1, 999, 2001), (100, 900, 2100)):
        assert [idx.covers("chr1", p, padding) for p in (first - 1, first, last, last + 1)] == [
            False, True, True, False]


def test_covers_at_the_chromosome_start(tmp_path):
    idx = _index(tmp_path, [("chr1", 30, 200)])
    assert idx.covers("chr1", 1, 30) and not idx.covers("chr1", 1, 29)
    # Position 0 exists in VCF (telomere) but in no BED interval, padded or not
    assert not idx.covers("chr1", 0, 100)


def test_covers_wgs_and_unknown_chrom_ignore_padding(tmp_path):
    assert CaptureIndex.wgs().covers("chr1", 5, 10)
    assert not _index(tmp_path, [("chr1", 30, 200)]).covers("chr2", 100, 1000)


def test_covers_equals_brute_force_on_every_small_bed(tmp_path):
    """All sets of up to three intervals in [0, 6], overlapping, adjacent, nested and empty."""
    intervals = [(s, e) for s in range(7) for e in range(s, 7)]
    for n in (1, 2, 3):
        for chosen in itertools.combinations(intervals, n):
            idx = CaptureIndex()
            idx._index = {"chr1": CaptureIndex._pack(list(chosen))}
            for padding in (0, 1, 2, 5):
                got = [idx.covers("chr1", p, padding) for p in range(0, 14)]
                want = [any(max(0, s - padding) < p <= e + padding for s, e in chosen)
                        for p in range(0, 14)]
                assert got == want, (chosen, padding)


@pytest.mark.skipif(shutil.which("bedtools") is None, reason="bedtools not installed")
def test_covers_equals_bedtools_slop(tmp_path):
    sizes = {"chr1": 20_000, "chr2": 3_000, "chrX": 800}
    rng = random.Random(1)
    rows = []
    for chrom, size in sizes.items():
        rows += [(chrom, 0, 5), (chrom, size - 5, size), (chrom, size // 2, size // 2)]
        for _ in range(size // 400):
            start = rng.randrange(size - 1)
            rows.append((chrom, start, min(size, start + rng.randint(1, 150))))
    rng.shuffle(rows)
    idx = _index(tmp_path, rows)
    genome = tmp_path / "genome.txt"
    genome.write_text("".join(f"{c}\t{n}\n" for c, n in sizes.items()))
    for padding in (0, 1, 7, 100, 5000):
        slop = subprocess.run(
            ["bedtools", "slop", "-i", str(tmp_path / "k.bed"), "-g", str(genome),
             "-b", str(padding)],
            check=True, capture_output=True, text=True,
        ).stdout
        expected = {c: set() for c in sizes}
        for line in slop.splitlines():
            chrom, start, end = line.split("\t")
            expected[chrom].update(range(int(start) + 1, int(end) + 1))
        for chrom, size in sizes.items():
            covered = {p for p in range(1, size + 1) if idx.covers(chrom, p, padding)}
            assert covered == expected[chrom], (chrom, padding)


def test_same_regions(tmp_path):
    base = _index(tmp_path, [("chr1", 10, 30), ("chr2", 5, 9)])

    def same(*intervals):
        return base.same_regions(_index(tmp_path, intervals))

    # Order, chrom naming, duplicates and splitting are irrelevant
    assert same(("2", 5, 9), ("1", 20, 30), ("1", 10, 20), ("1", 12, 15), ("1", 30, 30))
    assert not same(("chr1", 10, 31), ("chr2", 5, 9))
    assert not same(("chr1", 10, 20), ("chr1", 21, 30), ("chr2", 5, 9))
    assert not same(("chr1", 10, 30))
    # An isolated empty interval covers positions once padded
    assert not same(("chr1", 10, 30), ("chr1", 50, 50), ("chr2", 5, 9))
    assert not base.same_regions(CaptureIndex.wgs())
    assert CaptureIndex.wgs().same_regions(CaptureIndex.wgs())


# ---------------------------------------------------------------------------
# create-db
# ---------------------------------------------------------------------------

def test_create_stores_and_applies_each_padding(work):
    rows = [("w", "WGS"), ("a", "kit"), ("b", "kit"), ("c", "kit"), ("d", "kit2")]
    db = work.create(work.manifest(rows, ["", "100", "50", "", "1"]))
    assert _stored(db) == {"w": 0, "a": 100, "b": 50, "c": 0, "d": 1}
    assert _sql(db, "SELECT tech_name FROM technologies ORDER BY tech_id") == [
        ("WGS",), ("kit",), ("kit2",)]
    # Two alleles for w everywhere, a in 900..2100, b in 950..2050, d in 999..2001, c in 1000..2000
    assert _an(db) == [2, 4, 4, 6, 8, 10, 10, 8, 6, 4, 4, 2]


def test_create_without_padding_keeps_the_known_format(work):
    rows = [("w", "WGS"), ("a", "kit")]
    absent = work.create(work.manifest(rows))
    zero = work.create(work.manifest(rows, ["0", ""]), name="db2")
    for db in (absent, zero):
        assert _columns(db) == SAMPLE_COLUMNS
        assert type(CaptureIndex.load(f"{db}/capture/tech_1.pickle")) is CaptureIndex
        assert _an(db) == [2, 2, 2, 2, 2, 4, 4, 2, 2, 2, 2, 2]


def test_padded_database_is_unreadable_for_releases_without_padding(work, monkeypatch):
    rows = [("w", "WGS"), ("a", "kit"), ("b", "kit2")]
    db = work.create(work.manifest(rows, ["", "10", ""]))
    kinds = [type(CaptureIndex.load(f"{db}/capture/tech_{i}.pickle")).__name__ for i in range(3)]
    assert kinds == ["CaptureIndex", "SamplePaddedCaptureIndex", "CaptureIndex"]
    # Such releases lack the class
    monkeypatch.delattr(capture_module, "SamplePaddedCaptureIndex")
    with pytest.raises(AttributeError, match="SamplePaddedCaptureIndex"):
        Database(db)


# ---------------------------------------------------------------------------
# Every way of reading a database
# ---------------------------------------------------------------------------

class Surfaces:
    """The same random cohort stored twice.

    ``padded`` uses one kit whose samples come from batches with different padding.
    ``split`` gives each batch its own technology with an already padded BED, so it
    needs no padding support and tells what the first must report.
    """

    BATCHES = {"b0": 0, "b30": 30, "b100": 100}
    CHROMS = {"chr1": 4000, "chr22": 1500, "chrX": 3_002_000}

    def __init__(self, root: Path):
        rng = random.Random(7)
        work = Workdir(root)
        intervals = [("chr1", 40, 60), ("chr1", 999, 1200), ("chr1", 1150, 1300),
                     ("chr1", 1300, 1310), ("chr1", 1500, 1500), ("chr1", 1700, 2000),
                     ("chr22", 200, 700), ("chrX", 3_000_500, 3_001_000)]

        def bed(name, padding):
            (work.beds / f"{name}.bed").write_text("".join(
                f"{c}\t{max(0, s - padding)}\t{e + padding}\n" for c, s, e in intervals))

        bed("kit", 0)
        for batch, padding in self.BATCHES.items():
            bed(batch, padding)
        self.positions = {}
        for chrom in self.CHROMS:
            edges = [x + d + o for c, s, e in intervals if c == chrom for x, sign in ((s, -1), (e, 1))
                     for d in (0, sign * 30, sign * 100) for o in (0, 1)]
            self.positions[chrom] = sorted({p for p in edges if p >= 1})
        # At least one WGS carrier per position keeps every one of them in the database
        calls, one, two, cells = {}, [], [], []
        for i in range(15):
            batch = [*self.BATCHES, "WGS"][i % 4]
            name = f"s{i}"
            calls[name] = [
                (chrom, p, rng.choice(["0/1", "1/1"]))
                for chrom, positions in self.positions.items() for p in positions
                if i == 3 or rng.random() < 0.4
            ]
            one.append((name, "WGS" if batch == "WGS" else "kit"))
            two.append((name, batch))
            cells.append(self.BATCHES.get(batch, ""))
        self.padded = Database(work.create(work.manifest(one, cells, calls=calls), name="padded"))
        self.split = Database(work.create(work.manifest(two, calls=calls), name="split"))
        self.root = root


@pytest.fixture(scope="module")
def surfaces(tmp_path_factory):
    return Surfaces(tmp_path_factory.mktemp("surfaces"))


def test_surface_point_query(surfaces):
    seen = set()
    for chrom, positions in surfaces.positions.items():
        for pos in positions:
            result = surfaces.padded.query(chrom, pos)
            assert result and result == surfaces.split.query(chrom, pos), (chrom, pos)
            seen.add(result[0].AN)
    assert len(seen) >= 4    # no batch, and each combination of nested batches


def test_surface_region_and_batch(surfaces):
    for chrom, end in surfaces.CHROMS.items():
        region = surfaces.padded.query_region(chrom, 1, end)
        assert len(region) == len(surfaces.positions[chrom])
        assert region == surfaces.split.query_region(chrom, 1, end)
        variants = [(p, "A", "T") for p in surfaces.positions[chrom]]
        batch = surfaces.padded.query_batch(chrom, variants)
        assert batch == region == surfaces.split.query_batch(chrom, variants)


def test_surface_variant_info(surfaces):
    def carriers(database, chrom, pos):
        return [(c.sample_name, c.genotype) for c in database.variant_info(chrom, pos)]

    for chrom, positions in surfaces.positions.items():
        counts = {r.variant.pos: r.N_HET + r.N_HOM_ALT for r in
                  surfaces.padded.query_region(chrom, 1, surfaces.CHROMS[chrom])}
        for pos in positions[::3]:
            listed = carriers(surfaces.padded, chrom, pos)
            assert listed == carriers(surfaces.split, chrom, pos)
            assert len(listed) == counts[pos]


def test_surface_annotate(surfaces):
    vcf = surfaces.root / "input.vcf"
    _vcf(vcf, [(c, p, "0/1") for c, ps in surfaces.positions.items() for p in ps])
    texts = []
    for name in ("padded", "split"):
        out = surfaces.root / f"{name}.vcf"
        getattr(surfaces, name).annotate_vcf(str(vcf), str(out), n_workers=1)
        texts.append([line for line in out.read_text().splitlines() if line[0] != "#"])
    assert texts[0] == texts[1]
    assert len(texts[0]) == sum(len(p) for p in surfaces.positions.values())
    first = texts[0][0].split("\t")
    r = surfaces.padded.query(first[0], int(first[1]))[0]
    assert f"AFQUERY_AN={r.AN}" in first[7].split(";")


def _dump(database, path, **kwargs) -> list[dict]:
    database.dump(output=str(path), include_ac_zero=True, n_workers=1, **kwargs)
    return list(csv.DictReader(io.StringIO(path.read_text())))


def test_surface_dump(surfaces):
    padded = _dump(surfaces.padded, surfaces.root / "p.csv", by_tech=True)
    split = _dump(surfaces.split, surfaces.root / "s.csv", by_tech=True)
    assert len(padded) == len(split) == sum(len(p) for p in surfaces.positions.values())
    # One technology, one set of columns, whatever the number of batches
    assert {c for c in padded[0] if c.startswith("AN_")} == {"AN_WGS", "AN_kit"}
    for a, b in zip(padded, split):
        for field in ("chrom", "pos", "AC", "AN", "AC_REF", "N_HOM_REF", "AN_WGS"):
            assert a[field] == b[field]
        for field in ("AC", "AN", "N_HOM_REF"):
            assert int(a[f"{field}_kit"]) == sum(
                int(b[f"{field}_{batch}"]) for batch in surfaces.BATCHES)


def test_filter_by_technology_selects_every_batch(surfaces):
    in_all = surfaces.padded.query("chr1", 1000, tech=["kit"])[0]
    assert in_all.n_samples_eligible == 12
    only_widest = surfaces.padded.query("chr1", 900, tech=["kit"])[0]
    assert only_widest.n_samples_eligible == 4


def test_coverage_criteria_stay_per_technology(work):
    rows = [("w", "WGS"), ("a", "kit"), ("b", "kit"), ("c", "kit"), ("d", "kit2")]
    calls = {"a": [("chr1", 1500, "0/1")], "w": [("chr1", 1500, "0/1")]}
    db = Database(work.create(work.manifest(rows, ["", "100", "50", "", ""], calls=calls)))
    # The call of one batch is evidence for the whole kit; kit2 has none
    r = db.query("chr1", 1500, min_pass=1)[0]
    assert (r.N_NO_COVERAGE, r.N_HOM_REF, r.n_samples_eligible) == (1, 2, 5)
    r = db.query("chr1", 1500, min_pass=2)[0]
    assert (r.N_NO_COVERAGE, r.N_HOM_REF) == (3, 0)


def test_min_covered_counts_the_whole_kit_in_the_flanks(work):
    """Unlike --min-pass, which counts the samples eligible at the position."""
    rows = [("w", "WGS"), ("a", "kit"), ("b", "kit"), ("c", "kit")]
    flank = [("chr1", 950, "0/1")]
    calls = {"w": flank, "a": flank, "b": flank}    # a and b are not covered there
    manifest = work.manifest(rows, ["", "", "", "100"], calls=calls)
    r = Database(work.create(manifest, min_covered=2)).query("chr1", 950)[0]
    assert (r.AC, r.AN, r.N_HOM_REF, r.N_NO_COVERAGE) == (1, 4, 1, 0)
    r = Database(work.create(manifest, name="db3", min_covered=3)).query("chr1", 950)[0]
    assert (r.AC, r.AN, r.N_HOM_REF, r.N_NO_COVERAGE) == (1, 4, 0, 1)
    r = Database(work.create(manifest, name="plain")).query("chr1", 950, min_pass=1)[0]
    assert (r.AC, r.AN, r.N_HOM_REF, r.N_NO_COVERAGE) == (1, 4, 0, 1)


# ---------------------------------------------------------------------------
# update-db
# ---------------------------------------------------------------------------

@pytest.fixture
def padded_db(work):
    return work.create(work.manifest([("w", "WGS"), ("a", "kit")], ["0", "100"]))


@pytest.fixture
def plain_db(work):
    """Same format as the databases written before padding existed."""
    return work.create(work.manifest([("w", "WGS"), ("a", "kit")]))


@pytest.fixture
def no_warnings():
    with warnings.catch_warnings():
        warnings.simplefilter("error", AfqueryWarning)
        yield


def test_update_existing_technology_with_any_padding(work, padded_db, no_warnings):
    rows = [("b", "kit"), ("c", "kit"), ("d", "kit2")]
    work.add(padded_db, work.manifest(rows, ["50", "", "1"], name="add.tsv"))
    assert _stored(padded_db) == {"w": 0, "a": 100, "b": 50, "c": 0, "d": 1}
    assert _an(padded_db) == [2, 4, 4, 6, 8, 10, 10, 8, 6, 4, 4, 2]


def test_update_without_column_adds_unpadded_samples(work, padded_db, no_warnings):
    work.add(padded_db, work.manifest([("b", "kit")], name="add.tsv"))
    assert _stored(padded_db) == {"w": 0, "a": 100, "b": 0}
    assert _an(padded_db) == [2, 4, 4, 4, 4, 6, 6, 4, 4, 4, 4, 2]


def test_update_removing_a_padded_sample(work, padded_db):
    work.add(padded_db, work.manifest([("b", "kit")], ["50"], name="add.tsv"))
    remove_samples(padded_db, ["a"])
    assert _an(padded_db) == [2, 2, 2, 4, 4, 4, 4, 4, 4, 2, 2, 2]


def test_plain_database_without_padding_keeps_its_format(work, plain_db, no_warnings):
    work.add(plain_db, work.manifest([("b", "kit"), ("c", "kit2")], ["0", ""], name="add.tsv"))
    assert _columns(plain_db) == SAMPLE_COLUMNS
    for path in Path(plain_db, "capture").iterdir():
        assert type(CaptureIndex.load(str(path))) is CaptureIndex
    assert _an(plain_db) == [2, 2, 2, 2, 2, 8, 8, 2, 2, 2, 2, 2]


def test_plain_database_gains_padding(work, plain_db, no_warnings):
    work.add(plain_db, work.manifest([("b", "kit"), ("c", "kit2")], ["100", ""], name="add.tsv"))
    assert _stored(plain_db) == {"w": 0, "a": 0, "b": 100, "c": 0}
    assert _an(plain_db) == [2, 4, 4, 4, 4, 8, 8, 4, 4, 4, 4, 2]
    # Not readable any more for releases that would ignore the padding
    kinds = [type(CaptureIndex.load(f"{plain_db}/capture/tech_{i}.pickle")).__name__
             for i in range(3)]
    assert kinds == ["CaptureIndex", "SamplePaddedCaptureIndex", "CaptureIndex"]
    assert sorted(p.name for p in Path(plain_db, "capture").iterdir()) == [
        f"tech_{i}.pickle" for i in range(3)]


def test_plain_database_untouched_when_ingest_fails(work, plain_db):
    before = _digest(plain_db)
    manifest = work.manifest([("b", "kit")], ["100"], name="add.tsv")
    (work.root / "b.vcf").write_text("not a vcf\n")
    with pytest.raises(IngestError):
        work.add(plain_db, manifest)
    assert _digest(plain_db) == before


def test_schema_change_is_rolled_back(work, plain_db, monkeypatch):
    def fail(con):
        assert "padding_bp" in [r[1] for r in con.execute("PRAGMA table_info(samples)")]
        raise RuntimeError("late failure")

    monkeypatch.setattr(update_module, "_regenerate_precomputed_bitmaps", fail)
    with pytest.raises(RuntimeError, match="late failure"):
        work.add(plain_db, work.manifest([("b", "kit")], ["100"], name="add.tsv"))
    assert _columns(plain_db) == SAMPLE_COLUMNS
    assert type(CaptureIndex.load(f"{plain_db}/capture/tech_1.pickle")) is CaptureIndex


def test_store_padding_opens_its_own_transaction():
    from afquery.models import Sample
    con = sqlite3.connect(":memory:")
    con.execute("CREATE TABLE samples (sample_id INTEGER PRIMARY KEY)")
    con.commit()
    update_module.store_sample_padding(con, [Sample(0, "a", "male", 1, padding_bp=5)])
    con.rollback()
    assert load_sample_padding(con) == {}
    assert [r[1] for r in con.execute("PRAGMA table_info(samples)")] == ["sample_id"]


def test_update_unreadable_index_fails_before_ingest(work, plain_db, monkeypatch):
    monkeypatch.setattr(update_module, "ingest_all", lambda *a, **k: pytest.fail("ingest ran"))
    Path(plain_db, "capture", "tech_1.pickle").write_bytes(b"broken")
    with pytest.warns(AfqueryWarning, match="Could not compare"), \
            pytest.raises(UpdateError, match="Cannot read capture index"):
        work.add(plain_db, work.manifest([("b", "kit")], ["1"], name="add.tsv"))


# ---------------------------------------------------------------------------
# update-db: BED of an existing technology
# ---------------------------------------------------------------------------

def test_update_warns_when_bed_differs(work, padded_db):
    beds = work.root / "other"
    beds.mkdir()
    (beds / "kit.bed").write_text(BED.replace("2000", "2001"))
    manifest = work.manifest([("b", "kit")], ["100"], name="add.tsv")
    with pytest.warns(AfqueryWarning, match="differs from the capture regions stored .*'kit'"):
        work.add(padded_db, manifest, bed_dir=beds)
    # The stored regions still apply
    assert _an(padded_db)[-2:] == [6, 2]


def test_update_warns_when_registered_bed_was_edited(work, padded_db):
    (work.beds / "kit.bed").write_text("chr1\t999\t2000\n")
    with pytest.warns(AfqueryWarning, match="differs from the capture regions"):
        work.add(padded_db, work.manifest([("b", "kit")], name="add.tsv"))


def test_update_silent_when_bed_moved_or_reordered(work, padded_db, no_warnings):
    beds = work.root / "other"
    beds.mkdir()
    (beds / "kit.bed").write_text("22\t30\t200\n1\t5000\t5100\n1\t999\t2000\n")
    work.add(padded_db, work.manifest([("b", "kit")], ["7"], name="add.tsv"), bed_dir=beds)


def test_update_not_blocked_by_an_unreadable_bed(work, padded_db):
    (work.beds / "kit.bed").write_text("chr1 no tabs\n")
    with pytest.warns(AfqueryWarning, match="kit"):
        result = work.add(padded_db, work.manifest([("b", "kit")], name="add.tsv"))
    assert result["new_samples"] == 1


# ---------------------------------------------------------------------------
# check
# ---------------------------------------------------------------------------

def test_check_reports_padding_only_when_used(work, padded_db):
    results = check_database(padded_db)
    assert "1 sample(s) with padded capture regions (padding_bp > 0)" in [
        r.message for r in results]
    assert not any(r.severity == "error" for r in results)
    plain = work.create(work.manifest([("a", "kit")]), name="plain")
    assert not any("padded" in r.message for r in check_database(plain))
