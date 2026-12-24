"""Annotating a VCF that already carries AFQUERY_* fields, and BCF output.

Expected counts are worked out by hand from the four samples of ``db``.
"""
import cyvcf2
import pytest

from test_variant_info import _build_db

A = ("chr1", 5000, "G", "A")
HEADER = (
    "##fileformat=VCFv4.2\n"
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
    "{old}"
    "##contig=<ID=chr1>\n##contig=<ID=chrY>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP\n"
)
RECORDS = [("chr1", 5000, "G", "A,T"), ("chr1", 6000, "C", "T"), ("chrY", 5_000_000, "G", "A")]


@pytest.fixture(scope="module")
def db(tmp_path_factory):
    """Females only: A 0/1, A 1/1, a failed A and one reference. Nobody on chrY."""
    return _build_db(tmp_path_factory.mktemp("reannotate"), [
        ("S0", "female", "WGS", [(*A, "0/1")]),
        ("S1", "female", "WGS", [(*A, "1/1")]),
        ("S2", "female", "WGS", [(*A, "0/1", "LowQual")]),
        ("S3", "female", "WGS", [("chr1", 100, "C", "G", "0/1")]),
    ])


def _write(path, info="DP=7", old=""):
    path.write_text(HEADER.format(old=old) + "".join(
        f"{c}\t{p}\t.\t{r}\t{a}\t30\tPASS\t{info}\tGT\t0/1\n" for c, p, r, a in RECORDS))
    return str(path)


def _infos(path):
    """INFO of each record as written, as {name: text}."""
    return [dict(f.split("=") for f in ln.split("\t")[7].split(";"))
            for ln in open(path) if not ln.startswith("#")]


def test_reannotating_equals_annotating_once(db, tmp_path):
    src, first, again = _write(tmp_path / "in.vcf"), str(tmp_path / "1.vcf"), str(tmp_path / "2.vcf")
    fresh = str(tmp_path / "fresh.vcf")
    db.annotate_vcf(src, first, n_workers=1, ci=True)
    db.annotate_vcf(first, again, n_workers=1, fail_as_ref=True)
    db.annotate_vcf(src, fresh, n_workers=1, fail_as_ref=True)
    assert "AFQUERY_FAF95" in open(first).read()
    # The header too: no line of the first run, and AFQUERY_AN described for this one
    assert open(again).read() == open(fresh).read()
    a, t, y = _infos(again)
    assert (a["DP"], a["AFQUERY_AC"], a["AFQUERY_AN"], a["AFQUERY_AF"]) == ("7", "3,0", "8", "0.375,0")
    assert t["AFQUERY_AC"] == "0"
    assert y == {"DP": "7", "AFQUERY_AN": "0"}


def test_old_values_are_removed_whatever_they_hold(db, tmp_path):
    """Missing values, and a field that no longer exists, go as well."""
    old = "".join(f'##INFO=<ID={i},Number={n},Type={t},Description="old">\n' for i, n, t in [
        ("AFQUERY_AC", "A", "Integer"), ("AFQUERY_FAF95", "A", "Float"),
        ("AFQUERY_GONE", "1", "String"), ("AFQUERY_FLAG", "0", "Flag")])
    src = _write(tmp_path / "in.vcf", "AFQUERY_AC=99;DP=7;AFQUERY_FAF95=.;AFQUERY_GONE=x;AFQUERY_FLAG", old)
    out = str(tmp_path / "out.vcf")
    db.annotate_vcf(src, out, n_workers=1)
    text = open(out).read()
    for gone in ("AFQUERY_FAF95", "AFQUERY_GONE", "AFQUERY_FLAG", '"old"', "99"):
        assert gone not in text
    a, _, y = _infos(out)
    assert (a["DP"], a["AFQUERY_AC"], a["AFQUERY_AN"]) == ("7", "3,0", "6")
    assert y == {"DP": "7", "AFQUERY_AN": "0"}
    [v, *_] = cyvcf2.VCF(out)
    assert v.genotypes == [[0, 1, False]]


@pytest.mark.parametrize("ext", ["vcf", "bcf"])
def test_old_values_without_header_are_removed(db, tmp_path, ext):
    """Nobody is on chrY, so only AN is written there and nothing replaces the old AC."""
    src = _write(tmp_path / "in.vcf", "AFQUERY_AC=99;DP=7;AFQUERY_AF=0.5;AFQUERY_N_FAIL=99")
    out = str(tmp_path / f"out.{ext}")
    db.annotate_vcf(src, out, n_workers=1)
    a, _, y = cyvcf2.VCF(out)
    assert dict(y.INFO) == {"DP": 7, "AFQUERY_AN": 0}
    assert (a.INFO["DP"], a.INFO["AFQUERY_AN"], a.INFO["AFQUERY_N_FAIL"]) == (7, 6, 1)


# ---------------------------------------------------------------------------
# BCF
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("declared", [True, False])
@pytest.mark.parametrize("ext", ["bcf", "bcf.gz"])
def test_bcf_fields_have_their_type(db, tmp_path, ext, declared):
    """Read back, the BCF holds numbers: 3/6 for A, 0/6 for T."""
    src = tmp_path / "in.vcf"
    _write(src)
    if not declared:
        src.write_text("".join(ln for ln in src.open() if not ln.startswith("##contig")))
    out = tmp_path / f"out.{ext}"
    db.annotate_vcf(str(src), str(out), n_workers=1, ci=True)
    a, t, y = cyvcf2.VCF(str(out))
    assert [(v.CHROM, v.POS, v.INFO["DP"], v.genotypes) for v in (a, t, y)] == [
        (c, p, 7, [[0, 1, False]]) for c, p, _, _ in RECORDS]
    # A field stored as text would come back as "3,0"
    assert (a.INFO["AFQUERY_AC"], a.INFO["AFQUERY_AN"], a.INFO["AFQUERY_AF"]) == ((3, 0), 6, (0.5, 0.0))
    assert a.INFO["AFQUERY_FAF95"] == pytest.approx((1.635383 / 12, 0), rel=1e-6)  # chi2.ppf(.05, 6)
    assert (t.INFO["AFQUERY_AC"], t.INFO["AFQUERY_AF"]) == (0, 0.0)
    assert (y.INFO["AFQUERY_AN"], y.INFO.get("AFQUERY_AC")) == (0, None)


def test_bcf_missing_values(tmp_path):
    """The only sample failed: AN is 0 and AF is missing, not 0."""
    failed = _build_db(tmp_path, [("S0", "female", "WGS", [(*A, "0/1", "LowQual")])])
    out = tmp_path / "out.bcf"
    failed.annotate_vcf(_write(tmp_path / "in.vcf"), str(out), n_workers=1)
    [a, *_] = cyvcf2.VCF(str(out))
    assert (a.INFO["AFQUERY_AN"], a.INFO["AFQUERY_N_FAIL"], a.INFO["AFQUERY_AC"]) == (0, 1, (0, 0))
    assert a.INFO["AFQUERY_AF"] == (None, None)


FLOATS_HEADER = (
    "##fileformat=VCFv4.2\n"
    '##INFO=<ID=F1,Number=1,Type=Float,Description="f">\n'
    '##INFO=<ID=FA,Number=A,Type=Float,Description="f">\n'
    '##INFO=<ID=IN,Number=1,Type=Integer,Description="i">\n'
    '##INFO=<ID=ST,Number=.,Type=String,Description="s">\n'
    '##INFO=<ID=FL,Number=0,Type=Flag,Description="flag">\n'
    "##contig=<ID=chr1>\n##contig=<ID=chrY>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=FF,Number=.,Type=Float,Description="f">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="d">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP\tQ\n"
)
FLOATS_RECORDS = (
    "chr1\t5000\tx\tG\tA,T\t284957.47\tPASS\tF1=284957.47;FL;FA=.,0.123456789;ST=1.23456789,b;IN=123456789"
    "\tGT:FF:DP\t0/1:0.123456789,.,1234567.9:12345678\t./.:.:.\n"
    "chrY\t5000000\t.\tG\tA\t.\tPASS\tF1=1e-20\tGT:DP:FF\t0/1:3:7654.3215\t0/1\n"
)


def _values(path):
    """Everything read from each record, except the annotations."""
    return [
        (v.CHROM, v.POS, v.ID, v.REF, v.ALT, v.QUAL, v.FILTER,
         [(k, x) for k, x in v.INFO if not k.startswith("AFQUERY_")],
         v.genotypes, str(v.format("FF").tolist()), str(v.format("DP").tolist()))
        for v in cyvcf2.VCF(str(path))
    ]


def test_bcf_keeps_the_floats_of_the_input(db, tmp_path):
    """htslib writes floats as text with 6 digits: 284957.47 would become 284957."""
    vcf, bcf, out = tmp_path / "in.vcf", tmp_path / "in.bcf", tmp_path / "out.bcf"
    vcf.write_text(FLOATS_HEADER + FLOATS_RECORDS)
    reader = cyvcf2.VCF(str(vcf))
    writer = cyvcf2.Writer(str(bcf), reader)
    for record in reader:
        writer.write_record(record)
    writer.close()
    assert _values(bcf)[0][5] == pytest.approx(284957.47, rel=1e-7)
    for source in (bcf, vcf):
        db.annotate_vcf(str(source), str(out), n_workers=1, ci=True)
        assert _values(out) == _values(bcf)
