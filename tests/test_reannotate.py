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
