"""Case has no meaning in the bases of a VCF: a>c, A>c and A>C are one variant."""
import cyvcf2
import pytest

from afquery.constants import normalize_allele

from test_variant_info import _build_db

A_C = ("chr1", 1000, "A", "C", "0/1")


@pytest.mark.parametrize("ref, alt", [("a", "C"), ("A", "c"), ("a", "c")])
def test_one_variant_whatever_the_case(tmp_path, ref, alt):
    db = _build_db(tmp_path, [
        ("S1", "female", "WGS", [("chr1", 1000, ref, alt, "1/1")]),
        ("S2", "female", "WGS", [A_C]),
        ("S3", "female", "WGS", [("chr1", 2000, "G", "T", "0/1")]),
    ])
    # S1 carries 2 alleles, S2 one and S3 none, of 6
    [r] = db.query("chr1", 1000)
    assert (r.variant.ref, r.variant.alt, r.AC, r.AN, r.N_FAIL) == ("A", "C", 3, 6, 0)
    assert [x.AC for x in db.query("chr1", 1000, ref=ref, alt=alt)] == [3]
    assert [x.AC for x in db.query_batch("chr1", [(1000, ref, alt), (1000, "A", "C")])] == [3]
    assert [x.AC for x in db.query_batch_multi([("chr1", 1000, ref, alt)])] == [3]
    assert [c.sample_name for c in db.variant_info("chr1", 1000, ref=ref, alt=alt)] == ["S1", "S2"]

    vcf = tmp_path / "in.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n##contig=<ID=chr1>\n"
                   "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                   f"chr1\t1000\t.\t{ref}\t{alt},g\t.\tPASS\t.\n")
    db.annotate_vcf(str(vcf), str(tmp_path / "out.vcf"), n_workers=1)
    [record] = cyvcf2.VCF(str(tmp_path / "out.vcf"))
    assert record.INFO["AFQUERY_AC"] == (3, 0)
    assert record.INFO["AFQUERY_AN"] == 6
    assert (record.REF, record.ALT) == (ref, [alt, "g"])  # the alleles are written as they were


def test_indel_in_lower_case(tmp_path):
    db = _build_db(tmp_path, [
        ("S1", "female", "WGS", [("chr1", 1000, "at", "a", "0/1")]),
        ("S2", "female", "WGS", [("chr1", 1000, "AT", "A", "0/1")]),
    ])
    [r] = db.query("chr1", 1000)
    assert (r.variant.ref, r.variant.alt, r.AC, r.AN) == ("AT", "A", 2, 4)


@pytest.mark.parametrize("allele", ["<DEL>", "<del>", "G]chr17:198982]", "]13:123456]t", "*"])
def test_symbolic_alleles_are_left_alone(allele):
    assert normalize_allele(allele) == allele
