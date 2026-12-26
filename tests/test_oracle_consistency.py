"""Query results checked against an independent reimplementation.

The oracle (tests/oracle.py) derives the expected counts from the VCF, BED and
manifest text without importing afquery. Anything the database and the oracle
disagree about is a real counting error, not a fixture that drifted.
"""
import csv
import io
import shutil

import cyvcf2
import pytest

from afquery.database import Database
from afquery.models import AfqueryWarning
from afquery.preprocess import run_preprocess
from afquery.preprocess.build import build_all_parquets
from afquery.preprocess.update import add_samples

import oracle
from test_update import write_manifest, write_vcf


def _assert_matches(db_dir, cohort, samples=None, phenotype=None, label="",
                    fail_as_ref=False):
    db = Database(str(db_dir))
    checked = 0
    for chrom, pos, ref, alt in cohort.variants():
        want = cohort.expect(chrom, pos, ref, alt, samples, fail_as_ref=fail_as_ref)
        kwargs = {"chrom": chrom, "pos": pos, "sex": "both", "fail_as_ref": fail_as_ref}
        if phenotype is not None:
            kwargs["phenotype"] = phenotype
        got = [r for r in db.query(**kwargs)
               if (r.variant.ref, r.variant.alt) == (ref, alt)]

        if want["n_eligible"] == 0:
            assert not got or got[0].AC == 0
            continue

        assert got, f"{label} {chrom}:{pos} {ref}>{alt} returned nothing, expected {want}"
        r = got[0]
        actual = {
            "AC": r.AC, "AN": r.AN, "AC_REF": r.AC_REF,
            "N_HET": r.N_HET, "N_HOM_ALT": r.N_HOM_ALT,
            "N_HEMI": r.N_HEMI, "N_FAIL": r.N_FAIL, "N_HOM_REF": r.N_HOM_REF,
            "n_eligible": r.n_samples_eligible,
        }
        assert actual == want, f"{label} {chrom}:{pos} {ref}>{alt}"
        checked += 1
    assert checked > 0, f"{label}: oracle checked nothing"


# ---------------------------------------------------------------------------
# Fixture cohort, both layouts
# ---------------------------------------------------------------------------

@pytest.fixture(scope="module")
def fixture_cohort(data_dir):
    return oracle.Cohort(data_dir / "manifest.tsv", bed_dir=data_dir / "beds")


@pytest.fixture(scope="module")
def built_db(tmp_path_factory, data_dir):
    db = tmp_path_factory.mktemp("oracle_db")
    run_preprocess(
        manifest_path=str(data_dir / "manifest.tsv"), output_dir=str(db),
        genome_build="GRCh37", bed_dir=str(data_dir / "beds"), threads=2,
    )
    return db


def test_partitioned_build_matches_oracle(built_db, fixture_cohort):
    _assert_matches(built_db, fixture_cohort, label="partitioned")


def test_fail_as_ref_matches_oracle(built_db, fixture_cohort):
    _assert_matches(built_db, fixture_cohort, label="fail as ref", fail_as_ref=True)


def test_flat_build_matches_oracle(tmp_path, built_db, fixture_cohort, data_dir):
    """The legacy layout must agree with the oracle too, and so with the buckets."""
    import sqlite3

    from afquery.models import Sample
    from afquery.preprocess.ingest import ingest_all

    flat = tmp_path / "flat"
    shutil.copytree(built_db, flat)
    shutil.rmtree(flat / "variants")
    (flat / "variants").mkdir()

    con = sqlite3.connect(flat / "metadata.sqlite")
    rows = con.execute("SELECT sample_id, sample_name, sex, tech_id FROM samples").fetchall()
    con.close()
    samples = [Sample(*r) for r in rows]
    vcfs = [str(data_dir / "vcfs" / f"{r[1]}.vcf") for r in rows]

    tmp = tmp_path / "ingest"
    tmp.mkdir()
    ingest_all(samples, vcfs, str(tmp), "GRCh37", n_workers=1)
    build_all_parquets(str(tmp), str(flat / "variants"), n_workers=1, partitioned=False)

    _assert_matches(flat, fixture_cohort, label="flat")


def test_phenotype_subset_matches_oracle(built_db, fixture_cohort):
    subset = fixture_cohort.with_phenotype("E11.9")
    assert subset
    _assert_matches(built_db, fixture_cohort, samples=subset,
                    phenotype=["E11.9"], label="phenotype E11.9")


# ---------------------------------------------------------------------------
# After add-samples — the case the bug lived in
# ---------------------------------------------------------------------------

@pytest.fixture
def grown_db(built_db, tmp_path, data_dir):
    """Fixture cohort plus one wgs and one wes_kit_a sample, added via update."""
    db = tmp_path / "grown"
    shutil.copytree(built_db, db)

    entries = []
    for name, tech, sex, variants in [
        # S10's 0/1 on chrX non-PAR is a heterozygous call in a male, which has
        # one allele there: a failed call, on purpose, in the add-samples path.
        ("S10", "wgs", "male", [("chr1", 1500, "A", "T", "1/1"),
                                ("chr1", 7000, "A", "T", "0/1"),
                                ("chrX", 5000000, "A", "G", "0/1")]),
        ("S11", "wes_kit_a", "female", [("chr1", 1500, "A", "T", "0/1"),
                                        ("chr1", 1800, "C", "G", "1/1")]),
    ]:
        vcf = tmp_path / f"{name}.vcf"
        write_vcf(str(vcf), name, variants)
        entries.append((name, sex, tech, str(vcf), "ZZNEW"))

    manifest = tmp_path / "grow.tsv"
    write_manifest(str(manifest), entries)
    add_samples(str(db), str(manifest), threads=1, bed_dir=str(data_dir / "beds"))
    return db, manifest


def test_after_add_samples_matches_oracle(grown_db, data_dir, tmp_path):
    db, grow_manifest = grown_db

    # Oracle over the union of the original manifest and the added one
    combined = tmp_path / "combined.tsv"
    original = (data_dir / "manifest.tsv").read_text().rstrip("\n").splitlines()
    added = grow_manifest.read_text().rstrip("\n").splitlines()[1:]
    header = original[0].split("\t")

    out = [original[0]]
    for line in original[1:]:
        row = dict(zip(header, line.split("\t")))
        # the fixture manifest's paths are relative to tests/data
        row["vcf_path"] = str(data_dir / row["vcf_path"])
        out.append("\t".join(row[c] for c in header))
    for line in added:
        # write_manifest emits a different column order
        row = dict(zip(["sample_name", "sex", "tech_name", "vcf_path", "phenotype_codes"],
                       line.split("\t")))
        out.append("\t".join(row[c] for c in header))
    combined.write_text("\n".join(out) + "\n")

    cohort = oracle.Cohort(combined, bed_dir=data_dir / "beds")
    for name in ("S10", "S11"):
        assert name in cohort.samples

    _assert_matches(db, cohort, label="after add")


def test_after_add_samples_new_phenotype_matches_oracle(grown_db, data_dir, tmp_path):
    """Restricted to the added samples, the numbers must describe only them."""
    db, grow_manifest = grown_db
    cohort = oracle.Cohort(grow_manifest, bed_dir=data_dir / "beds")
    _assert_matches(db, cohort, samples=["S10", "S11"],
                    phenotype=["ZZNEW"], label="added-only")


# ---------------------------------------------------------------------------
# Multi-allelic cohort
# ---------------------------------------------------------------------------

def test_multiallelic_cohort_matches_oracle(tmp_path):
    """Two ALT alleles at one position, a 1/2 carrier, partial capture and a
    FILTER failure: every allele's tallies agree with the oracle."""
    calls = {
        # name: (sex, tech, [(chrom, pos, ref, alt, gt, filter)])
        "A_HET":  ("female", "WGS",   [("chr1", 5000, "G", "A", "0/1", "PASS")]),
        "A_HOM":  ("male",   "WGS",   [("chr1", 5000, "G", "A", "1/1", "PASS")]),
        "T_HET":  ("female", "WGS",   [("chr1", 5000, "G", "T", "0/1", "PASS")]),
        "AT_HET": ("male",   "WGS",   [("chr1", 5000, "G", "A,T", "1/2", "PASS")]),
        "T_FAIL": ("female", "WGS",   [("chr1", 5000, "G", "T", "0/1", "LowQual")]),
        # A failed multi-allelic site as normalize_vcf.sh writes it
        "F_SPLIT": ("male",  "WGS",   [("chr1", 5000, "G", "A", "./.", "LowQual"),
                                       ("chr1", 5000, "G", "T", "./.", "LowQual")]),
        "REF":    ("female", "WGS",   [("chr1", 100, "C", "G", "0/1", "PASS")]),
        "P_T":    ("female", "PANEL", [("chr1", 5000, "G", "T", "1/1", "PASS")]),
        "P_REF":  ("male",   "PANEL", [("chr1", 100, "C", "G", "0/1", "PASS")]),
        "P_OFF":  ("female", "PANEL", [("chr1", 9000, "C", "G", "0/1", "PASS"),
                                       ("chr1", 9000, "C", "T", "0/1", "PASS")]),
        "X_A":    ("male",   "WGS",   [("chrX", 5000000, "A", "G,C", "1", "PASS")]),
        "X_C":    ("female", "WGS",   [("chrX", 5000000, "A", "C", "0/1", "PASS")]),
        # Two ALT alleles on a haploid region: more alleles than the sample has
        "X_GC":   ("male",   "WGS",   [("chrX", 5000000, "A", "G,C", "1/2", "PASS")]),
    }
    beds = tmp_path / "beds"
    beds.mkdir()
    (beds / "PANEL.bed").write_text("chr1\t0\t6000\n")
    manifest = ["sample_name\tsex\ttech_name\tvcf_path\tphenotype_codes"]
    for name, (sex, tech, records) in calls.items():
        vcf = tmp_path / f"{name}.vcf"
        with open(vcf, "w") as f:
            f.write("##fileformat=VCFv4.2\n")
            f.write('##FILTER=<ID=LowQual,Description="Low quality">\n')
            for contig in sorted({r[0] for r in records}):
                f.write(f"##contig=<ID={contig}>\n")
            f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
            f.write(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{name}\n")
            for chrom, pos, ref, alt, gt, flt in records:
                f.write(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\t{flt}\t.\tGT\t{gt}\n")
        manifest.append(f"{name}\t{sex}\t{tech}\t{vcf}\tE11.9")
    manifest_path = tmp_path / "manifest.tsv"
    manifest_path.write_text("\n".join(manifest) + "\n")

    db = tmp_path / "db"
    run_preprocess(
        manifest_path=str(manifest_path), output_dir=str(db),
        genome_build="GRCh37", bed_dir=str(beds), threads=1,
    )
    cohort = oracle.Cohort(manifest_path, bed_dir=beds)
    _assert_matches(db, cohort, label="multiallelic")
    _assert_matches(db, cohort, label="multiallelic, fail as ref", fail_as_ref=True)

    # Spot-check chr1:5000, where all 13 samples are eligible (the panel BED
    # covers it). Hom-ref for both alleles: REF, P_REF, P_OFF, X_A, X_C, X_GC.
    got = {r.variant.alt: r for r in Database(str(db)).query("chr1", 5000)}
    assert got["A"].n_samples_eligible == 13
    # T_FAIL and F_SPLIT failed at the position: N_FAIL for both alleles, out of AN.
    # A: A_HET, AT_HET het; A_HOM hom; T_HET, P_T carry only T.
    assert (got["A"].N_HET, got["A"].N_HOM_ALT, got["A"].N_FAIL, got["A"].N_HOM_REF) == (2, 1, 2, 6)
    # T: T_HET, AT_HET het; P_T hom; A_HET, A_HOM carry only A.
    assert (got["T"].N_HET, got["T"].N_HOM_ALT, got["T"].N_FAIL, got["T"].N_HOM_REF) == (2, 1, 2, 6)
    assert got["A"].AN == got["T"].AN == 22

    # chrX:5000000: X_GC carries G and C on one allele, so it is a failed call
    got = {r.variant.alt: r for r in Database(str(db)).query("chrX", 5000000)}
    assert got["G"].N_FAIL == got["C"].N_FAIL == 1


def _write_cohort(tmp_path, calls):
    """Manifest of ``{name: (sex, [(chrom, pos, ref, alt, gt)])}``, all WGS."""
    entries = []
    for name, (sex, records) in calls.items():
        vcf = tmp_path / f"{name}.vcf"
        write_vcf(str(vcf), name, records)
        entries.append((name, sex, "wgs", str(vcf), "E11.9"))
    manifest = tmp_path / f"{next(iter(calls))}.tsv"
    write_manifest(str(manifest), entries)
    return manifest


def test_snv_and_indel_at_one_position_match_oracle(tmp_path):
    """A sample may carry more ALT copies than chromosomes: both alleles count, and
    AC_REF does not go below its own reference alleles. Also through add-samples,
    in the groups of a dump and in annotate."""
    A, X, M = 1000, 5000000, 100
    SNV, INS, DEL = ("A", "T"), ("A", "AG"), ("AG", "A")
    first = {
        "HOM_BOTH": ("male",   [("chr1", A, *SNV, "1/1"), ("chr1", A, *DEL, "1/1"),
                                ("chrM", M, *SNV, "1"), ("chrM", M, *INS, "1")]),
        "HOM_HET":  ("female", [("chr1", A, *SNV, "0/1"), ("chr1", A, *DEL, "1/1")]),
        "HET_HET":  ("female", [("chr1", A, *SNV, "0/1"), ("chr1", A, *INS, "0/1")]),
        "THREE":    ("female", [("chr1", A, *INS, "0/1"), ("chr1", A, *DEL, "1/1")]),
        "SNV":      ("male",   [("chr1", A, *SNV, "0/1"), ("chrX", X, *SNV, "1")]),
        "REF":      ("female", []),
    }
    added = {
        "HEMI":     ("male",   [("chr1", A, *SNV, "1/1"), ("chr1", A, *INS, "0/1"),
                                ("chrX", X, *SNV, "1"), ("chrX", X, *INS, "1/1")]),
        "X_HET":    ("male",   [("chrX", X, *SNV, "1"), ("chrX", X, *INS, "0/1")]),
        "MT_HET":   ("female", [("chrM", M, *SNV, "0/1"), ("chrM", M, *INS, "0/1")]),
        # A 1/2 split leaving the other allele as missing
        "X_SPLIT":  ("male",   [("chrX", X, *SNV, "1/."), ("chrX", X, *INS, "./1")]),
        "MT_SPLIT": ("female", [("chr1", A, *SNV, "1/."), ("chr1", A, *INS, "./1"),
                                ("chrM", M, *SNV, "1/."), ("chrM", M, *INS, "./1")]),
    }
    db = tmp_path / "db"
    run_preprocess(manifest_path=str(_write_cohort(tmp_path, first)), output_dir=str(db),
                   genome_build="GRCh37", threads=1)
    add_samples(str(db), str(_write_cohort(tmp_path, added)), threads=1)
    cohort = oracle.Cohort(_write_cohort(tmp_path, first | added))
    _assert_matches(db, cohort, label="SNV and indel")
    _assert_matches(db, cohort, label="SNV and indel, fail as ref", fail_as_ref=True)

    database = Database(str(db))
    by_allele = {(r.variant.ref, r.variant.alt): r for r in database.query("chr1", A)}
    # HOM_BOTH 2 + HOM_HET 1 + HET_HET 1 + SNV 1 + HEMI 2 + MT_SPLIT 1, out of 10
    # called samples
    assert (by_allele[SNV].AC, by_allele[SNV].AN, by_allele[SNV].N_FAIL) == (8, 20, 1)
    assert (by_allele[SNV].N_HET, by_allele[SNV].N_HOM_ALT) == (4, 2)
    assert (by_allele[DEL].AC, by_allele[INS].AC) == (4, 3)
    # SNV 1, and 2 of REF, X_HET, MT_HET and X_SPLIT: AN is less than AC_REF + the
    # sum of AC
    assert {r.AC_REF for r in by_allele.values()} == {9}
    # Only HEMI and SNV are called on chrX among the carriers; HEMI has no REF left
    assert {r.AC_REF for r in database.query("chrX", X, sex="male")} == {1}
    assert {(r.AC, r.N_HEMI) for r in database.query("chrX", X, sex="male")} == {(2, 2), (1, 1)}
    assert {r.N_FAIL for r in database.query("chrX", X)} == {2}      # X_HET, X_SPLIT
    assert {r.N_FAIL for r in database.query("chrM", M)} == {2}      # MT_HET, MT_SPLIT

    out = io.StringIO()
    database.dump(output=out, by_sex=True)
    for row in csv.DictReader(io.StringIO(out.getvalue())):
        assert int(row["AC_REF"]) == int(row["AC_REF_male"]) + int(row["AC_REF_female"])
        assert int(row["AC_REF"]) == cohort.expect(
            row["chrom"], int(row["pos"]), row["ref"], row["alt"])["AC_REF"]

    write_vcf(str(tmp_path / "in.vcf"), "Q", [("chr1", A, *SNV, "0/1")])
    database.annotate_vcf(str(tmp_path / "in.vcf"), str(tmp_path / "out.vcf"))
    [v] = cyvcf2.VCF(str(tmp_path / "out.vcf"))
    assert (v.INFO["AFQUERY_AC"], v.INFO["AFQUERY_AN"], v.INFO["AFQUERY_AC_REF"]) == (8, 20, 9)


def test_sex_chromosome_cohort_matches_oracle(tmp_path):
    """Hemizygous, failed and heteroplasmic calls on the sex chromosomes and chrM.

    chrX non-PAR and chrY: a male's 1 or 1/1 is a hemizygous carrier, his 0/1 a
    failed call. chrX PAR: diploid for everyone. chrY PAR: not genotyped.
    chrM: every carrier, 0/1 included, counts in N_HOM_ALT."""
    X, XPAR, Y, YPAR, M = 5000000, 100000, 2700000, 500000, 100
    calls = {
        # name: (sex, [(chrom, pos, ref, alt, gt)])
        "M_HAP":  ("male",   [("chrX", X, "A", "G", "1"), ("chrY", Y, "C", "T", "1"),
                              ("chrX", XPAR, "C", "G", "0/1"), ("chrM", M, "C", "A", "1")]),
        "M_HOM":  ("male",   [("chrX", X, "A", "G", "1/1"), ("chrY", Y, "C", "T", "1/1"),
                              ("chrY", YPAR, "G", "A", "1"), ("chrM", M, "C", "A", "0/1")]),
        "M_HET":  ("male",   [("chrX", X, "A", "G", "0/1"), ("chrY", Y, "C", "T", "0/1")]),
        "M_REF":  ("male",   []),
        "F_HET":  ("female", [("chrX", X, "A", "G", "0/1"), ("chrX", XPAR, "C", "G", "1/1"),
                              ("chrM", M, "C", "A", "1/1")]),
        "F_HOM":  ("female", [("chrX", X, "A", "G", "1/1")]),
        "F_REF":  ("female", []),
    }
    manifest = ["sample_name\tsex\ttech_name\tvcf_path\tphenotype_codes"]
    for name, (sex, records) in calls.items():
        vcf = tmp_path / f"{name}.vcf"
        with open(vcf, "w") as f:
            f.write("##fileformat=VCFv4.2\n")
            for contig in ("chrX", "chrY", "chrM"):
                f.write(f"##contig=<ID={contig}>\n")
            f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
            f.write(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{name}\n")
            for chrom, pos, ref, alt, gt in sorted(records, key=lambda r: (r[0], r[1])):
                f.write(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t{gt}\n")
        manifest.append(f"{name}\t{sex}\twgs\t{vcf}\tE11.9")
    manifest_path = tmp_path / "manifest.tsv"
    manifest_path.write_text("\n".join(manifest) + "\n")

    db = tmp_path / "db"
    run_preprocess(manifest_path=str(manifest_path), output_dir=str(db),
                   genome_build="GRCh37", threads=1)
    cohort = oracle.Cohort(manifest_path)
    # The chrY PAR call is looked up too, and warned about
    with pytest.warns(AfqueryWarning, match="pseudoautosomal"):
        _assert_matches(db, cohort, label="sex chromosomes")
    with pytest.warns(AfqueryWarning, match="pseudoautosomal"):
        _assert_matches(db, cohort, label="sex chromosomes, fail as ref", fail_as_ref=True)

    database = Database(str(db))

    def counts(chrom, pos, **kw):
        [r] = database.query(chrom, pos, **kw)
        return (r.N_HET, r.N_HOM_ALT, r.N_HEMI, r.N_HOM_REF, r.N_FAIL, r.AC, r.AN)

    # chrX non-PAR: M_HAP and M_HOM hemizygous, M_HET failed, M_REF hemizygous REF;
    # F_HET het, F_HOM hom, F_REF hom-ref. AN: 3 males x 1 + 3 females x 2.
    assert counts("chrX", X) == (1, 1, 2, 2, 1, 5, 9)
    assert counts("chrX", X, sex="male") == (0, 0, 2, 1, 1, 2, 3)
    # chrY non-PAR: males only
    assert counts("chrY", Y) == (0, 0, 2, 1, 1, 2, 3)
    # chrX PAR: diploid; M_HAP's 0/1 is a genuine heterozygote there
    assert counts("chrX", XPAR) == (1, 1, 0, 5, 0, 3, 14)
    # chrM: M_HAP 1, M_HOM 0/1, F_HET 1/1 all count once, in N_HOM_ALT
    assert counts("chrM", M) == (0, 3, 0, 4, 0, 3, 7)
    # chrY PAR: nobody genotyped
    assert database.query_region("chrY", YPAR, YPAR) == []
