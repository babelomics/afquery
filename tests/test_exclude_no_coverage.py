"""exclude_no_coverage: a technology failing a coverage criterion is off target.

Expected values are worked out by hand, or by ``_expected``: the oracle's counts
over the samples left once the failing technologies are taken out, with the
criteria evaluated here from the raw calls.
"""
import csv
import io
import random
import warnings

import cyvcf2
import pytest
from click.testing import CliRunner

import oracle
from afquery import Database
from afquery.cli import cli
from afquery.models import AfqueryWarning, QueryParams, SampleFilter

from test_no_coverage import _make_phase2_db
from test_variant_info import _build_db

pytestmark = pytest.mark.filterwarnings("ignore::afquery.models.AfqueryWarning")

A = ("chr1", 5000, "G", "A")
FIELDS = ["AC", "AN", "AC_REF", "N_HET", "N_HOM_ALT", "N_HEMI", "N_HOM_REF", "N_FAIL"]


def _query_modes(db, chrom, pos, alleles, **kw):
    """The same position through every query entry point, as {alt: result}."""
    keys = [(pos, ref, alt) for ref, alt in alleles]
    runs = [
        db.query(chrom, pos, **kw),
        db.query_region(chrom, pos, pos, **kw),
        db.query_region_multi([(chrom, pos, pos)], **kw),
        db.query_batch(chrom, keys, **kw),
        db.query_batch_multi([(chrom, *k) for k in keys], **kw),
    ]
    # One allele at a time: the others must still count as evidence
    runs.append([r for k in keys for r in db.query_batch(chrom, [k], **kw)])
    dicts = [{r.variant.alt: r for r in run} for run in runs]
    for d in dicts[1:]:
        assert d == dicts[0]
    return dicts[0]


def _annotate(db, tmp_path, records, **kw):
    """Annotate (chrom, pos, ref, [alts]) records; return them in order."""
    src, out = tmp_path / "in.vcf", tmp_path / "out.vcf"
    contigs = "".join(f"##contig=<ID={c}>\n" for c in sorted({r[0] for r in records}))
    src.write_text(
        f"##fileformat=VCFv4.2\n{contigs}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        + "".join(f"{c}\t{p}\t.\t{r}\t{','.join(alts)}\t.\tPASS\t.\n" for c, p, r, alts in records)
    )
    stats = db.annotate_vcf(str(src), str(out), n_workers=1, **kw)
    return list(cyvcf2.VCF(str(out))), stats


def _dump(db, **kw):
    buf = io.StringIO()
    db.dump(output=buf, n_workers=1, **kw)
    return {(r["chrom"], int(r["pos"]), r["ref"], r["alt"]): r
            for r in csv.DictReader(io.StringIO(buf.getvalue()))}


def _per_alt(value):
    return tuple(value) if isinstance(value, tuple) else (value,)


# ---------------------------------------------------------------------------
# Hand-worked cohort: every kit covers a window of its own, with one site in it
# ---------------------------------------------------------------------------

# site -> (kit, [(sex, alt, gt, filter) of each kit sample, or None if it has no call])
PAIR, SEXES, ALLELES, FAILED, TRIO = 11_000, 21_000, 31_000, 41_000, 51_000
SMALL_KITS = {
    PAIR:    ("PAIR",    [("female", "A", "0/1", "PASS"), ("female", "A", "0/1", "LowQual")]),
    SEXES:   ("SEXES",   [("female", "A", "0/1", "PASS"), ("male", "A", "0/1", "PASS"),
                          ("male", None, None, None)]),
    ALLELES: ("ALLELES", [("female", "A", "0/1", "PASS"), ("female", "T", "1/1", "PASS"),
                          ("female", None, None, None)]),
    FAILED:  ("FAILED",  [("female", "A", "0/1", "LowQual")]),
    TRIO:    ("TRIO",    [("female", "A", "0/1", "PASS"), ("female", "A", "0/1", "PASS"),
                          ("female", "A", "0/1", "LowQual")]),
}


def _hand_db(root, n_kit, **build):
    """Four WGS females, the small kits, and KIT with ``n_kit`` females.

    At every site WGS has one het for A (W0); at FAILED also one failed call (W1).
    KIT covers chr1:1-6000 and has one het at chr1:5000.
    """
    def site(pos, alt="A", gt="0/1", flt="PASS"):
        return ("chr1", pos, "G", alt, gt, flt)

    cohort = [("W0", "female", "WGS", [site(p) for p in (5000, *SMALL_KITS)]),
              ("W1", "female", "WGS", [site(FAILED, flt="LowQual")]),
              ("W2", "female", "WGS", []), ("W3", "female", "WGS", [])]
    beds = {}
    for pos, (tech, members) in SMALL_KITS.items():
        beds[tech] = f"chr1\t{pos - 1000}\t{pos + 1000}\n"
        for i, (sex, alt, gt, flt) in enumerate(members):
            calls = [site(pos, alt, gt, flt)] if alt else []
            cohort.append((f"{tech}{i}", sex, tech, calls))
    for i in range(n_kit):
        beds["KIT"] = "chr1\t0\t6000\n"
        cohort.append((f"K{i}", "female", "KIT", [site(5000)] if i == 0 else []))
    return _build_db(root, cohort, beds=beds, **build)


@pytest.fixture(scope="module")
def hundred_db(tmp_path_factory):
    return _hand_db(tmp_path_factory.mktemp("hundred"), 100)


@pytest.fixture(scope="module")
def covered_db(tmp_path_factory):
    """Built with --min-covered 2. Without quality thresholds every PASS carrier
    is quality evidence."""
    return _hand_db(tmp_path_factory.mktemp("covered"), 0, min_covered=2)


def test_min_pass_2_with_one_carrier_in_100(hundred_db):
    [off] = hundred_db.query("chr1", 5000, min_pass=2)
    assert (off.AC, off.AN, off.n_samples_eligible) == (2, 208, 104)
    assert (off.N_HET, off.N_HOM_REF, off.N_NO_COVERAGE) == (2, 3, 99)

    # Only the WGS samples are left. Dropping just the 99 non-carriers would give
    # AC=2, AN=10.
    on = _query_modes(hundred_db, "chr1", 5000, [("G", "A")],
                      min_pass=2, exclude_no_coverage=True)["A"]
    assert (on.AC, on.AN, on.AF, on.AC_REF, on.n_samples_eligible) == (1, 8, 0.125, 7, 4)
    assert (on.N_HET, on.N_HOM_REF, on.N_NO_COVERAGE) == (1, 3, 0)


def test_kit_meeting_the_criterion_is_kept(hundred_db):
    [r] = hundred_db.query("chr1", 5000, min_pass=1, exclude_no_coverage=True)
    assert (r.AC, r.AN, r.n_samples_eligible, r.N_NO_COVERAGE) == (2, 208, 104, 0)


def test_nobody_left_reads_as_off_target(hundred_db, tmp_path):
    """With only KIT queried nobody is left, and every command answers as it does
    where no sample is eligible."""
    kw = dict(tech=["KIT"], min_pass=2, exclude_no_coverage=True)
    assert _query_modes(hundred_db, "chr1", 5000, [("G", "A")], **kw) == {}
    # chr1:7000 is outside KIT's BED
    (dropped, off_target), stats = _annotate(
        hundred_db, tmp_path, [("chr1", 5000, "G", ["A"]), ("chr1", 7000, "G", ["A"])], **kw)
    for v in (dropped, off_target):
        assert dict(v.INFO) == {"AFQUERY_AN": 0}
    assert stats["n_uncovered"] == 2
    assert A not in _dump(hundred_db, include_ac_zero=True, **kw)


def test_group_with_nobody_left_in_dump(hundred_db):
    row = _dump(hundred_db, by_tech=True, min_pass=2, exclude_no_coverage=True)[A]
    assert (row["AC"], row["AN"], row["n_eligible"]) == ("1", "8", "4")
    assert (row["AC_WGS"], row["AN_WGS"], row["n_eligible_WGS"]) == ("1", "8", "4")
    assert row["AF_KIT"] == ""
    for field in FIELDS + ["n_eligible", "N_NO_COVERAGE"]:
        assert row[f"{field}_KIT"] == "0", field


def test_dump_groups_are_judged_on_their_own_samples(hundred_db):
    """SEXES has two carriers, one per sex: with min_pass=2 it stays in the total
    and leaves both sex groups, which then do not add up to the total."""
    row = _dump(hundred_db, by_sex=True, min_pass=2,
                exclude_no_coverage=True)["chr1", SEXES, "G", "A"]
    assert (row["AC"], row["AN"], row["n_eligible"]) == ("3", "14", "7")
    assert (row["AC_female"], row["AN_female"], row["n_eligible_female"]) == ("1", "8", "4")
    assert (row["AC_male"], row["AN_male"], row["n_eligible_male"]) == ("0", "0", "0")


# ---------------------------------------------------------------------------
# The verdict is on the technology, not on its non-carriers
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("db_name, pos, kw, before", [
    ("hundred_db", PAIR, dict(min_pass=2), (2, 10)),
    ("hundred_db", PAIR, dict(min_observed=3), (2, 10)),
    ("covered_db", PAIR, {}, (2, 10)),
    ("covered_db", TRIO, dict(min_quality_evidence=3), (3, 12)),
])
def test_kit_with_only_carriers_and_failed_calls_is_judged(request, db_name, pos, kw, before):
    """The kit holds PASS carriers and one failed call: no non-carrier to land in
    N_NO_COVERAGE, but the technology still fails the criterion."""
    db = request.getfixturevalue(db_name)
    [off] = db.query("chr1", pos, **kw)
    assert (off.AC, off.AN, off.N_FAIL, off.N_NO_COVERAGE) == (*before, 1, 0)
    [on] = db.query("chr1", pos, exclude_no_coverage=True, **kw)
    assert (on.AC, on.AN, on.AC_REF, on.N_FAIL, on.n_samples_eligible) == (1, 8, 7, 0, 4)


def test_fail_as_ref_does_not_bring_back_failed_calls(hundred_db):
    [r] = hundred_db.query("chr1", FAILED, min_pass=1, exclude_no_coverage=True, fail_as_ref=True)
    assert (r.AC, r.AN, r.AC_REF, r.N_FAIL) == (1, 8, 7, 1)


def test_fully_covered_techs_are_never_dropped(hundred_db):
    [r] = hundred_db.query("chr1", 5000, min_pass=1000, exclude_no_coverage=True)
    assert (r.AC, r.AN, r.n_samples_eligible) == (1, 8, 4)


# ---------------------------------------------------------------------------
# One verdict per position
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("db_name, two, three", [
    ("hundred_db", dict(min_pass=2), dict(min_pass=3)),
    # Each allele alone fails --min-covered 2 at build time; together they pass
    ("covered_db", {}, dict(min_quality_evidence=3)),
])
def test_alleles_share_the_verdict(request, db_name, two, three):
    """The kit carries A once and T once: two carriers at the position. A criterion
    asking for two keeps it for both alleles, one asking for three drops it."""
    db = request.getfixturevalue(db_name)
    alleles = [("G", "A"), ("G", "T")]
    kept = _query_modes(db, "chr1", ALLELES, alleles, exclude_no_coverage=True, **two)
    assert [(kept[a].AC, kept[a].AN, kept[a].AC_REF) for a in "AT"] == [(2, 14, 10), (2, 14, 10)]
    out = _query_modes(db, "chr1", ALLELES, alleles, exclude_no_coverage=True, **three)
    assert [(out[a].AC, out[a].AN, out[a].AC_REF) for a in "AT"] == [(1, 8, 7), (0, 8, 7)]


def test_annotate_absent_alleles(hundred_db, tmp_path):
    """An allele not in the database follows the verdict of its position; where
    nothing is stored no technology has evidence."""
    # KIT passes min_pass=1 at 5000 and fails at 5001, where nobody has a call
    (stored, bare), _ = _annotate(
        hundred_db, tmp_path, [("chr1", 5000, "G", ["C", "A"]), ("chr1", 5001, "G", ["A"])],
        min_pass=1, exclude_no_coverage=True)
    assert stored.INFO["AFQUERY_AN"] == 208
    assert _per_alt(stored.INFO["AFQUERY_AC"]) == (0, 2)
    assert _per_alt(stored.INFO["AFQUERY_N_HOM_REF"]) == (102, 102)
    assert (bare.INFO["AFQUERY_AN"], bare.INFO["AFQUERY_AC_REF"]) == (8, 8)
    assert (bare.INFO["AFQUERY_N_HOM_REF"], bare.INFO["AFQUERY_N_NO_COVERAGE"]) == (4, 0)

    [failing], _ = _annotate(hundred_db, tmp_path, [("chr1", 5000, "G", ["C", "A"])],
                             min_pass=2, exclude_no_coverage=True)
    assert failing.INFO["AFQUERY_AN"] == 8
    assert _per_alt(failing.INFO["AFQUERY_AC"]) == (0, 1)
    assert _per_alt(failing.INFO["AFQUERY_N_HOM_REF"]) == (3, 3)
    assert _per_alt(failing.INFO["AFQUERY_N_NO_COVERAGE"]) == (0, 0)


# ---------------------------------------------------------------------------
# Quality data
# ---------------------------------------------------------------------------

def test_stored_build_verdict_drops_the_tech(test_db, tmp_path):
    """chr1:3500: S07 is WES_B's only carrier, S08 and S09 are stored as filtered."""
    db = Database(_make_phase2_db(test_db, tmp_path, [8, 9], [7]))
    [off] = db.query("chr1", 3500)
    [on] = db.query("chr1", 3500, exclude_no_coverage=True)
    assert off.N_NO_COVERAGE == 2
    assert on.N_NO_COVERAGE == 0
    assert on.n_samples_eligible == off.n_samples_eligible - 3


def test_quality_evidence_needs_quality_data(test_db):
    with pytest.raises(ValueError, match="coverage quality"):
        Database(test_db).query("chr1", 3500, min_quality_evidence=1, exclude_no_coverage=True)


# ---------------------------------------------------------------------------
# Warnings, CLI and variant-info
# ---------------------------------------------------------------------------

def _messages(func, *args, **kw):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        func(*args, **kw)
    return [str(w.message) for w in caught
            if issubclass(w.category, AfqueryWarning) and "exclude_no_coverage" in str(w.message)]


def _every_command(db, tmp_path):
    vcf = tmp_path / "w.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n##contig=<ID=chr1>\n"
                   "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                   "chr1\t5000\t.\tG\tA\t.\tPASS\t.\n")
    return [
        (db.query, ("chr1", 5000)),
        (db.query_region, ("chr1", 1, 6000)),
        (db.query_region_multi, ([("chr1", 1, 200), ("chr1", 4000, 6000)],)),
        (db.query_batch, ("chr1", [A[1:]])),
        (db.query_batch_multi, ([A],)),
        (db.annotate_vcf, (str(vcf), str(tmp_path / "w.out.vcf"))),
        (db.dump, (io.StringIO(),)),
    ]


def test_each_command_warns_once(hundred_db, tmp_path):
    for func, args in _every_command(hundred_db, tmp_path):
        extra = {"n_workers": 1} if func in (hundred_db.dump, hundred_db.annotate_vcf) else {}
        [msg] = _messages(func, *args, min_pass=2, exclude_no_coverage=True, **extra)
        assert "biases AF upwards" in msg
        [msg] = _messages(func, *args, exclude_no_coverage=True, **extra)
        assert "no effect" in msg
        assert _messages(func, *args, min_pass=2, **extra) == []


def test_build_time_criterion_counts_as_active(covered_db):
    [msg] = _messages(covered_db.query, "chr1", PAIR, exclude_no_coverage=True)
    assert "biases AF upwards" in msg


def test_no_active_criterion_changes_nothing(hundred_db, tmp_path):
    assert hundred_db.query_region("chr1", 1, 6000, exclude_no_coverage=True) == \
        hundred_db.query_region("chr1", 1, 6000)
    assert _dump(hundred_db, by_tech=True, exclude_no_coverage=True) == \
        _dump(hundred_db, by_tech=True)
    recs = [("chr1", 5000, "G", ["A", "C"]), ("chr1", 5001, "G", ["A"])]
    on, off = (_annotate(hundred_db, tmp_path, recs, exclude_no_coverage=x)[0]
               for x in (True, False))
    assert [str(v) for v in on] == [str(v) for v in off]


def test_cli(hundred_db, tmp_path):
    db = str(hundred_db._path)
    run = CliRunner().invoke
    flags = ["--min-pass", "2", "--exclude-no-coverage"]

    batch = tmp_path / "v.tsv"
    batch.write_text("chr1\t5000\tG\tA\n")
    for where in (["--locus", "chr1:5000"], ["--region", "chr1:4000-6000"],
                  ["--from-file", str(batch)]):
        res = run(cli, ["query", "--db", db, *where, "--format", "tsv", "--no-warn", *flags])
        [row] = csv.DictReader(io.StringIO(res.stdout), delimiter="\t")
        assert (row["AC"], row["AN"], row["n_eligible"]) == ("1", "8", "4")

    out = tmp_path / "d.csv"
    assert run(cli, ["dump", "--db", db, "-o", str(out), "--threads", "1", *flags]).exit_code == 0
    with open(out) as f:
        [row] = [r for r in csv.DictReader(f) if r["pos"] == "5000"]
    assert (row["AC"], row["AN"], row["n_eligible"]) == ("1", "8", "4")

    vcf = tmp_path / "a.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n##contig=<ID=chr1>\n"
                   "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                   "chr1\t5000\t.\tG\tA\t.\tPASS\t.\n")
    res = run(cli, ["annotate", "--db", db, "--input", str(vcf),
                    "--output", str(tmp_path / "a.out.vcf"), "--threads", "1", *flags])
    assert res.exit_code == 0
    annotated = cyvcf2.VCF(str(tmp_path / "a.out.vcf"))
    assert "without enough coverage evidence" in annotated.get_header_type("AFQUERY_AN")["Description"]
    [v] = annotated
    assert (v.INFO["AFQUERY_AC"], v.INFO["AFQUERY_AN"]) == (1, 8)


def test_variant_info_ignores_the_option(hundred_db):
    """The dropped carriers stay listed with their genotype, next to the
    no_coverage samples of their technology."""
    infos = [
        hundred_db._engine.variant_info(QueryParams("chr1", 5000, SampleFilter(
            min_pass=2, exclude_no_coverage=on)))
        for on in (False, True)
    ]
    assert infos[0] == infos[1]
    kit = [c for c in infos[1] if c.tech_name == "KIT"]
    assert [c.sample_name for c in kit if c.genotype == "het"] == ["K0"]
    assert sum(c.genotype == "no_coverage" for c in kit) == 99


# ---------------------------------------------------------------------------
# Random cohorts against an independent count
# ---------------------------------------------------------------------------

# Five buckets; every kit covers a different subset of the positions
SITES = [("chr1", p) for p in (5000, 5010, 5020, 8000, 8010, 8020)]
SITES += [("chrX", 100_000), ("chrX", 100_010), ("chrX", 5_000_000), ("chrX", 5_000_010),
          ("chrY", 2_700_000), ("chrY", 2_700_010), ("chrM", 300), ("chrM", 310)]
BEDS = {
    "KIT1": "chr1\t0\t9000\nchrX\t0\t6000000\nchrY\t0\t3000000\nchrM\t0\t1000\n",
    "KIT2": "chr1\t4000\t6000\nchrX\t4000000\t6000000\nchrM\t0\t1000\n",
    "KIT3": "chr1\t0\t9000\nchrX\t0\t200000\nchrY\t0\t3000000\n",
}
MIN_DP = 20
SPLIT = 16   # samples in the first build; the rest are added later


def _random_cohort(root):
    """Write 20 VCFs with DP. Returns (manifest rows, {(sample, chrom, pos): DP})."""
    rng = random.Random(7)
    depth, rows = {}, []
    for i in range(20):
        name = f"S{i}"
        sex = rng.choice(["male", "female"])
        tech = ["WGS", *BEDS][i % 4]
        lines = []
        for chrom, pos in SITES:
            if chrom == "chrY" and sex == "female":
                continue
            if rng.random() > (0.35 if tech != "KIT3" else 0.8):
                continue
            haploid = chrom in ("chrY", "chrM") or (pos > 3_000_000 and sex == "male")
            alt, gt = rng.choice(
                [("A", "1"), ("T", "1")] if haploid else
                [("A", "0/1"), ("A", "1/1"), ("T", "0/1"), ("T", "1/1"), ("A,T", "1/2")])
            flt = rng.choice(["PASS", "PASS", "PASS", "LowQual"])
            depth[name, chrom, pos] = dp = rng.choice([5, 40])
            lines.append(f"{chrom}\t{pos}\t.\tG\t{alt}\t.\t{flt}\t.\tGT:DP\t{gt}:{dp}\n")
        vcf = root / f"{name}.vcf"
        vcf.write_text(
            '##fileformat=VCFv4.2\n##FILTER=<ID=LowQual,Description="Low quality">\n'
            + "".join(f"##contig=<ID={c}>\n" for c in ("chr1", "chrX", "chrY", "chrM"))
            + '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            + '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
            + f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{name}\n" + "".join(lines))
        rows.append(f"{name}\t{sex}\t{tech}\t{vcf}\tP{i % 2}\n")
    return rows, depth


def _expected(cohort, depth, chrom, pos, alt, samples, min_covered,
              min_pass=0, min_observed=0, min_quality_evidence=0, fail_as_ref=False):
    """Counts of one allele once the failing technologies are taken out."""
    states = {}
    for (c, p, _ref, _alt), calls in cohort.calls.items():
        if (c, p) == (chrom, pos):
            for s, state in calls.items():
                states.setdefault(s, set()).add(state)
    passing = {s for s, st in states.items() if st & {"het", "hom"}}
    good = {s for s in passing if depth[s, chrom, pos] >= MIN_DP}

    eligible = cohort.eligible(chrom, pos, samples)
    kept = []
    for tech in sorted({cohort.tech[s] for s in eligible}):
        mine = {s for s in eligible if cohort.tech[s] == tech}
        whole = {s for s in cohort.samples if cohort.tech[s] == tech}
        if tech == "WGS" or (
            len(mine & passing) >= min_pass
            and len(mine & set(states)) >= min_observed
            and len(mine & good) >= min_quality_evidence
            and len(whole & good) >= min_covered
        ):
            kept += mine
    want = cohort.expect(chrom, pos, "G", alt, samples=kept, fail_as_ref=fail_as_ref)
    want["N_NO_COVERAGE"] = 0
    return want


CRITERIA = [
    {}, dict(min_pass=1), dict(min_pass=2), dict(min_observed=2), dict(min_quality_evidence=1),
    dict(min_pass=1, min_observed=3), dict(min_pass=2, min_quality_evidence=2, fail_as_ref=True),
]


def _by_position(results):
    out = {}
    for r in results:
        out.setdefault((r.variant.chrom, r.variant.pos), {})[r.variant.alt] = r
    return out


def _check_against_brute_force(db, cohort, depth, min_covered, tmp_path, criteria_sets):
    """Every site of the cohort through every query mode, annotate and dump.

    Each set of criteria is checked on the whole cohort and one subset of it, and
    dump on every sex x technology group.
    """
    everyone = ({}, cohort.samples)
    subsets = [({"sex": x}, [s for s in cohort.samples if cohort.sex[s] == x])
               for x in ("female", "male")]
    subsets += [({"tech": [x]}, [s for s in cohort.samples if cohort.tech[s] == x])
                for x in ("KIT1", "KIT3")]
    # Sorted, as annotate writes the records bucket by bucket; nothing is stored at 6000
    records = [("chr1", 5000, "G", ["A", "T", "C"]), ("chr1", 6000, "G", ["A"])]
    records += [(c, p, "G", ["A", "T", "C"]) for c, p in SITES[1:]]
    chroms = [(c, 1, 10_000_000) for c in ("chr1", "chrX", "chrY", "chrM")]
    groups = {f"{sex}_{tech}": [s for s in cohort.samples
                                if (cohort.sex[s], cohort.tech[s]) == (sex, tech)]
              for sex in ("male", "female") for tech in ("WGS", *BEDS)}
    dropped = 0
    for n, criteria in enumerate(criteria_sets):
        kw = dict(criteria, exclude_no_coverage=True)

        def expected(chrom, pos, alt, samples):
            return _expected(cohort, depth, chrom, pos, alt, samples, min_covered, **criteria)

        for selection, samples in (everyone, subsets[n % len(subsets)]):
            regions = _by_position(db.query_region_multi(chroms, **selection, **kw))
            assert _by_position(db.query_batch_multi(sorted(cohort.calls), **selection, **kw)) \
                == regions, (criteria, selection)
            if samples is cohort.samples:
                for chrom, pos in SITES:
                    assert {r.variant.alt: r for r in db.query(chrom, pos, **kw)} \
                        == regions.get((chrom, pos), {}), (criteria, chrom, pos)
            annotated, _ = _annotate(db, tmp_path, records, **selection, **kw)
            for (chrom, pos, _ref, alts), v in zip(records, annotated, strict=True):
                where = (criteria, selection, chrom, pos)
                want = {alt: expected(chrom, pos, alt, samples) for alt in alts}
                n_eligible = want["A"]["n_eligible"]
                dropped += n_eligible < len(cohort.eligible(chrom, pos, samples))

                got = regions.get((chrom, pos), {})
                stored = {a for a in alts if (chrom, pos, "G", a) in cohort.calls}
                assert set(got) == (stored if n_eligible else set()), where
                for alt, r in got.items():
                    have = {f: getattr(r, f) for f in FIELDS + ["N_NO_COVERAGE"]}
                    assert {**have, "n_eligible": r.n_samples_eligible} == want[alt], (where, alt)
                    assert r.AN == r.AC_REF + sum(x.AC for x in got.values()), where

                assert v.INFO["AFQUERY_AN"] == want["A"]["AN"], where
                for f in FIELDS + ["N_NO_COVERAGE"] if n_eligible else []:
                    values = [want[a][f] for a in alts]
                    per_site = f in ("AN", "AC_REF", "N_FAIL")
                    assert _per_alt(v.INFO[f"AFQUERY_{f}"]) == tuple(
                        values[:1] if per_site else values), (where, f)

        rows = _dump(db, include_ac_zero=True, by_sex=True, by_tech=True, **kw)
        for key in cohort.calls:
            chrom, pos, _ref, alt = key
            want = expected(chrom, pos, alt, cohort.samples)
            assert (key in rows) == (want["n_eligible"] > 0), (criteria, key)
            if key in rows:
                assert {f: int(rows[key][f]) for f in want} == want, (criteria, key)
                for label, samples in groups.items():
                    want = expected(chrom, pos, alt, samples)
                    assert {f: int(rows[key][f"{f}_{label}"]) for f in want} == want, \
                        (criteria, key, label)
    assert dropped > 5   # the cohort does exercise the option


@pytest.fixture(scope="module")
def random_cohort(tmp_path_factory):
    """(rows, depth, beds, manifest, build, cohort): build(min_covered) makes a database of
    the first SPLIT samples; manifest(rows) and cohort(rows) take manifest rows."""
    from afquery.preprocess import run_preprocess

    root = tmp_path_factory.mktemp("random")
    beds = root / "beds"
    beds.mkdir()
    for tech, text in BEDS.items():
        (beds / f"{tech}.bed").write_text(text)
    rows, depth = _random_cohort(root)

    def manifest(selected):
        path = root / "manifest.tsv"
        path.write_text("sample_name\tsex\ttech_name\tvcf_path\tphenotype_codes\n"
                        + "".join(selected))
        return path

    def build(min_covered):
        db = root / f"db{min_covered}"
        run_preprocess(manifest_path=str(manifest(rows[:SPLIT])), output_dir=str(db),
                       genome_build="GRCh37", bed_dir=str(beds), threads=1,
                       min_dp=MIN_DP, min_covered=min_covered)
        return Database(str(db))

    def cohort(selected):
        return oracle.Cohort(manifest(selected), bed_dir=beds)

    return rows, depth, beds, manifest, build, cohort


def test_random_cohort_matches_brute_force(random_cohort, tmp_path):
    rows, depth, _beds, _manifest, build, cohort = random_cohort
    _check_against_brute_force(build(0), cohort(rows[:SPLIT]), depth, 0, tmp_path, CRITERIA)


def test_random_cohort_with_min_covered(random_cohort, tmp_path):
    """The build-time criterion, on the cohort as built and as it is after
    adding and removing samples."""
    rows, depth, beds, manifest, build, cohort = random_cohort
    db = build(2)
    _check_against_brute_force(db, cohort(rows[:SPLIT]), depth, 2, tmp_path,
                               [{}, dict(min_pass=3), dict(min_quality_evidence=2)])

    db.add_samples(str(manifest(rows[SPLIT:])), threads=1, bed_dir=str(beds))
    gone = {"S0", "S5", "S6", "S11"}
    db.remove_samples(sorted(gone))
    now = cohort(rows)
    now.samples = [s for s in now.samples if s not in gone]
    # The rows of removed carriers stay in the database until it is compacted
    now.calls = {k: {s: st for s, st in calls.items() if s not in gone}
                 for k, calls in now.calls.items()}
    _check_against_brute_force(db, now, depth, 2, tmp_path, [{}, dict(min_observed=3)])
