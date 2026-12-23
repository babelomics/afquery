"""``ci``: the confidence bounds of AF in query and annotate.

The expected bounds come from ``_exact``, which bisects the defining tail
probabilities in 50-digit decimal arithmetic and shares nothing with
``afquery.intervals``. Expected counts are worked out by hand.
"""
import csv
import inspect
import io
import json
from decimal import Decimal, localcontext
from functools import lru_cache
from math import comb

import cyvcf2
import pytest
from click.testing import CliRunner

from afquery import Database
from afquery.cli import cli

from test_exclude_no_coverage import (
    A, B, ELSEWHERE, KIT_BED, _annotate, _call, _per_alt, _query_modes,
)
from test_variant_info import _build_db

pytestmark = pytest.mark.filterwarnings("ignore::afquery.models.AfqueryWarning")

BOUNDS = ("AF_CI_LOW", "AF_CI_HIGH", "FAF95")
INFO = tuple(f"AFQUERY_{name}" for name in BOUNDS)
NONE = (None, None, None)


# ---------------------------------------------------------------------------
# Independent reference
# ---------------------------------------------------------------------------

def _bisect(increasing, target, hi):
    lo, hi = Decimal(0), Decimal(hi)
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if increasing(mid) < target else (lo, mid)
    return float(lo)


@lru_cache(maxsize=None)
def _exact(ac, an):
    """(low, high, faf95) from their definitions."""
    def at_least(k, p):
        """P(X >= k), X ~ Binomial(an, p)."""
        return 1 - sum((comb(an, i) * p**i * (1 - p)**(an - i) for i in range(k)), Decimal(0))

    def poisson_at_least(f):
        mean = an * f
        term = total = (-mean).exp()
        for i in range(1, ac):
            term *= mean / i
            total += term
        return 1 - total

    with localcontext() as ctx:
        ctx.prec = 50
        tail = Decimal("0.025")
        low = 0.0 if ac == 0 else _bisect(lambda p: at_least(ac, p), tail, 1)
        high = 1.0 if ac == an else _bisect(lambda p: at_least(ac + 1, p), 1 - tail, 1)
        faf = 0.0 if ac <= 1 else _bisect(poisson_at_least, Decimal("0.05"), 1)
    return low, high, faf


def _bounds(r):
    return tuple(getattr(r, name) for name in BOUNDS)


def _check(r, ac, an, rel=1e-9):
    assert (r.AC, r.AN) == (ac, an)
    if an == 0:
        assert (r.AF, _bounds(r)) == (None, NONE)
    else:
        assert _bounds(r) == pytest.approx(_exact(ac, an), rel=rel, abs=1e-15)


def _check_info(v, acs, an):
    assert (_per_alt(v.INFO["AFQUERY_AC"]), v.INFO["AFQUERY_AN"]) == (acs, an)
    for i, field in enumerate(INFO):
        want = [None if an == 0 else _exact(ac, an)[i] for ac in acs]
        # cyvcf2 reads INFO floats in single precision
        assert _per_alt(v.INFO[field]) == pytest.approx(want, rel=1e-7, abs=1e-15), field


def test_reference_against_known_values():
    """AC=1/AN=100 is 0.025 %-5.4 %; chi2.ppf(0.05, 4) = 0.710723."""
    assert _exact(1, 100) == pytest.approx((0.00025, 0.0544594, 0), abs=5e-6)
    assert _exact(2, 100)[2] == pytest.approx(0.710723 / 200, rel=1e-6)
    # AC=0: the rule of three, exactly 1 - 0.025 ** (1 / AN)
    assert _exact(0, 100) == pytest.approx((0, 1 - 0.025 ** 0.01, 0))


# ---------------------------------------------------------------------------
# One database with the cases that change AC and AN
# ---------------------------------------------------------------------------

X, Y = ("chrX", 5_000_000, "G", "A"), ("chrY", 5_000_000, "G", "A")
FAILED = ("chr1", 7000, "C", "T")   # every WGS sample has a failed call


@pytest.fixture(scope="module")
def db(tmp_path_factory):
    """50 KIT (1 het A) and 10 WGS samples, 5 of them male.

    WGS at chr1:5000: W0 A/A, W1 A/T, W2 T with a failed call, the rest nothing.
    """
    calls = {
        0: [_call(A, "1/1"), _call(X, "0/1")],
        1: [("chr1", 5000, "G", "A,T", "1/2")],
        2: [_call(B, "0/1", "LowQual")],
        5: [_call(X, "1"), _call(Y, "1")],
        6: [_call(X, "1"), _call(Y, "1")],
    }
    kit = [(f"K{i}", "female", "KIT", [_call(A, "0/1")] if i == 0 else [ELSEWHERE])
           for i in range(50)]
    wgs = [(f"W{i}", "male" if i >= 5 else "female", "WGS",
            [*calls.get(i, []), _call(FAILED, "0/1", "LowQual")]) for i in range(10)]
    return _build_db(tmp_path_factory.mktemp("ci"), kit + wgs, beds=KIT_BED)


# options -> AC of A, AC of T, AN at chr1:5000
CASES = [
    ({}, 4, 1, 118),
    ({"fail_as_ref": True}, 4, 1, 120),
    ({"tech": ["KIT"]}, 1, 0, 100),
    ({"tech": ["^KIT"]}, 3, 1, 18),
    ({"sex": "male"}, 0, 0, 10),
    ({"phenotype": ["NOBODY"]}, None, None, 0),
    ({"min_pass": 2}, 4, 1, 118),
    ({"min_pass": 2, "exclude_no_coverage": True}, 3, 1, 18),
    ({"min_pass": 2, "exclude_no_coverage": True, "fail_as_ref": True}, 3, 1, 20),
]


@pytest.mark.parametrize("kw, ac_a, ac_t, an", CASES)
def test_bounds_follow_the_reported_counts(db, tmp_path, kw, ac_a, ac_t, an):
    got = _query_modes(db, "chr1", 5000, [("G", "A"), ("G", "T")], ci=True, **kw)
    if an:
        _check(got["A"], ac_a, an)
        _check(got["T"], ac_t, an)
    else:
        assert got == {}
    # C is not in the database: AC=0 among the same alleles
    [v], _ = _annotate(db, tmp_path, [("chr1", 5000, "G", ["C", "T", "A"])], ci=True, **kw)
    if an:
        _check_info(v, (0, ac_t, ac_a), an)
    else:
        assert v.INFO["AFQUERY_AN"] == 0
        assert [v.INFO.get(f) for f in (*INFO, "AFQUERY_AF")] == [None] * 4


@pytest.mark.parametrize("key, kw, ac, an", [
    (X, {}, 3, 15), (X, {"sex": "male"}, 2, 5), (X, {"sex": "female"}, 1, 10),
    (Y, {}, 2, 5),
])
def test_haploid_regions(db, tmp_path, key, kw, ac, an):
    chrom, pos, ref, alt = key
    _check(_query_modes(db, chrom, pos, [(ref, alt)], ci=True, **kw)[alt], ac, an)
    [v], _ = _annotate(db, tmp_path, [(chrom, pos, ref, [alt])], ci=True, **kw)
    _check_info(v, (ac,), an)


def test_every_allele_carried(tmp_path):
    """AC = AN: the upper bound is 1."""
    single = _build_db(tmp_path, [("S0", "female", "WGS", [_call(A, "1/1")]),
                                  ("S1", "male", "WGS", [_call(A, "1/1")])])
    [r] = single.query("chr1", 5000, ci=True)
    _check(r, 4, 4)
    assert r.AF_CI_HIGH == 1.0


def test_no_called_alleles(db, tmp_path):
    """Every eligible sample failed: AN is 0 and the bounds are missing, like AF."""
    [r] = db.query("chr1", 7000, tech=["WGS"], ci=True)
    _check(r, 0, 0)
    [v], _ = _annotate(db, tmp_path, [("chr1", 7000, "C", ["T", "G"])], tech=["WGS"], ci=True)
    assert (v.INFO["AFQUERY_AN"], v.INFO["AFQUERY_N_FAIL"]) == (0, 10)
    fields = dict(f.split("=") for f in str(v).split("\t")[7].strip().split(";") if "=" in f)
    assert {fields[f] for f in (*INFO, "AFQUERY_AF")} == {".,."}
    # Counted as reference, the same calls do give an interval
    [r] = db.query("chr1", 7000, tech=["WGS"], fail_as_ref=True, ci=True)
    _check(r, 0, 20)


def test_repeated_record_does_not_abort(tmp_path):
    """A record repeated with two genotypes counts twice: AC=3 for two alleles."""
    bad = _build_db(tmp_path, [("S0", "female", "WGS", [_call(A, "0/1"), _call(A, "1/1")])])
    [r] = bad.query("chr1", 5000, ci=True)
    assert r.AC > r.AN
    assert _bounds(r) == NONE
    [v], _ = _annotate(bad, tmp_path, [("chr1", 5000, "G", ["A"])], ci=True)
    assert [v.INFO.get(f) for f in INFO] == [None] * 3


# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------

def _run(db, *args):
    res = CliRunner().invoke(cli, [args[0], "--db", str(db._path), *args[1:]])
    assert res.exit_code == 0, res.output
    return res.stdout


@pytest.mark.parametrize("mode", ["locus", "region", "file"])
def test_cli_query(db, tmp_path, mode):
    batch = tmp_path / "v.tsv"
    batch.write_text("chr1\t5000\tG\tA\nchr1\t5000\tG\tT\nchr1\t7000\tC\tT\n")
    where = {"locus": ["--locus", "chr1:5000"], "region": ["--region", "chr1:5000-7000"],
             "file": ["--from-file", str(batch)]}[mode]
    where += ["--tech", "WGS"]
    counts = [(3, 18), (1, 18), (0, 0)][:2 if mode == "locus" else 3]

    # Without the option nothing mentions the bounds; with it they go last
    off, on = (_run(db, "query", *where, "--format", "tsv", *x).splitlines() for x in ([], ["--ci"]))
    assert [line.split("\t")[:-3] for line in on] == [line.split("\t") for line in off]
    rows = [line.split("\t")[-3:] for line in on]
    assert rows[0] == list(BOUNDS)
    assert len(rows) == len(counts) + 1
    for row, (ac, an) in zip(rows[1:], counts):
        if an == 0:
            assert row == ["NA"] * 3
        else:
            assert [float(x) for x in row] == pytest.approx(_exact(ac, an), rel=1e-9)

    off, on = (json.loads(_run(db, "query", *where, "--format", "json", *x)) for x in ([], ["--ci"]))
    for old, new, (ac, an) in zip(off, on, counts, strict=True):
        assert list(new) == [*old, *BOUNDS]
        assert {k: new[k] for k in old} == old
        want = list(NONE) if an == 0 else pytest.approx(_exact(ac, an), rel=1e-9)
        assert [new[k] for k in BOUNDS] == want

    off, on = (_run(db, "query", *where, *x).splitlines() for x in ([], ["--ci"]))
    for old, new, (ac, an) in zip(off, on, counts, strict=True):
        assert new.startswith(old + "  AF_CI_LOW=")
        assert "CI" not in old and "FAF" not in old
        tail = dict(f.split("=") for f in new[len(old):].split())
        assert list(tail) == list(BOUNDS)
        if an == 0:
            assert set(tail.values()) == {"NA"}
        else:
            assert [float(x) for x in tail.values()] == pytest.approx(_exact(ac, an), rel=6e-6)


def test_tsv_resolves_small_frequencies(capsys):
    """Values around 1e-5 keep their digits instead of being cut to 6 decimals."""
    from afquery.cli import _print_results
    from afquery.models import QueryResult, VariantKey
    low, high, faf = 1.23456789e-05, 2.3456789012e-05, 9.99999e-06
    r = QueryResult(VariantKey("chr1", 1, "A", "T"), 5, 10**6, 5e-6, 500_000,
                    AF_CI_LOW=low, AF_CI_HIGH=high, FAF95=faf)
    _print_results([r], "tsv", ci=True)
    [row] = csv.DictReader(io.StringIO(capsys.readouterr().out), delimiter="\t")
    assert [float(row[k]) for k in BOUNDS] == pytest.approx([low, high, faf], rel=1e-9)
    _print_results([r], "text", ci=True)
    assert "FAF95=9.99999e-06" in capsys.readouterr().out


def test_cli_annotate(db, tmp_path):
    src = tmp_path / "in.vcf"
    src.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1>\n##contig=<ID=chrX>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t5000\t.\tG\tC,A\t.\tPASS\t.\nchr1\t5001\t.\tG\tA\t.\tPASS\t.\n"
        "chrX\t5000000\t.\tG\tA\t.\tPASS\t.\n")
    texts = {}
    for name, extra in {"off": [], "on": ["--ci"], "on2": ["--ci", "--threads", "2"]}.items():
        out = tmp_path / f"{name}.vcf"
        _run(db, "annotate", "--input", str(src), "--output", str(out), *(extra or ["--threads", "1"]))
        texts[name] = out.read_text()
    assert texts["on"] == texts["on2"]

    header_off, header_on = ([ln for ln in texts[k].splitlines() if ln.startswith("##")]
                             for k in ("off", "on"))
    assert header_on[:len(header_off)] == header_off
    vcf = cyvcf2.VCF(str(tmp_path / "on.vcf"))
    assert len(header_on) == len(header_off) + 3
    for line, field in zip(header_on[-3:], INFO):
        assert f"ID={field},Number=A,Type=Float" in line
        assert "independent alleles" in vcf.get_header_type(field)["Description"]
    assert "grpmax" in vcf.get_header_type("AFQUERY_FAF95")["Description"]

    body_off, body_on = ([ln for ln in texts[k].splitlines() if not ln.startswith("#")]
                         for k in ("off", "on"))
    for old, new in zip(body_off, body_on, strict=True):
        assert new.startswith(old + ";AFQUERY_AF_CI_LOW=")
    # The text itself keeps 10 significant digits
    written = dict(f.split("=") for f in body_on[2].split("\t")[7].split(";"))
    assert [float(written[f]) for f in INFO] == pytest.approx(_exact(3, 15), rel=1e-9)
    first, second, x = vcf
    _check_info(first, (0, 4), 118)
    _check_info(second, (0,), 120)
    _check_info(x, (3,), 15)


def test_api_results_without_the_option(db):
    [a, t] = db.query("chr1", 5000)
    assert _bounds(a) == _bounds(t) == NONE


def test_dump_does_not_offer_it(db):
    assert "ci" not in inspect.signature(Database.dump).parameters
    res = CliRunner().invoke(cli, ["dump", "--db", str(db._path), "--ci"])
    assert res.exit_code == 2 and "No such option" in res.output


@pytest.mark.parametrize("command", ["query", "annotate"])
def test_help_states_the_assumptions(command):
    text = " ".join(CliRunner().invoke(cli, [command, "--help"]).output.split())
    for phrase in ("independent alleles", "0 if AC <= 1", "not equivalent to the gnomAD grpmax FAF"):
        assert phrase in text
