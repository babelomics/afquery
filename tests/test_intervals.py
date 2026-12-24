"""Tests for the confidence bounds of allele frequencies."""

import random

import pytest

from afquery.intervals import clopper_pearson, faf95

RTOL = 1e-9
# scipy's beta quantile is only used as a reference up to this AN: beyond it,
# its own relative error can exceed RTOL.
MAX_SCIPY_AN = 10**6


def _grid():
    pairs = {(ac, an) for an in range(1, 81) for ac in range(an + 1)}
    for an in (500, 5008, 10**4, 10**5, MAX_SCIPY_AN):
        acs = (0, 1, 2, 3, 10, 30, 31, 32, 100, 1000, an // 10, an // 2,
               an // 2 + 1, an - 31, an - 2, an - 1, an)
        pairs.update((ac, an) for ac in acs if 0 <= ac <= an)
    rng = random.Random(1)
    for _ in range(3000):
        an = int(10 ** rng.uniform(0, 6))
        ac = min(an, int(10 ** rng.uniform(0, 6)) if rng.random() < 0.5
                 else rng.randint(0, an))
        pairs.update([(ac, an), (an - ac, an)])
    return sorted(pairs)


@pytest.mark.parametrize("level", [0.5, 0.95, 0.99, 0.999999])
def test_clopper_pearson_matches_scipy(level):
    beta = pytest.importorskip("scipy.stats").beta
    pairs = _grid()
    tail = (1 - level) / 2
    ac = [p[0] for p in pairs]
    an = [p[1] for p in pairs]
    low = beta.ppf(tail, ac, [n - k + 1 for k, n in pairs])
    high = beta.isf(tail, [k + 1 for k in ac], [n - k for k, n in pairs])
    for k, n, ref_low, ref_high in zip(ac, an, low, high):
        got_low, got_high = clopper_pearson(k, n, level)
        ref_low = 0.0 if k == 0 else ref_low
        ref_high = 1.0 if k == n else ref_high
        assert got_low == pytest.approx(ref_low, rel=RTOL, abs=0), (k, n)
        assert got_high == pytest.approx(ref_high, rel=RTOL, abs=0), (k, n)


def test_faf95_matches_scipy():
    chi2 = pytest.importorskip("scipy.stats").chi2
    pairs = [p for p in _grid() if p[0] > 1]
    pairs += [(10**6, 10**8), (10**7, 10**9), (123456, 10**6)]
    ref = chi2.ppf(0.05, [2 * k for k, _ in pairs])
    for (k, n), quantile in zip(pairs, ref):
        assert faf95(k, n) == pytest.approx(quantile / (2 * n), rel=RTOL, abs=0), (k, n)


# Computed with 60-digit decimal arithmetic.
@pytest.mark.parametrize(
    "ac, an, level, low, high",
    [
        (1, 10**8, 0.95, 2.531780798108495e-10, 5.571643263581065e-08),
        (31, 10**8, 0.95, 2.1062996920342353e-07, 4.4002022645210184e-07),
        (1000, 10**8, 0.95, 9.389733002270437e-06, 1.0639517958009881e-05),
        (1000, 10**7, 0.99, 9.204276624237836e-05, 1.084368293381313e-04),
    ],
)
def test_clopper_pearson_large_an(ac, an, level, low, high):
    assert clopper_pearson(ac, an, level) == pytest.approx((low, high), rel=RTOL, abs=0)


def test_reference_examples():
    low, high = clopper_pearson(1, 100)
    assert low == pytest.approx(0.00025, abs=5e-6)
    assert high == pytest.approx(0.054, abs=5e-4)
    assert faf95(1, 100) == 0.0
    # chi2.ppf(0.05, 4) / 200
    assert faf95(2, 100) == pytest.approx(0.710723021397324 / 200, rel=RTOL)


def test_an_zero():
    assert clopper_pearson(0, 0) == (None, None)
    assert faf95(0, 0) is None


@pytest.mark.parametrize("an", [1, 2, 100, 10**9])
def test_boundary_counts(an):
    assert clopper_pearson(0, an)[0] == 0.0
    assert clopper_pearson(an, an)[1] == 1.0
    assert faf95(0, an) == 0.0
    assert faf95(1, an) == 0.0


def test_bounds_are_ordered_and_monotonic():
    for an in (7, 1000, 10**8):
        acs = sorted({0, 1, 2, 3, an // 3, an // 2, an // 2 + 1, an - 2, an - 1, an})
        previous = (-1.0, -1.0, -1.0)
        for ac in acs:
            low, high = clopper_pearson(ac, an)
            faf = faf95(ac, an)
            assert 0.0 <= low <= ac / an <= high <= 1.0
            assert 0.0 <= faf <= ac / an
            assert low > previous[0] and high > previous[1] and faf >= previous[2]
            previous = (low, high, faf)


@pytest.mark.parametrize("func", [clopper_pearson, faf95])
@pytest.mark.parametrize("ac, an", [(-1, 10), (11, 10), (0, -1), (1, 0)])
def test_counts_out_of_range(func, ac, an):
    with pytest.raises(ValueError):
        func(ac, an)


@pytest.mark.parametrize("func", [clopper_pearson, faf95])
def test_counts_must_be_integers(func):
    with pytest.raises(TypeError):
        func(1.0, 10)


def test_numpy_integers_are_accepted():
    np = pytest.importorskip("numpy")
    assert clopper_pearson(np.int64(3), np.int32(50)) == clopper_pearson(3, 50)
    assert faf95(np.int64(3), np.int32(50)) == faf95(3, 50)


@pytest.mark.parametrize("level", [0.0, 1.0, -0.5, 95])
def test_level_out_of_range(level):
    with pytest.raises(ValueError):
        clopper_pearson(1, 10, level)
