"""Confidence bounds for allele frequencies, computed from AC and AN.

Two quantities are provided, and :func:`frequency_bounds` returns both:

* :func:`clopper_pearson` -- the exact (Clopper-Pearson) binomial confidence
  interval of ``AC / AN``.
* :func:`faf95` -- the filtering allele frequency at 95 % confidence.

Both treat the ``AN`` alleles as independent draws. Relatives in the cohort,
population structure and inbreeding (the two alleles of a homozygote) break that
assumption, and the true uncertainty is then larger than the bounds suggest.

Both are written in pure Python so that no numerical library is needed at run
time. The quantiles are found by Halley iteration on ``log(tail probability)``
against ``log(p)``. Binomial and Poisson point probabilities are evaluated with
Loader's saddle-point expansion, which stays accurate for large counts where
differences of ``lgamma`` values would lose digits.

Results are memoised, since many variants in a cohort share the same counts.
"""

from functools import lru_cache
from math import exp, expm1, lgamma, log, log1p, pi, sqrt
from operator import index
from statistics import NormalDist

__all__ = ["clopper_pearson", "faf95", "frequency_bounds"]

_CACHE_SIZE = 1 << 17
_EPS = 1e-16
_TINY = 1e-300
# Halley converges cubically: after a relative step h the remaining relative
# error is of order slope**2 * h**3. Below this value it is floating-point noise.
_ERROR_TOL = 1e-14
_MAX_STEPS = 200
# Up to this AC the binomial CDF is summed term by term.
_MAX_SUMMED_AC = 30


def clopper_pearson(
    ac: int, an: int, level: float = 0.95
) -> tuple[float | None, float | None]:
    """Exact two-sided binomial confidence interval for the allele frequency.

    Args:
        ac: Allele count, ``0 <= ac <= an``.
        an: Allele number (called alleles).
        level: Confidence level, strictly between 0 and 1.

    Returns:
        ``(low, high)``. Special cases:

        * ``an == 0``: ``(None, None)``, there is nothing to estimate.
        * ``ac == 0``: ``low`` is exactly 0.
        * ``ac == an``: ``high`` is exactly 1.

    Raises:
        TypeError: if ``ac`` or ``an`` is not an integer.
        ValueError: if the counts or the level are out of range.
    """
    ac, an = _check_counts(ac, an)
    if not 0.0 < level < 1.0:
        raise ValueError(f"level must be between 0 and 1, got {level!r}")
    if an == 0:
        return None, None
    return _clopper_pearson(ac, an, level)


def faf95(ac: int, an: int) -> float | None:
    """Filtering allele frequency at 95 % confidence.

    The largest allele frequency ``f`` for which the probability of observing
    ``ac`` or more alleles, ``P(X >= ac)`` with ``X ~ Poisson(an * f)``, does
    not exceed 0.05. It equals ``chi2.ppf(0.05, 2 * ac) / (2 * an)``.

    The value refers to the samples the counts come from, taken as one group. It
    is not equivalent to the grpmax FAF of gnomAD, which is the highest of the
    values computed separately for each genetic ancestry group.

    Args:
        ac: Allele count, ``0 <= ac <= an``.
        an: Allele number (called alleles).

    Returns:
        The filtering allele frequency. Special cases:

        * ``an == 0``: ``None``.
        * ``ac <= 1`` (including ``ac == 0``): 0.0. A single observation gives
          no support for a frequency above zero; Hail and gnomAD follow the
          same convention.
        * ``ac == an``: no special treatment, the value is below 1.

    Raises:
        TypeError: if ``ac`` or ``an`` is not an integer.
        ValueError: if the counts are out of range.
    """
    ac, an = _check_counts(ac, an)
    if an == 0:
        return None
    if ac <= 1:
        return 0.0
    return _poisson_mean_bound(ac) / an


def frequency_bounds(
    ac: int, an: int
) -> tuple[float | None, float | None, float | None]:
    """``(low, high, faf95)``: 95 % Clopper-Pearson interval and FAF95.

    All three are ``None`` where there is no frequency to bound: ``an == 0``, or
    ``ac > an``. The latter only arises in databases built by releases that
    counted twice a record repeated with different genotypes for the same sample,
    and must not abort a whole query.
    """
    if an == 0 or ac > an:
        return None, None, None
    return (*clopper_pearson(ac, an), faf95(ac, an))


def _check_counts(ac: int, an: int) -> tuple[int, int]:
    # index() accepts any integer type (NumPy included) and rejects floats.
    ac, an = index(ac), index(an)
    if not 0 <= ac <= an:
        raise ValueError(f"expected 0 <= AC <= AN, got AC={ac}, AN={an}")
    return ac, an


@lru_cache(maxsize=_CACHE_SIZE)
def _clopper_pearson(ac: int, an: int, level: float) -> tuple[float, float]:
    tail = (1.0 - level) / 2.0
    if ac == an:
        return exp(log(tail) / an), 1.0

    # low(AC) == 1 - high(AN - AC). Solving only for AC <= AN / 2 keeps the
    # unknown away from 1, where the iteration loses precision.
    if 2 * ac > an:
        low, high = _clopper_pearson(an - ac, an, level)
        return 1.0 - high, 1.0 - low

    z = -NormalDist().inv_cdf(tail)

    if ac == 0:
        low = 0.0
    else:
        low = _solve(
            lambda p: _upper_tail(ac, an, p), tail, _wilson(ac - 0.5, an, -z), 1.0
        )

    if ac == 0:
        high = -expm1(log(tail) / an)
    else:
        high = _solve(
            lambda p: _lower_tail(ac, an, p), tail, _wilson(ac + 0.5, an, z), 1.0
        )

    return low, high


@lru_cache(maxsize=_CACHE_SIZE)
def _poisson_mean_bound(ac: int) -> float:
    """Poisson mean ``m`` such that ``P(X >= ac) == 0.05`` (``ac >= 2``)."""
    # Wilson-Hilferty approximation of the gamma quantile as starting point.
    z = NormalDist().inv_cdf(0.05)
    start = ac * (1.0 - 1.0 / (9.0 * ac) + z / (3.0 * sqrt(ac))) ** 3

    def tail(mean: float) -> tuple[float, float, float]:
        # P(X >= ac) = P(X = ac) * series
        term = series = 1.0
        k = ac
        while term > series * _EPS:
            k += 1
            term *= mean / k
            series += term
        return _poisson_pmf(ac, mean) * series, ac / series, ac - mean

    # The bound lies below ac, the Poisson mean at which the tail exceeds 0.5.
    return _solve(tail, 0.05, start, float(ac))


def _solve(tail, target: float, start: float, upper: float) -> float:
    """Find ``x`` in ``(0, upper)`` where a monotone tail equals ``target``.

    ``tail(x)`` returns the probability, its logarithmic derivative
    ``slope = d log(prob) / d log(x)`` and ``bend = d log|d prob / d log(x)| /
    d log(x)``, which gives the second derivative of ``log(prob)`` as
    ``slope * (bend - slope)``. The sign of the slope gives the direction of
    monotonicity. Steps that leave the current bracket are replaced by bisection.
    """
    low, high = 0.0, upper
    x = start if low < start < high else upper / 2.0
    for _ in range(_MAX_STEPS):
        prob, slope, bend = tail(x)
        if prob > 0.0:
            gap = log(prob / target)
            if gap == 0.0:
                return x
            if (gap > 0.0) == (slope > 0.0):
                high = x
            else:
                low = x
            step = -gap / slope
            # Halley's correction of the Newton step, used only near the root
            correction = 1.0 + step * (bend - slope) / 2.0
            if 0.5 < correction < 2.0:
                step /= correction
                if slope * slope * abs(step) ** 3 < _ERROR_TOL:
                    return x + x * expm1(step)
            new = x * exp(min(step, 50.0))
        else:
            # Underflow: x is far out in the tail of the distribution.
            if slope > 0.0:
                low = x
            else:
                high = x
            new = low
        if not low < new < high:
            new = (low + high) / 2.0
        if new == x:
            return x
        x = new
    raise ArithmeticError("quantile iteration did not converge")


def _upper_tail(k: int, n: int, p: float) -> tuple[float, float, float]:
    """``P(X >= k)`` for ``X ~ Binomial(n, p)``, ``0 < k < n``, slope and bend.

    Uses ``P(X >= k) = I_p(k, n - k + 1)``.
    """
    a, b = k, n - k + 1
    frac = _beta_fraction(a, b, p)
    prob = _binom_pmf(a, n + 1, p, 1.0 - p) * (b / (n + 1)) * frac
    return prob, a / ((1.0 - p) * frac), k - (n - k) * p / (1.0 - p)


def _lower_tail(k: int, n: int, p: float) -> tuple[float, float, float]:
    """``P(X <= k)`` for ``X ~ Binomial(n, p)``, ``0 < k < n``, slope and bend."""
    q = 1.0 - p
    bend = k + 1 - (n - k - 1) * p / q
    if k <= _MAX_SUMMED_AC:
        # Summing avoids evaluating 1 - p when p is tiny.
        term = total = exp(n * log1p(-p))
        for j in range(k):
            term *= (n - j) / (j + 1) * (p / q)
            total += term
        if total <= 0.0:
            return 0.0, -1.0, bend
        return total, -p * (n - k) * term / (q * total), bend
    # P(X <= k) = I_q(n - k, k + 1)
    frac = _beta_fraction(n - k, k + 1, q)
    prob = _binom_pmf(k, n, p, q) * p * frac
    return prob, -(n - k) / (q * frac), bend


def _beta_fraction(a: int, b: int, x: float) -> float:
    """Continued fraction of the incomplete beta function (modified Lentz).

    ``I_x(a, b) = x**a * (1 - x)**b / (a * B(a, b)) * fraction``
    """
    a, b = float(a), float(b)
    ab = a + b
    c = 1.0
    d = 1.0 / ((1.0 - ab * x / (a + 1.0)) or _TINY)
    result = d
    m = 0.0
    a2m = a  # a + 2 * m
    while m < 1e6:
        m += 1.0
        a2m += 2.0
        # Even step, then odd step. A zero denominator is replaced by _TINY.
        coef = m * (b - m) * x / ((a2m - 1.0) * a2m)
        d = 1.0 / ((1.0 + coef * d) or _TINY)
        c = (1.0 + coef / c) or _TINY
        result *= d * c
        coef = -(a + m) * (ab + m) * x / (a2m * (a2m + 1.0))
        d = 1.0 / ((1.0 + coef * d) or _TINY)
        c = (1.0 + coef / c) or _TINY
        delta = d * c
        result *= delta
        if -3e-16 < delta - 1.0 < 3e-16:
            return result
    raise ArithmeticError("incomplete beta fraction did not converge")


def _wilson(k: float, n: int, z: float) -> float:
    """Wilson score bound. Moving ``k`` half a count outwards brings it closer
    to the exact bound, so it is used as the starting point of the iteration."""
    p = k / n
    z2 = z * z
    half = z * sqrt(p * (1.0 - p) / n + z2 / (4.0 * n * n))
    return (p + z2 / (2.0 * n) + half) / (1.0 + z2 / n)


def _stirling_error(n: int) -> float:
    """``log(n!) - log(sqrt(2 * pi * n) * (n / e)**n)``."""
    if n <= 15:
        return lgamma(n + 1) - (n + 0.5) * log(n) + n - 0.5 * log(2.0 * pi)
    n2 = n * n
    return (1 / 12 - (1 / 360 - (1 / 1260 - (1 / 1680) / n2) / n2) / n2) / n


def _deviance(x: int, mean: float) -> float:
    """``x * log(x / mean) + mean - x``, stable when ``x`` is close to ``mean``."""
    diff = x - mean
    if abs(diff) >= 0.1 * (x + mean):
        return x * log(x / mean) - diff
    v = diff / (x + mean)
    total = diff * v
    term = 2.0 * x * v
    v2 = v * v
    j = 3
    while True:
        term *= v2
        new = total + term / j
        if new == total:
            return new
        total = new
        j += 2


def _binom_pmf(k: int, n: int, p: float, q: float) -> float:
    """Binomial point probability for ``0 < k < n``."""
    exponent = (
        _stirling_error(n)
        - _stirling_error(k)
        - _stirling_error(n - k)
        - _deviance(k, n * p)
        - _deviance(n - k, n * q)
    )
    return exp(exponent) * sqrt(n / (2.0 * pi * k * (n - k)))


def _poisson_pmf(k: int, mean: float) -> float:
    """Poisson point probability for ``k > 0``."""
    return exp(-_stirling_error(k) - _deviance(k, mean)) / sqrt(2.0 * pi * k)
