"""Tests for ecosystem.tolerances_mc. Spec: docs/specs/project-04-tolerance-stackup.md, Part B.

Statistical tolerances (spec Part B), n = 200,000, fixed seed:
    mean:        |mean - expected| <= 5 se_mean
    std:         |std - expected|  <= 5 se_std
    percentiles: |p - expected|    <= 0.1 sigma_expected
    fraction:    |f - expected|    <= 5 sqrt(p (1 - p) / n)
The seed is fixed, so each run is deterministic; the margins say the checks
pass by design, not by luck.

Oracle case 5 (normal, k = 3): mean 77.00 mm, sigma = sqrt(0.035) / 3 = 0.062361 mm,
    -/+3 sigma = 77 -/+ 0.18708 = 76.813 to 77.187 mm.
Oracle case 18 (case 5, uniform): sigma = sqrt(0.035 / 3) = 0.10801 mm, all
    samples within the worst case 76.70 to 77.30 mm.
Oracle case 17: mean 0.625 mm, sigma 0.053359 mm.
Oracle case 19: case 17 with limits 0.50 to 0.80 mm, fraction out 0.010094;
    5 sqrt(0.010094 x 0.989906 / 200000) = 0.00112.
"""
import dataclasses
import math
import warnings

import numpy as np
import pytest

from ecosystem.tolerances import Contributor, rss
from ecosystem.tolerances_mc import MonteCarloResult, monte_carlo, wilson_interval
from ecosystem.units import Q_

N = 200_000
SEED = 20261216


def mm(x):
    return Q_(x, "mm")


def m(q):
    return q.to("m").magnitude


def case5(distribution="normal"):
    return [
        Contributor.symmetric("p1", mm(25.00), mm(0.10), +1, distribution),
        Contributor.symmetric("p2", mm(40.00), mm(0.15), +1, distribution),
        Contributor.symmetric("p3", mm(12.00), mm(0.05), +1, distribution),
    ]


def case17():
    return [
        Contributor("A", mm(50.00), mm(0.20), mm(0.00), +1),
        Contributor("B", mm(20.00), mm(0.05), mm(-0.10), -1),
        Contributor.symmetric("C", mm(29.50), mm(0.10), -1),
    ]


def quiet_mc(parts, **kw):
    """Run monte_carlo and fail on any warning."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        return monte_carlo(parts, **kw)


# B1
def test_reproducible():
    a = monte_carlo(case17(), n_samples=N, seed=SEED, keep_samples=True)
    b = monte_carlo(case17(), n_samples=N, seed=SEED, keep_samples=True)
    assert isinstance(a, MonteCarloResult)
    assert np.array_equal(a.samples, b.samples)
    assert a.mean == b.mean
    assert a.std == b.std


# B2
def test_seed_matters():
    a = monte_carlo(case17(), n_samples=N, seed=1, keep_samples=True)
    b = monte_carlo(case17(), n_samples=N, seed=2, keep_samples=True)
    assert not np.array_equal(a.samples, b.samples)


# B3
def test_case5_mean_and_std():
    """mean 77.000 mm, std sqrt(0.035)/3 = 0.062361 mm, each within 5 SE."""
    r = quiet_mc(case5(), n_samples=N, seed=SEED)
    assert abs(m(r.mean) - 77.000e-3) <= 5 * m(r.se_mean)
    assert abs(m(r.std) - 0.062361e-3) <= 5 * m(r.se_std)
    assert r.n_samples == N
    assert r.seed == SEED
    assert str(r.mean.units) == "meter"


# B4
def test_case5_percentiles():
    """p_low 77 - 0.18708 = 76.813 mm, p_high 77.187 mm, within 0.1 sigma."""
    r = quiet_mc(case5(), n_samples=N, seed=SEED)
    sigma = 0.062361e-3
    assert abs(m(r.p_low) - 76.81292e-3) <= 0.1 * sigma
    assert abs(m(r.p_high) - 77.18708e-3) <= 0.1 * sigma


# B5
def test_case18_uniform():
    """mean 77.000, std sqrt(0.035/3) = 0.10801 mm; samples inside 76.70 to 77.30 mm."""
    r = quiet_mc(case5("uniform"), n_samples=N, seed=SEED)
    assert abs(m(r.mean) - 77.000e-3) <= 5 * m(r.se_mean)
    assert abs(m(r.std) - 0.10801e-3) <= 5 * m(r.se_std)
    assert m(r.sample_min) >= 76.70e-3
    assert m(r.sample_max) <= 77.30e-3
    assert m(r.p_low) > 76.70e-3
    assert m(r.p_high) < 77.30e-3


# B6
def test_case17_mean_shift():
    """mean 50.10 - 19.975 - 29.50 = 0.625 mm, std 0.053359 mm, within 5 SE."""
    r = quiet_mc(case17(), n_samples=N, seed=SEED)
    assert abs(m(r.mean) - 0.625e-3) <= 5 * m(r.se_mean)
    assert abs(m(r.std) - 0.053359e-3) <= 5 * m(r.se_std)


# B7
def test_case19_fraction():
    """fraction_out 0.010094 within 5 sqrt(p(1-p)/n) = 0.00112."""
    r = quiet_mc(case17(), n_samples=N, seed=SEED,
                 lower_limit=mm(0.50), upper_limit=mm(0.80))
    p = 0.010094
    assert abs(r.fraction_out - p) <= 5 * math.sqrt(p * (1 - p) / N)
    lo, hi = r.fraction_out_ci
    assert lo <= r.fraction_out <= hi
    assert r.count_low + r.count_high == round(r.fraction_out * N)
    assert r.fraction_low == r.count_low / N
    assert r.fraction_high == r.count_high / N


# B8
def test_wilson_known_values():
    """(0, 100): p = 0, d = 1.038415, centre = 0.019207 / 1.038415 = 0.018496,
    half = 0.018496 -> (0, 0.036993).
    (10, 100): p = 0.1, centre = 0.119207 / 1.038415 = 0.114797,
    half = (1.887453) x sqrt(0.0009 + 0.0000960) = 0.059568 -> (0.055229, 0.17437)."""
    lo, hi = wilson_interval(0, 100)
    assert lo == 0.0
    assert hi == pytest.approx(0.036993, rel=1e-4)
    lo, hi = wilson_interval(10, 100)
    assert lo == pytest.approx(0.055229, rel=1e-4)
    assert hi == pytest.approx(0.17437, rel=1e-4)


@pytest.mark.parametrize(
    "args, exc",
    [
        ((-1, 100), ValueError),
        ((101, 100), ValueError),
        ((0, 0), ValueError),
        ((1.0, 100), TypeError),
        ((1, 100.0), TypeError),
        ((True, 100), TypeError),
    ],
)
def test_wilson_validation(args, exc):
    with pytest.raises(exc):
        wilson_interval(*args)


# B9
def test_se_formulas():
    r = quiet_mc(case17(), n_samples=N, seed=SEED)
    std = m(r.std)
    assert m(r.se_mean) == pytest.approx(std / math.sqrt(N), rel=1e-12)
    assert m(r.se_std) == pytest.approx(std / math.sqrt(2 * (N - 1)), rel=1e-12)


# B10
def test_small_n_warning():
    with pytest.warns(UserWarning, match="below 10,000"):
        monte_carlo(case17(), n_samples=5000, seed=SEED)
    quiet_mc(case17(), n_samples=10_000, seed=SEED)


# B11
def test_rare_event_warning():
    """Limits 76.5 to 77.5 mm are 0.5 / 0.062361 = 8.0 sigma out: expect no samples."""
    with pytest.warns(UserWarning, match="fell out of spec"):
        r = monte_carlo(case5(), n_samples=N, seed=SEED,
                        lower_limit=mm(76.5), upper_limit=mm(77.5))
    assert r.count_low == 0
    assert r.count_high == 0
    assert r.fraction_out == 0.0
    assert r.fraction_out_ci[0] == 0.0
    assert r.fraction_out_ci[1] > 0


# B12
def test_no_limits():
    r = quiet_mc(case17(), n_samples=N, seed=SEED)
    for field in ("count_low", "count_high", "fraction_low", "fraction_high",
                  "fraction_out", "fraction_out_ci"):
        assert getattr(r, field) is None


def test_one_sided_limit():
    r = quiet_mc(case17(), n_samples=N, seed=SEED, lower_limit=mm(0.50))
    assert r.count_high is None
    assert r.fraction_high is None
    assert r.fraction_out == r.fraction_low


# B13
def test_keep_samples():
    """Samples are metres: case 5 mean 77 mm = 0.077 m."""
    assert quiet_mc(case5(), n_samples=N, seed=SEED).samples is None
    r = quiet_mc(case5(), n_samples=N, seed=SEED, keep_samples=True)
    assert isinstance(r.samples, np.ndarray)
    assert r.samples.dtype == np.float64
    assert r.samples.shape == (N,)
    assert r.samples.mean() == pytest.approx(0.077, rel=1e-3)
    assert m(r.sample_min) == r.samples.min()
    assert m(r.sample_max) == r.samples.max()


# B14
def test_zero_width_part():
    """Appending 10 +0/-0 mm (+1) adds exactly 0.010 m to every sample."""
    zero = Contributor("z", mm(10), mm(0), mm(0), +1)
    a = quiet_mc(case5(), n_samples=N, seed=SEED)
    b = quiet_mc(case5() + [zero], n_samples=N, seed=SEED)
    assert m(b.mean) - m(a.mean) == pytest.approx(0.010, rel=1e-9)
    assert m(b.std) == pytest.approx(m(a.std), rel=1e-9)


# B15
def test_global_rng_untouched():
    np.random.seed(0)
    a = np.random.random()
    np.random.seed(0)
    monte_carlo(case17(), n_samples=N, seed=SEED)
    b = np.random.random()
    assert a == b


# B16
@pytest.mark.parametrize(
    "kwargs, exc",
    [
        (dict(n_samples=1), ValueError),
        (dict(n_samples=0), ValueError),
        (dict(n_samples=10_000_001), ValueError),
        (dict(seed=-1), ValueError),
        (dict(contributors=[]), ValueError),
        (dict(contributors=case17() + [case17()[0]]), ValueError),
        (dict(lower_limit=mm(0.8), upper_limit=mm(0.5)), ValueError),
        (dict(lower_limit=mm(0.8), upper_limit=mm(0.8)), ValueError),
        (dict(n_samples=1000.0), TypeError),
        (dict(n_samples=True), TypeError),
        (dict(n_samples=None), TypeError),
        (dict(seed=1.0), TypeError),
        (dict(seed=False), TypeError),
        (dict(seed=None), TypeError),
        (dict(contributors=[case17()[0], "B"]), TypeError),
        (dict(upper_limit=0.8), TypeError),
        (dict(keep_samples=1), TypeError),
    ],
)
def test_validation(kwargs, exc):
    args = dict(contributors=case17(), n_samples=N, seed=SEED)
    args.update(kwargs)
    contributors = args.pop("contributors")
    with pytest.raises(exc):
        monte_carlo(contributors, **args)


def test_n_samples_and_seed_required():
    with pytest.raises(TypeError):
        monte_carlo(case17(), seed=SEED)
    with pytest.raises(TypeError):
        monte_carlo(case17(), n_samples=N)


def test_frozen():
    r = quiet_mc(case17(), n_samples=N, seed=SEED, keep_samples=True)
    with pytest.raises(dataclasses.FrozenInstanceError):
        r.seed = 1
    with pytest.raises(ValueError):
        r.samples[0] = 0.0


# B17
def test_rss_agreement():
    """Case 17 is all normal, so the stack is exactly normal: MC std vs RSS sigma within 5 SE."""
    r = quiet_mc(case17(), n_samples=N, seed=SEED)
    assert abs(m(r.std) - m(rss(case17()).sigma)) <= 5 * m(r.se_std)
