"""Tests for ecosystem.tolerances. Spec: docs/specs/project-04-tolerance-stackup.md, Part A.

Oracle case 5: 25.00 +/- 0.10, 40.00 +/- 0.15, 12.00 +/- 0.05 mm, all +1.
    nominal = 77.00 mm; WC half band = 0.10 + 0.15 + 0.05 = 0.30 mm
    RSS half band = sqrt(0.01 + 0.0225 + 0.0025) = sqrt(0.035) = 0.18708 mm
    sigma (normal, k = 3) = 0.18708 / 3 = 0.062361 mm

Oracle case 17: gap = A - B - C
    A 50.00 +0.20/-0.00 (+1), B 20.00 +0.05/-0.10 (-1), C 29.50 +/- 0.10 (-1)
    nominal 0.500; means A 50.10, B 19.975, C 29.50 -> mean 0.625 mm
    WC max = 50.20 - 19.90 - 29.40 = 0.900; min = 50.00 - 20.05 - 29.60 = 0.350
    half bands 0.10, 0.075, 0.10; WC half band 0.275
    RSS half band sqrt(0.025625) = 0.16008; range 0.46492 to 0.78508
    sigma = 0.16008 / 3 = 0.053359 mm

Oracle case 19: case 17 with limits 0.50 to 0.80 mm
    z_low = -2.3426 -> 0.0095748; z_high = 3.2796 -> 0.00051968; total 0.010094
"""
import dataclasses
import math
import warnings

import pytest

from ecosystem.tolerances import (
    Contributor,
    RSSResult,
    WorstCaseResult,
    normal_cdf,
    rss,
    worst_case,
)
from ecosystem.units import Q_

REL = 1e-3


def mm(x):
    return Q_(x, "mm")


def m(q):
    """SI magnitude in metres."""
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


def no_warning_rss(parts, **kw):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        return rss(parts, **kw)


# A1
def test_case5_worst_case():
    """nominal 77.00, half band 0.10 + 0.15 + 0.05 = 0.30, range 76.70 to 77.30 mm."""
    r = worst_case(case5())
    assert isinstance(r, WorstCaseResult)
    assert m(r.nominal) == pytest.approx(77.00e-3, rel=REL)
    assert m(r.half_band) == pytest.approx(0.30e-3, rel=REL)
    assert m(r.minimum) == pytest.approx(76.70e-3, rel=REL)
    assert m(r.maximum) == pytest.approx(77.30e-3, rel=REL)
    assert str(r.nominal.units) == "meter"


# A2
def test_case5_rss():
    """half band sqrt(0.035) = 0.18708 mm, sigma 0.18708 / 3 = 0.062361 mm, mean 77.00."""
    r = no_warning_rss(case5())
    assert isinstance(r, RSSResult)
    assert m(r.half_band) == pytest.approx(0.18708e-3, rel=REL)
    assert m(r.sigma) == pytest.approx(0.062361e-3, rel=REL)
    assert m(r.mean) == pytest.approx(77.00e-3, rel=REL)
    assert m(r.nominal) == pytest.approx(77.00e-3, rel=REL)


# A3
def test_case17_worst_case():
    """nominal 0.500, mean 0.625, min 0.350, max 0.900, half band 0.275 mm."""
    r = worst_case(case17())
    assert m(r.nominal) == pytest.approx(0.500e-3, rel=REL)
    assert m(r.mean) == pytest.approx(0.625e-3, rel=REL)
    assert m(r.minimum) == pytest.approx(0.350e-3, rel=REL)
    assert m(r.maximum) == pytest.approx(0.900e-3, rel=REL)
    assert m(r.half_band) == pytest.approx(0.275e-3, rel=REL)


# A4
def test_case17_rss():
    """half band sqrt(0.1^2 + 0.075^2 + 0.1^2) = 0.16008; 0.625 -/+ 0.16008 =
    0.46492 to 0.78508; sigma 0.16008 / 3 = 0.053359 mm."""
    r = no_warning_rss(case17())
    assert m(r.half_band) == pytest.approx(0.16008e-3, rel=REL)
    assert m(r.minimum) == pytest.approx(0.46492e-3, rel=REL)
    assert m(r.maximum) == pytest.approx(0.78508e-3, rel=REL)
    assert m(r.sigma) == pytest.approx(0.053359e-3, rel=REL)
    assert m(r.mean) == pytest.approx(0.625e-3, rel=REL)


# A5
def test_case17_contributions():
    """WC: 0.10/0.275 = 0.3636, 0.075/0.275 = 0.2727, 0.3636.
    RSS: 0.01/0.025625 = 0.3902, 0.005625/0.025625 = 0.2195, 0.3902."""
    wc = worst_case(case17()).contributions
    rs = rss(case17()).contributions
    assert list(wc) == ["A", "B", "C"]
    assert list(rs) == ["A", "B", "C"]
    assert [wc[k] for k in "ABC"] == pytest.approx([0.3636, 0.2727, 0.3636], rel=REL)
    assert [rs[k] for k in "ABC"] == pytest.approx([0.3902, 0.2195, 0.3902], rel=REL)
    assert sum(wc.values()) == pytest.approx(1.0, rel=1e-12)
    assert sum(rs.values()) == pytest.approx(1.0, rel=1e-12)
    assert all(type(v) is float for v in wc.values())


# A6
def test_case19_rss_fractions():
    """Phi((0.50 - 0.625)/0.053359) = Phi(-2.3426) = 0.0095748;
    Phi((0.625 - 0.80)/0.053359) = Phi(-3.2796) = 0.00051968; sum 0.010094."""
    r = rss(case17(), lower_limit=mm(0.50), upper_limit=mm(0.80))
    assert r.fraction_low == pytest.approx(0.0095748, rel=REL)
    assert r.fraction_high == pytest.approx(0.00051968, rel=REL)
    assert r.fraction_out == pytest.approx(0.010094, rel=REL)


# A7
def test_gap_check():
    """WC range 0.350 to 0.900 lies inside 0.30 to 1.00 but not inside 0.50 to 0.80."""
    assert worst_case(case17(), lower_limit=mm(0.30), upper_limit=mm(1.00)).passes is True
    assert worst_case(case17(), lower_limit=mm(0.50), upper_limit=mm(0.80)).passes is False


# A8
def test_one_sided_limit():
    r = rss(case17(), upper_limit=mm(0.80))
    assert r.fraction_low is None
    assert r.fraction_high == pytest.approx(0.00051968, rel=REL)
    assert r.fraction_out == r.fraction_high
    assert worst_case(case17(), upper_limit=mm(0.80)).passes is False
    assert worst_case(case17(), lower_limit=mm(0.30)).passes is True


# A9
def test_no_limits():
    assert worst_case(case17()).passes is None
    r = rss(case17())
    assert r.fraction_low is None
    assert r.fraction_high is None
    assert r.fraction_out is None


# A10
def test_mixed_units():
    """40.00 mm +/- 0.15 mm given as 4.0 cm +/- 150 um gives the same answers."""
    parts = case5()
    parts[1] = Contributor.symmetric("p2", Q_(4.0, "cm"), Q_(150, "um"), +1)
    wc = worst_case(parts)
    assert m(wc.nominal) == pytest.approx(77.00e-3, rel=REL)
    assert m(wc.half_band) == pytest.approx(0.30e-3, rel=REL)
    rs = no_warning_rss(parts)
    assert m(rs.half_band) == pytest.approx(0.18708e-3, rel=REL)
    assert m(rs.sigma) == pytest.approx(0.062361e-3, rel=REL)


# A11
def test_single_contributor():
    """sqrt(t^2) = t."""
    parts = [Contributor("a", mm(10), mm(0.2), mm(-0.1), +1)]
    assert m(rss(parts).half_band) == pytest.approx(m(worst_case(parts).half_band), rel=1e-12)


# A12
def test_scaling():
    """4 x 0.1 = 0.4 mm worst case; sqrt(4) x 0.1 = 0.2 mm RSS."""
    parts = [Contributor.symmetric(f"p{i}", mm(10), mm(0.1), +1) for i in range(4)]
    assert m(worst_case(parts).half_band) == pytest.approx(0.4e-3, rel=REL)
    assert m(rss(parts).half_band) == pytest.approx(0.2e-3, rel=REL)


# A13
def test_uniform_contributors():
    """sigma = sqrt(0.035 / 3) = 0.10801 mm; half band still sqrt(0.035) = 0.18708."""
    with pytest.warns(UserWarning, match="uniform"):
        r = rss(case5("uniform"))
    assert m(r.sigma) == pytest.approx(0.10801e-3, rel=REL)
    assert m(r.half_band) == pytest.approx(0.18708e-3, rel=REL)


# A14
def test_k_sigma_2():
    """sigma = 0.2 / 2 = 0.1 mm."""
    parts = [Contributor.symmetric("a", mm(10), mm(0.2), +1, k_sigma=2.0)]
    assert m(parts[0].sigma) == pytest.approx(0.1e-3, rel=REL)
    with pytest.warns(UserWarning, match="k_sigma = 2.0"):
        r = rss(parts)
    assert m(r.sigma) == pytest.approx(0.1e-3, rel=REL)


# A15
def test_zero_width_part():
    """A 10 +0/-0 part shifts the stack by 10 mm and adds nothing to any band."""
    zero = Contributor("z", mm(10), mm(0), mm(0), +1)
    assert m(zero.half_band) == 0.0
    assert m(zero.sigma) == 0.0
    base_wc, base_rs = worst_case(case5()), rss(case5())
    wc, rs = worst_case(case5() + [zero]), rss(case5() + [zero])
    assert m(wc.half_band) == pytest.approx(m(base_wc.half_band), rel=1e-12)
    assert m(rs.half_band) == pytest.approx(m(base_rs.half_band), rel=1e-12)
    assert m(rs.sigma) == pytest.approx(m(base_rs.sigma), rel=1e-12)
    assert m(wc.nominal) == pytest.approx(87.00e-3, rel=REL)
    assert wc.contributions["z"] == 0.0
    assert rs.contributions["z"] == 0.0

    all_zero = [zero, Contributor("y", mm(5), mm(0), mm(0), -1)]
    assert worst_case(all_zero).contributions == {"z": 0.0, "y": 0.0}
    assert rss(all_zero).contributions == {"z": 0.0, "y": 0.0}


# A16
def test_direction_sign():
    flipped = [dataclasses.replace(c, direction=-c.direction) for c in case17()]
    a, b = worst_case(case17()), worst_case(flipped)
    assert m(b.nominal) == pytest.approx(-m(a.nominal), rel=1e-9)
    assert m(b.mean) == pytest.approx(-m(a.mean), rel=1e-9)
    assert m(b.minimum) == pytest.approx(-m(a.maximum), rel=1e-9)
    assert m(b.maximum) == pytest.approx(-m(a.minimum), rel=1e-9)
    assert m(b.half_band) == pytest.approx(m(a.half_band), rel=1e-12)
    ra, rb = rss(case17()), rss(flipped)
    assert m(rb.mean) == pytest.approx(-m(ra.mean), rel=1e-9)
    assert m(rb.minimum) == pytest.approx(-m(ra.maximum), rel=1e-9)
    assert m(rb.half_band) == pytest.approx(m(ra.half_band), rel=1e-12)
    assert m(rb.sigma) == pytest.approx(m(ra.sigma), rel=1e-12)


# A17
def test_symmetric_constructor():
    a = Contributor.symmetric("a", mm(25), mm(0.1), +1)
    b = Contributor("a", mm(25), mm(0.1), mm(-0.1), +1)
    assert a == b
    assert m(a.mean_size) == pytest.approx(25e-3, rel=1e-12)
    assert m(a.half_band) == pytest.approx(0.1e-3, rel=1e-12)


def test_derived_sizes():
    """25 +0.10/-0.05: min 24.95, max 25.10, mean 25.025, half band 0.075 mm."""
    c = Contributor("a", mm(25), mm(0.10), mm(-0.05), +1)
    assert m(c.min_size) == pytest.approx(24.95e-3, rel=1e-9)
    assert m(c.max_size) == pytest.approx(25.10e-3, rel=1e-9)
    assert m(c.mean_size) == pytest.approx(25.025e-3, rel=1e-9)
    assert m(c.half_band) == pytest.approx(0.075e-3, rel=1e-9)
    assert m(c.sigma) == pytest.approx(0.025e-3, rel=1e-9)
    assert str(c.nominal.units) == "meter"
    u = Contributor("u", mm(25), mm(0.10), mm(-0.05), +1, "uniform")
    assert m(u.sigma) == pytest.approx(0.075e-3 / math.sqrt(3), rel=1e-9)


# A18
def test_frozen():
    c = case17()[0]
    with pytest.raises(dataclasses.FrozenInstanceError):
        c.direction = -1
    with pytest.raises(dataclasses.FrozenInstanceError):
        worst_case(case17()).passes = True
    with pytest.raises(dataclasses.FrozenInstanceError):
        rss(case17()).sigma = mm(1)


# A19
def _contributor(**overrides):
    kw = dict(name="a", nominal=mm(10), upper_deviation=mm(0.1),
              lower_deviation=mm(-0.1), direction=1)
    kw.update(overrides)
    return Contributor(**kw)


@pytest.mark.parametrize(
    "make, exc",
    [
        (lambda: worst_case([]), ValueError),
        (lambda: rss([]), ValueError),
        (lambda: worst_case([_contributor(), _contributor()]), ValueError),
        (lambda: rss([_contributor(), _contributor()]), ValueError),
        (lambda: _contributor(nominal=mm(0)), ValueError),
        (lambda: _contributor(nominal=mm(-5)), ValueError),
        (lambda: _contributor(upper_deviation=mm(-0.2)), ValueError),
        (lambda: _contributor(nominal=mm(0.1), lower_deviation=mm(-0.2)), ValueError),
        (lambda: _contributor(nominal=mm(0.1), lower_deviation=mm(-0.1)), ValueError),
        (lambda: Contributor.symmetric("a", mm(10), mm(-0.1), 1), ValueError),
        (lambda: _contributor(nominal=mm(math.inf)), ValueError),
        (lambda: _contributor(upper_deviation=mm(math.nan)), ValueError),
        (lambda: _contributor(nominal=Q_(10, "kg")), ValueError),
        (lambda: _contributor(direction=0), ValueError),
        (lambda: _contributor(direction=2), ValueError),
        (lambda: _contributor(direction=True), ValueError),
        (lambda: _contributor(direction=1.0), ValueError),
        (lambda: _contributor(distribution="triangular"), ValueError),
        (lambda: _contributor(distribution=None), ValueError),
        (lambda: _contributor(k_sigma=0.0), ValueError),
        (lambda: _contributor(k_sigma=-3.0), ValueError),
        (lambda: _contributor(k_sigma=math.inf), ValueError),
        (lambda: _contributor(k_sigma=math.nan), ValueError),
        (lambda: worst_case(case17(), lower_limit=mm(0.8), upper_limit=mm(0.5)), ValueError),
        (lambda: rss(case17(), lower_limit=mm(0.8), upper_limit=mm(0.8)), ValueError),
        (lambda: _contributor(nominal=10.0), TypeError),
        (lambda: _contributor(lower_deviation=-0.1), TypeError),
        (lambda: Contributor.symmetric("a", mm(10), 0.1, 1), TypeError),
        (lambda: worst_case(case17(), upper_limit=0.8), TypeError),
        (lambda: rss(case17(), lower_limit=0.5), TypeError),
        (lambda: worst_case([_contributor(), "b"]), TypeError),
        (lambda: rss([_contributor(), None]), TypeError),
        (lambda: _contributor(name=5), TypeError),
        (lambda: _contributor(k_sigma=True), TypeError),
        (lambda: _contributor(k_sigma="3"), TypeError),
    ],
)
def test_validation(make, exc):
    with pytest.raises(exc):
        make()


# A20
def test_normal_cdf():
    """Standard normal table: Phi(-3) = 0.0013499, Phi(3) = 0.99865."""
    assert normal_cdf(0) == 0.5
    assert normal_cdf(-3) == pytest.approx(0.0013499, rel=1e-4)
    assert normal_cdf(3) == pytest.approx(0.99865, rel=1e-4)


# A21
def test_sigma_zero_with_limits():
    """Zero-width parts 0.8 - 0.3 = 0.5 mm exactly; 0.5 < 0.6 so all below, none above."""
    parts = [Contributor("a", mm(0.8), mm(0), mm(0), +1),
             Contributor("b", mm(0.3), mm(0), mm(0), -1)]
    r = rss(parts, lower_limit=mm(0.6), upper_limit=mm(1.0))
    assert m(r.sigma) == 0.0
    assert r.fraction_low == 1.0
    assert r.fraction_high == 0.0
    assert r.fraction_out == 1.0


# A22 (spec v1.1)
def test_oracle_case50_fischer_examples_7_2_and_8_2():
    """Oracle case 50. Fischer, Examples 7.2 (worst case) and 8.2 (RSS).
    Entered in drawing form; Fischer converts each to equal-bilateral form:
        1: 12 +1/-0.85    -> 12.075 +/- 0.925, direction -1
        2: 17 +1/-0       -> 17.5   +/- 0.5,   direction -1
        3: 57 +3/-1       -> 58     +/- 2,     direction +1 (spans the gap)
        4: limit 19 / 17  -> 18     +/- 1,     direction -1 (entered 18 +1/-1)

    Hand calc:
        nominal (drawing nominals) = 57 - 12 - 17 - 18 = 10.000 mm
        mean = 58 - 12.075 - 17.5 - 18 = 10.425 mm (book "distance 10.425")
        WC half band = 0.925 + 0.5 + 2 + 1 = 4.425 mm
            min = 10.425 - 4.425 = 6.000; max = 10.425 + 4.425 = 14.850 mm
        sum of squares = 0.855625 + 0.25 + 4 + 1 = 6.105625 (book 6.11)
        RSS half band = sqrt(6.105625) = 2.4710 mm (book 2.47)
            range 10.425 -/+ 2.4710 = 7.9540 to 12.896 mm
        RSS contributions = 0.855625, 0.25, 4, 1 over 6.105625
            = 0.14014, 0.040946, 0.65513, 0.16378
    All parts normal with k = 3, so rss must not warn.
    Tolerance rel 1e-3 on calculated values; book 2.47 at rel 2e-3.
    """
    parts = [
        Contributor("1", mm(12), mm(1), mm(-0.85), -1),
        Contributor("2", mm(17), mm(1), mm(0), -1),
        Contributor("3", mm(57), mm(3), mm(-1), +1),
        Contributor("4", mm(18), mm(1), mm(-1), -1),
    ]
    wc = worst_case(parts)
    assert m(wc.nominal) == pytest.approx(10.000e-3, rel=REL)
    assert m(wc.mean) == pytest.approx(10.425e-3, rel=REL)
    assert m(wc.minimum) == pytest.approx(6.000e-3, rel=REL)
    assert m(wc.maximum) == pytest.approx(14.850e-3, rel=REL)
    assert m(wc.half_band) == pytest.approx(4.425e-3, rel=REL)

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        r = rss(parts)
    assert m(r.half_band) == pytest.approx(2.4710e-3, rel=REL)
    assert m(r.half_band) == pytest.approx(2.47e-3, rel=2e-3)  # book value
    assert m(r.minimum) == pytest.approx(7.9540e-3, rel=REL)
    assert m(r.maximum) == pytest.approx(12.896e-3, rel=REL)
    expected = {"1": 0.14014, "2": 0.040946, "3": 0.65513, "4": 0.16378}
    for name, value in expected.items():
        assert r.contributions[name] == pytest.approx(value, rel=REL)


# A23 (spec v1.1)
def test_oracle_case51_fischer_examples_7_1_and_8_1():
    """Oracle case 51. Fischer, Examples 7.1 (worst case) and 8.1 (RSS):
    groove width in a pin. Overall length 45 +/- 0.5 (+1); groove to head
    30 +/- 0.2 (-1); tip to groove 13.2 +/- 0.5 (-1).

    Hand calc:
        nominal gap = 45 - 30 - 13.2 = 1.800 mm
        WC half band = 0.5 + 0.2 + 0.5 = 1.200 mm; min 0.600, max 3.000 mm
        sum of squares = 0.25 + 0.04 + 0.25 = 0.54
        RSS half band = sqrt(0.54) = 0.73485 mm (book 0.74)
    Book note: with only three contributors Fischer advises against the
    statistical method, so the RSS band here is a teaching check, not a
    design recommendation.
    Tolerance rel 1e-3 on 0.73485; rel 1e-2 against the printed 0.74.
    """
    parts = [
        Contributor.symmetric("overall", mm(45), mm(0.5), +1),
        Contributor.symmetric("groove to head", mm(30), mm(0.2), -1),
        Contributor.symmetric("tip to groove", mm(13.2), mm(0.5), -1),
    ]
    wc = worst_case(parts)
    assert m(wc.nominal) == pytest.approx(1.800e-3, rel=REL)
    assert m(wc.half_band) == pytest.approx(1.200e-3, rel=REL)
    assert m(wc.minimum) == pytest.approx(0.600e-3, rel=REL)
    assert m(wc.maximum) == pytest.approx(3.000e-3, rel=REL)

    r = rss(parts)
    assert m(r.half_band) == pytest.approx(0.73485e-3, rel=REL)
    assert m(r.half_band) == pytest.approx(0.74e-3, rel=1e-2)  # book value
