"""Tests for ecosystem.fatigue_marin. Spec: docs/specs/project-05-fatigue.md, Part A.

Oracle case 20, spec v1.1, Shigley 11th ed. constants (steel, Sut = 600 MPa, machined, d = 30 mm, rotating bending,
kd = kf = 1, 99% reliability):
    Se' = 0.5 x 600 = 300 MPa
    ka  = 3.04 x 600^-0.217 = 0.75860
    kb  = 1.24 x 30^-0.107  = 0.86173
    kc  = 1 (bending), ke = 0.814 (99%)
    Se  = 0.75860 x 0.86173 x 1 x 1 x 0.814 x 1 x 300 = 159.64 MPa

Marin constants checked by the owner against Shigley 11th ed. (2026-12-18).
"""
import dataclasses
import math
import warnings

import pytest

from ecosystem.fatigue_marin import (
    EnduranceLimit,
    endurance_limit,
    load_factor,
    reliability_factor,
    size_factor,
    specimen_endurance_limit,
    surface_factor,
)
from ecosystem.units import Q_

REL = 1e-3

SUT = Q_(600, "MPa")
D = Q_(30, "mm")


def case20(**overrides) -> EnduranceLimit:
    kwargs = dict(
        finish="machined",
        d=D,
        loading="bending",
        kd=1.0,
        kf=1.0,
        reliability_percent=99,
    )
    kwargs.update(overrides)
    sut = kwargs.pop("sut", SUT)
    return endurance_limit(sut, **kwargs)


@pytest.fixture
def no_warnings():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        yield


# A1 to A4: oracle case 20 ------------------------------------------------------


def test_a1_case20_specimen_endurance_limit(no_warnings):
    """Se' = 0.5 x 600 MPa = 300 MPa."""
    se_prime = specimen_endurance_limit(SUT)
    assert str(se_prime.units) == "pascal"
    assert se_prime.magnitude == pytest.approx(300e6, rel=REL)


def test_a2_case20_surface_factor(no_warnings):
    """ka = 3.04 x 600^-0.217 = 0.75860."""
    assert surface_factor(SUT, "machined") == pytest.approx(0.75860, rel=REL)


def test_a3_case20_size_factor(no_warnings):
    """kb = 1.24 x 30^-0.107 = 0.86173."""
    assert size_factor(D, "bending") == pytest.approx(0.86173, rel=REL)


def test_a4_case20_corrected_endurance_limit(no_warnings):
    """Se = 0.75860 x 0.86173 x 1 x 1 x 0.814 x 1 x 300 MPa = 159.64 MPa."""
    r = case20()
    assert str(r.se.units) == "pascal"
    assert str(r.se_prime.units) == "pascal"
    assert r.se_prime.magnitude == pytest.approx(300e6, rel=REL)
    assert r.se.magnitude == pytest.approx(159.64e6, rel=REL)
    assert r.ka == pytest.approx(0.75860, rel=REL)
    assert r.kb == pytest.approx(0.86173, rel=REL)
    assert r.kc == 1.0
    assert r.kd == 1.0
    assert r.ke == 0.814
    assert r.kf == 1.0


# A5: Se' cap -------------------------------------------------------------------


def test_a5_se_prime_capped_above_1400_mpa():
    """Sut 1500 MPa > 1400 MPa, so Se' = 700 MPa (not 0.5 x 1500 = 750 MPa)."""
    with pytest.warns(UserWarning, match="700 MPa"):
        se_prime = specimen_endurance_limit(Q_(1500, "MPa"))
    assert se_prime.magnitude == pytest.approx(700e6, rel=REL)


def test_a5_se_prime_at_1400_mpa_is_not_capped(no_warnings):
    """Sut = 1400 MPa is on the 0.5 Sut branch: Se' = 700 MPa, no warning."""
    assert specimen_endurance_limit(Q_(1400, "MPa")).magnitude == pytest.approx(
        700e6, rel=REL
    )


# A6, A7: size factor branches ---------------------------------------------------


@pytest.mark.parametrize(
    "d_mm, expected",
    [
        (7.62, 0.99782),  # 1.24 x 7.62^-0.107; not exactly 1 because 1.24 is rounded
        (51.0, 0.81416),  # 1.24 x 51^-0.107 (upper end of the first fit)
        (100.0, 0.73279),  # 1.51 x 100^-0.157
        (254.0, 0.63302),  # 1.51 x 254^-0.157
    ],
)
def test_a6_size_factor_branches(no_warnings, d_mm, expected):
    assert size_factor(Q_(d_mm, "mm"), "bending") == pytest.approx(expected, rel=REL)


def test_a6_torsion_uses_bending_fits(no_warnings):
    """Eq. 6-20 applies to bending and torsion alike."""
    assert size_factor(D, "torsion") == size_factor(D, "bending")


def test_a7_size_factor_seam_at_51_mm(no_warnings):
    """Just above 51 mm the second fit applies: 1.51 x 51^-0.157 = 0.81449.

    The two fits differ by 0.04% at 51 mm (0.81416 vs 0.81449). That is a
    curve-fit seam in Shigley's Eq. 6-20, not a bug.
    """
    below = size_factor(Q_(51, "mm"), "bending")
    # d = 51 mm exactly must use the first fit. rel 1e-9 because the two fits
    # are within rel 1e-3 of each other here.
    assert below == pytest.approx(1.24 * 51**-0.107, rel=1e-9)
    above = size_factor(Q_(51.0001, "mm"), "bending")
    assert above == pytest.approx(0.81449, rel=REL)
    assert above > below
    assert (above - below) / below == pytest.approx(4.07e-4, rel=0.05)


# A8: axial ---------------------------------------------------------------------


def test_a8_axial(no_warnings):
    assert size_factor(None, "axial") == 1.0
    assert size_factor(Q_(500, "mm"), "axial") == 1.0
    assert load_factor("axial") == 0.85


def test_load_factor_bending(no_warnings):
    assert load_factor("bending") == 1.0


def test_load_factor_torsion_warns():
    with pytest.warns(UserWarning, match="von Mises"):
        assert load_factor("torsion") == 0.59


def test_endurance_limit_axial_without_diameter(no_warnings):
    """Axial, d omitted: Se = 0.75860 x 1 x 0.85 x 1 x 0.814 x 1 x 300 = 157.46 MPa."""
    r = case20(loading="axial", d=None)
    assert r.kb == 1.0
    assert r.kc == 0.85
    assert r.se.magnitude == pytest.approx(157.46e6, rel=REL)


def test_endurance_limit_torsion_warns_once():
    """Se = 0.75860 x 0.86173 x 0.59 x 0.814 x 300 MPa = 94.185 MPa."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = case20(loading="torsion")
    assert len(caught) == 1
    assert "kc = 0.59" in str(caught[0].message)
    assert r.se.magnitude == pytest.approx(94.185e6, rel=REL)


# A9: reliability ---------------------------------------------------------------


@pytest.mark.parametrize(
    "percent, expected",
    [
        (50, 1.000),
        (90, 0.897),
        (95, 0.868),
        (99, 0.814),
        (99.9, 0.753),
        (99.99, 0.702),
    ],
)
def test_a9_reliability_table(percent, expected):
    assert reliability_factor(percent) == expected


@pytest.mark.parametrize("percent", [97, 99.999, 99.9999])
def test_a9_unlisted_reliability_raises(percent):
    """97 was never tabulated; 99.999 and 99.9999 are in the 9th ed. Table 6-5
    but not the 11th ed. Table 6-4."""
    with pytest.raises(ValueError, match="99.99"):
        reliability_factor(percent)


# A10: mixed units --------------------------------------------------------------


def test_a10_mixed_units(no_warnings):
    """Case 20 in US units: 87.02 ksi = 599.98 MPa, 1.1811 in = 30.000 mm.

    Se = 159.64 MPa to rel 1e-3.
    """
    r = case20(sut=Q_(87.02, "ksi"), d=Q_(1.1811, "inch"))
    assert r.se.magnitude == pytest.approx(159.64e6, rel=REL)


# A11: validation ---------------------------------------------------------------


@pytest.mark.parametrize(
    "overrides, match",
    [
        ({"sut": Q_(0, "MPa")}, "sut"),
        ({"sut": Q_(-600, "MPa")}, "sut"),
        ({"finish": "polished"}, "machined"),
        ({"loading": "shear"}, "bending"),
        ({"d": Q_(7.6, "mm")}, "7.62"),
        ({"d": Q_(2.79, "mm")}, "7.62"),  # was the 9th ed. lower limit
        ({"d": Q_(255, "mm")}, "254"),
        ({"d": Q_(300, "mm"), "loading": "torsion"}, "254"),
        ({"d": None}, "d"),
        ({"d": Q_(-30, "mm"), "loading": "axial"}, "d"),
        ({"kd": 0.0}, "kd"),
        ({"kd": -0.5}, "kd"),
        ({"kd": 1.21}, "kd"),
        ({"kf": 1.3}, "kf"),
        ({"kf": float("nan")}, "kf"),
        ({"kd": float("inf")}, "kd"),
        ({"reliability_percent": 97}, "reliability"),
        ({"reliability_percent": float("nan")}, "reliability"),
    ],
)
def test_a11_value_errors(overrides, match):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with pytest.raises(ValueError, match=match):
            case20(**overrides)


def test_a11_kd_kf_upper_bound_inclusive(no_warnings):
    """kd = kf = 1.2 is allowed: Se = 159.64 x 1.44 = 229.88 MPa."""
    r = case20(kd=1.2, kf=1.2)
    assert r.se.magnitude == pytest.approx(229.88e6, rel=REL)


@pytest.mark.parametrize(
    "call",
    [
        lambda: specimen_endurance_limit(600e6),
        lambda: surface_factor(600.0, "machined"),
        lambda: size_factor(30.0, "bending"),
        lambda: case20(sut=600e6),
        lambda: case20(d=0.03),
    ],
)
def test_a11_bare_float_raises_type_error(call):
    with pytest.raises(TypeError):
        call()


def test_a11_wrong_dimension_raises():
    with pytest.raises(ValueError, match="dimension"):
        case20(sut=Q_(600, "mm"))
    with pytest.raises(ValueError, match="dimension"):
        case20(d=Q_(30, "MPa"))


@pytest.mark.parametrize("bad", [True, "1.0", None])
def test_factor_wrong_type_raises_type_error(bad):
    with pytest.raises(TypeError, match="kd"):
        case20(kd=bad)


def test_reliability_bool_raises_type_error():
    with pytest.raises(TypeError, match="reliability"):
        reliability_factor(True)


def test_unknown_strings_list_valid_options():
    with pytest.raises(ValueError, match="ground.*machined.*hot_rolled.*as_forged"):
        surface_factor(SUT, "polished")
    with pytest.raises(ValueError, match="bending.*torsion.*axial"):
        load_factor("shear")
    with pytest.raises(ValueError, match="bending.*torsion.*axial"):
        size_factor(D, "shear")


def test_keyword_arguments_required():
    with pytest.raises(TypeError):
        endurance_limit(SUT, "machined", D, "bending", 1.0, 1.0, 99)
    with pytest.raises(TypeError):
        endurance_limit(SUT, finish="machined", d=D, loading="bending", kd=1.0, kf=1.0)


# Surface factor warning and table ------------------------------------------------


def test_surface_factor_above_one_warns():
    """Ground, Sut 100 MPa: ka = 1.38 x 100^-0.067 = 1.38 x 0.73451 = 1.0136 > 1, returned as computed.

    ka = 1 for ground at Sut = 1.38^(1/0.067) = 122 MPa.
    """
    with pytest.warns(UserWarning, match="ka"):
        ka = surface_factor(Q_(100, "MPa"), "ground")
    assert ka == pytest.approx(1.0136, rel=REL)
    assert ka > 1.0


@pytest.mark.parametrize(
    "finish, expected",
    [
        ("ground", 1.38 * 600**-0.067),  # 0.89897
        ("machined", 3.04 * 600**-0.217),  # 0.75860
        ("hot_rolled", 38.6 * 600**-0.650),  # 0.60366
        ("as_forged", 54.9 * 600**-0.758),  # 0.43026
    ],
)
def test_surface_factor_each_finish(no_warnings, finish, expected):
    assert surface_factor(SUT, finish) == pytest.approx(expected, rel=1e-9)


# A12: frozen -------------------------------------------------------------------


def test_a12_result_is_frozen(no_warnings):
    r = case20()
    with pytest.raises(dataclasses.FrozenInstanceError):
        r.se = Q_(1, "Pa")
    with pytest.raises(dataclasses.FrozenInstanceError):
        r.ka = 1.0


def test_se_is_product_of_factors(no_warnings):
    r = case20(finish="hot_rolled", d=Q_(120, "mm"), kd=0.9, kf=0.8, reliability_percent=90)
    product = r.ka * r.kb * r.kc * r.kd * r.ke * r.kf
    assert r.se.magnitude == pytest.approx(product * r.se_prime.magnitude, rel=1e-12)
    assert math.isfinite(r.se.magnitude)
