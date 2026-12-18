"""Tests for ecosystem.fatigue_notch. Spec: docs/specs/project-05-fatigue.md, Part B (v1.3).

Oracle case 21, notch part (Shigley 11th ed. Eqs. 6-34 to 6-36, SI fit,
owner-verified 2026-12-18). Sut = 600 MPa, r = 3 mm, Kt = 2.0.
    Bending: sqrt(a) = 1.24 - 2.25e-3(600) + 1.60e-6(600)^2 - 4.11e-10(600)^3
                     = 1.24 - 1.35 + 0.576 - 0.088776 = 0.377224 mm^0.5
             q  = 1 / (1 + 0.377224 / sqrt(3)) = 1 / (1 + 0.217790) = 0.82116
             Kf = 1 + 0.82116 (2 - 1) = 1.82116
    Torsion: sqrt(a) = 0.958 - 1.098 + 0.5148 - 0.088776 = 0.286024 mm^0.5
             q_s = 1 / (1 + 0.286024 / sqrt(3)) = 1 / (1 + 0.165136) = 0.85827

Owner decision 2026-12-18 (not in spec v1.3): where the fit gives sqrt(a) <= 0
(Sut >= 1749.5 MPa bending/axial, >= 1617.5 MPa torsion) raise ValueError.
"""
import math
import warnings

import pytest

from ecosystem.fatigue_notch import fatigue_kf, neuber_sqrt_a, notch_sensitivity
from ecosystem.units import Q_

REL = 1e-3

SUT = Q_(600, "MPa")
R = Q_(3, "mm")


@pytest.fixture
def no_warnings():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        yield


# B1 to B4: oracle case 21 ------------------------------------------------------


def test_b1_case21_sqrt_a_bending(no_warnings):
    """sqrt(a) = 1.24 - 1.35 + 0.576 - 0.088776 = 0.377224 mm^0.5."""
    sqrt_a = neuber_sqrt_a(SUT, "bending")
    assert sqrt_a.check("[length]**0.5")
    assert sqrt_a.to("mm**0.5").magnitude == pytest.approx(0.377224, rel=REL)


def test_b1_axial_shares_bending_fit(no_warnings):
    assert neuber_sqrt_a(SUT, "axial") == neuber_sqrt_a(SUT, "bending")


def test_b2_case21_q_bending(no_warnings):
    """q = 1 / (1 + 0.377224 / sqrt(3)) = 0.82116."""
    q = notch_sensitivity(R, SUT, "bending")
    assert isinstance(q, float)
    assert q == pytest.approx(0.82116, rel=REL)


def test_b3_case21_kf(no_warnings):
    """Kf = 1 + 0.82116 x (2.0 - 1) = 1.82116."""
    q = notch_sensitivity(R, SUT, "bending")
    assert fatigue_kf(2.0, q) == pytest.approx(1.82116, rel=REL)


def test_b4_case21_torsion(no_warnings):
    """sqrt(a) = 0.958 - 1.098 + 0.5148 - 0.088776 = 0.286024 mm^0.5;
    q_s = 1 / (1 + 0.286024 / sqrt(3)) = 0.85827."""
    sqrt_a = neuber_sqrt_a(SUT, "torsion")
    assert sqrt_a.to("mm**0.5").magnitude == pytest.approx(0.286024, rel=REL)
    assert notch_sensitivity(R, SUT, "torsion") == pytest.approx(0.85827, rel=REL)


def test_b4_kfs_from_q_s(no_warnings):
    """Kfs = 1 + q_s (Kts - 1) = 1 + 0.85827 x 0.6 = 1.51496 (Kts = 1.6)."""
    q_s = notch_sensitivity(R, SUT, "torsion")
    assert fatigue_kf(1.6, q_s) == pytest.approx(1.51496, rel=REL)


# B5: limits --------------------------------------------------------------------


def test_b5_kf_limits():
    """Kt = 1 means no notch: Kf = 1. q = 1: Kf = Kt. q = 0: Kf = 1."""
    assert fatigue_kf(1.0, 0.7) == 1.0
    assert fatigue_kf(2.5, 1.0) == 2.5
    assert fatigue_kf(2.5, 0.0) == 1.0


# B6: trend ---------------------------------------------------------------------


def test_b6_q_rises_with_r(no_warnings):
    """Sut 600 MPa bending, sqrt(a) = 0.377224 mm^0.5:
    r = 0.5, 1, 3, 10 mm gives q = 0.65211, 0.72610, 0.82116, 0.89342."""
    qs = [notch_sensitivity(Q_(r, "mm"), SUT, "bending") for r in (0.5, 1, 3, 10)]
    assert all(a < b for a, b in zip(qs, qs[1:]))
    assert qs == pytest.approx([0.65211, 0.72610, 0.82116, 0.89342], rel=REL)


def test_b6_q_rises_with_sut(no_warnings):
    """r = 3 mm bending: Sut 400, 600, 1000, 1400 MPa gives
    sqrt(a) = 0.569696, 0.377224, 0.179, 0.098216 mm^0.5 and
    q = 0.75249, 0.82116, 0.90633, 0.94634."""
    qs = [notch_sensitivity(R, Q_(s, "MPa"), "bending") for s in (400, 600, 1000, 1400)]
    assert all(a < b for a, b in zip(qs, qs[1:]))
    assert qs == pytest.approx([0.75249, 0.82116, 0.90633, 0.94634], rel=REL)


# B7: units ---------------------------------------------------------------------


def test_b7_radius_in_inches(no_warnings):
    """0.11811 in = 3.0000 mm, so q matches the 3 mm value, 0.82116."""
    q_in = notch_sensitivity(Q_(0.11811, "inch"), SUT, "bending")
    assert q_in == pytest.approx(notch_sensitivity(R, SUT, "bending"), rel=REL)
    assert q_in == pytest.approx(0.82116, rel=REL)


def test_b7_sut_in_ksi(no_warnings):
    """87.023 ksi = 600.00 MPa, so sqrt(a) matches 0.377224 mm^0.5."""
    sqrt_a = neuber_sqrt_a(Q_(87.023, "ksi"), "bending")
    assert sqrt_a.to("mm**0.5").magnitude == pytest.approx(0.377224, rel=REL)
    assert notch_sensitivity(R, Q_(87.023, "ksi"), "bending") == pytest.approx(
        0.82116, rel=REL
    )


def test_b7_sqrt_a_converts_to_inch_units(no_warnings):
    """0.377224 mm^0.5 = 0.377224 / sqrt(25.4) = 0.074848 in^0.5. The kpsi fit
    gives 0.074726; the 0.16% gap is the difference between the two fits."""
    sqrt_a = neuber_sqrt_a(SUT, "bending")
    assert sqrt_a.to("inch**0.5").magnitude == pytest.approx(0.074848, rel=REL)


# B8: warnings ------------------------------------------------------------------


@pytest.mark.parametrize(
    "sut_mpa, loading",
    [
        (300, "bending"),  # below 340
        (1720, "bending"),  # above 1700; sqrt(a) = 0.012088, still positive
        (300, "torsion"),
        (1600, "torsion"),  # above 1500; sqrt(a) = 0.007344, still positive
    ],
)
def test_b8_sut_outside_fit_range_warns(sut_mpa, loading):
    with pytest.warns(UserWarning, match="fit range"):
        sqrt_a = neuber_sqrt_a(Q_(sut_mpa, "MPa"), loading)
    assert sqrt_a.magnitude > 0


def test_b8_sut_warning_values():
    """Sut 300 MPa bending: sqrt(a) = 0.697903 mm^0.5, returned with a warning."""
    with pytest.warns(UserWarning, match="300.0 MPa"):
        sqrt_a = neuber_sqrt_a(Q_(300, "MPa"), "bending")
    assert sqrt_a.to("mm**0.5").magnitude == pytest.approx(0.697903, rel=REL)


@pytest.mark.parametrize(
    "sut_mpa, loading",
    [(340, "bending"), (1700, "bending"), (340, "torsion"), (1500, "torsion")],
)
def test_b8_fit_range_limits_inclusive(no_warnings, sut_mpa, loading):
    neuber_sqrt_a(Q_(sut_mpa, "MPa"), loading)


def test_b8_sharp_notch_warns():
    """r = 0.2 mm < 0.25 mm: q = 1 / (1 + 0.377224 / sqrt(0.2)) = 0.54245, with warning."""
    with pytest.warns(UserWarning, match="consider q = 1"):
        q = notch_sensitivity(Q_(0.2, "mm"), SUT, "bending")
    assert q == pytest.approx(0.54245, rel=REL)


def test_b8_r_at_0_25_mm_does_not_warn(no_warnings):
    notch_sensitivity(Q_(0.25, "mm"), SUT, "bending")


# B8: errors --------------------------------------------------------------------


@pytest.mark.parametrize(
    "sut_mpa, loading",
    [
        (1750, "bending"),  # sqrt(a) = 0 at 1749.5 MPa
        (2000, "axial"),
        (1620, "torsion"),  # sqrt(a) = 0 at 1617.5 MPa
    ],
)
def test_b8_non_positive_sqrt_a_raises(sut_mpa, loading):
    """Owner decision 2026-12-18: the fit has no meaning once sqrt(a) <= 0."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with pytest.raises(ValueError, match="sqrt\\(a\\)"):
            neuber_sqrt_a(Q_(sut_mpa, "MPa"), loading)
        with pytest.raises(ValueError, match="sqrt\\(a\\)"):
            notch_sensitivity(R, Q_(sut_mpa, "MPa"), loading)


@pytest.mark.parametrize(
    "kt, q, match",
    [
        (0.99, 0.5, "kt"),
        (-2.0, 0.5, "kt"),
        (2.0, -0.01, "q"),
        (2.0, 1.01, "q"),
        (float("nan"), 0.5, "kt"),
        (float("inf"), 0.5, "kt"),
        (2.0, float("nan"), "q"),
    ],
)
def test_b8_fatigue_kf_value_errors(kt, q, match):
    with pytest.raises(ValueError, match=match):
        fatigue_kf(kt, q)


@pytest.mark.parametrize("kt, q", [(True, 0.5), (2.0, False), ("2.0", 0.5), (2.0, None)])
def test_b8_fatigue_kf_type_errors(kt, q):
    with pytest.raises(TypeError):
        fatigue_kf(kt, q)


@pytest.mark.parametrize(
    "r, sut, match",
    [
        (Q_(0, "mm"), SUT, "r"),
        (Q_(-3, "mm"), SUT, "r"),
        (R, Q_(0, "MPa"), "sut"),
        (R, Q_(-600, "MPa"), "sut"),
        (Q_(3, "MPa"), SUT, "dimension"),
        (R, Q_(600, "mm"), "dimension"),
    ],
)
def test_b8_notch_sensitivity_value_errors(r, sut, match):
    with pytest.raises(ValueError, match=match):
        notch_sensitivity(r, sut, "bending")


@pytest.mark.parametrize(
    "call",
    [
        lambda: neuber_sqrt_a(600.0, "bending"),
        lambda: notch_sensitivity(3.0, SUT, "bending"),
        lambda: notch_sensitivity(R, 600e6, "bending"),
    ],
)
def test_b8_bare_float_raises_type_error(call):
    with pytest.raises(TypeError):
        call()


def test_b8_unknown_loading_lists_options():
    with pytest.raises(ValueError, match="bending.*axial.*torsion"):
        neuber_sqrt_a(SUT, "shear")
    with pytest.raises(ValueError, match="bending.*axial.*torsion"):
        notch_sensitivity(R, SUT, "shear")


def test_q_within_zero_one(no_warnings):
    for r in (0.25, 1, 100):
        for s in (340, 1000, 1700):
            q = notch_sensitivity(Q_(r, "mm"), Q_(s, "MPa"), "bending")
            assert 0.0 < q < 1.0 and math.isfinite(q)
