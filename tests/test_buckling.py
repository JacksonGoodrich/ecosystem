"""Tests for ecosystem.buckling. Spec: docs/specs/project-02-vessels-torsion-buckling.md, Part C.

Common bar (oracle cases 6, 11, 12): solid round steel, d = 20 mm,
E = 200 GPa, sigma_y = 250 MPa.
    A = pi 0.02^2 / 4  = 3.1416e-4 m^2
    I = pi 0.02^4 / 64 = 7.854e-9 m^4
    r = sqrt(I / A) = d / 4 = 5 mm
    transition slenderness = pi sqrt(2 x 200e9 / 250e6) = pi sqrt(1600)
                           = 40 pi = 125.66
Pinned-pinned, L = 1.0 m (case 6):
    P_cr = pi^2 x 200e9 x 7.854e-9 / 1.0^2 = 9.8696 x 1570.8 = 15503 N
    sigma_cr = 15503 / 3.1416e-4 = 49.35e6 Pa;  KL/r = 1.0 / 0.005 = 200

Sign convention: critical_load and critical_stress are positive magnitudes of
compressive capacity, not signed load effects.
"""
import math
import warnings

import pytest

from ecosystem.buckling import (
    RECOMMENDED_K_AISC,
    THEORETICAL_K,
    EulerBucklingResult,
    euler_buckling,
)
from ecosystem.sections import solid_circle
from ecosystem.units import Q_, ureg

REL = 1e-3

BAR = solid_circle(Q_(20, "mm"))


def case6_inputs():
    """Oracle case 6: pinned-pinned, L = 1.0 m."""
    return {
        "E": Q_(200, "GPa"),
        "I": BAR.I,
        "A": BAR.area,
        "L": Q_(1.0, "m"),
        "K": 1.0,
        "sigma_y": Q_(250, "MPa"),
    }


def _messages(record):
    return [str(w.message) for w in record]


# C1
def test_oracle_case6_load():
    """P_cr = pi^2 x 200e9 x 7.854e-9 / 1.0^2 = 15503 N."""
    result = euler_buckling(**case6_inputs())
    assert isinstance(result, EulerBucklingResult)
    assert result.critical_load.to("N").magnitude == pytest.approx(15503, rel=REL)


# C2
def test_oracle_case6_stress_and_slenderness():
    """sigma_cr = 15503 / 3.1416e-4 = 49.35e6 Pa; KL/r = 1.0 / 0.005 = 200;
    transition = 40 pi = 125.66."""
    result = euler_buckling(**case6_inputs())
    assert result.critical_stress.to("Pa").magnitude == pytest.approx(49.35e6, rel=REL)
    assert isinstance(result.slenderness, float)
    assert isinstance(result.transition_slenderness, float)
    assert result.slenderness == pytest.approx(200.0, rel=REL)
    assert result.transition_slenderness == pytest.approx(125.66, rel=REL)


def test_output_units_are_si():
    """critical_load in N, critical_stress in Pa."""
    result = euler_buckling(**case6_inputs())
    assert result.critical_load.units == ureg.newton
    assert result.critical_stress.units == ureg.pascal


# C3
def test_no_warning_at_oracle_case6():
    """KL/r = 200 > 125.66 and sigma_cr = 49.35 MPa < 250 MPa."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        euler_buckling(**case6_inputs())


# C4
def test_fixed_free():
    """K = 2.0: (KL)^2 = 4, P_cr = 15503 / 4 = 3876 N; KL/r = 2.0 / 0.005 = 400.
    sigma_cr = 3876 / 3.1416e-4 = 12.34e6 Pa < 250e6 Pa.
    Oracle case 11: 400 > 125.66 and sigma_cr < sigma_y, so no warning."""
    inputs = case6_inputs()
    inputs["K"] = 2.0
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        result = euler_buckling(**inputs)
        assert result.critical_load.to("N").magnitude == pytest.approx(3876, rel=REL)
        assert result.slenderness == pytest.approx(400.0, rel=REL)


# C5
def test_fixed_fixed_warns_slenderness_only():
    """K = 0.5: (KL)^2 = 0.25, P_cr = 15503 / 0.25 = 62013 N;
    sigma_cr = 62013 / 3.1416e-4 = 197.4e6 Pa < 250e6 Pa, so no yield warning;
    KL/r = 0.5 / 0.005 = 100 < 125.66, so slenderness warning."""
    inputs = case6_inputs()
    inputs["K"] = 0.5
    with pytest.warns(UserWarning) as record:
        result = euler_buckling(**inputs)
        assert result.critical_load.to("N").magnitude == pytest.approx(62013, rel=REL)
        assert result.critical_stress.to("Pa").magnitude == pytest.approx(197.4e6, rel=REL)
        assert result.slenderness == pytest.approx(100.0, rel=REL)
    messages = _messages(record)
    assert len(messages) == 1
    assert "transition slenderness" in messages[0]


# C6
def test_short_column_both_warnings():
    """Oracle case 12: L = 0.2 m, (KL)^2 = 0.04, P_cr = 15503 / 0.04 = 387578 N;
    sigma_cr = 387578 / 3.1416e-4 = 1233.7e6 Pa > 250e6 Pa;
    KL/r = 0.2 / 0.005 = 40 < 125.66."""
    inputs = case6_inputs()
    inputs["L"] = Q_(0.2, "m")
    with pytest.warns(UserWarning) as record:
        result = euler_buckling(**inputs)
        assert result.slenderness == pytest.approx(40.0, rel=REL)
        assert result.critical_load.to("N").magnitude == pytest.approx(387578, rel=REL)
        assert result.critical_stress.to("Pa").magnitude == pytest.approx(1233.7e6, rel=REL)
    messages = _messages(record)
    assert len(messages) == 2
    assert any("transition slenderness" in m for m in messages)
    assert any("yield" in m for m in messages)


# C7
def test_load_scales_with_inverse_length_squared():
    """P_cr proportional to 1 / (KL)^2: L doubled gives P_cr / 4."""
    base = euler_buckling(**case6_inputs())
    inputs = case6_inputs()
    inputs["L"] = Q_(2.0, "m")
    long = euler_buckling(**inputs)
    ratio = (base.critical_load / long.critical_load).to("").magnitude
    assert ratio == pytest.approx(4.000, rel=REL)


# C8
def test_theoretical_k_values():
    assert THEORETICAL_K == {
        "pinned-pinned": 1.0,
        "fixed-free": 2.0,
        "fixed-pinned": 0.7,
        "fixed-fixed": 0.5,
    }


# C8b
def test_recommended_k_aisc_values():
    """AISC 360 Commentary Table C-A-7.1, cases (a) to (f) (spec 1.2)."""
    assert RECOMMENDED_K_AISC == {
        "fixed-fixed": 0.65,
        "fixed-pinned": 0.80,
        "fixed-fixed-sway": 1.2,
        "pinned-pinned": 1.0,
        "fixed-free": 2.1,
        "pinned-fixed-rotation-sway": 2.0,
    }


def test_recommended_k_not_below_theoretical():
    """Design values allow for non-ideal restraint, so never below theory:
    fixed-fixed 0.65 >= 0.5; fixed-pinned 0.80 >= 0.7; pinned-pinned 1.0 >= 1.0;
    fixed-free 2.1 >= 2.0."""
    shared = RECOMMENDED_K_AISC.keys() & THEORETICAL_K.keys()
    assert shared == {"fixed-fixed", "fixed-pinned", "pinned-pinned", "fixed-free"}
    for name in shared:
        assert RECOMMENDED_K_AISC[name] >= THEORETICAL_K[name], name


# C9
def test_mixed_units():
    """200000 MPa = 200 GPa, 7854 mm^4 = 7.854e-9 m^4, 314.16 mm^2 = 3.1416e-4 m^2,
    1000 mm = 1.0 m, 0.25 GPa = 250 MPa, so same as C1: 15503 N."""
    result = euler_buckling(
        E=Q_(200000, "MPa"),
        I=Q_(7854, "mm**4"),
        A=Q_(314.16, "mm**2"),
        L=Q_(1000, "mm"),
        K=1.0,
        sigma_y=Q_(0.25, "GPa"),
    )
    assert result.critical_load.to("N").magnitude == pytest.approx(15503, rel=REL)


# C10
@pytest.mark.parametrize("bad_k", [True, "1", Q_(1.0, "")], ids=["bool", "str", "quantity"])
def test_bad_k_type_rejected(bad_k):
    inputs = case6_inputs()
    inputs["K"] = bad_k
    with pytest.raises(TypeError):
        euler_buckling(**inputs)


@pytest.mark.parametrize("bad_k", [0, -1, math.nan, math.inf], ids=["zero", "neg", "nan", "inf"])
def test_bad_k_value_rejected(bad_k):
    inputs = case6_inputs()
    inputs["K"] = bad_k
    with pytest.raises(ValueError):
        euler_buckling(**inputs)


def test_integer_k_accepted():
    """K = 1 (int) is the same as K = 1.0: P_cr = 15503 N."""
    inputs = case6_inputs()
    inputs["K"] = 1
    result = euler_buckling(**inputs)
    assert result.critical_load.to("N").magnitude == pytest.approx(15503, rel=REL)


# C11
def test_k_below_half_warns():
    """K = 0.4 < 0.5 (theoretical fixed-fixed). Also KL/r = 80 < 125.66 and
    sigma_cr = 49.35 / 0.16 = 308 MPa > 250 MPa, so the other two warn too."""
    inputs = case6_inputs()
    inputs["K"] = 0.4
    with pytest.warns(UserWarning) as record:
        euler_buckling(**inputs)
    messages = _messages(record)
    assert len(messages) == 3
    assert any("fixed-fixed" in m for m in messages)
    assert any("transition slenderness" in m for m in messages)
    assert any("yield" in m for m in messages)


# C12
PHYSICAL = ["E", "I", "A", "L", "sigma_y"]


@pytest.mark.parametrize("name", PHYSICAL)
def test_bare_float_rejected(name):
    inputs = case6_inputs()
    inputs[name] = inputs[name].magnitude
    with pytest.raises(TypeError):
        euler_buckling(**inputs)


@pytest.mark.parametrize(
    "name, wrong",
    [
        ("E", Q_(200, "m")),
        ("I", Q_(7854, "mm**2")),
        ("A", Q_(314.16, "mm**4")),
        ("L", Q_(1.0, "N")),
        ("sigma_y", Q_(250, "N")),
    ],
)
def test_wrong_dimension_rejected(name, wrong):
    inputs = case6_inputs()
    inputs[name] = wrong
    with pytest.raises(ValueError):
        euler_buckling(**inputs)


@pytest.mark.parametrize("name", PHYSICAL)
@pytest.mark.parametrize("magnitude", [0, -1])
def test_non_positive_rejected(name, magnitude):
    inputs = case6_inputs()
    inputs[name] = Q_(magnitude, inputs[name].units)
    with pytest.raises(ValueError):
        euler_buckling(**inputs)


# V2 (spec v1.3)
def test_oracle_case48_shigley_example_4_16_euler_valid():
    """Oracle case 48. Shigley Examples 4-16 to 4-18 (owner's extract,
    pp. 214 and 215). Solid round steel, d = 40 mm, l = 1.5 m, C = 1 (K = 1),
    E = 207 GPa, S_y = 500 MPa. Book: (l/k)_1 = 90.4; l/k = 1.5 / 0.010 = 150,
    so Euler applies.

    Hand calc:
        A = pi 0.04^2 / 4 = 1.2566e-3 m^2; I = pi 0.04^4 / 64 = 1.2566e-7 m^4
        r = d / 4 = 0.010 m; KL/r = 1.5 / 0.010 = 150.0
        transition = pi sqrt(2 x 207e9 / 500e6) = pi sqrt(828) = 90.40
        P_cr = pi^2 x 207e9 x 1.2566e-7 / 1.5^2 = 256,732 / 2.25 = 114.1e3 N
        sigma_cr = 114.1e3 / 1.2566e-3 = 90.8e6 Pa < 500 MPa
    150 > 90.4 and sigma_cr < S_y, so neither warning fires.
    Tolerance rel 1e-3 (90.40 against the book's 90.4).
    """
    bar = solid_circle(Q_(40, "mm"))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        result = euler_buckling(
            E=Q_(207, "GPa"), I=bar.I, A=bar.area, L=Q_(1.5, "m"),
            K=1.0, sigma_y=Q_(500, "MPa"),
        )
    assert bar.I.to("m**4").magnitude == pytest.approx(1.2566e-7, rel=REL)
    assert bar.area.to("m**2").magnitude == pytest.approx(1.2566e-3, rel=REL)
    assert result.transition_slenderness == pytest.approx(90.4, rel=REL)
    assert result.slenderness == pytest.approx(150.0, rel=REL)
    assert result.critical_load.to("kN").magnitude == pytest.approx(114.1, rel=REL)
    assert result.critical_stress.to("MPa").magnitude == pytest.approx(90.8, rel=REL)


# V3 (spec v1.3)
def test_oracle_case49_shigley_example_4_18_slenderness_warning_only():
    """Oracle case 49. Shigley Example 4-18. Same material as case 48
    (E = 207 GPa, S_y = 500 MPa, C = 1), d = 20 mm, l = 375 mm. Book:
    l/k = 75 < (l/k)_1 = 90.4, so the book switches to the Johnson parabola.
    Johnson is out of project 2's scope, so the book's d = 19.0 mm is not
    tested; this test separates the two warnings (case 12 fires both).

    Hand calc:
        A = 3.1416e-4 m^2; I = 7.854e-9 m^4; r = 0.005 m
        KL/r = 0.375 / 0.005 = 75.0 < 90.40, so the slenderness warning fires
        P_cr = pi^2 x 207e9 x 7.854e-9 / 0.375^2 = 16,046 / 0.140625 = 114.1e3 N
        sigma_cr = 114.1e3 / 3.1416e-4 = 363.2e6 Pa < 500 MPa, so no yield warning
    Tolerance rel 1e-3.
    """
    with pytest.warns(UserWarning, match="transition slenderness") as record:
        result = euler_buckling(
            E=Q_(207, "GPa"), I=BAR.I, A=BAR.area, L=Q_(0.375, "m"),
            K=1.0, sigma_y=Q_(500, "MPa"),
        )
    assert result.slenderness == pytest.approx(75.0, rel=REL)
    assert result.critical_load.to("kN").magnitude == pytest.approx(114.1, rel=REL)
    assert result.critical_stress.to("MPa").magnitude == pytest.approx(363.2, rel=REL)
    messages = _messages(record)
    assert len(messages) == 1
    assert not any("yield" in msg for msg in messages)
