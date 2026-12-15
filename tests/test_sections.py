"""Tests for ecosystem.sections. Spec: docs/specs/project-02-vessels-torsion-buckling.md, Part B1.

Solid, d = 20 mm:
    A = pi 0.02^2 / 4  = 3.1416e-4 m^2
    I = pi 0.02^4 / 64 = 7.8540e-9 m^4
    J = pi 0.02^4 / 32 = 1.5708e-8 m^4
    r = sqrt(I / A) = d / 4 = 5.000e-3 m
Hollow, 40 / 30 mm:
    A = pi (0.04^2 - 0.03^2) / 4  = pi 7.0e-4 / 4   = 5.4978e-4 m^2
    I = pi (0.04^4 - 0.03^4) / 64 = pi 1.75e-6 / 64 = 8.5903e-8 m^4
    J = pi 1.75e-6 / 32 = 1.7181e-7 m^4
"""
import pytest

from ecosystem.sections import CircularSection, hollow_circle, solid_circle
from ecosystem.units import Q_, ureg

REL = 1e-3


# S1
def test_solid_d20():
    """A = 3.1416e-4 m^2, I = 7.8540e-9 m^4, J = 1.5708e-8 m^4, r = d/4 = 5 mm."""
    s = solid_circle(Q_(20, "mm"))
    assert isinstance(s, CircularSection)
    assert s.d_outer.to("m").magnitude == pytest.approx(0.020, rel=REL)
    assert s.d_inner.to("m").magnitude == 0.0
    assert s.area.to("m**2").magnitude == pytest.approx(3.1416e-4, rel=REL)
    assert s.I.to("m**4").magnitude == pytest.approx(7.8540e-9, rel=REL)
    assert s.J.to("m**4").magnitude == pytest.approx(1.5708e-8, rel=REL)
    assert s.r_gyration.to("m").magnitude == pytest.approx(5.000e-3, rel=REL)


def test_solid_output_units_are_si():
    """Outputs in SI base units: m, m^2, m^4."""
    s = solid_circle(Q_(20, "mm"))
    assert s.d_outer.units == ureg.m
    assert s.d_inner.units == ureg.m
    assert s.area.units == ureg.m**2
    assert s.I.units == ureg.m**4
    assert s.J.units == ureg.m**4
    assert s.r_gyration.units == ureg.m


# S2
def test_hollow_40_30():
    """A = 5.4978e-4 m^2, I = 8.5903e-8 m^4, J = 1.7181e-7 m^4.
    r = sqrt(8.5903e-8 / 5.4978e-4) = sqrt(1.5625e-4) = 0.0125 m
    (= sqrt(do^2 + di^2) / 4 = sqrt(0.0025) / 4)."""
    s = hollow_circle(Q_(40, "mm"), Q_(30, "mm"))
    assert s.d_inner.to("m").magnitude == pytest.approx(0.030, rel=REL)
    assert s.area.to("m**2").magnitude == pytest.approx(5.4978e-4, rel=REL)
    assert s.I.to("m**4").magnitude == pytest.approx(8.5903e-8, rel=REL)
    assert s.J.to("m**4").magnitude == pytest.approx(1.7181e-7, rel=REL)
    assert s.r_gyration.to("m").magnitude == pytest.approx(0.0125, rel=REL)


# S3
@pytest.mark.parametrize(
    "section",
    [
        lambda: solid_circle(Q_(20, "mm")),
        lambda: hollow_circle(Q_(40, "mm"), Q_(30, "mm")),
    ],
    ids=["solid", "hollow"],
)
def test_J_is_twice_I(section):
    """J = I_x + I_y = 2 I for a circular section."""
    s = section()
    ratio = (s.J / s.I).to("").magnitude
    assert ratio == pytest.approx(2.0, rel=1e-12)


# S4
def test_hollow_tends_to_solid():
    """d_inner = 1 nm: di^4 / do^4 = (1e-9 / 0.02)^4 = 6e-30, so matches S1."""
    solid = solid_circle(Q_(20, "mm"))
    hollow = hollow_circle(Q_(20, "mm"), Q_(1, "nm"))
    for name in ("area", "I", "J", "r_gyration"):
        assert getattr(hollow, name).magnitude == pytest.approx(
            getattr(solid, name).magnitude, rel=1e-6
        ), name


# S5
@pytest.mark.parametrize("d_inner_mm", [40, 50], ids=["equal", "greater"])
def test_bad_hollow_rejected(d_inner_mm):
    with pytest.raises(ValueError):
        hollow_circle(Q_(40, "mm"), Q_(d_inner_mm, "mm"))


# S6
def test_solid_bare_float_rejected():
    with pytest.raises(TypeError):
        solid_circle(0.02)


def test_solid_wrong_dimension_rejected():
    with pytest.raises(ValueError):
        solid_circle(Q_(20, "N"))


@pytest.mark.parametrize("magnitude", [0, -20])
def test_solid_non_positive_rejected(magnitude):
    with pytest.raises(ValueError):
        solid_circle(Q_(magnitude, "mm"))


@pytest.mark.parametrize("name", ["d_outer", "d_inner"])
def test_hollow_bare_float_rejected(name):
    inputs = {"d_outer": Q_(40, "mm"), "d_inner": Q_(30, "mm")}
    inputs[name] = 0.03
    with pytest.raises(TypeError):
        hollow_circle(**inputs)


@pytest.mark.parametrize("name", ["d_outer", "d_inner"])
def test_hollow_wrong_dimension_rejected(name):
    inputs = {"d_outer": Q_(40, "mm"), "d_inner": Q_(30, "mm")}
    inputs[name] = Q_(30, "Pa")
    with pytest.raises(ValueError):
        hollow_circle(**inputs)


@pytest.mark.parametrize("name", ["d_outer", "d_inner"])
@pytest.mark.parametrize("magnitude", [0, -10])
def test_hollow_non_positive_rejected(name, magnitude):
    inputs = {"d_outer": Q_(40, "mm"), "d_inner": Q_(30, "mm")}
    inputs[name] = Q_(magnitude, "mm")
    with pytest.raises(ValueError):
        hollow_circle(**inputs)
