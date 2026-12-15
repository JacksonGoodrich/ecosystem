"""Tests for ecosystem.threads. Spec: docs/specs/project-03-bolt-preload.md, Part A.

M12 coarse (oracle case 13): d = 12 mm, P = 1.75 mm.
    d2 = 12 - (3 sqrt(3) / 8) x 1.75   = 12 - 0.649519 x 1.75 = 10.8633 mm
    d3 = 12 - (17 sqrt(3) / 24) x 1.75 = 12 - 1.226869 x 1.75 = 9.8530 mm
    A_s = pi / 4 x ((10.8633 + 9.8530) / 2)^2 = pi / 4 x 10.3582^2 = 84.27 mm^2
"""
import math

import pytest

from ecosystem.threads import (
    COARSE_PITCH_MM,
    ThreadGeometry,
    coarse_pitch,
    thread_geometry,
)
from ecosystem.units import Q_

REL = 1e-3


@pytest.fixture
def m12():
    return thread_geometry(Q_(12, "mm"))


# A1
def test_oracle_case13_pitch_diameter(m12):
    """d2 = 12 - 0.649519 x 1.75 = 10.863 mm."""
    assert isinstance(m12, ThreadGeometry)
    assert m12.pitch_diameter.to("mm").magnitude == pytest.approx(10.863, rel=REL)


# A2
def test_oracle_case13_minor_diameter(m12):
    """d3 = 12 - 1.226869 x 1.75 = 9.853 mm."""
    assert m12.minor_diameter.to("mm").magnitude == pytest.approx(9.853, rel=REL)


# A3
def test_oracle_case13_tensile_stress_area(m12):
    """A_s = pi / 4 x ((10.863 + 9.853) / 2)^2 = 84.27 mm^2."""
    assert m12.tensile_stress_area.to("mm**2").magnitude == pytest.approx(
        84.27, rel=REL
    )


# A4
def test_agrees_with_oracle_case4(m12):
    """Oracle case 4 uses the ISO 898-1 table value A_s = 84.3 mm^2."""
    assert m12.tensile_stress_area.to("mm**2").magnitude == pytest.approx(
        84.3, rel=REL
    )


# A5
@pytest.mark.parametrize("d_mm", sorted(COARSE_PITCH_MM))
def test_two_tensile_area_forms_agree(d_mm):
    """(pi/4)((d2 + d3)/2)^2 == (pi/4)(d - 0.938194 P)^2, since
    (0.649519 + 1.226869) / 2 = 0.938194."""
    p_mm = COARSE_PITCH_MM[d_mm]
    geom = thread_geometry(Q_(d_mm, "mm"))
    short_form = math.pi / 4 * (d_mm - 0.938194 * p_mm) ** 2
    assert geom.tensile_stress_area.to("mm**2").magnitude == pytest.approx(
        short_form, rel=1e-6
    )


# A6
@pytest.mark.parametrize(
    "d_mm, a_s_mm2",
    [(8, 36.6), (10, 58.0), (16, 157), (20, 245), (24, 353), (30, 561), (36, 817)],
)
def test_published_tensile_stress_areas(d_mm, a_s_mm2):
    """ISO 898-1 table values, rounded to 3 s.f., so rel 3e-3.
    e.g. M8: pi / 4 x (8 - 0.938194 x 1.25)^2 = pi / 4 x 6.8273^2 = 36.61 mm^2."""
    geom = thread_geometry(Q_(d_mm, "mm"))
    assert geom.tensile_stress_area.to("mm**2").magnitude == pytest.approx(
        a_s_mm2, rel=3e-3
    )


# A7
def test_coarse_lookup():
    assert coarse_pitch(Q_(12, "mm")).to("mm").magnitude == pytest.approx(1.75)


# A8
def test_coarse_lookup_other_units():
    assert coarse_pitch(Q_(0.012, "m")).to("mm").magnitude == pytest.approx(1.75)


# A9
def test_unknown_size_raises():
    with pytest.raises(ValueError, match="available"):
        coarse_pitch(Q_(13, "mm"))


# A10
def test_explicit_fine_pitch():
    """12 - 0.938194 x 1.25 = 10.82726 mm; squared 117.2296; x pi/4 = 92.07 mm^2."""
    geom = thread_geometry(Q_(12, "mm"), Q_(1.25, "mm"))
    assert geom.pitch.to("mm").magnitude == pytest.approx(1.25)
    assert geom.tensile_stress_area.to("mm**2").magnitude == pytest.approx(
        92.07, rel=REL
    )


# A11
def test_nominal_area(m12):
    """A_d = pi x 12^2 / 4 = 113.10 mm^2."""
    assert m12.nominal_area.to("mm**2").magnitude == pytest.approx(113.10, rel=REL)


# A12
def test_output_units(m12):
    assert m12.tensile_stress_area.units == Q_(1, "m**2").units
    assert m12.pitch_diameter.units == Q_(1, "m").units


# A13
def test_bare_float_rejected():
    with pytest.raises(TypeError):
        thread_geometry(0.012)


# A14
@pytest.mark.parametrize("value", [0.0, -12.0])
def test_non_positive_d_rejected(value):
    with pytest.raises(ValueError):
        thread_geometry(Q_(value, "mm"))


@pytest.mark.parametrize("value", [0.0, -1.75])
def test_non_positive_pitch_rejected(value):
    with pytest.raises(ValueError):
        thread_geometry(Q_(12, "mm"), Q_(value, "mm"))


# A15
def test_absurd_pitch_rejected():
    """P = 3 mm = d / 4 for d = 12 mm, the rejection limit."""
    with pytest.raises(ValueError, match="pitch"):
        thread_geometry(Q_(12, "mm"), Q_(3, "mm"))
