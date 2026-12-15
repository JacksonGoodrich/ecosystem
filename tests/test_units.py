"""Scaffold smoke tests: Pint registry and boundary validation.

Hand calculation for the oracle section (conventions: oracle-cases.md, common
section): b = 0.020 m, h = 0.040 m
    I = b h^3 / 12 = 0.020 * 0.040^3 / 12 = 1.0667e-7 m^4  (106,667 mm^4)
"""
import math

import pint
import pytest

from ecosystem.units import Q_, require_quantity

REL = 1e-3


def test_mm_to_m_conversion():
    assert Q_(1, "mm").to("m").magnitude == pytest.approx(1e-3, rel=REL)


def test_boundary_converts_mm_to_si():
    b = require_quantity(Q_(20, "mm"), "[length]", "b")
    assert b.magnitude == pytest.approx(0.020, rel=REL)


def test_oracle_section_second_moment_of_area():
    b = require_quantity(Q_(20, "mm"), "[length]", "b", positive=True)
    h = require_quantity(Q_(40, "mm"), "[length]", "h", positive=True)
    second_moment = b * h**3 / 12
    assert second_moment.to("m**4").magnitude == pytest.approx(1.0667e-7, rel=REL)
    assert second_moment.to("mm**4").magnitude == pytest.approx(106_667, rel=REL)


def test_bare_float_rejected():
    with pytest.raises(TypeError):
        require_quantity(0.02, "[length]", "b")


def test_quantity_from_other_registry_rejected():
    foreign = pint.UnitRegistry().Quantity(20, "mm")
    with pytest.raises(TypeError):
        require_quantity(foreign, "[length]", "b")


def test_wrong_dimension_rejected():
    with pytest.raises(ValueError):
        require_quantity(Q_(1000, "N"), "[length]", "L")


@pytest.mark.parametrize("bad", [0, -0.5])
def test_non_positive_rejected(bad):
    with pytest.raises(ValueError):
        require_quantity(Q_(bad, "m"), "[length]", "L", positive=True)


@pytest.mark.parametrize("bad", [math.nan, math.inf])
def test_non_finite_rejected(bad):
    with pytest.raises(ValueError):
        require_quantity(Q_(bad, "m"), "[length]", "L")
