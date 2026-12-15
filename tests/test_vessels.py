"""Tests for ecosystem.vessels. Spec: docs/specs/project-02-vessels-torsion-buckling.md, Part A.

Oracle case 3: p = 2 MPa, mean radius r = 0.5 m, t = 5 mm, so r/t = 100.
    hoop  = p r / t       = 2e6 * 0.5 / 0.005       = 200e6 Pa
    axial = p r / (2 t)   = 2e6 * 0.5 / (2 * 0.005) = 100e6 Pa

Sign convention: tension positive. Under internal pressure both stresses are
positive.
"""
import warnings

import pytest

from ecosystem.units import Q_, ureg
from ecosystem.vessels import ThinCylinderResult, thin_cylinder_stresses

REL = 1e-3


def case3_inputs():
    """Oracle case 3: thin-wall cylinder."""
    return {"p": Q_(2, "MPa"), "r": Q_(0.5, "m"), "t": Q_(5, "mm")}


# A1
def test_oracle_case3_hoop():
    """hoop = 2e6 * 0.5 / 0.005 = 200e6 Pa, tension so positive."""
    result = thin_cylinder_stresses(**case3_inputs())
    assert isinstance(result, ThinCylinderResult)
    assert result.hoop_stress.to("Pa").magnitude == pytest.approx(200e6, rel=REL)


# A2
def test_oracle_case3_axial():
    """axial = 2e6 * 0.5 / (2 * 0.005) = 100e6 Pa, tension so positive."""
    result = thin_cylinder_stresses(**case3_inputs())
    assert result.axial_stress.to("Pa").magnitude == pytest.approx(100e6, rel=REL)


# A3
def test_hoop_is_twice_axial():
    """hoop / axial = (p r / t) / (p r / (2 t)) = 2."""
    result = thin_cylinder_stresses(**case3_inputs())
    ratio = (result.hoop_stress / result.axial_stress).to("").magnitude
    assert ratio == pytest.approx(2.000, rel=REL)


# A4
def test_r_over_t_returned():
    """r/t = 0.5 / 0.005 = 100, returned as a plain float."""
    result = thin_cylinder_stresses(**case3_inputs())
    assert isinstance(result.r_over_t, float)
    assert result.r_over_t == pytest.approx(100.0, rel=REL)


# A5
def test_mixed_units():
    """20 bar = 2e6 Pa, 500 mm = 0.5 m, 0.005 m = 5 mm, so same as A1 and A2:
    hoop = 200e6 Pa, axial = 100e6 Pa."""
    result = thin_cylinder_stresses(p=Q_(20, "bar"), r=Q_(500, "mm"), t=Q_(0.005, "m"))
    assert result.hoop_stress.to("Pa").magnitude == pytest.approx(200e6, rel=REL)
    assert result.axial_stress.to("Pa").magnitude == pytest.approx(100e6, rel=REL)


# A6
def test_output_units_are_pascal():
    """Outputs are in SI: Pa, not MPa and not kg/(m s^2)."""
    result = thin_cylinder_stresses(**case3_inputs())
    assert result.hoop_stress.units == ureg.pascal
    assert result.axial_stress.units == ureg.pascal


# A7
def test_hoop_scales_with_inverse_thickness():
    """t halved to 2.5 mm: hoop = 2e6 * 0.5 / 0.0025 = 400e6 Pa, twice case 3."""
    base = thin_cylinder_stresses(**case3_inputs())
    inputs = case3_inputs()
    inputs["t"] = Q_(2.5, "mm")
    thin = thin_cylinder_stresses(**inputs)
    ratio = (thin.hoop_stress / base.hoop_stress).to("").magnitude
    assert ratio == pytest.approx(2.000, rel=REL)


# A8
def test_bare_float_rejected():
    inputs = case3_inputs()
    inputs["p"] = 2e6
    with pytest.raises(TypeError):
        thin_cylinder_stresses(**inputs)


# A9
def test_wrong_dimension_rejected():
    """p in N is a force, not a pressure."""
    inputs = case3_inputs()
    inputs["p"] = Q_(2e6, "N")
    with pytest.raises(ValueError):
        thin_cylinder_stresses(**inputs)


# A10
@pytest.mark.parametrize("name", ["p", "r", "t"])
@pytest.mark.parametrize("magnitude", [0, -1])
def test_non_positive_inputs_rejected(name, magnitude):
    inputs = case3_inputs()
    inputs[name] = Q_(magnitude, inputs[name].units)
    with pytest.raises(ValueError):
        thin_cylinder_stresses(**inputs)


# A11
def test_thick_wall_warns_and_returns():
    """r/t = 0.050 / 0.010 = 5 < 10, so warn.
    hoop = 2e6 * 0.05 / 0.010 = 10e6 Pa, still returned."""
    with pytest.warns(UserWarning, match=r"r/t = 5"):
        result = thin_cylinder_stresses(p=Q_(2, "MPa"), r=Q_(50, "mm"), t=Q_(10, "mm"))
        assert result.hoop_stress.to("Pa").magnitude == pytest.approx(10e6, rel=REL)


# A12
def test_boundary_r_over_t_10_does_not_warn():
    """r/t = 0.050 / 0.005 = 10.0, exactly the limit, so no warning."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        result = thin_cylinder_stresses(p=Q_(2, "MPa"), r=Q_(50, "mm"), t=Q_(5, "mm"))
        assert result.r_over_t == pytest.approx(10.0, rel=REL)


# A13
def test_no_warning_at_oracle_case():
    """Case 3: r/t = 100 >= 10."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        thin_cylinder_stresses(**case3_inputs())


# A14
def test_impossible_geometry_rejected():
    """t = 20 mm >= 2 r = 20 mm, so inner radius r - t/2 = 0: impossible."""
    with pytest.raises(ValueError):
        thin_cylinder_stresses(p=Q_(2, "MPa"), r=Q_(10, "mm"), t=Q_(20, "mm"))


# Owner's tolerance (spec 1.1): r/t that rounds to 10 at 2 significant
# figures counts as 10, so the warning threshold is r/t < 9.95.


# A15
def test_r_over_t_rounding_to_10_does_not_warn():
    """r/t = 0.0498 / 0.005 = 9.96, which rounds to 10 at 2 s.f., so no warning."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        result = thin_cylinder_stresses(p=Q_(2, "MPa"), r=Q_(49.8, "mm"), t=Q_(5, "mm"))
        assert result.r_over_t == pytest.approx(9.96, rel=REL)


# A16
def test_r_over_t_rounding_below_10_warns():
    """r/t = 0.0497 / 0.005 = 9.94, which rounds to 9.9 at 2 s.f., so warn."""
    with pytest.warns(UserWarning, match=r"r/t = 9.94"):
        thin_cylinder_stresses(p=Q_(2, "MPa"), r=Q_(49.7, "mm"), t=Q_(5, "mm"))
