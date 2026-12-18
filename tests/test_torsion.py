"""Tests for ecosystem.torsion. Spec: docs/specs/project-02-vessels-torsion-buckling.md, Part B2.

Oracle case 7 (solid): T = 100 N m, d = 20 mm, L = 0.5 m, G = 80 GPa.
    J     = pi 0.02^4 / 32 = 1.5708e-8 m^4
    tau   = 16 T / (pi d^3) = 16 x 100 / (pi x 0.02^3) = 63.66e6 Pa
    theta = T L / (G J) = 50 / (80e9 x 1.5708e-8) = 50 / 1256.6 = 0.03979 rad
          = 2.280 degrees
Oracle case 10 (hollow): T = 500 N m, 40 / 30 mm, L = 1.0 m, G = 80 GPa.
    J     = pi (0.04^4 - 0.03^4) / 32 = 1.7181e-7 m^4
    tau   = 500 x 0.020 / 1.7181e-7 = 58.21e6 Pa
    theta = 500 x 1.0 / (80e9 x 1.7181e-7) = 500 / 13745 = 0.03638 rad
"""
import pytest

from ecosystem.torsion import TorsionResult, shaft_torsion
from ecosystem.units import Q_, ureg

REL = 1e-3


def case7_inputs():
    """Oracle case 7: solid shaft."""
    return {
        "T": Q_(100, "N*m"),
        "L": Q_(0.5, "m"),
        "G": Q_(80, "GPa"),
        "d_outer": Q_(20, "mm"),
    }


def case10_inputs():
    """Oracle case 10: hollow shaft."""
    return {
        "T": Q_(500, "N*m"),
        "L": Q_(1.0, "m"),
        "G": Q_(80, "GPa"),
        "d_outer": Q_(40, "mm"),
        "d_inner": Q_(30, "mm"),
    }


# T1
def test_oracle_case7_stress():
    """tau = 16 x 100 / (pi x 0.02^3) = 63.66e6 Pa."""
    result = shaft_torsion(**case7_inputs())
    assert isinstance(result, TorsionResult)
    assert result.max_shear_stress.to("Pa").magnitude == pytest.approx(63.66e6, rel=REL)
    assert result.J.to("m**4").magnitude == pytest.approx(1.5708e-8, rel=REL)


# T2
def test_oracle_case7_twist():
    """theta = 100 x 0.5 / (80e9 x 1.5708e-8) = 0.03979 rad."""
    result = shaft_torsion(**case7_inputs())
    assert result.twist.to("radian").magnitude == pytest.approx(0.03979, rel=REL)


# T3
def test_oracle_case7_twist_degrees():
    """0.03979 rad x 180 / pi = 2.280 degrees (display only)."""
    result = shaft_torsion(**case7_inputs())
    assert result.twist.to("degree").magnitude == pytest.approx(2.280, rel=REL)


# T4
def test_oracle_case10_stress():
    """tau = 500 x 0.020 / 1.7181e-7 = 58.21e6 Pa."""
    result = shaft_torsion(**case10_inputs())
    assert result.max_shear_stress.to("Pa").magnitude == pytest.approx(58.21e6, rel=REL)
    assert result.J.to("m**4").magnitude == pytest.approx(1.7181e-7, rel=REL)


# T5
def test_oracle_case10_twist():
    """theta = 500 x 1.0 / (80e9 x 1.7181e-7) = 500 / 13745 = 0.03638 rad."""
    result = shaft_torsion(**case10_inputs())
    assert result.twist.to("radian").magnitude == pytest.approx(0.03638, rel=REL)


# T6
def test_mixed_units():
    """0.1 kN m = 100 N m, 0.02 m = 20 mm, 500 mm = 0.5 m, 80000 MPa = 80 GPa,
    so same as T1 and T2: 63.66e6 Pa and 0.03979 rad."""
    result = shaft_torsion(
        T=Q_(0.1, "kN*m"), L=Q_(500, "mm"), G=Q_(80000, "MPa"), d_outer=Q_(0.02, "m")
    )
    assert result.max_shear_stress.to("Pa").magnitude == pytest.approx(63.66e6, rel=REL)
    assert result.twist.to("radian").magnitude == pytest.approx(0.03979, rel=REL)


# T7
def test_stress_scales_with_inverse_d_cubed():
    """tau = 16 T / (pi d^3): d doubled gives tau / 2^3 = tau / 8."""
    base = shaft_torsion(**case7_inputs())
    inputs = case7_inputs()
    inputs["d_outer"] = Q_(40, "mm")
    big = shaft_torsion(**inputs)
    ratio = (base.max_shear_stress / big.max_shear_stress).to("").magnitude
    assert ratio == pytest.approx(8.000, rel=REL)


# T8
def test_twist_proportional_to_length():
    """theta = T L / (G J): L doubled gives twist x 2."""
    base = shaft_torsion(**case7_inputs())
    inputs = case7_inputs()
    inputs["L"] = Q_(1.0, "m")
    long = shaft_torsion(**inputs)
    ratio = (long.twist / base.twist).to("").magnitude
    assert ratio == pytest.approx(2.000, rel=REL)


# T9
def test_output_units():
    """Twist in radian; stress in Pa; J in m^4."""
    result = shaft_torsion(**case7_inputs())
    assert result.twist.units == ureg.radian
    assert result.max_shear_stress.units == ureg.pascal
    assert result.J.units == ureg.m**4


# T10
@pytest.mark.parametrize("name", ["T", "L", "G", "d_outer"])
def test_bare_float_rejected(name):
    inputs = case7_inputs()
    inputs[name] = inputs[name].magnitude
    with pytest.raises(TypeError):
        shaft_torsion(**inputs)


@pytest.mark.parametrize(
    "name, wrong",
    [
        ("T", Q_(100, "N")),
        ("L", Q_(0.5, "Pa")),
        ("G", Q_(80, "m")),
        ("d_outer", Q_(20, "N*m")),
    ],
)
def test_wrong_dimension_rejected(name, wrong):
    inputs = case7_inputs()
    inputs[name] = wrong
    with pytest.raises(ValueError):
        shaft_torsion(**inputs)


@pytest.mark.parametrize("name", ["T", "L", "G", "d_outer"])
@pytest.mark.parametrize("magnitude", [0, -1])
def test_non_positive_rejected(name, magnitude):
    inputs = case7_inputs()
    inputs[name] = Q_(magnitude, inputs[name].units)
    with pytest.raises(ValueError):
        shaft_torsion(**inputs)


# T11
@pytest.mark.parametrize("d_inner_mm", [40, 50], ids=["equal", "greater"])
def test_bad_hollow_rejected(d_inner_mm):
    inputs = case10_inputs()
    inputs["d_inner"] = Q_(d_inner_mm, "mm")
    with pytest.raises(ValueError):
        shaft_torsion(**inputs)


# V1 (spec v1.3)
def test_oracle_case47_shigley_example_3_11_imperial():
    """Oracle case 47. Shigley, Mechanical Engineering Design, Example 3-11
    (owner's extract, p. 131), Eqs. 3-37 and 3-39. Hollow round tube,
    do = 1 in, di = 0.9 in. Book result: tau_max = 14.809 T (T in lbf in,
    tau in psi). Inputs entered in lbf and inch through Pint, so this also
    checks the US-to-SI conversion.

    Hand calc:
        J = pi (do^4 - di^4) / 32 = pi (1 - 0.6561) / 32 = pi x 0.3439 / 32
          = 0.033762 in^4 = 0.033762 x 0.0254^4 m^4 = 1.4053e-8 m^4
        tau_max = T (do / 2) / J = 100 x 0.5 / 0.033762 = 1480.9 psi
                = 1480.9 x 6894.76 Pa = 10.211 MPa
    L and G do not affect tau or J; any positive values (here 10 in, 11.5 Mpsi).
    Tolerance rel 1e-3 (oracle case 47).
    """
    result = shaft_torsion(
        T=Q_(100, "lbf*inch"),
        L=Q_(10, "inch"),
        G=Q_(11.5e6, "psi"),
        d_outer=Q_(1, "inch"),
        d_inner=Q_(0.9, "inch"),
    )
    assert result.max_shear_stress.to("psi").magnitude == pytest.approx(1480.9, rel=REL)
    assert result.max_shear_stress.to("MPa").magnitude == pytest.approx(10.211, rel=REL)
    assert result.J.to("m**4").magnitude == pytest.approx(1.4053e-8, rel=REL)
    assert result.J.to("inch**4").magnitude == pytest.approx(0.033762, rel=REL)
