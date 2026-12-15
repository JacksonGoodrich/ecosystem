"""Tests for ecosystem.bolts. Spec: docs/specs/project-03-bolt-preload.md, Part B.

M12, K = 0.2, d = 12 mm, A_s = 84.3 mm^2, S_p = 580 MPa (8.8, d <= 16 mm).
Oracle case 4: T = 0.2 x 30 000 N x 0.012 m = 72.0 N m;
    stress = 30 000 / 84.3e-6 = 355.87 MPa.
Oracle case 14 (u = 0.25, so K band 0.15 to 0.25):
    F_min = 72 / (0.25 x 0.012) = 24 000 N; F_max = 72 / (0.15 x 0.012) = 40 000 N
    alpha_A = 40.0 / 24.0 = 1.25 / 0.75 = 1.667

Both torque_from_preload and preload_from_torque always warn about K
uncertainty, so every call here goes through a pytest.warns wrapper.
"""
import math
import warnings

import pytest

from ecosystem.bolts import (
    NUT_FACTOR_SHIGLEY,
    PROPERTY_CLASS_ISO898_MPA,
    TIGHTENING_FACTOR_VDI2230,
    BoltStressResult,
    PreloadResult,
    check_bolt_stress,
    k_uncertainty_from_tightening_factor,
    preload_from_torque,
    proof_load,
    recommended_preload,
    tensile_stress,
    torque_from_preload,
)
from ecosystem.units import Q_

REL = 1e-3

D = Q_(12, "mm")
A_S = Q_(84.3, "mm**2")
S_P = Q_(580, "MPa")


def t_from_f(*args, **kwargs) -> PreloadResult:
    with pytest.warns(UserWarning, match="uncertainty"):
        return torque_from_preload(*args, **kwargs)


def f_from_t(*args, **kwargs) -> PreloadResult:
    with pytest.warns(UserWarning, match="uncertainty"):
        return preload_from_torque(*args, **kwargs)


@pytest.fixture
def case4():
    return t_from_f(Q_(30, "kN"), D, 0.2)


@pytest.fixture
def case14():
    return f_from_t(Q_(72, "N*m"), D, 0.2, k_uncertainty=0.25)


def test_reference_tables_present():
    """Reference data only; spot-check one entry of each."""
    assert NUT_FACTOR_SHIGLEY["zinc-plated"] == 0.20
    assert TIGHTENING_FACTOR_VDI2230["angle controlled"] == (1.2, 1.4)
    assert PROPERTY_CLASS_ISO898_MPA["8.8 (d <= 16 mm)"][0] == 580.0


# B1
def test_oracle_case4_torque(case4):
    """T = 0.2 x 30 000 x 0.012 = 72.0 N m."""
    assert isinstance(case4, PreloadResult)
    assert case4.torque.to("N*m").magnitude == pytest.approx(72.0, rel=REL)


# B2
def test_oracle_case4_stress(case4):
    """30 000 / 84.3e-6 = 355.87 MPa."""
    result = check_bolt_stress(case4, A_S, S_P)
    assert isinstance(result, BoltStressResult)
    assert result.stress.to("MPa").magnitude == pytest.approx(355.9, rel=REL)


# B3
def test_oracle_case4_warning():
    """Band at T = 72 N m: 24.0 to 40.0 kN."""
    with pytest.warns(UserWarning, match="uncertainty") as record:
        torque_from_preload(Q_(30, "kN"), D, 0.2)
    message = str(record[0].message)
    assert "25%" in message
    assert "0.200" in message
    assert "24.0 kN" in message and "40.0 kN" in message


# B4
def test_oracle_case14_band(case14):
    """F = 72 / (0.2 x 0.012) = 30 000 N; min 24 000 N; max 40 000 N."""
    assert case14.preload.to("kN").magnitude == pytest.approx(30.0, rel=REL)
    assert case14.preload_min.to("kN").magnitude == pytest.approx(24.0, rel=REL)
    assert case14.preload_max.to("kN").magnitude == pytest.approx(40.0, rel=REL)


# B5
def test_oracle_case14_tightening_factor(case14):
    """40.0 / 24.0 = 1.25 / 0.75 = 1.667."""
    assert case14.tightening_factor == pytest.approx(1.667, rel=REL)


# B6
def test_oracle_case14_k_band(case14):
    """0.2 x 0.75 = 0.15; 0.2 x 1.25 = 0.25."""
    assert case14.k == pytest.approx(0.2)
    assert case14.k_min == pytest.approx(0.15)
    assert case14.k_max == pytest.approx(0.25)


# B7
def test_band_is_asymmetric(case14):
    """+10.0 kN above nominal, -6.0 kN below: not a naive +/-25% on F."""
    above = (case14.preload_max - case14.preload).to("kN").magnitude
    below = (case14.preload - case14.preload_min).to("kN").magnitude
    assert above == pytest.approx(10.0, rel=REL)
    assert below == pytest.approx(6.0, rel=REL)
    assert above > below


# B8
def test_round_trip():
    design = t_from_f(Q_(30, "kN"), D, 0.2)
    check = f_from_t(design.torque, D, 0.2)
    assert check.preload.to("N").magnitude == pytest.approx(
        design.preload.to("N").magnitude, rel=1e-9
    )
    assert check.preload_min.to("N").magnitude == pytest.approx(
        design.preload_min.to("N").magnitude, rel=1e-9
    )


# B9
def test_oracle_case14_stress_band(case14):
    """24 000 / 84.3e-6 = 284.70 MPa; 40 000 / 84.3e-6 = 474.50 MPa;
    355.87 / 580 = 0.614; 474.50 / 580 = 0.818."""
    result = check_bolt_stress(case14, A_S, S_P)
    assert result.stress_min.to("MPa").magnitude == pytest.approx(284.7, rel=REL)
    assert result.stress.to("MPa").magnitude == pytest.approx(355.9, rel=REL)
    assert result.stress_max.to("MPa").magnitude == pytest.approx(474.5, rel=REL)
    assert result.utilisation == pytest.approx(0.614, rel=REL)
    assert result.utilisation_max == pytest.approx(0.818, rel=REL)


# B10
def test_no_proof_warning_below_proof(case14):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        check_bolt_stress(case14, A_S, S_P)


# B11
def test_proof_warning():
    """F_max = 40 000 x 0.2 / 0.15 = 53 333 N; / 84.3e-6 = 632.7 MPa > 580."""
    preload = t_from_f(Q_(40, "kN"), D, 0.2, k_uncertainty=0.25)
    with pytest.warns(UserWarning, match="proof") as record:
        result = check_bolt_stress(preload, A_S, S_P)
    assert result.stress_max.to("MPa").magnitude == pytest.approx(632.7, rel=REL)
    message = str(record[0].message)
    assert "632.7 MPa" in message and "580.0 MPa" in message


# B12
@pytest.mark.parametrize(
    "alpha_a, u",
    [(1.4, 0.1667), (1.6, 0.2308), (2.5, 0.4286), (4.0, 0.6000)],
)
def test_alpha_a_to_u(alpha_a, u):
    """u = (alpha_A - 1) / (alpha_A + 1), e.g. 0.6 / 2.6 = 0.2308."""
    assert k_uncertainty_from_tightening_factor(alpha_a) == pytest.approx(u, rel=REL)


# B13
def test_zero_uncertainty():
    """u = 0: K band collapses, min = max = 72 / (0.2 x 0.012) = 30.0 kN."""
    result = f_from_t(Q_(72, "N*m"), D, 0.2, k_uncertainty=0.0)
    assert result.preload_min.to("kN").magnitude == pytest.approx(30.0, rel=REL)
    assert result.preload_max.to("kN").magnitude == pytest.approx(30.0, rel=REL)
    assert result.tightening_factor == pytest.approx(1.0)


# B14
def test_proof_load():
    """84.3e-6 x 580e6 = 48 894 N."""
    assert proof_load(A_S, S_P).to("kN").magnitude == pytest.approx(48.89, rel=REL)


# B15
def test_recommended_preload():
    """0.75 x 48 894 = 36 671 N; 0.90 x 48 894 = 44 005 N."""
    assert recommended_preload(A_S, S_P).to("kN").magnitude == pytest.approx(
        36.67, rel=REL
    )
    assert recommended_preload(A_S, S_P, permanent=True).to(
        "kN"
    ).magnitude == pytest.approx(44.00, rel=REL)


# B16
def test_mixed_units():
    """Same as B1 and B2 with F_i = 30000 N, d = 0.012 m, A_s = 0.843 cm^2."""
    preload = t_from_f(Q_(30000, "N"), Q_(0.012, "m"), 0.2)
    assert preload.torque.to("N*m").magnitude == pytest.approx(72.0, rel=REL)
    stress = check_bolt_stress(preload, Q_(0.843, "cm**2"), S_P)
    assert stress.stress.to("MPa").magnitude == pytest.approx(355.9, rel=REL)


# B17
def test_torque_scales_with_d():
    """T = 0.2 x 30 000 x 0.024 = 144.0 N m."""
    result = t_from_f(Q_(30, "kN"), Q_(24, "mm"), 0.2)
    assert result.torque.to("N*m").magnitude == pytest.approx(144.0, rel=REL)


# B18
@pytest.mark.parametrize("k", [0.0, -0.2, math.nan])
def test_bad_k(k):
    with pytest.raises(ValueError):
        torque_from_preload(Q_(30, "kN"), D, k)
    with pytest.raises(ValueError):
        preload_from_torque(Q_(72, "N*m"), D, k)


# B19
@pytest.mark.parametrize("u", [-0.1, 1.0, 1.5])
def test_bad_u(u):
    with pytest.raises(ValueError):
        torque_from_preload(Q_(30, "kN"), D, 0.2, k_uncertainty=u)
    with pytest.raises(ValueError):
        preload_from_torque(Q_(72, "N*m"), D, 0.2, k_uncertainty=u)


# B20
def test_bad_alpha_a():
    with pytest.raises(ValueError):
        k_uncertainty_from_tightening_factor(0.9)


# B21
def test_bare_float_rejected():
    with pytest.raises(TypeError):
        torque_from_preload(30000, D, 0.2)


def test_wrong_dimension_rejected():
    with pytest.raises(ValueError):
        torque_from_preload(Q_(30, "N*m"), D, 0.2)


def test_non_positive_force_and_torque_rejected():
    with pytest.raises(ValueError):
        torque_from_preload(Q_(0, "kN"), D, 0.2)
    with pytest.raises(ValueError):
        preload_from_torque(Q_(-72, "N*m"), D, 0.2)
    with pytest.raises(ValueError):
        tensile_stress(Q_(-1, "kN"), A_S)


# B22
def test_output_units(case4):
    assert case4.torque.check("[force]*[length]")
    assert case4.torque.units == Q_(1, "N*m").to_base_units().units
    stress = check_bolt_stress(case4, A_S, S_P)
    assert stress.stress.units == Q_(1, "Pa").to_base_units().units
    assert tensile_stress(Q_(30, "kN"), A_S).to("MPa").magnitude == pytest.approx(
        355.9, rel=REL
    )
