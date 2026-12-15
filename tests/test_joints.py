"""Tests for ecosystem.joints. Spec: docs/specs/project-03-bolt-preload.md, Part C.

Oracle case 15: M12, A_d = pi x 0.012^2 / 4 = 1.13097e-4 m^2, A_s = 84.3 mm^2,
l_d = l_t = 20 mm, grip l = 40 mm, E = 200 GPa, D = 18 mm, F_i = 30 kN,
P = 10 kN, S_p = 580 MPa.
    k_b = (1.13097e-4 x 84.3e-6 x 200e9) / (1.13097e-4 x 0.020 + 84.3e-6 x 0.020)
        = 1.90682e3 / 3.94794e-6 = 4.8299e8 N/m
    frustum (t = 0.020 m): 2 t tan30 = 0.0230940 m
        num = (0.0230940 + 0.018 - 0.012)(0.030) = 8.72820e-4
        den = (0.0230940 + 0.030)(0.006)         = 3.18564e-4
        ln(2.73987) = 1.00791
        k = pi x 200e9 x 0.012 x 0.577350 / 1.00791 = 4.3190e9 N/m
    k_m = 4.3190e9 / 2 = 2.1595e9 N/m
    C = 4.8299e8 / (4.8299e8 + 2.1595e9) = 0.18278
    F_b = 30 000 + 0.18278 x 10 000 = 31 828 N
    clamp = 30 000 - 0.81722 x 10 000 = 21 828 N; P_0 = 30 000 / 0.81722 = 36 710 N
    n_p = 48 894 / 31 828 = 1.536; n_L = (48 894 - 30 000) / 1 827.8 = 10.34;
    n_0 = 30 000 / 8 172.2 = 3.671

Oracle case 16 (Shigley 9th ed. Example 8-2) values come from the book, not
the spec author: treat a failure in C18 to C21 as a real error.
"""
import math
import warnings

import pytest

from ecosystem.joints import (
    JointLoadResult,
    bolt_stiffness,
    frustum_stiffness,
    joint_constant,
    joint_under_load,
    member_stiffness,
)
from ecosystem.units import Q_

REL = 1e-3

E = Q_(200, "GPa")
D_BOLT = Q_(12, "mm")
A_D = math.pi / 4 * Q_(12, "mm") ** 2
A_S = Q_(84.3, "mm**2")
L_D = Q_(20, "mm")
L_T = Q_(20, "mm")
GRIP = Q_(40, "mm")
WASHER = Q_(18, "mm")
F_I = Q_(30, "kN")
P = Q_(10, "kN")
S_P = Q_(580, "MPa")


def kb_case15():
    return bolt_stiffness(A_D, A_S, L_D, L_T, E)


def km_case15():
    return member_stiffness(E, D_BOLT, GRIP, WASHER)


def load_case15(external_load=P, k_bolt=None, k_member=None):
    return joint_under_load(
        F_I,
        external_load,
        kb_case15() if k_bolt is None else k_bolt,
        km_case15() if k_member is None else k_member,
        A_S,
        S_P,
    )


# C1
def test_oracle_case15_bolt_stiffness():
    """k_b = 1.90682e3 / 3.94794e-6 = 4.830e8 N/m."""
    assert kb_case15().to("N/m").magnitude == pytest.approx(4.830e8, rel=REL)


# C2
def test_bolt_springs_in_series():
    """1/k_b = l_d / (A_d E) + l_t / (A_s E)."""
    expected = (L_D / (A_D * E) + L_T / (A_S * E)).to("m/N").magnitude
    assert (1 / kb_case15()).to("m/N").magnitude == pytest.approx(expected, rel=1e-9)


# C3
def test_fully_threaded():
    """l_d = 0: k_b = A_s E / l_t = 84.3e-6 x 200e9 / 0.040 = 4.215e8 N/m."""
    k_b = bolt_stiffness(A_D, A_S, Q_(0, "mm"), Q_(40, "mm"), E)
    assert k_b.to("N/m").magnitude == pytest.approx(4.215e8, rel=REL)


# C4
def test_oracle_case15_member_stiffness():
    """k_m = 4.3190e9 / 2 = 2.1595e9 N/m."""
    assert km_case15().to("N/m").magnitude == pytest.approx(2.1595e9, rel=REL)


# C5
def test_member_stiffness_vs_shigley_closed_form():
    """Shigley Eq. 8-22, D = 1.5 d:
    k_m = 0.5774 pi E d / (2 ln(5 (0.5774 l + 0.5 d) / (0.5774 l + 2.5 d))).
    Differs from the exact tan 30 form by about 6e-5 (rounded 0.5774)."""
    e_pa, d_m, l_m = 200e9, 0.012, 0.040
    closed = (
        0.5774 * math.pi * e_pa * d_m
        / (2 * math.log(5 * (0.5774 * l_m + 0.5 * d_m) / (0.5774 * l_m + 2.5 * d_m)))
    )
    assert km_case15().to("N/m").magnitude == pytest.approx(closed, rel=REL)


# C6
def test_member_is_two_frusta_in_series():
    frustum = frustum_stiffness(E, D_BOLT, WASHER, GRIP / 2)
    assert km_case15().to("N/m").magnitude == pytest.approx(
        (frustum / 2).to("N/m").magnitude, rel=1e-12
    )


# C7
def test_oracle_case15_joint_constant():
    """C = 4.8299e8 / (4.8299e8 + 2.1595e9) = 0.18278."""
    assert joint_constant(kb_case15(), km_case15()) == pytest.approx(0.1828, rel=REL)


# C8
def test_oracle_case15_forces():
    """F_b = 31 828 N; clamp = 21 828 N; P_0 = 36 710 N."""
    result = load_case15()
    assert isinstance(result, JointLoadResult)
    assert result.bolt_force.to("kN").magnitude == pytest.approx(31.83, rel=REL)
    assert result.clamp_force.to("kN").magnitude == pytest.approx(21.83, rel=REL)
    assert result.separation_load.to("kN").magnitude == pytest.approx(36.71, rel=REL)
    assert result.joint_constant == pytest.approx(0.1828, rel=REL)
    assert result.separated is False


# C9
def test_equilibrium_before_separation():
    """F_b - F_m = (F_i + C P) - (F_i - (1 - C) P) = P."""
    result = load_case15()
    assert (result.bolt_force - result.clamp_force).to("N").magnitude == pytest.approx(
        P.to("N").magnitude, rel=1e-9
    )


# C10
def test_oracle_case15_factors():
    """n_p = 48 894 / 31 828 = 1.536; n_L = 18 894 / 1 827.8 = 10.34;
    n_0 = 30 000 / 8 172.2 = 3.671."""
    result = load_case15()
    assert result.yield_factor == pytest.approx(1.536, rel=REL)
    assert result.load_factor == pytest.approx(10.34, rel=REL)
    assert result.separation_factor == pytest.approx(3.671, rel=REL)


# C11
def test_separation():
    """P = 50 kN > P_0 = 36.71 kN: bolt carries all of P.
    The yield warning also fires: n_p = 48 894 / 50 000 = 0.978 < 1."""
    with pytest.warns(UserWarning) as record:
        result = load_case15(external_load=Q_(50, "kN"))
    messages = [str(w.message) for w in record]
    assert any("separat" in m for m in messages)
    assert result.separated is True
    assert result.clamp_force.to("N").magnitude == 0.0
    assert result.bolt_force.to("kN").magnitude == pytest.approx(50.0, rel=REL)
    assert result.yield_factor == pytest.approx(0.978, rel=REL)


# C12
def test_just_below_separation():
    """P = 36.0 kN < P_0 = 36.71 kN. n_p = 48 894 / 36 580 = 1.34, so no warnings."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        result = load_case15(external_load=Q_(36.0, "kN"))
    assert result.separated is False
    assert result.clamp_force.to("N").magnitude > 0


# C13
def test_rigid_members_limit():
    """k_m = 1e6 k_b: C = 1 / (1 + 1e6) ~ 1e-6, so F_b ~ F_i."""
    k_b = kb_case15()
    result = load_case15(k_bolt=k_b, k_member=1e6 * k_b)
    assert result.joint_constant < 1e-5
    assert result.bolt_force.to("N").magnitude == pytest.approx(
        F_I.to("N").magnitude, rel=1e-4
    )


# C14
def test_washer_too_small():
    with pytest.raises(ValueError, match="washer"):
        member_stiffness(E, D_BOLT, GRIP, D_BOLT)
    with pytest.raises(ValueError, match="washer"):
        frustum_stiffness(E, D_BOLT, Q_(10, "mm"), Q_(20, "mm"))


# C15
@pytest.mark.parametrize(
    "l_d, l_t",
    [(Q_(0, "mm"), Q_(0, "mm")), (Q_(-5, "mm"), Q_(20, "mm")), (Q_(20, "mm"), Q_(-5, "mm"))],
)
def test_bad_lengths(l_d, l_t):
    with pytest.raises(ValueError):
        bolt_stiffness(A_D, A_S, l_d, l_t, E)


# C16
def test_mixed_units():
    """E = 200 000 MPa, lengths in m: same as C1 and C4."""
    e_mpa = Q_(200_000, "MPa")
    k_b = bolt_stiffness(A_D, A_S, Q_(0.020, "m"), Q_(0.020, "m"), e_mpa)
    k_m = member_stiffness(e_mpa, Q_(0.012, "m"), Q_(0.040, "m"), Q_(0.018, "m"))
    assert k_b.to("N/m").magnitude == pytest.approx(4.830e8, rel=REL)
    assert k_m.to("N/m").magnitude == pytest.approx(2.1595e9, rel=REL)


# C17
def test_output_units():
    for k in (kb_case15(), km_case15()):
        assert k.check("[force]/[length]")
        assert k.units == Q_(1, "N/m").to_base_units().units


# C18
def test_oracle_case16_bolt_stiffness():
    """Shigley Ex. 8-2(d): k_b = 0.1963 x 0.1599 x 30e6 / (0.1963 x 1.095 + 0.1599 x 0.25)
    = 3.694e6 lbf/in; book gives 3.69e6 (3 s.f.), so rel 2e-3."""
    k_b = bolt_stiffness(
        math.pi / 4 * Q_(0.5, "inch") ** 2,
        Q_(0.1599, "inch**2"),
        Q_(0.25, "inch"),
        Q_(1.095, "inch"),
        Q_(30e6, "psi"),
    )
    assert k_b.to("lbf/inch").magnitude == pytest.approx(3.69e6, rel=2e-3)


def _ex82b_member():
    return member_stiffness(Q_(30e6, "psi"), Q_(0.5, "inch"), Q_(1.345, "inch"))


# C19
def test_oracle_case16_member_all_steel():
    """Shigley Ex. 8-2(b): k_m = 14.64e6 lbf/in. Default washer 1.5 x 0.5 = 0.75 in."""
    assert _ex82b_member().to("lbf/inch").magnitude == pytest.approx(14.64e6, rel=REL)


# C20
def test_oracle_case16_mixed_frusta():
    """Shigley Ex. 8-2(a): k1 = 30.80e6, k2 = 285.5e6, k3 = 14.15e6 lbf/in;
    in series 1 / (1/k1 + 1/k2 + 1/k3) = 9.378e6 lbf/in."""
    d = Q_(0.5, "inch")
    k1 = frustum_stiffness(Q_(30e6, "psi"), d, Q_(0.75, "inch"), Q_(0.595, "inch"))
    k2 = frustum_stiffness(Q_(14.5e6, "psi"), d, Q_(1.437, "inch"), Q_(0.0775, "inch"))
    k3 = frustum_stiffness(Q_(14.5e6, "psi"), d, Q_(0.75, "inch"), Q_(0.6725, "inch"))
    k1, k2, k3 = (k.to("lbf/inch").magnitude for k in (k1, k2, k3))
    assert k1 == pytest.approx(30.80e6, rel=REL)
    assert k2 == pytest.approx(285.5e6, rel=REL)
    assert k3 == pytest.approx(14.15e6, rel=REL)
    assert 1 / (1 / k1 + 1 / k2 + 1 / k3) == pytest.approx(9.378e6, rel=REL)


# C21
def test_oracle_case16_us_in_si_out():
    """14.638e6 lbf/in x 4.448222 N/lbf / 0.0254 m/in = 2.5636e9 N/m."""
    k_m = _ex82b_member()
    assert k_m.units == Q_(1, "N/m").to_base_units().units
    assert k_m.magnitude == pytest.approx(2.5636e9, rel=REL)


def test_non_positive_loads_rejected():
    with pytest.raises(ValueError):
        load_case15(external_load=Q_(0, "kN"))
    with pytest.raises(ValueError):
        joint_under_load(Q_(-1, "kN"), P, kb_case15(), km_case15(), A_S, S_P)


def test_bare_float_rejected():
    with pytest.raises(TypeError):
        joint_constant(4.83e8, km_case15())
