"""Tests for ecosystem.vibration_forced. Spec: docs/specs/project-06-vibration.md, Part B (v1.1).

Oracle case 24 (hand calc, AI-derived; on the verification backlog).
System: case 23 (m = 10 kg, k = 40 kN/m, c = 100 N s/m, wn = 63.246 rad/s,
zeta = 0.079057). F0 = 100 N, omega = 50 rad/s.
    r     = 50 / 63.246 = 0.79057;  r^2 = 0.625;  2 zeta r = 0.125
    M     = 1 / sqrt((1 - 0.625)^2 + 0.125^2) = 1 / sqrt(0.140625 + 0.015625) = 2.5298
    X     = 2.5298 x F0 / k = 2.5298 x 2.5 mm = 6.3246 mm
    phase = atan2(0.125, 0.375) = 0.32175 rad (18.435 deg)
    TR    = sqrt(1 + 0.015625) x 2.5298 = 2.5495;  F_T = 2.5495 x 100 = 254.95 N
    At r = 1: M = 1 / (2 zeta) = 6.3246;  TR = 1 at r = sqrt(2) for any zeta.

Owner decisions 2026-12-18 (not in spec v1.1):
- base_response phase is the lag of the absolute mass motion behind the base
  motion: atan2(2 zeta r^3, 1 - r^2 + (2 zeta r)^2).
- unbalance_response transmitted_force = TR x m_e e omega^2; transmitted_force
  is None only for base excitation.
- peak_magnification raises ValueError for zeta == 0 (M_peak infinite).
- unbalance_response phase is the lag behind the unbalance force, same formula
  as force excitation.
"""
import math
import warnings

import pytest

from ecosystem.units import Q_
from ecosystem.vibration_forced import (
    HarmonicResponse,
    base_response,
    force_response,
    peak_magnification,
    unbalance_response,
)
from ecosystem.vibration_sdof import sdof, sdof_from_zeta

REL = 1e-3

M_ = Q_(10, "kg")
K = Q_(40, "kN/m")
F0 = Q_(100, "N")
OMEGA = Q_(50, "rad/s")
WN = math.sqrt(4000.0)  # rad/s, case 23


@pytest.fixture
def no_warnings():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        yield


@pytest.fixture
def case23():
    return sdof(M_, K, Q_(100, "N*s/m"))


@pytest.fixture
def case24(case23) -> HarmonicResponse:
    return force_response(case23, F0=F0, omega=OMEGA)


def _at_r(r: float):
    return Q_(r * WN, "rad/s")


# B1 to B3: oracle case 24 ------------------------------------------------------


def test_b1_case24_ratio(case24):
    """r = 50 / 63.246 = 0.79057."""
    assert isinstance(case24.r, float)
    assert case24.r == pytest.approx(0.79057, rel=REL)


def test_b2_case24_response(case23, no_warnings):
    """M = 2.5298, X = 6.3246 mm, phase = atan2(0.125, 0.375) = 0.32175 rad = 18.435 deg."""
    res = force_response(case23, F0=F0, omega=OMEGA)
    assert isinstance(res.magnification, float)
    assert res.magnification == pytest.approx(2.5298, rel=REL)
    assert res.amplitude.to("mm").magnitude == pytest.approx(6.3246, rel=REL)
    assert res.phase.to("rad").magnitude == pytest.approx(0.32175, rel=REL)
    assert res.phase.to("deg").magnitude == pytest.approx(18.435, rel=REL)


def test_b3_case24_transmissibility(case24):
    """TR = sqrt(1.015625) x 2.5298 = 2.5495; F_T = 254.95 N."""
    assert isinstance(case24.transmissibility, float)
    assert case24.transmissibility == pytest.approx(2.5495, rel=REL)
    assert case24.transmitted_force.to("N").magnitude == pytest.approx(254.95, rel=REL)


def test_result_is_frozen(case24):
    with pytest.raises(AttributeError):
        case24.r = 2.0


# B4 to B8 ----------------------------------------------------------------------


def test_b4_resonance(case23):
    """r = 1: M = 1 / (2 x 0.079057) = 6.3246; phase = atan2(2 zeta, 0) = pi/2."""
    res = force_response(case23, F0=F0, omega=case23.omega_n)
    assert res.r == pytest.approx(1.0, rel=1e-12)
    assert res.magnification == pytest.approx(6.3246, rel=REL)
    assert res.phase.to("rad").magnitude == pytest.approx(math.pi / 2, rel=1e-12)


def test_b5_peak(case23):
    """r_peak = sqrt(1 - 2 x 0.0062500) = 0.99373;
    M_peak = 1 / (2 x 0.079057 x sqrt(1 - 0.0062500)) = 6.3444."""
    r_peak, m_peak = peak_magnification(case23)
    assert r_peak == pytest.approx(0.99373, rel=REL)
    assert m_peak == pytest.approx(6.3444, rel=REL)


def test_b5_peak_matches_force_response(case23):
    """M at r_peak from force_response equals M_peak."""
    r_peak, m_peak = peak_magnification(case23)
    res = force_response(case23, F0=F0, omega=_at_r(r_peak))
    assert res.magnification == pytest.approx(m_peak, rel=1e-9)


def test_b5_no_peak_above_limit():
    """zeta >= 1/sqrt(2): M falls monotonically from 1, no peak."""
    assert peak_magnification(sdof_from_zeta(M_, K, 1 / math.sqrt(2))) is None
    assert peak_magnification(sdof_from_zeta(M_, K, 2.0)) is None


@pytest.mark.parametrize("zeta", [0.079, 0.5])
def test_b6_isolation_crossover(zeta):
    """r = sqrt 2: (1 - r^2)^2 = 1, so TR = sqrt(1 + 8 zeta^2) / sqrt(1 + 8 zeta^2) = 1."""
    s = sdof_from_zeta(M_, K, zeta)
    res = force_response(s, F0=F0, omega=_at_r(math.sqrt(2)))
    assert res.transmissibility == pytest.approx(1.0, rel=REL)


def test_b7_isolation_region(case23):
    """r = 2: 2 zeta r = 0.31623, TR = sqrt(1.1) / sqrt(9 + 0.1) = 0.34768.
    r = 3: 2 zeta r = 0.47434, TR = sqrt(1.225) / sqrt(64 + 0.225) = 0.13811."""
    tr2 = force_response(case23, F0=F0, omega=_at_r(2)).transmissibility
    tr3 = force_response(case23, F0=F0, omega=_at_r(3)).transmissibility
    assert tr2 == pytest.approx(0.34768, rel=REL)
    assert tr3 == pytest.approx(0.13811, rel=REL)


def test_b8_limits(case23):
    """omega = 1e-3 rad/s: r = 1.6e-5, M -> 1, phase -> 0.
    r = 100: phase = atan2(15.8, -9999) -> pi."""
    low = force_response(case23, F0=F0, omega=Q_(1e-3, "rad/s"))
    assert low.magnification == pytest.approx(1.0, rel=REL)
    assert low.phase.to("rad").magnitude == pytest.approx(0.0, abs=0.01)
    assert low.amplitude.to("mm").magnitude == pytest.approx(2.5, rel=REL)
    high = force_response(case23, F0=F0, omega=_at_r(100))
    assert high.phase.to("rad").magnitude == pytest.approx(math.pi, abs=0.01)


def test_phase_in_range_for_all_r(case23):
    """phase lag in [0, pi] for r from below to well above resonance."""
    for r in (0.01, 0.5, 0.99, 1.0, 1.01, 2.0, 50.0):
        phi = force_response(case23, F0=F0, omega=_at_r(r)).phase.to("rad").magnitude
        assert 0.0 <= phi <= math.pi


# B9, B10 -----------------------------------------------------------------------


def test_b9_unbalance(case23, no_warnings):
    """m_e e = 0.002 kg m, omega 50 rad/s: r^2 M = 0.625 x 2.5298 = 1.5811;
    X = (0.002 / 10) x 1.5811 m = 0.31623 mm."""
    res = unbalance_response(case23, me_e=Q_(0.002, "kg*m"), omega=OMEGA)
    assert res.r**2 * res.magnification == pytest.approx(1.5811, rel=REL)
    assert res.amplitude.to("mm").magnitude == pytest.approx(0.31623, rel=REL)


def test_b9_unbalance_phase_and_force(case23):
    """Decision: phase as force excitation, 0.32175 rad. Unbalance force amplitude
    = 0.002 x 50^2 = 5 N; F_T = 2.5495 x 5 = 12.748 N."""
    res = unbalance_response(case23, me_e=Q_(2, "kg*mm"), omega=OMEGA)
    assert res.phase.to("rad").magnitude == pytest.approx(0.32175, rel=REL)
    assert res.transmissibility == pytest.approx(2.5495, rel=REL)
    assert res.transmitted_force.to("N").magnitude == pytest.approx(12.748, rel=REL)


def test_b10_base_equals_force_tr(case23, case24):
    """Base excitation: X / Y = TR = 2.5495, same r."""
    y = Q_(1, "mm")
    res = base_response(case23, Y=y, omega=OMEGA)
    assert res.r == pytest.approx(case24.r, rel=1e-12)
    assert (res.amplitude / y).to("").magnitude == pytest.approx(
        case24.transmissibility, rel=1e-12
    )
    assert res.transmissibility == pytest.approx(case24.transmissibility, rel=1e-12)
    assert res.magnification == pytest.approx(case24.magnification, rel=1e-12)
    assert res.transmitted_force is None


def test_b10_base_phase(case23):
    """Decision: lag of mass behind base, atan2(2 zeta r^3, 1 - r^2 + (2 zeta r)^2)
    = atan2(0.125 x 0.625, 0.375 + 0.015625) = atan2(0.078125, 0.390625)
    = atan(0.2) = 0.19740 rad."""
    res = base_response(case23, Y=Q_(1, "mm"), omega=OMEGA)
    assert res.phase.to("rad").magnitude == pytest.approx(0.19740, rel=REL)


# B11: undamped resonance -------------------------------------------------------


@pytest.fixture
def undamped():
    return sdof(M_, K, Q_(0, "N*s/m"))


def test_b11_undamped_resonance_raises(undamped):
    with pytest.raises(ValueError):
        force_response(undamped, F0=F0, omega=undamped.omega_n)
    with pytest.raises(ValueError):
        base_response(undamped, Y=Q_(1, "mm"), omega=undamped.omega_n)
    with pytest.raises(ValueError):
        unbalance_response(undamped, me_e=Q_(0.002, "kg*m"), omega=undamped.omega_n)


def test_b11_near_undamped_resonance_warns(undamped):
    """r = 1.01, zeta 0: M = 1 / abs(1 - 1.0201) = 49.751."""
    with pytest.warns(UserWarning, match="undamped resonance"):
        res = force_response(undamped, F0=F0, omega=_at_r(1.01))
    assert res.magnification == pytest.approx(49.751, rel=REL)


def test_b11_undamped_away_from_resonance_no_warning(undamped, no_warnings):
    """r = 1.03 is outside the 0.02 band: M = 1 / 0.0609 = 16.420, no warning."""
    res = force_response(undamped, F0=F0, omega=_at_r(1.03))
    assert res.magnification == pytest.approx(16.420, rel=REL)


def test_b11_damped_near_resonance_no_warning(case23, no_warnings):
    force_response(case23, F0=F0, omega=_at_r(1.01))


def test_b11_peak_undamped_raises(undamped):
    """Decision: zeta == 0 gives M_peak = 1 / 0, so ValueError."""
    with pytest.raises(ValueError):
        peak_magnification(undamped)


# B12: validation ---------------------------------------------------------------


@pytest.mark.parametrize("bad", [Q_(0, "N"), Q_(-1, "N"), Q_(1, "m")])
def test_b12_force_errors(case23, bad):
    with pytest.raises(ValueError):
        force_response(case23, F0=bad, omega=OMEGA)


@pytest.mark.parametrize("bad", [Q_(0, "mm"), Q_(-1, "mm"), Q_(1, "N")])
def test_b12_base_errors(case23, bad):
    with pytest.raises(ValueError):
        base_response(case23, Y=bad, omega=OMEGA)


@pytest.mark.parametrize("bad", [Q_(0, "kg*m"), Q_(-0.002, "kg*m"), Q_(0.002, "kg")])
def test_b12_unbalance_errors(case23, bad):
    with pytest.raises(ValueError):
        unbalance_response(case23, me_e=bad, omega=OMEGA)


@pytest.mark.parametrize("bad", [Q_(0, "rad/s"), Q_(-50, "rad/s"), Q_(50, "m")])
def test_b12_omega_errors(case23, bad):
    with pytest.raises(ValueError):
        force_response(case23, F0=F0, omega=bad)
    with pytest.raises(ValueError):
        base_response(case23, Y=Q_(1, "mm"), omega=bad)
    with pytest.raises(ValueError):
        unbalance_response(case23, me_e=Q_(0.002, "kg*m"), omega=bad)


def test_b12_type_errors(case23):
    with pytest.raises(TypeError):
        force_response(case23, F0=100.0, omega=OMEGA)
    with pytest.raises(TypeError):
        force_response(case23, F0=F0, omega=50.0)
    with pytest.raises(TypeError):
        base_response(case23, Y=0.001, omega=OMEGA)
    with pytest.raises(TypeError):
        unbalance_response(case23, me_e=0.002, omega=OMEGA)
    with pytest.raises(TypeError):
        force_response("not a system", F0=F0, omega=OMEGA)
    with pytest.raises(TypeError):
        peak_magnification("not a system")


@pytest.mark.parametrize(
    "omega, expected",
    [
        (6.0, 0.04998),   # Bottega Example 3.15
        (60.0, 0.03092),  # Bottega Example 3.16
    ],
)
def test_b13_case57_unbalance_bottega_ex_3_15_3_16(omega, expected):
    """Oracle case 57, Bottega Examples 3.15 and 3.16 (Eqs. 3.142, 3.143).

    m = 4 kg (total, including m_e), k = 64 N/m, c = 6.4 N s/m,
    so omega_n = sqrt(64 / 4) = 4 rad/s, zeta = 6.4 / (2 sqrt(64 x 4)) = 0.2.
    m_e e = 0.1232 kg m. X = (m_e e / m) r^2 M.
    Ex. 3.15, Omega = 6 rad/s: r = 1.5, 2 zeta r = 0.6
        r^2 M = 2.25 / sqrt((1 - 2.25)^2 + 0.36) = 2.25 / 1.38654 = 1.62274
        X = 0.1232 x 1.62274 / 4 = 0.049980 m  (book 0.05 m, which it inverts
        from the rounded 0.1232)
    Ex. 3.16, Omega = 60 rad/s: r = 15, 2 zeta r = 6
        r^2 M = 225 / sqrt(224^2 + 36) = 225 / 224.0803 = 1.00410
        X = 0.1232 x 1.00410 / 4 = 0.030926 m
    """
    system = sdof(Q_(4, "kg"), Q_(64, "N/m"), Q_(6.4, "N*s/m"))
    resp = unbalance_response(
        system, me_e=Q_(0.1232, "kg*m"), omega=Q_(omega, "rad/s")
    )
    assert resp.amplitude.to("m").magnitude == pytest.approx(expected, rel=REL)
