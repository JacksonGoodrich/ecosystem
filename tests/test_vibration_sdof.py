"""Tests for ecosystem.vibration_sdof. Spec: docs/specs/project-06-vibration.md, Part A (v1.1).

Oracle case 23 (hand calc, AI-derived, Rao Ch. 2; on the verification backlog).
m = 10 kg, k = 40 kN/m, c = 100 N s/m.
    omega_n = sqrt(40000 / 10)          = 63.246 rad/s
    f_n     = 63.246 / (2 pi)           = 10.066 Hz
    c_c     = 2 sqrt(40000 x 10)        = 1264.9 N s/m
    zeta    = 100 / 1264.9              = 0.079057
    omega_d = 63.246 sqrt(1 - 0.0062500) = 63.048 rad/s (10.034 Hz)
    delta   = 2 pi 0.079057 / sqrt(1 - 0.0062500) = 0.49829
    Free response, x0 = 1 mm, v0 = 0, t = 0.05 s:
        x = e^(-zeta wn t) [x0 cos(wd t) + zeta wn x0 / wd sin(wd t)] = -0.77942 mm

Agent assumptions accepted by the owner 2026-12-18 (not in spec v1.1):
- v0 is a signed "[length] / [time]" quantity, x0 a signed "[length]" quantity.
- Scalar t returns a scalar quantity; 1D t returns a 1D array; ndim > 1 raises ValueError.
- zeta and delta must be finite real numbers; bool raises TypeError.
"""
import math
import warnings

import numpy as np
import pytest

from ecosystem.units import Q_
from ecosystem.vibration_sdof import (
    SDOFSystem,
    free_response,
    sdof,
    sdof_from_zeta,
    springs_in_parallel,
    springs_in_series,
    zeta_from_log_decrement,
)

REL = 1e-3

M = Q_(10, "kg")
K = Q_(40, "kN/m")
C = Q_(100, "N*s/m")
X0 = Q_(1, "mm")
V0 = Q_(0, "m/s")


@pytest.fixture
def no_warnings():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        yield


@pytest.fixture
def case23() -> SDOFSystem:
    return sdof(M, K, C)


# A1 to A3: oracle case 23 ------------------------------------------------------


def test_a1_case23_natural_frequency(case23, no_warnings):
    """omega_n = sqrt(40000 / 10) = 63.246 rad/s; f_n = 63.246 / 2 pi = 10.066 Hz."""
    assert case23.omega_n.to("rad/s").magnitude == pytest.approx(63.246, rel=REL)
    assert case23.f_n.to("Hz").magnitude == pytest.approx(10.066, rel=REL)


def test_a2_case23_damping(case23):
    """c_c = 2 sqrt(40000 x 10) = 1264.9 N s/m; zeta = 100 / 1264.9 = 0.079057."""
    assert case23.c_critical.to("N*s/m").magnitude == pytest.approx(1264.9, rel=REL)
    assert isinstance(case23.zeta, float)
    assert case23.zeta == pytest.approx(0.079057, rel=REL)


def test_a3_case23_damped(case23):
    """omega_d = 63.246 sqrt(1 - 0.079057^2) = 63.048 rad/s = 10.034 Hz;
    delta = 2 pi (0.079057) / sqrt(1 - 0.0062500) = 0.49829."""
    assert case23.omega_d.to("rad/s").magnitude == pytest.approx(63.048, rel=REL)
    assert case23.f_d.to("Hz").magnitude == pytest.approx(10.034, rel=REL)
    assert case23.log_decrement == pytest.approx(0.49829, rel=REL)


def test_result_is_frozen(case23):
    with pytest.raises(AttributeError):
        case23.zeta = 0.5


# A4 to A6 ----------------------------------------------------------------------


def test_a4_inverse_log_decrement():
    """zeta = 0.49829 / sqrt(4 pi^2 + 0.49829^2) = 0.49829 / 6.30285 = 0.079057."""
    assert zeta_from_log_decrement(0.49829) == pytest.approx(0.079057, rel=REL)


def test_a4_inverse_is_exact(case23):
    """Round trip zeta -> delta -> zeta is exact to rounding."""
    assert zeta_from_log_decrement(case23.log_decrement) == pytest.approx(
        case23.zeta, rel=1e-12
    )


def test_a5_sdof_from_zeta():
    """c = 2 zeta sqrt(k m) = 2 x 0.079057 x sqrt(40000 x 10) = 0.079057 x 1264.9 = 100 N s/m."""
    s = sdof_from_zeta(M, K, 0.079057)
    assert s.c.to("N*s/m").magnitude == pytest.approx(100, rel=REL)
    assert s.zeta == pytest.approx(0.079057, rel=1e-12)


def test_a6_springs():
    """Series: 1 / (1/80 + 1/80) = 40 kN/m. Parallel: 80 + 80 = 160 kN/m."""
    k = Q_(80, "kN/m")
    assert springs_in_series(k, k).to("kN/m").magnitude == pytest.approx(40, rel=REL)
    assert springs_in_parallel(k, k).to("kN/m").magnitude == pytest.approx(160, rel=REL)


def test_a6_single_spring_and_mixed_units():
    """One spring returns itself; 80 kN/m in series with 80 N/mm (= 80 kN/m) is 40 kN/m."""
    k = Q_(80, "kN/m")
    assert springs_in_series(k).to("kN/m").magnitude == pytest.approx(80, rel=1e-12)
    assert springs_in_parallel(k).to("kN/m").magnitude == pytest.approx(80, rel=1e-12)
    assert springs_in_series(k, Q_(80, "N/mm")).to("kN/m").magnitude == pytest.approx(
        40, rel=1e-12
    )


# A7, A8: free response ---------------------------------------------------------


def test_a7_free_response_underdamped(case23, no_warnings):
    """x = e^(-0.079057 x 63.246 x 0.05) [1 cos(63.048 x 0.05)
           + 0.079057 x 63.246 / 63.048 sin(63.048 x 0.05)] mm = -0.77942 mm."""
    x = free_response(case23, x0=X0, v0=V0, t=Q_(0.05, "s"))
    assert x.check("[length]")
    assert x.to("mm").magnitude == pytest.approx(-0.77942, rel=REL)


def test_a8_free_response_critical():
    """wn = 63.246, t = 0.05: x = [1 + 63.246 x 0.05] e^(-3.1623) mm
    = 4.1623 x 0.042329 = 0.17619 mm."""
    s = sdof_from_zeta(M, K, 1.0)
    assert s.omega_d is None
    assert s.f_d is None
    assert s.log_decrement is None
    x = free_response(s, x0=X0, v0=V0, t=Q_(0.05, "s"))
    assert x.to("mm").magnitude == pytest.approx(0.17619, rel=REL)


def test_a8_free_response_overdamped():
    """zeta = 2: s1 = -63.246 (2 - sqrt 3) = -16.947, s2 = -63.246 (2 + sqrt 3) = -236.04.
    A = (0 - s2 x 1) / (s1 - s2) = 236.04 / 219.09 = 1.07735, B = 1 - A = -0.07735.
    x = 1.07735 e^(-0.84733) + (-0.07735) e^(-11.802) = 0.46171 mm."""
    s = sdof_from_zeta(M, K, 2.0)
    assert s.omega_d is None
    assert s.log_decrement is None
    x = free_response(s, x0=X0, v0=V0, t=Q_(0.05, "s"))
    assert x.to("mm").magnitude == pytest.approx(0.46171, rel=REL)


def test_a8_signed_initial_velocity_underdamped(case23):
    """x0 = 0, v0 = -0.1 m/s, t = 0.01 s:
    x = e^(-0.05) (-0.1 / 63.048) sin(0.63048) = 0.951229 x -1.58609e-3 x 0.589529 m
      = -0.88949 mm."""
    x = free_response(case23, x0=Q_(0, "m"), v0=Q_(-0.1, "m/s"), t=Q_(0.01, "s"))
    assert x.to("mm").magnitude == pytest.approx(-0.88949, rel=REL)


# A9 to A12 ---------------------------------------------------------------------


def test_a9_two_pi(case23):
    """f = omega / 2 pi, not omega read as Hz."""
    assert case23.f_n.to("Hz").magnitude == pytest.approx(
        case23.omega_n.to("rad/s").magnitude / (2 * math.pi), rel=1e-12
    )
    assert case23.f_d.to("Hz").magnitude == pytest.approx(
        case23.omega_d.to("rad/s").magnitude / (2 * math.pi), rel=1e-12
    )


@pytest.mark.parametrize("zeta", [0.0, 0.079057, 1.0, 2.0])
@pytest.mark.parametrize("v0", [Q_(0, "m/s"), Q_(0.3, "m/s")])
def test_a10_initial_conditions(zeta, v0):
    """x(0) = x0 in every regime."""
    s = sdof_from_zeta(M, K, zeta)
    x = free_response(s, x0=X0, v0=v0, t=Q_(0, "s"))
    assert x.to("mm").magnitude == pytest.approx(1.0, rel=1e-12)


def test_a11_undamped(no_warnings):
    """c = 0: zeta = 0, omega_d = omega_n sqrt(1 - 0) = omega_n, delta = 0."""
    s = sdof(M, K, Q_(0, "N*s/m"))
    assert s.zeta == 0.0
    assert s.omega_d.to("rad/s").magnitude == pytest.approx(
        s.omega_n.to("rad/s").magnitude, rel=1e-12
    )
    assert s.log_decrement == 0.0


def test_a11_undamped_free_response_is_cosine():
    """zeta = 0, v0 = 0: x = x0 cos(wn t); t = 0.05: cos(3.16228) = -0.99996 mm."""
    s = sdof(M, K, Q_(0, "N*s/m"))
    x = free_response(s, x0=X0, v0=V0, t=Q_(0.05, "s"))
    assert x.to("mm").magnitude == pytest.approx(math.cos(math.sqrt(4000) * 0.05), rel=1e-12)


def test_a12_array_t(case23):
    """t = [0, 0.05] s gives [1, -0.77942] mm (A10 and A7)."""
    x = free_response(case23, x0=X0, v0=V0, t=Q_(np.array([0.0, 0.05]), "s"))
    assert x.check("[length]")
    mm = np.asarray(x.to("mm").magnitude)
    assert mm.shape == (2,)
    assert mm[0] == pytest.approx(1.0, rel=1e-12)
    assert mm[1] == pytest.approx(-0.77942, rel=REL)


def test_a12_array_t_in_ms(case23):
    """t in ms is converted: [0, 50] ms matches [0, 0.05] s."""
    x = free_response(case23, x0=X0, v0=V0, t=Q_(np.array([0.0, 50.0]), "ms"))
    assert x.to("mm").magnitude[1] == pytest.approx(-0.77942, rel=REL)


# A13: validation ---------------------------------------------------------------


@pytest.mark.parametrize(
    "m, k, c",
    [
        (Q_(0, "kg"), K, C),
        (Q_(-1, "kg"), K, C),
        (M, Q_(0, "N/m"), C),
        (M, Q_(-1, "N/m"), C),
        (M, K, Q_(-1, "N*s/m")),
        (Q_(10, "m"), K, C),
        (M, Q_(40, "N"), C),
        (M, K, Q_(100, "N/m")),
    ],
)
def test_a13_sdof_value_errors(m, k, c):
    with pytest.raises(ValueError):
        sdof(m, k, c)


@pytest.mark.parametrize(
    "m, k, c", [(10.0, K, C), (M, 40000.0, C), (M, K, 100.0)]
)
def test_a13_sdof_bare_float(m, k, c):
    with pytest.raises(TypeError):
        sdof(m, k, c)


def test_a13_sdof_from_zeta_errors():
    with pytest.raises(ValueError):
        sdof_from_zeta(M, K, -0.1)
    with pytest.raises(ValueError):
        sdof_from_zeta(M, K, math.nan)
    with pytest.raises(TypeError):
        sdof_from_zeta(M, K, True)
    with pytest.raises(TypeError):
        sdof_from_zeta(M, K, Q_(0.1, ""))


def test_a13_log_decrement_errors():
    for bad in (0.0, -0.5, math.inf, math.nan):
        with pytest.raises(ValueError):
            zeta_from_log_decrement(bad)
    with pytest.raises(TypeError):
        zeta_from_log_decrement(True)
    with pytest.raises(TypeError):
        zeta_from_log_decrement("0.5")


def test_a13_spring_errors():
    with pytest.raises(ValueError):
        springs_in_series()
    with pytest.raises(ValueError):
        springs_in_parallel()
    with pytest.raises(ValueError):
        springs_in_series(K, Q_(0, "N/m"))
    with pytest.raises(ValueError):
        springs_in_parallel(K, Q_(-1, "N/m"))
    with pytest.raises(TypeError):
        springs_in_series(K, 40000.0)


def test_a13_free_response_errors(case23):
    with pytest.raises(ValueError):
        free_response(case23, x0=X0, v0=V0, t=Q_(-0.01, "s"))
    with pytest.raises(ValueError):
        free_response(case23, x0=X0, v0=V0, t=Q_(np.array([0.0, -0.01]), "s"))
    with pytest.raises(ValueError):
        free_response(case23, x0=X0, v0=V0, t=Q_(np.array([0.0, np.nan]), "s"))
    with pytest.raises(ValueError):
        free_response(case23, x0=X0, v0=V0, t=Q_(np.zeros((2, 2)), "s"))
    with pytest.raises(ValueError):
        free_response(case23, x0=X0, v0=V0, t=Q_(0.05, "m"))
    with pytest.raises(ValueError):
        free_response(case23, x0=Q_(1, "s"), v0=V0, t=Q_(0.05, "s"))
    with pytest.raises(ValueError):
        free_response(case23, x0=X0, v0=Q_(1, "m"), t=Q_(0.05, "s"))
    with pytest.raises(TypeError):
        free_response(case23, x0=X0, v0=V0, t=0.05)
    with pytest.raises(TypeError):
        free_response(case23, x0=0.001, v0=V0, t=Q_(0.05, "s"))
    with pytest.raises(TypeError):
        free_response(case23, x0=X0, v0=0.0, t=Q_(0.05, "s"))
    with pytest.raises(TypeError):
        free_response("not a system", x0=X0, v0=V0, t=Q_(0.05, "s"))


def test_a14_case56_log_decrement_bottega_ex_2_12():
    """Oracle case 56, Bottega Example 2.12 (Eqs. 2.84, 2.85).

    95% decay in one cycle, so x2 = 0.05 x1.
        delta = ln(1 / 0.05) = ln 20 = 2.995732
        zeta  = delta / sqrt(4 pi^2 + delta^2)
              = 2.995732 / sqrt(39.478418 + 8.974412) = 0.430371  (book 0.4304)
    """
    assert zeta_from_log_decrement(math.log(20)) == pytest.approx(0.4304, rel=REL)


def test_a15_case56_free_decay_bottega_ex_2_13():
    """Oracle case 56, Bottega Example 2.13 (Eq. 2.90).

    m = 4 kg, k = 400 N/m, c = 16 N s/m, x0 = 0.5 m, v0 = 0.
        omega_n = sqrt(400 / 4)               = 10 rad/s
        zeta    = 16 / (2 sqrt(400 x 4))      = 0.2
        omega_d = 10 sqrt(1 - 0.04)           = 9.79796 rad/s
        T_d     = 2 pi / 9.79796              = 0.641275 s
    At t = 3 T_d the cosine term is 1 and the sine term is 0, so
        x = 0.5 exp(-0.2 x 10 x 3 x 0.641275) = 0.0106649 m  (book 0.01066 m)
    """
    system = sdof(Q_(4, "kg"), Q_(400, "N/m"), Q_(16, "N*s/m"))
    assert system.omega_n.to("rad/s").magnitude == pytest.approx(10.0, rel=REL)
    assert system.zeta == pytest.approx(0.2, rel=REL)
    t = 2 * math.pi / system.omega_d.to("rad/s").magnitude * 3
    x = free_response(system, x0=Q_(0.5, "m"), v0=Q_(0, "m/s"), t=Q_(t, "s"))
    assert x.to("m").magnitude == pytest.approx(0.01066, rel=REL)
