"""Single-degree-of-freedom (SDOF) system properties and free vibration.

Spec: docs/specs/project-06-vibration.md, Part A (v1.1).

    omega_n = sqrt(k / m)              f_n = omega_n / (2 pi)
    c_c     = 2 sqrt(k m)              zeta = c / c_c
    omega_d = omega_n sqrt(1 - zeta^2) (underdamped only)
    delta   = 2 pi zeta / sqrt(1 - zeta^2) (logarithmic decrement)

Free response (Rao, Inman; standard results):
- underdamped, 0 <= zeta < 1:
    x = e^(-zeta wn t) [x0 cos(wd t) + (v0 + zeta wn x0) / wd sin(wd t)]
- critical, abs(zeta - 1) < 1e-9:
    x = [x0 + (v0 + wn x0) t] e^(-wn t)
- overdamped, zeta > 1:
    s1,2 = -wn (zeta -/+ sqrt(zeta^2 - 1)),  x = A e^(s1 t) + B e^(s2 t),
    A = (v0 - s2 x0) / (s1 - s2),  B = x0 - A

Assumptions:
1. Linear spring, linear viscous damper, rigid lumped mass, one translational
   degree of freedom.
2. Spring mass neglected (no Rayleigh correction).
3. Damping is viscous. Structural (hysteretic) or Coulomb damping is out of scope.
4. Displacement x is positive in the direction of positive force; x0 and v0
   are signed.

Silent-failure risks (project 6):
1. rad/s versus Hz. Pint treats radian as dimensionless, so rad/s and Hz are
   both 1/s and ``.to("Hz")`` on an angular frequency silently drops 2 pi.
   Every frequency has two fields: ``omega_*`` (angular, rad/s) and ``f_*``
   (cyclic, Hz), with f = omega / (2 pi) computed explicitly here. Never call
   ``.to("Hz")`` on an ``omega_*`` field. Test A9 checks the 2 pi.
2. Mass per unit length (Part C).
3. Wrong bending axis (Part C).
4. Damping near resonance: the resonant amplitude is set entirely by zeta,
   usually the least certain input (Part B).
5. Base versus force excitation (Part B).
6. Free-free rigid modes (Part C).

Out of scope: multi-DOF systems, rotational SDOF, Coulomb and hysteretic
damping, Rayleigh spring-mass correction.

Physical inputs are Pint quantities from ecosystem.units; zeta and the log
decrement are plain floats. Outputs are in SI.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
import pint

from ecosystem.units import Q_, require_quantity, ureg

# abs(zeta - 1) below this is treated as critical damping (spec v1.1, Part A).
_CRITICAL_TOL = 1e-9

_MASS = "[mass]"
_STIFFNESS = "[force] / [length]"
_DAMPING = "[force] * [time] / [length]"


@dataclass(frozen=True)
class SDOFSystem:
    """SDOF system properties, all quantities in SI.

    omega_n, omega_d: angular frequency, rad/s. f_n, f_d: cyclic frequency, Hz.
    omega_d, f_d and log_decrement are None unless 0 <= zeta < 1.
    """

    m: pint.Quantity
    k: pint.Quantity
    c: pint.Quantity
    omega_n: pint.Quantity
    f_n: pint.Quantity
    c_critical: pint.Quantity
    zeta: float
    omega_d: pint.Quantity | None
    f_d: pint.Quantity | None
    log_decrement: float | None


def _require_ratio(value, name: str) -> float:
    """A finite real number (int or float, not bool, not a quantity)."""
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise TypeError(f"{name} must be a real number, got {type(value).__name__}")
    value = float(value)
    if not math.isfinite(value):
        raise ValueError(f"{name} must be finite, got {value}")
    return value


def _is_critical(zeta: float) -> bool:
    return abs(zeta - 1.0) < _CRITICAL_TOL


def sdof(m, k, c) -> SDOFSystem:
    """Build an SDOF system from mass, stiffness and viscous damping.

    Args:
        m: mass, [mass], > 0.
        k: stiffness, [force]/[length], > 0.
        c: viscous damping coefficient, [force][time]/[length], >= 0 (0 is undamped).

    Raises:
        TypeError: an input is not a Pint quantity.
        ValueError: wrong dimension, m <= 0, k <= 0 or c < 0.
    """
    m_si = require_quantity(m, _MASS, "m", positive=True)
    k_si = require_quantity(k, _STIFFNESS, "k", positive=True)
    c_si = require_quantity(c, _DAMPING, "c")
    if c_si.magnitude < 0:
        raise ValueError(f"c must be >= 0, got {c}")

    m_kg = m_si.magnitude
    k_n_per_m = k_si.magnitude
    c_ns_per_m = c_si.magnitude

    omega_n = math.sqrt(k_n_per_m / m_kg)
    c_crit = 2.0 * math.sqrt(k_n_per_m * m_kg)
    zeta = c_ns_per_m / c_crit

    omega_d_q = f_d_q = None
    log_dec = None
    if zeta < 1.0 and not _is_critical(zeta):
        root = math.sqrt(1.0 - zeta * zeta)
        omega_d = omega_n * root
        omega_d_q = Q_(omega_d, "rad/s")
        f_d_q = Q_(omega_d / (2.0 * math.pi), "Hz")
        log_dec = 2.0 * math.pi * zeta / root

    return SDOFSystem(
        m=Q_(m_kg, "kg"),
        k=Q_(k_n_per_m, "N/m"),
        c=Q_(c_ns_per_m, "N*s/m"),
        omega_n=Q_(omega_n, "rad/s"),
        f_n=Q_(omega_n / (2.0 * math.pi), "Hz"),
        c_critical=Q_(c_crit, "N*s/m"),
        zeta=zeta,
        omega_d=omega_d_q,
        f_d=f_d_q,
        log_decrement=log_dec,
    )


def sdof_from_zeta(m, k, zeta: float) -> SDOFSystem:
    """Builds c = 2 zeta sqrt(k m), then calls sdof.

    Args:
        m: mass, [mass], > 0.
        k: stiffness, [force]/[length], > 0.
        zeta: damping ratio, plain float, >= 0.
    """
    zeta = _require_ratio(zeta, "zeta")
    if zeta < 0:
        raise ValueError(f"zeta must be >= 0, got {zeta}")
    m_si = require_quantity(m, _MASS, "m", positive=True)
    k_si = require_quantity(k, _STIFFNESS, "k", positive=True)
    c = 2.0 * zeta * math.sqrt(k_si.magnitude * m_si.magnitude)
    return sdof(m_si, k_si, Q_(c, "N*s/m"))


def _require_springs(ks: tuple) -> list[float]:
    if len(ks) < 1:
        raise ValueError("at least one spring stiffness is required")
    return [
        require_quantity(k, _STIFFNESS, f"ks[{i}]", positive=True).magnitude
        for i, k in enumerate(ks)
    ]


def springs_in_series(*ks) -> pint.Quantity:
    """Equivalent stiffness of springs in series, 1 / sum(1 / k_i), in N/m."""
    values = _require_springs(ks)
    return Q_(1.0 / sum(1.0 / k for k in values), "N/m")


def springs_in_parallel(*ks) -> pint.Quantity:
    """Equivalent stiffness of springs in parallel, sum(k_i), in N/m."""
    values = _require_springs(ks)
    return Q_(sum(values), "N/m")


def zeta_from_log_decrement(delta: float) -> float:
    """zeta = delta / sqrt(4 pi^2 + delta^2) (exact inverse).

    Args:
        delta: logarithmic decrement ln(x_i / x_{i+1}), plain float, > 0.
    """
    delta = _require_ratio(delta, "delta")
    if delta <= 0:
        raise ValueError(f"delta must be > 0, got {delta}")
    return delta / math.sqrt(4.0 * math.pi**2 + delta * delta)


def _require_time_array(t) -> np.ndarray:
    """Validate t locally (require_quantity rejects arrays): returns seconds.

    t may be a scalar or 1D array quantity of [time], finite and >= 0.
    """
    if not isinstance(t, ureg.Quantity):
        raise TypeError(
            f"t must be a Pint quantity from ecosystem.units, got {type(t).__name__}"
        )
    if not t.check("[time]"):
        raise ValueError(f"t must have dimension [time], got {t.units}")
    t_s = np.asarray(t.to("s").magnitude, dtype=float)
    if t_s.ndim > 1:
        raise ValueError(f"t must be a scalar or 1D array, got shape {t_s.shape}")
    if not np.all(np.isfinite(t_s)):
        raise ValueError("t must be finite")
    if not np.all(t_s >= 0):
        raise ValueError("t must be >= 0")
    return t_s


def free_response(system: SDOFSystem, *, x0, v0, t) -> pint.Quantity:
    """Displacement at time(s) t. t may be a scalar quantity or a 1D NumPy array
    quantity (see note). Uses the closed-form solution for each damping regime.

    Args:
        system: an SDOFSystem from sdof or sdof_from_zeta.
        x0: initial displacement, [length], signed.
        v0: initial velocity, [length]/[time], signed.
        t: time, [time], scalar or 1D array, >= 0.

    Returns:
        Displacement in metres: a scalar quantity for scalar t, a 1D array
        quantity for 1D t.
    """
    if not isinstance(system, SDOFSystem):
        raise TypeError(f"system must be an SDOFSystem, got {type(system).__name__}")
    x0_m = require_quantity(x0, "[length]", "x0").magnitude
    v0_mps = require_quantity(v0, "[length] / [time]", "v0").magnitude
    t_s = _require_time_array(t)

    wn = system.omega_n.to("rad/s").magnitude
    zeta = system.zeta

    if _is_critical(zeta):
        x = (x0_m + (v0_mps + wn * x0_m) * t_s) * np.exp(-wn * t_s)
    elif zeta < 1.0:
        wd = system.omega_d.to("rad/s").magnitude
        x = np.exp(-zeta * wn * t_s) * (
            x0_m * np.cos(wd * t_s)
            + (v0_mps + zeta * wn * x0_m) / wd * np.sin(wd * t_s)
        )
    else:
        root = math.sqrt(zeta * zeta - 1.0)
        s1 = -wn * (zeta - root)
        s2 = -wn * (zeta + root)
        a = (v0_mps - s2 * x0_m) / (s1 - s2)
        b = x0_m - a
        x = a * np.exp(s1 * t_s) + b * np.exp(s2 * t_s)

    if np.ndim(x) == 0:
        return Q_(float(x), "m")
    return Q_(x, "m")
