"""Steady-state harmonic forced response and transmissibility of an SDOF system.

Spec: docs/specs/project-06-vibration.md, Part B (v1.1).
Formulas: standard results (Rao "Mechanical Vibrations" Ch. 3; page refs on
the verification backlog). With r = omega / omega_n:

    M   = 1 / sqrt((1 - r^2)^2 + (2 zeta r)^2)       magnification
    phi = atan2(2 zeta r, 1 - r^2), in [0, pi]        lag behind the force
    TR  = sqrt(1 + (2 zeta r)^2) M                    transmissibility
    force:     X = M F0 / k,           F_T = TR F0
    base:      X = TR Y (absolute mass displacement)
    unbalance: X = (m_e e / m) r^2 M,  F_T = TR m_e e omega^2
    peak (zeta < 1/sqrt 2): r = sqrt(1 - 2 zeta^2), M = 1 / (2 zeta sqrt(1 - zeta^2))

Assumptions:
1. Steady-state response only; the transient has decayed.
2. Force F(t) = F0 sin(omega t) applied to the mass. Base excitation
   y(t) = Y sin(omega t). Rotating unbalance m_e e omega^2 sin(omega t), with
   m the **total** mass including m_e (Rao's convention).
3. Same linear SDOF model as Part A (vibration_sdof).

Owner decisions 2026-12-18 (not in spec v1.1):
- base_response phase is the lag of the absolute mass motion behind the base
  motion, atan2(2 zeta r^3, 1 - r^2 + (2 zeta r)^2), not the force phase.
- unbalance_response phase is the lag behind the unbalance force (force
  formula), and its transmitted_force is TR m_e e omega^2. transmitted_force
  is None only for base excitation.
- peak_magnification raises ValueError for zeta == 0 (M_peak infinite).

Silent-failure risks (project 6):
1. rad/s versus Hz. omega is an angular frequency in rad/s. Pint cannot tell
   Hz from rad/s (both are 1/s), so passing Hz is wrong by 2 pi with no error.
2. Mass per unit length (Part C).
3. Wrong bending axis (Part C).
4. Damping near resonance. M at r = 1 is 1 / (2 zeta), set entirely by zeta,
   which is usually the least certain input. Quote resonant amplitudes with
   that caveat.
5. Base versus force excitation. Both use the TR formula but mean different
   things: force transmitted to the ground, or absolute mass motion per unit
   base motion. Name the case in any report.
6. Free-free rigid modes (Part C).

Out of scope: non-harmonic and transient forcing, multi-DOF, vibration
absorbers, frequency sweeps and plots.

Physical inputs are Pint quantities from ecosystem.units; r, magnification
and transmissibility are plain floats. Outputs are in SI.
"""
from __future__ import annotations

import math
import warnings
from dataclasses import dataclass

import pint

from ecosystem.units import Q_, require_quantity
from ecosystem.vibration_sdof import SDOFSystem

# Undamped resonance warning band, abs(r - 1) < this (spec v1.1, Part B).
_UNDAMPED_WARN_BAND = 0.02


@dataclass(frozen=True)
class HarmonicResponse:
    """Steady-state response to harmonic excitation, SI units.

    phase: lag in radians, in [0, pi]. amplitude: metres.
    transmitted_force: N, None for base excitation.
    """

    r: float
    magnification: float
    phase: pint.Quantity
    amplitude: pint.Quantity
    transmissibility: float
    transmitted_force: pint.Quantity | None


@dataclass(frozen=True)
class _Ratios:
    r: float
    zeta: float
    magnification: float
    phase_rad: float
    transmissibility: float


def _require_system(system) -> SDOFSystem:
    if not isinstance(system, SDOFSystem):
        raise TypeError(f"system must be an SDOFSystem, got {type(system).__name__}")
    return system


def _ratios(system: SDOFSystem, omega) -> _Ratios:
    """Frequency ratio, magnification, force phase and TR, with resonance checks."""
    system = _require_system(system)
    omega_rad_s = require_quantity(omega, "1 / [time]", "omega", positive=True).magnitude
    wn = system.omega_n.to("rad/s").magnitude
    zeta = system.zeta
    r = omega_rad_s / wn

    if zeta == 0.0:
        if r == 1.0:
            raise ValueError(
                "undamped resonance (zeta = 0, r = 1): amplitude is infinite"
            )
        if abs(r - 1.0) < _UNDAMPED_WARN_BAND:
            warnings.warn(
                f"undamped resonance: amplitude tends to infinity (zeta = 0, r = {r:.4g})",
                UserWarning,
                stacklevel=3,
            )

    two_zeta_r = 2.0 * zeta * r
    magnification = 1.0 / math.sqrt((1.0 - r * r) ** 2 + two_zeta_r**2)
    phase = math.atan2(two_zeta_r, 1.0 - r * r)
    tr = math.sqrt(1.0 + two_zeta_r**2) * magnification
    return _Ratios(r, zeta, magnification, phase, tr)


def force_response(system: SDOFSystem, *, F0, omega) -> HarmonicResponse:
    """Steady-state response to F(t) = F0 sin(omega t) on the mass.

    Args:
        system: SDOFSystem from vibration_sdof.
        F0: force amplitude, [force], > 0.
        omega: angular frequency, rad/s; do not pass Hz.

    Returns:
        amplitude X = M F0 / k; phase is the lag behind the force;
        transmitted_force = TR F0 (force on the ground).
    """
    _require_system(system)
    f0_n = require_quantity(F0, "[force]", "F0", positive=True).magnitude
    q = _ratios(system, omega)
    k_n_per_m = system.k.to("N/m").magnitude
    return HarmonicResponse(
        r=q.r,
        magnification=q.magnification,
        phase=Q_(q.phase_rad, "rad"),
        amplitude=Q_(q.magnification * f0_n / k_n_per_m, "m"),
        transmissibility=q.transmissibility,
        transmitted_force=Q_(q.transmissibility * f0_n, "N"),
    )


def base_response(system: SDOFSystem, *, Y, omega) -> HarmonicResponse:
    """amplitude is the absolute mass displacement X = TR * Y.

    Args:
        system: SDOFSystem from vibration_sdof.
        Y: base displacement amplitude, [length], > 0.
        omega: angular frequency, rad/s; do not pass Hz.

    Returns:
        phase is the lag of the mass motion behind the base motion,
        atan2(2 zeta r^3, 1 - r^2 + (2 zeta r)^2). transmitted_force is None.
    """
    _require_system(system)
    y_m = require_quantity(Y, "[length]", "Y", positive=True).magnitude
    q = _ratios(system, omega)
    two_zeta_r = 2.0 * q.zeta * q.r
    phase = math.atan2(two_zeta_r * q.r * q.r, 1.0 - q.r * q.r + two_zeta_r**2)
    return HarmonicResponse(
        r=q.r,
        magnification=q.magnification,
        phase=Q_(phase, "rad"),
        amplitude=Q_(q.transmissibility * y_m, "m"),
        transmissibility=q.transmissibility,
        transmitted_force=None,
    )


def unbalance_response(system: SDOFSystem, *, me_e, omega) -> HarmonicResponse:
    """me_e is the unbalance m_e * e in kg m.

    Args:
        system: SDOFSystem from vibration_sdof; system.m is the total mass,
            including m_e.
        me_e: unbalance m_e e, [mass][length], > 0.
        omega: angular frequency, rad/s; do not pass Hz.

    Returns:
        amplitude X = (m_e e / m) r^2 M; phase is the lag behind the unbalance
        force; transmitted_force = TR m_e e omega^2.
    """
    _require_system(system)
    me_e_kgm = require_quantity(me_e, "[mass] * [length]", "me_e", positive=True).magnitude
    q = _ratios(system, omega)
    m_kg = system.m.to("kg").magnitude
    omega_rad_s = q.r * system.omega_n.to("rad/s").magnitude
    return HarmonicResponse(
        r=q.r,
        magnification=q.magnification,
        phase=Q_(q.phase_rad, "rad"),
        amplitude=Q_(me_e_kgm / m_kg * q.r * q.r * q.magnification, "m"),
        transmissibility=q.transmissibility,
        transmitted_force=Q_(q.transmissibility * me_e_kgm * omega_rad_s**2, "N"),
    )


def peak_magnification(system: SDOFSystem) -> tuple[float, float] | None:
    """(r_peak, M_peak) or None if zeta >= 1/sqrt(2).

    r_peak = sqrt(1 - 2 zeta^2), M_peak = 1 / (2 zeta sqrt(1 - zeta^2)).

    Raises:
        ValueError: zeta == 0 (M_peak is infinite).
    """
    system = _require_system(system)
    zeta = system.zeta
    if zeta == 0.0:
        raise ValueError("zeta = 0: peak magnification is infinite at r = 1")
    if zeta >= 1.0 / math.sqrt(2.0):
        return None
    r_peak = math.sqrt(1.0 - 2.0 * zeta * zeta)
    m_peak = 1.0 / (2.0 * zeta * math.sqrt(1.0 - zeta * zeta))
    return r_peak, m_peak
