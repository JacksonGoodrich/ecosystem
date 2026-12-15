"""Bolt tightening torque, preload with nut-factor uncertainty, and bolt stress.

T = K F_i d; F = T / (K d); sigma = F / A_s; F_p = A_s S_p

Assumptions:
1. Short-form torque relation T = K F_i d, with d the nominal diameter.
   K (the nut factor) lumps thread friction, bearing-face friction and thread
   geometry into one empirical number. It is not a friction coefficient.
2. K is uncertain. It is modelled as a worst-case band
   K_min = K (1 - u), K_max = K (1 + u), default u = 0.25. No probability
   distribution is assumed (Monte Carlo is project 4).
3. At a fixed torque, preload is inversely proportional to K, so the preload
   band is not symmetric about the nominal value:
   F_min = T / (K_max d), F_max = T / (K_min d).
4. Tightening factor alpha_A = F_max / F_min = (1 + u) / (1 - u) (VDI 2230
   definition). Conversely u = (alpha_A - 1) / (alpha_A + 1).
5. Bolt stress is axial only: sigma = F / A_s. The torsional stress from
   thread friction during tightening is ignored, so the check is
   unconservative during tightening.
6. Static, room temperature. No embedding (relaxation) losses, no thermal
   preload change, no prevailing-torque nuts.

Sign convention: preload, torque and stress are positive magnitudes (tension
positive). Zero or negative inputs raise ValueError.

Out of scope: long-form VDI 2230 torque equation, torsional stress during
tightening, Monte Carlo, embedding losses, fatigue, looking up K or S_p by name.

Physical inputs are Pint quantities from ecosystem.units; K, u and alpha_A
are plain floats. Outputs are in SI base units.
"""
from __future__ import annotations

import math
import warnings
from dataclasses import dataclass

import pint

from ecosystem.units import require_quantity

# Torque factor K by bolt condition, for use with T = K F_i d.
# Shigley's Mechanical Engineering Design, Table 8-15 (with Eq. 8-27).
# Verified by the owner against the book, 2026-12-15.
# Bowman entries are proprietary products; kept for completeness.
NUT_FACTOR_SHIGLEY: dict[str, float] = {
    "non-plated, black finish": 0.30,
    "zinc-plated": 0.20,
    "lubricated": 0.18,
    "cadmium-plated": 0.16,
    "with Bowman Anti-Seize": 0.12,
    "with Bowman-Grip nuts": 0.09,
}

# Tightening factor alpha_A = F_max / F_min, (low, high), from VDI 2230 Part 1
# Table A8 as summarised by Bossard technical sheet F-045 (secondary source;
# owner to check against VDI 2230 itself).
TIGHTENING_FACTOR_VDI2230: dict[str, tuple[float, float]] = {
    "elongation or ultrasound controlled": (1.1, 1.2),
    "yield-point controlled": (1.2, 1.4),
    "angle controlled": (1.2, 1.4),
    "torque wrench or signalling wrench": (1.4, 1.6),
    "torque controlled, estimated friction": (1.6, 2.0),
    "impact wrench or hand tightening": (2.5, 4.0),
}

# ISO 898-1 bolt strengths in MPa: (stress under proof load S_p nominal,
# Rp0.2 min, Rm min). ISO 898-1 mechanical properties table. Verified by the
# owner against the ISO 898-1 table, 2026-12-15. 8.8 changes at d = 16 mm.
PROPERTY_CLASS_ISO898_MPA: dict[str, tuple[float, float, float]] = {
    "8.8 (d <= 16 mm)": (580.0, 640.0, 800.0),
    "8.8 (d > 16 mm)": (600.0, 660.0, 830.0),
    "10.9": (830.0, 940.0, 1040.0),
    "12.9": (970.0, 1100.0, 1220.0),
}
# The dicts above are reference data only. No function looks values up from
# them; the caller passes K and S_p explicitly.

# Default K uncertainty: +/-25%. Oracle case 4 notes K typically spans 0.15 to
# 0.25 around 0.2 with large scatter.
DEFAULT_K_UNCERTAINTY = 0.25

# Recommended preload as a fraction of proof load, Shigley Section 8-8:
# 0.75 F_p for reusable joints, 0.90 F_p for permanent joints. (Spec author is
# confident of 0.75/0.90; owner to confirm the section number in their edition.)
_PRELOAD_FRACTION_REUSABLE = 0.75
_PRELOAD_FRACTION_PERMANENT = 0.90

_TORQUE_DIM = "[force] * [length]"


@dataclass(frozen=True)
class PreloadResult:
    torque: pint.Quantity  # [force]*[length], nominal tightening torque
    preload: pint.Quantity  # [force], nominal preload (at K)
    preload_min: pint.Quantity  # [force], at K_max and the nominal torque
    preload_max: pint.Quantity  # [force], at K_min and the nominal torque
    k: float
    k_min: float
    k_max: float
    tightening_factor: float  # alpha_A = preload_max / preload_min


@dataclass(frozen=True)
class BoltStressResult:
    stress: pint.Quantity  # [pressure], at nominal preload
    stress_min: pint.Quantity  # at preload_min
    stress_max: pint.Quantity  # at preload_max
    utilisation: float  # stress / proof_strength
    utilisation_max: float  # stress_max / proof_strength


def _require_float(value: object, name: str) -> float:
    """Validate a dimensionless input: plain int or float, finite."""
    # bool is a subclass of int, so reject it explicitly.
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise TypeError(f"{name} must be a plain int or float, got {type(value).__name__}")
    value = float(value)
    if not math.isfinite(value):
        raise ValueError(f"{name} must be finite, got {value}")
    return value


def _require_k(k: object) -> float:
    k = _require_float(k, "k")
    if k <= 0:
        raise ValueError(f"nut factor k must be positive, got {k}")
    return k


def _require_u(u: object) -> float:
    u = _require_float(u, "k_uncertainty")
    if not 0 <= u < 1:
        raise ValueError(f"k_uncertainty must satisfy 0 <= u < 1, got {u}")
    return u


def _preload_band(
    torque: pint.Quantity, d: pint.Quantity, k: float, u: float
) -> PreloadResult:
    """Build the result from a validated SI torque, and warn about K scatter."""
    k_min = k * (1 - u)
    k_max = k * (1 + u)
    preload = (torque / (k * d)).to_base_units()
    preload_min = (torque / (k_max * d)).to_base_units()
    preload_max = (torque / (k_min * d)).to_base_units()
    tightening_factor = float((preload_max / preload_min).to("").magnitude)

    warnings.warn(
        f"nut factor K = {k:.3f} carries +/-{u * 100:.0f}% uncertainty; "
        f"preload at this torque ranges {preload_min.to('kN').magnitude:.1f} kN "
        f"to {preload_max.to('kN').magnitude:.1f} kN",
        UserWarning,
        stacklevel=3,
    )

    return PreloadResult(
        torque=torque,
        preload=preload,
        preload_min=preload_min,
        preload_max=preload_max,
        k=k,
        k_min=k_min,
        k_max=k_max,
        tightening_factor=tightening_factor,
    )


def torque_from_preload(
    preload: pint.Quantity,
    d: pint.Quantity,
    k: float,
    *,
    k_uncertainty: float = DEFAULT_K_UNCERTAINTY,
) -> PreloadResult:
    """Design direction: target preload in, torque to specify out.

    T = K F_i d. preload_min/max are what that torque actually delivers across
    the K band: F_min = T / (K_max d), F_max = T / (K_min d).

    Args:
        preload: target preload F_i, [force], positive.
        d: nominal bolt diameter, [length], positive.
        k: nut factor K, plain float > 0.
        k_uncertainty: u, plain float, 0 <= u < 1. K band is K (1 +/- u).

    Returns:
        PreloadResult in SI base units.

    Raises:
        TypeError: physical input not a Pint quantity, or k/u not a plain number.
        ValueError: wrong dimension, non-positive, non-finite, or u outside [0, 1).

    Warns:
        UserWarning, always: K value, uncertainty as a percentage, preload range.
    """
    preload = require_quantity(preload, "[force]", "preload", positive=True)
    d = require_quantity(d, "[length]", "d", positive=True)
    k = _require_k(k)
    u = _require_u(k_uncertainty)
    torque = (k * preload * d).to_base_units()
    return _preload_band(torque, d, k, u)


def preload_from_torque(
    torque: pint.Quantity,
    d: pint.Quantity,
    k: float,
    *,
    k_uncertainty: float = DEFAULT_K_UNCERTAINTY,
) -> PreloadResult:
    """Check direction: applied torque in, preload band out.

    F = T / (K d); F_min = T / (K_max d); F_max = T / (K_min d).

    Args:
        torque: tightening torque T, [force]*[length], positive. Pint treats
            N m of torque and J of energy as the same dimension; accepted.
        d: nominal bolt diameter, [length], positive.
        k: nut factor K, plain float > 0.
        k_uncertainty: u, plain float, 0 <= u < 1.

    Returns:
        PreloadResult in SI base units.

    Raises:
        TypeError, ValueError: as torque_from_preload.

    Warns:
        UserWarning, always: K value, uncertainty as a percentage, preload range.
    """
    torque = require_quantity(torque, _TORQUE_DIM, "torque", positive=True)
    d = require_quantity(d, "[length]", "d", positive=True)
    k = _require_k(k)
    u = _require_u(k_uncertainty)
    return _preload_band(torque, d, k, u)


def k_uncertainty_from_tightening_factor(alpha_a: float) -> float:
    """u = (alpha_A - 1) / (alpha_A + 1), the inverse of alpha_A = (1 + u) / (1 - u).

    Raises:
        TypeError: alpha_a not a plain number.
        ValueError: non-finite, or alpha_A < 1 (F_max cannot be below F_min).
    """
    alpha_a = _require_float(alpha_a, "alpha_a")
    if alpha_a < 1:
        raise ValueError(f"tightening factor alpha_A must be >= 1, got {alpha_a}")
    return (alpha_a - 1) / (alpha_a + 1)


def tensile_stress(force: pint.Quantity, area: pint.Quantity) -> pint.Quantity:
    """sigma = F / A, axial only. Both positive. Returns Pa (SI base units)."""
    force = require_quantity(force, "[force]", "force", positive=True)
    area = require_quantity(area, "[area]", "area", positive=True)
    return (force / area).to_base_units()


def proof_load(
    tensile_stress_area: pint.Quantity, proof_strength: pint.Quantity
) -> pint.Quantity:
    """F_p = A_s S_p. Returns N (SI base units)."""
    a_s = require_quantity(
        tensile_stress_area, "[area]", "tensile_stress_area", positive=True
    )
    s_p = require_quantity(proof_strength, "[pressure]", "proof_strength", positive=True)
    return (a_s * s_p).to_base_units()


def recommended_preload(
    tensile_stress_area: pint.Quantity,
    proof_strength: pint.Quantity,
    *,
    permanent: bool = False,
) -> pint.Quantity:
    """Shigley Section 8-8 guidance: F_i = 0.75 F_p for reusable joints,
    0.90 F_p for permanent joints. (Author is confident of 0.75/0.90; owner to
    confirm the section number in their edition.)

    Returns N (SI base units).
    """
    if not isinstance(permanent, bool):
        raise TypeError(f"permanent must be a bool, got {type(permanent).__name__}")
    fraction = _PRELOAD_FRACTION_PERMANENT if permanent else _PRELOAD_FRACTION_REUSABLE
    return fraction * proof_load(tensile_stress_area, proof_strength)


def check_bolt_stress(
    preload: PreloadResult,
    tensile_stress_area: pint.Quantity,
    proof_strength: pint.Quantity,
) -> BoltStressResult:
    """Axial bolt stress across the preload band, against proof strength.

    sigma = F / A_s at nominal, min and max preload; utilisation = sigma / S_p.

    The torsional stress from thread friction during tightening is ignored.
    Real assembly stress is higher (VDI 2230 combines axial and torsional
    stress by von Mises), so this check is unconservative during tightening.

    Args:
        preload: a PreloadResult from torque_from_preload or preload_from_torque.
        tensile_stress_area: A_s, [area], positive.
        proof_strength: S_p, [pressure], positive.

    Returns:
        BoltStressResult, stresses in Pa.

    Raises:
        TypeError: preload is not a PreloadResult, or a quantity input is not Pint.
        ValueError: wrong dimension, non-positive or non-finite input.

    Warns:
        UserWarning if stress_max > proof_strength (strictly; equal does not warn).
    """
    if not isinstance(preload, PreloadResult):
        raise TypeError(
            f"preload must be a PreloadResult, got {type(preload).__name__}"
        )
    a_s = require_quantity(
        tensile_stress_area, "[area]", "tensile_stress_area", positive=True
    )
    s_p = require_quantity(proof_strength, "[pressure]", "proof_strength", positive=True)

    stress = tensile_stress(preload.preload, a_s)
    stress_min = tensile_stress(preload.preload_min, a_s)
    stress_max = tensile_stress(preload.preload_max, a_s)
    utilisation = float((stress / s_p).to("").magnitude)
    utilisation_max = float((stress_max / s_p).to("").magnitude)

    if stress_max > s_p:
        warnings.warn(
            f"bolt stress at maximum preload {stress_max.to('MPa').magnitude:.1f} MPa "
            f"exceeds proof strength {s_p.to('MPa').magnitude:.1f} MPa",
            UserWarning,
            stacklevel=2,
        )

    return BoltStressResult(
        stress=stress,
        stress_min=stress_min,
        stress_max=stress_max,
        utilisation=utilisation,
        utilisation_max=utilisation_max,
    )
