"""Bolted joint stiffness and response to an external separating load.

Follows Shigley's Mechanical Engineering Design, 9th ed. (Budynas and
Nisbett), Section 8-4 (bolt stiffness, Eq. 8-17) and Section 8-5 (member
stiffness, Eqs. 8-18, 8-19, 8-22). Checked against the owner's copy. The
external-load relations (items 5 and 6) follow Section 8-7, Eqs. 8-24 and
8-25, checked 2026-12-18 (Shigley writes the member load as negative; this
module reports its magnitude as clamp_force). The factors n_p, n_L, n_0 were
accepted by the owner, 2026-12-18.

Assumptions:
1. Linear elastic bolt and members. One bolt, one concentric tensile external
   load P, static.
2. Bolt stiffness: the unthreaded shank (length l_d, area A_d) and the
   threaded part within the grip (length l_t, area A_s) act as springs in
   series: k_b = A_d A_s E / (A_d l_t + A_s l_d) (Shigley Eq. 8-17). Head and
   nut compliance are ignored, so k_b is overestimated (slightly
   unconservative for the bolt).
3. Member stiffness: two identical frusta in series, each of thickness l / 2
   (l = grip length), 30 degree half-angle, both members the same material,
   washer-face diameter D (default 1.5 d). Each frustum:
   k = pi E d tan(a) / ln[((2 t tan(a) + D - d)(D + d)) / ((2 t tan(a) + D + d)(D - d))]
   with a = 30 degrees and t = l / 2 (Shigley Eq. 8-19). Then k_m = k / 2
   (two identical springs in series, Eq. 8-18).
4. External load introduced at the bolt head and nut faces (VDI 2230 load
   introduction factor n = 1). This gives the largest bolt share of the
   external load: conservative for the bolt, unconservative for separation.
5. Joint constant C = k_b / (k_b + k_m).
6. Before separation: bolt force F_b = F_i + C P; clamp force
   F_m = F_i - (1 - C) P. Separation load P_0 = F_i / (1 - C).
7. No gasket, no thermal load, no embedding loss, no prying, no bending.

Sign convention: preload F_i and external load P are positive magnitudes.
Bolt force is tension positive. clamp_force is the positive magnitude of
member compression; it is 0 once the joint has separated.

Out of scope: members of different materials or thicknesses (frustum_stiffness
can be combined by hand), gaskets, load introduction factor n < 1, eccentric
loading, fatigue, multiple bolts.

Physical inputs are Pint quantities from ecosystem.units. Outputs are in SI
base units (N/m, N); dimensionless results are plain floats.
"""
from __future__ import annotations

import math
import warnings
from dataclasses import dataclass

import pint

from ecosystem.units import Q_, require_quantity

# Frustum half-angle, Shigley Section 8-5: 30 degrees is the value Shigley
# recommends for the pressure-cone method (Eqs. 8-19 to 8-22).
FRUSTUM_HALF_ANGLE_RAD = math.radians(30)

# Default washer-face diameter D = 1.5 d, Shigley Section 8-5 (the standard
# washer-face / hexagon-head assumption behind Eq. 8-22).
DEFAULT_WASHER_RATIO = 1.5

_STIFFNESS_DIM = "[force] / [length]"


@dataclass(frozen=True)
class JointLoadResult:
    bolt_force: pint.Quantity  # [force], tension positive
    clamp_force: pint.Quantity  # [force], positive magnitude; 0 once separated
    separation_load: pint.Quantity  # [force], P_0
    joint_constant: float  # C
    separated: bool
    yield_factor: float  # n_p = S_p A_s / F_b
    load_factor: float  # n_L = (S_p A_s - F_i) / (C P)
    separation_factor: float  # n_0 = F_i / (P (1 - C))


def bolt_stiffness(
    nominal_area: pint.Quantity,
    tensile_stress_area: pint.Quantity,
    unthreaded_length: pint.Quantity,
    threaded_length: pint.Quantity,
    e_bolt: pint.Quantity,
) -> pint.Quantity:
    """Bolt stiffness, shank and threads in series (Shigley Eq. 8-17).

    k_b = A_d A_s E / (A_d l_t + A_s l_d)

    Args:
        nominal_area: A_d, [area], positive.
        tensile_stress_area: A_s, [area], positive.
        unthreaded_length: l_d, shank length within the grip, [length], >= 0.
        threaded_length: l_t, threaded length within the grip, [length], >= 0.
            l_d and l_t may each be zero but not both.
        e_bolt: Young's modulus of the bolt, [pressure], positive.

    Returns:
        k_b in N/m.

    Raises:
        TypeError: an input is not a Pint quantity.
        ValueError: wrong dimension, non-finite, non-positive area or modulus,
            negative length, or both lengths zero.
    """
    a_d = require_quantity(nominal_area, "[area]", "nominal_area", positive=True)
    a_s = require_quantity(
        tensile_stress_area, "[area]", "tensile_stress_area", positive=True
    )
    l_d = require_quantity(unthreaded_length, "[length]", "unthreaded_length")
    l_t = require_quantity(threaded_length, "[length]", "threaded_length")
    e = require_quantity(e_bolt, "[pressure]", "e_bolt", positive=True)

    for name, length in (("unthreaded_length", l_d), ("threaded_length", l_t)):
        if length.magnitude < 0:
            raise ValueError(f"{name} must not be negative, got {length}")
    if l_d.magnitude == 0 and l_t.magnitude == 0:
        raise ValueError("unthreaded_length and threaded_length cannot both be zero")

    return (a_d * a_s * e / (a_d * l_t + a_s * l_d)).to_base_units()


def frustum_stiffness(
    e: pint.Quantity,
    d: pint.Quantity,
    washer_diameter: pint.Quantity,
    thickness: pint.Quantity,
) -> pint.Quantity:
    """Stiffness of one 30 degree pressure-cone frustum (Shigley Eq. 8-19).

    k = pi E d tan(a) / ln[((2 t tan(a) + D - d)(D + d)) / ((2 t tan(a) + D + d)(D - d))]

    Args:
        e: Young's modulus of the member, [pressure], positive.
        d: bolt (hole) diameter, [length], positive.
        washer_diameter: D, diameter at the small end of the frustum, [length],
            must exceed d.
        thickness: t, frustum height, [length], positive.

    Returns:
        k in N/m.

    Raises:
        TypeError: an input is not a Pint quantity.
        ValueError: wrong dimension, non-positive, or washer_diameter <= d
            (the log term is undefined at D = d).
    """
    e = require_quantity(e, "[pressure]", "e", positive=True)
    d = require_quantity(d, "[length]", "d", positive=True)
    big_d = require_quantity(washer_diameter, "[length]", "washer_diameter", positive=True)
    t = require_quantity(thickness, "[length]", "thickness", positive=True)
    if big_d <= d:
        raise ValueError(
            f"washer_diameter {big_d.to('mm').magnitude:g} mm must be greater than "
            f"d = {d.to('mm').magnitude:g} mm"
        )

    tan_a = math.tan(FRUSTUM_HALF_ANGLE_RAD)
    rise = 2 * t * tan_a
    ratio = ((rise + big_d - d) * (big_d + d)) / ((rise + big_d + d) * (big_d - d))
    log_term = math.log(ratio.to("").magnitude)
    return (math.pi * e * d * tan_a / log_term).to_base_units()


def member_stiffness(
    e_member: pint.Quantity,
    d: pint.Quantity,
    grip_length: pint.Quantity,
    washer_diameter: pint.Quantity | None = None,
) -> pint.Quantity:
    """Two identical 30-degree frusta of thickness grip_length/2 in series.
    washer_diameter=None uses 1.5 d.

    k_m = k_frustum(t = l / 2) / 2 (Shigley Eqs. 8-18, 8-19). Both members are
    the same material. For different materials, combine frustum_stiffness
    results in series by hand.

    Returns:
        k_m in N/m.

    Raises:
        TypeError, ValueError: as frustum_stiffness; grip_length must be positive.
    """
    d = require_quantity(d, "[length]", "d", positive=True)
    grip = require_quantity(grip_length, "[length]", "grip_length", positive=True)
    if washer_diameter is None:
        washer_diameter = DEFAULT_WASHER_RATIO * d
    frustum = frustum_stiffness(e_member, d, washer_diameter, grip / 2)
    return (frustum / 2).to_base_units()


def joint_constant(k_bolt: pint.Quantity, k_member: pint.Quantity) -> float:
    """C = k_b / (k_b + k_m), the bolt's share of the external load.

    Raises:
        TypeError: an input is not a Pint quantity.
        ValueError: wrong dimension, non-finite or non-positive stiffness.
    """
    k_b = require_quantity(k_bolt, _STIFFNESS_DIM, "k_bolt", positive=True)
    k_m = require_quantity(k_member, _STIFFNESS_DIM, "k_member", positive=True)
    return float((k_b / (k_b + k_m)).to("").magnitude)


def joint_under_load(
    preload: pint.Quantity,
    external_load: pint.Quantity,
    k_bolt: pint.Quantity,
    k_member: pint.Quantity,
    tensile_stress_area: pint.Quantity,
    proof_strength: pint.Quantity,
) -> JointLoadResult:
    """Bolt and clamp forces under a concentric external separating load.

    Before separation: F_b = F_i + C P; F_m = F_i - (1 - C) P.
    P_0 = F_i / (1 - C). Once P >= P_0 the bolt carries all of P and the
    clamp force is zero.
    n_p = S_p A_s / F_b; n_L = (S_p A_s - F_i) / (C P); n_0 = F_i / (P (1 - C)).
    The factors are always computed from these formulas, using the reported
    bolt_force for n_p (so after separation F_b = P).

    Args:
        preload: F_i, [force], positive.
        external_load: P, [force], positive.
        k_bolt: k_b, [force]/[length], positive.
        k_member: k_m, [force]/[length], positive.
        tensile_stress_area: A_s, [area], positive.
        proof_strength: S_p, [pressure], positive.

    Returns:
        JointLoadResult, forces in N.

    Raises:
        TypeError: an input is not a Pint quantity.
        ValueError: wrong dimension, non-finite or non-positive input.

    Warns:
        UserWarning if the joint has separated (P >= P_0).
        UserWarning if yield_factor < 1 (bolt force exceeds proof load).
    """
    f_i = require_quantity(preload, "[force]", "preload", positive=True)
    p = require_quantity(external_load, "[force]", "external_load", positive=True)
    a_s = require_quantity(
        tensile_stress_area, "[area]", "tensile_stress_area", positive=True
    )
    s_p = require_quantity(proof_strength, "[pressure]", "proof_strength", positive=True)
    c = joint_constant(k_bolt, k_member)

    separation_load = (f_i / (1 - c)).to_base_units()
    separated = bool(p >= separation_load)
    if separated:
        bolt_force = p
        clamp_force = Q_(0.0, "N").to_base_units()
        warnings.warn(
            f"joint has separated: external load {p.to('kN').magnitude:.2f} kN "
            f">= separation load {separation_load.to('kN').magnitude:.2f} kN; "
            "the bolt carries all of the external load",
            UserWarning,
            stacklevel=2,
        )
    else:
        bolt_force = (f_i + c * p).to_base_units()
        clamp_force = (f_i - (1 - c) * p).to_base_units()

    f_proof = (s_p * a_s).to_base_units()
    yield_factor = float((f_proof / bolt_force).to("").magnitude)
    load_factor = float(((f_proof - f_i) / (c * p)).to("").magnitude)
    separation_factor = float((f_i / (p * (1 - c))).to("").magnitude)

    # n_p < 1 means the bolt force exceeds the proof load S_p A_s.
    if yield_factor < 1:
        warnings.warn(
            f"yield factor n_p = {yield_factor:.3f} < 1: bolt force "
            f"{bolt_force.to('kN').magnitude:.2f} kN exceeds proof load "
            f"{f_proof.to('kN').magnitude:.2f} kN",
            UserWarning,
            stacklevel=2,
        )

    return JointLoadResult(
        bolt_force=bolt_force,
        clamp_force=clamp_force,
        separation_load=separation_load,
        joint_constant=c,
        separated=separated,
        yield_factor=yield_factor,
        load_factor=load_factor,
        separation_factor=separation_factor,
    )
