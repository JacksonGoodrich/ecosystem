"""Shear stress and angle of twist of a circular shaft under pure torsion.

tau_max = T (d_outer / 2) / J; theta = T L / (G J).

Assumptions:
1. Linear elastic, isotropic, homogeneous material. No yield check.
2. Circular cross-section (solid or hollow), so plane sections stay plane and
   do not warp. Not valid for any other shape.
3. Prismatic shaft, constant torque along the length, no stress raisers
   (keyways, shoulders, holes).
4. Small twist.
5. Shear modulus G is an input. It is not derived from E and Poisson's ratio,
   so no hidden Poisson's ratio is assumed.

Sign conventions:
- T is a positive magnitude.
- Shear stress and twist are returned as positive magnitudes. Twist is in
  radians; convert to degrees for display only. A signed convention
  (right-hand rule about +x) will be needed once loads are combined.

Silent-failure flag: Pint treats N m of torque and J of energy as the same
dimension, so a torque passed in joules is accepted without error.

Out of scope: non-circular sections, stepped shafts, stress concentrations,
combined bending and torsion, power and speed inputs, yield or fatigue checks.

All inputs are Pint quantities from ecosystem.units. Outputs are in Pa, rad
and m**4.
"""
from __future__ import annotations

from dataclasses import dataclass

import pint

from ecosystem.sections import hollow_circle, solid_circle
from ecosystem.units import require_quantity


@dataclass(frozen=True)
class TorsionResult:
    max_shear_stress: pint.Quantity  # Pa, at the outer surface, magnitude
    twist: pint.Quantity  # rad, magnitude
    J: pint.Quantity  # m**4


def shaft_torsion(
    T: pint.Quantity,
    L: pint.Quantity,
    G: pint.Quantity,
    d_outer: pint.Quantity,
    d_inner: pint.Quantity | None = None,
) -> TorsionResult:
    """Maximum shear stress and twist of a solid or hollow circular shaft.

    tau_max = T (d_outer / 2) / J; theta = T L / (G J).
    d_inner None gives a solid shaft. J comes from ecosystem.sections.

    Args:
        T: torque, positive magnitude, [force] * [length]. A value in joules
            is accepted too, since Pint cannot tell torque from energy.
        L: shaft length, [length].
        G: shear modulus, [pressure].
        d_outer: outer diameter, [length].
        d_inner: bore diameter, [length], or None for a solid shaft. If
            given it must be positive and less than d_outer.

    Returns:
        TorsionResult with max shear stress in Pa, twist in radian and J in
        m**4, all positive magnitudes.

    Raises:
        TypeError: an input is not a Pint quantity.
        ValueError: wrong dimension, non-finite or non-positive input, or
            d_inner >= d_outer.
    """
    T = require_quantity(T, "[force] * [length]", "T", positive=True)
    L = require_quantity(L, "[length]", "L", positive=True)
    G = require_quantity(G, "[pressure]", "G", positive=True)

    if d_inner is None:
        section = solid_circle(d_outer)
    else:
        section = hollow_circle(d_outer, d_inner)

    max_shear_stress = (T * (section.d_outer / 2) / section.J).to("Pa")
    twist = (T * L / (G * section.J)).to("radian")
    return TorsionResult(max_shear_stress=max_shear_stress, twist=twist, J=section.J)
