"""Membrane stresses in a thin-wall, closed-end cylinder under internal pressure.

sigma_hoop = p r / t; sigma_axial = p r / (2 t).

Assumptions:
1. Linear elastic, isotropic, homogeneous material. No yield check.
2. Thin wall: stress uniform through the thickness. Valid for r/t >= 10
   (limit from the owner's course notes, "Pressure Vessels: Combined
   Stresses", which use the inner radius; the owner chose to apply it to the
   mean radius, 2026-12-18). Below that a UserWarning is issued and the result
   is still returned. r/t that rounds to 10 at 2
   significant figures (r/t >= 9.95) is treated as 10 and does not warn.
3. Closed ends, so the axial stress comes from the pressure on the end caps.
4. Long cylinder: stresses are taken away from the heads and any openings.
   Discontinuity stresses at the heads are ignored.
5. Internal gauge pressure only. No external pressure, no self-weight, no
   fluid head.
6. r is the mean radius (mid-thickness).

Radial stress is not returned. It varies from -p at the inner surface to 0 at
the outer surface and is neglected in thin-wall theory.

Sign conventions (docs/conventions.md):
- p is a positive magnitude of internal gauge pressure.
- Stresses are signed, tension positive. Under internal pressure both are
  positive.

Out of scope: thick-wall (Lame), spheres, heads, external pressure, nozzle
reinforcement, code checks (ASME VIII, PD 5500, EN 13445), corrosion
allowance, weld efficiency.

All inputs are Pint quantities from ecosystem.units. Stresses are returned
in Pa.
"""
from __future__ import annotations

import warnings
from dataclasses import dataclass

import pint

from ecosystem.units import require_quantity

# Thin-wall validity limit r/t >= 10, from the owner's course notes ("Pressure
# Vessels: Combined Stresses"), which use the inner radius. The owner chose to
# apply it to the mean radius, 2026-12-18.
THIN_WALL_MIN_R_OVER_T = 10.0

# Owner's tolerance on that limit: any r/t that rounds to 10 at 2 significant
# figures counts as 10 and does not warn. At 2 s.f. that is r/t >= 9.95
# (9.95 rounds half up to 10, 9.94 rounds to 9.9). This also stops a floating-
# point ratio such as 9.999999999999998 from warning at the exact limit.
THIN_WALL_WARN_BELOW_R_OVER_T = 9.95


@dataclass(frozen=True)
class ThinCylinderResult:
    hoop_stress: pint.Quantity  # Pa, signed, tension positive
    axial_stress: pint.Quantity  # Pa, signed, tension positive
    r_over_t: float  # dimensionless ratio, plain float


def thin_cylinder_stresses(
    p: pint.Quantity, r: pint.Quantity, t: pint.Quantity
) -> ThinCylinderResult:
    """Hoop and axial stress in a thin-wall closed-end cylinder.

    sigma_hoop = p r / t; sigma_axial = p r / (2 t)

    Args:
        p: internal gauge pressure, positive magnitude, [pressure].
        r: mean (mid-thickness) radius, [length].
        t: wall thickness, [length].

    Returns:
        ThinCylinderResult with hoop and axial stress in Pa (tension
        positive) and r/t as a plain float. Radial stress is not returned.

    Raises:
        TypeError: an input is not a Pint quantity.
        ValueError: wrong dimension, non-finite or non-positive input, or
            t >= 2 r (inner radius r - t/2 would be zero or negative).

    Warns:
        UserWarning if r/t < 10 (thin-wall assumption may not hold), with a
            tolerance: r/t that rounds to 10 at 2 significant figures
            (r/t >= 9.95) does not warn.
    """
    p = require_quantity(p, "[pressure]", "p", positive=True)
    r = require_quantity(r, "[length]", "r", positive=True)
    t = require_quantity(t, "[length]", "t", positive=True)

    if t >= 2 * r:
        raise ValueError(
            f"t = {t.to('m'):~.4g} >= 2 r = {(2 * r).to('m'):~.4g}; "
            "inner radius r - t/2 would be zero or negative"
        )

    r_over_t = float((r / t).to("").magnitude)
    if r_over_t < THIN_WALL_WARN_BELOW_R_OVER_T:
        warnings.warn(
            f"r/t = {r_over_t:.3g} is below {THIN_WALL_MIN_R_OVER_T:g}; "
            "thin-wall assumption may not hold",
            UserWarning,
            stacklevel=2,
        )

    hoop_stress = (p * r / t).to("Pa")
    axial_stress = (p * r / (2 * t)).to("Pa")
    return ThinCylinderResult(
        hoop_stress=hoop_stress, axial_stress=axial_stress, r_over_t=r_over_t
    )
