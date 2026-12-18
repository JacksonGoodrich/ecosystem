"""Closed-form Euler-Bernoulli results for two textbook beam load cases.

Cases:
- Cantilever with a point load at the free tip.
- Simply supported beam with a point load at mid-span.
Plus the second moment of area of a solid rectangular section.

Assumptions:
1. Linear elastic, isotropic, homogeneous material. No yield check is made.
2. Euler-Bernoulli beam theory: plane sections stay plane, shear deformation
   neglected. Valid for slender beams (span/depth above about 10).
3. Small deflection and small rotation.
4. Prismatic beam: E and I constant along the span.
5. Section symmetric about the bending axis, so the extreme-fibre distance c
   is the same top and bottom.
6. Self-weight neglected.
7. Cantilever: fully fixed at x = 0, free at x = L, load at x = L.
   Simply supported: pin at x = 0, roller at x = L, load at x = L/2.

Sign conventions (docs/conventions.md):
- x along the beam, y up.
- P is a positive magnitude acting downward (-y).
- Deflection: downward negative.
- Bending moment: sagging positive, hogging negative.
- Bending stress: tension positive, from sigma = -M y / I, y up from the
  neutral axis.

All inputs are Pint quantities from ecosystem.units. Outputs are in
m, m**4, N*m and Pa.
"""
from __future__ import annotations

import warnings
from dataclasses import dataclass

import numpy as np
import pint

from ecosystem.units import require_quantity

# Judgement threshold, not from a standard (owner's judgement, accepted
# 2026-12-18): above |delta| / L = 0.1 the small-deflection assumption may no
# longer hold.
SMALL_DEFLECTION_LIMIT = 0.1


def _check_small_deflection(deflection: pint.Quantity, L: pint.Quantity) -> None:
    ratio = abs((deflection / L).to("").magnitude)
    if ratio > SMALL_DEFLECTION_LIMIT:
        warnings.warn(
            f"|deflection| / L = {ratio:.3g} exceeds {SMALL_DEFLECTION_LIMIT}; "
            "the small-deflection assumption may not hold.",
            UserWarning,
            stacklevel=3,
        )


def rectangular_second_moment(b: pint.Quantity, h: pint.Quantity) -> pint.Quantity:
    """I = b h^3 / 12 about the axis parallel to b.

    Args:
        b: width, [length].
        h: depth, [length].

    Returns:
        Second moment of area in m**4.
    """
    b = require_quantity(b, "[length]", "b", positive=True)
    h = require_quantity(h, "[length]", "h", positive=True)
    return (b * h**3 / 12).to("m**4")


@dataclass(frozen=True)
class CantileverTipLoadResult:
    tip_deflection: pint.Quantity  # m, signed, downward negative
    wall_moment: pint.Quantity  # N*m, signed, sagging positive


def cantilever_tip_load(
    P: pint.Quantity, L: pint.Quantity, E: pint.Quantity, I: pint.Quantity
) -> CantileverTipLoadResult:
    """Cantilever, fixed at x = 0, downward point load P at the free tip x = L.

    delta_tip = -P L^3 / (3 E I); M(x=0) = -P L (hogging).

    Args:
        P: load magnitude, positive, acting downward, [force].
        L: span, [length].
        E: Young's modulus, [pressure].
        I: second moment of area, [length]**4.

    Warns:
        UserWarning if |delta_tip| / L > 0.1.
    """
    P = require_quantity(P, "[force]", "P", positive=True)
    L = require_quantity(L, "[length]", "L", positive=True)
    E = require_quantity(E, "[pressure]", "E", positive=True)
    I = require_quantity(I, "[length] ** 4", "I", positive=True)

    tip_deflection = (-P * L**3 / (3 * E * I)).to("m")
    wall_moment = (-P * L).to("N*m")

    _check_small_deflection(tip_deflection, L)
    return CantileverTipLoadResult(tip_deflection=tip_deflection, wall_moment=wall_moment)


@dataclass(frozen=True)
class SimplySupportedCentralLoadResult:
    max_deflection: pint.Quantity  # m, signed, at x = L/2
    max_moment: pint.Quantity  # N*m, signed, at x = L/2
    stress_bottom: pint.Quantity  # Pa, signed, extreme fibre at y = -c
    stress_top: pint.Quantity  # Pa, signed, extreme fibre at y = +c


def simply_supported_central_load(
    P: pint.Quantity,
    L: pint.Quantity,
    E: pint.Quantity,
    I: pint.Quantity,
    c: pint.Quantity,
) -> SimplySupportedCentralLoadResult:
    """Simply supported (pin at x = 0, roller at x = L), downward point load P at x = L/2.

    delta = -P L^3 / (48 E I); M = +P L / 4 (sagging);
    sigma = -M y / I, so sigma_bottom (y = -c) = +M c / I and
    sigma_top (y = +c) = -M c / I.

    Args:
        P: load magnitude, positive, acting downward, [force].
        L: span, [length].
        E: Young's modulus, [pressure].
        I: second moment of area, [length]**4.
        c: neutral axis to extreme fibre distance, [length].

    Warns:
        UserWarning if |delta| / L > 0.1.
    """
    P = require_quantity(P, "[force]", "P", positive=True)
    L = require_quantity(L, "[length]", "L", positive=True)
    E = require_quantity(E, "[pressure]", "E", positive=True)
    I = require_quantity(I, "[length] ** 4", "I", positive=True)
    c = require_quantity(c, "[length]", "c", positive=True)

    max_deflection = (-P * L**3 / (48 * E * I)).to("m")
    max_moment = P * L / 4
    stress_bottom = (-max_moment * (-c) / I).to("Pa")
    stress_top = (-max_moment * c / I).to("Pa")

    _check_small_deflection(max_deflection, L)
    return SimplySupportedCentralLoadResult(
        max_deflection=max_deflection,
        max_moment=max_moment.to("N*m"),
        stress_bottom=stress_bottom,
        stress_top=stress_top,
    )


# ---------------------------------------------------------------------------
# Part 2: deflection and bending moment along the span
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class BeamProfile:
    x: pint.Quantity  # m, 1D array from 0 to L inclusive, evenly spaced
    deflection: pint.Quantity  # m, signed, downward negative
    moment: pint.Quantity  # N*m, signed, sagging positive
    title: str


def _require_n_points(n_points: int) -> int:
    # bool is a subclass of int, so reject it explicitly.
    if isinstance(n_points, bool) or not isinstance(n_points, int):
        raise TypeError(f"n_points must be an int, got {type(n_points).__name__}")
    if n_points < 3 or n_points % 2 == 0:
        # Odd count guarantees x = L/2 is a sample point.
        raise ValueError(f"n_points must be odd and at least 3, got {n_points}")
    return n_points


def _span_points(L: pint.Quantity, n_points: int) -> pint.Quantity:
    return (np.linspace(0.0, 1.0, n_points) * L).to("m")


def cantilever_tip_load_profile(
    P: pint.Quantity,
    L: pint.Quantity,
    E: pint.Quantity,
    I: pint.Quantity,
    n_points: int = 101,
) -> BeamProfile:
    """Deflection and moment along a cantilever with a downward tip load.

    Fixed at x = 0, load P at x = L. For 0 <= x <= L:
        v(x) = -P x^2 (3L - x) / (6 E I)
        M(x) = -P (L - x)

    Args:
        P, L, E, I: as cantilever_tip_load.
        n_points: number of evenly spaced points from 0 to L, odd, >= 3.

    Warns:
        UserWarning if max |v| / L > 0.1.
    """
    P = require_quantity(P, "[force]", "P", positive=True)
    L = require_quantity(L, "[length]", "L", positive=True)
    E = require_quantity(E, "[pressure]", "E", positive=True)
    I = require_quantity(I, "[length] ** 4", "I", positive=True)
    n_points = _require_n_points(n_points)

    x = _span_points(L, n_points)
    deflection = (-P * x**2 * (3 * L - x) / (6 * E * I)).to("m")
    moment = (-P * (L - x)).to("N*m")

    # Maximum |v| is at the tip, the last point.
    _check_small_deflection(deflection[-1], L)
    return BeamProfile(x=x, deflection=deflection, moment=moment, title="Cantilever, tip load")


def simply_supported_central_load_profile(
    P: pint.Quantity,
    L: pint.Quantity,
    E: pint.Quantity,
    I: pint.Quantity,
    n_points: int = 101,
) -> BeamProfile:
    """Deflection and moment along a simply supported beam with a central load.

    Pin at x = 0, roller at x = L, load P at x = L/2. For 0 <= x <= L/2:
        v(x) = -P x (3L^2 - 4x^2) / (48 E I)
        M(x) = +P x / 2
    and by symmetry v(x) = v(L - x), M(x) = M(L - x) for x > L/2.

    Args:
        P, L, E, I: as simply_supported_central_load. c is not needed.
        n_points: number of evenly spaced points from 0 to L, odd, >= 3.

    Warns:
        UserWarning if max |v| / L > 0.1.
    """
    P = require_quantity(P, "[force]", "P", positive=True)
    L = require_quantity(L, "[length]", "L", positive=True)
    E = require_quantity(E, "[pressure]", "E", positive=True)
    I = require_quantity(I, "[length] ** 4", "I", positive=True)
    n_points = _require_n_points(n_points)

    x = _span_points(L, n_points)
    # Distance from the nearer support: folds the right half onto the left.
    x_near = np.minimum(x, L - x)
    deflection = (-P * x_near * (3 * L**2 - 4 * x_near**2) / (48 * E * I)).to("m")
    moment = (P * x_near / 2).to("N*m")

    # Maximum |v| is at mid-span, the centre point (n_points is odd).
    _check_small_deflection(deflection[n_points // 2], L)
    return BeamProfile(
        x=x, deflection=deflection, moment=moment, title="Simply supported, central load"
    )
