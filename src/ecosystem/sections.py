"""Geometric properties of solid and hollow circular cross-sections.

A = pi (do^2 - di^2) / 4; I = pi (do^4 - di^4) / 64; J = 2 I; r = sqrt(I / A).
A solid section is the case di = 0.

Assumptions:
1. Exact circles, concentric bore for a hollow section.
2. I is about any diameter (all diameters are principal axes of a circle).
3. J is the polar second moment about the centroid, J = I_x + I_y = 2 I.

All inputs are Pint quantities from ecosystem.units. Outputs are in m, m**2
and m**4.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import pint

from ecosystem.units import Q_, require_quantity


@dataclass(frozen=True)
class CircularSection:
    d_outer: pint.Quantity  # m
    d_inner: pint.Quantity  # m; 0 m for a solid section
    area: pint.Quantity  # m**2
    I: pint.Quantity  # m**4, second moment about a diameter
    J: pint.Quantity  # m**4, polar second moment
    r_gyration: pint.Quantity  # m, sqrt(I / A)


def _section(d_outer: pint.Quantity, d_inner: pint.Quantity) -> CircularSection:
    """Build the section from validated SI diameters (d_inner may be 0 m)."""
    area = (math.pi * (d_outer**2 - d_inner**2) / 4).to("m**2")
    second_moment = (math.pi * (d_outer**4 - d_inner**4) / 64).to("m**4")
    polar_moment = (2 * second_moment).to("m**4")
    r_gyration = ((second_moment / area) ** 0.5).to("m")
    return CircularSection(
        d_outer=d_outer.to("m"),
        d_inner=d_inner.to("m"),
        area=area,
        I=second_moment,
        J=polar_moment,
        r_gyration=r_gyration,
    )


def solid_circle(d: pint.Quantity) -> CircularSection:
    """Solid circular section.

    A = pi d^2 / 4; I = pi d^4 / 64; J = pi d^4 / 32; r = d / 4.

    Args:
        d: diameter, [length].

    Returns:
        CircularSection with d_inner = 0 m.

    Raises:
        TypeError: d is not a Pint quantity.
        ValueError: wrong dimension, non-finite or non-positive d.
    """
    d = require_quantity(d, "[length]", "d", positive=True)
    return _section(d, Q_(0.0, "m"))


def hollow_circle(d_outer: pint.Quantity, d_inner: pint.Quantity) -> CircularSection:
    """Hollow circular (tube) section.

    A = pi (do^2 - di^2) / 4; I = pi (do^4 - di^4) / 64; J = 2 I.

    Args:
        d_outer: outer diameter, [length].
        d_inner: inner (bore) diameter, [length]. Must be positive; use
            solid_circle for a solid section.

    Raises:
        TypeError: an input is not a Pint quantity.
        ValueError: wrong dimension, non-finite or non-positive input, or
            d_inner >= d_outer.
    """
    d_outer = require_quantity(d_outer, "[length]", "d_outer", positive=True)
    d_inner = require_quantity(d_inner, "[length]", "d_inner", positive=True)
    if d_inner >= d_outer:
        raise ValueError(
            f"d_inner = {d_inner.to('m'):~.4g} must be less than "
            f"d_outer = {d_outer.to('m'):~.4g}"
        )
    return _section(d_outer, d_inner)
