"""Shared Pint registry and function-boundary validation helpers.

Assumptions:
- One registry for the whole project. Quantities from different registries
  cannot be combined, so every module imports ``ureg`` and ``Q_`` from here.
- SI internally. Convert to mm, MPa, GPa or degrees only for display.
- ``require_quantity`` returns SI base units (m, kg, s, so Pa as kg/(m s^2)).
  The magnitude is therefore in SI, which is what calculation code should use.
"""
from __future__ import annotations

import math
from typing import Any

import pint

ureg = pint.UnitRegistry()
Q_ = ureg.Quantity


def require_quantity(
    value: Any,
    dimension: str,
    name: str,
    *,
    positive: bool = False,
) -> pint.Quantity:
    """Validate a physical input and return it in SI base units.

    Args:
        value: the candidate input. Must be a Pint quantity from this registry.
        dimension: Pint dimension string, e.g. "[length]", "[pressure]", "[force]".
        name: argument name, used in error messages.
        positive: if True, reject zero and negative values.

    Raises:
        TypeError: value is not a Pint quantity from this registry (bare float,
            or a quantity from a different registry).
        ValueError: wrong dimension, non-finite magnitude, or not positive
            when ``positive`` is set.
    """
    if not isinstance(value, ureg.Quantity):
        raise TypeError(
            f"{name} must be a Pint quantity from ecosystem.units, "
            f"got {type(value).__name__}"
        )
    if not value.check(dimension):
        raise ValueError(f"{name} must have dimension {dimension}, got {value.units}")
    si = value.to_base_units()
    if not math.isfinite(si.magnitude):
        raise ValueError(f"{name} must be finite, got {value}")
    if positive and si.magnitude <= 0:
        raise ValueError(f"{name} must be positive, got {value}")
    return si
