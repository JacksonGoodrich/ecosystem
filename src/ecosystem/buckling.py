"""Elastic (Euler) buckling of an axially loaded column.

P_cr = pi^2 E I / (K L)^2; sigma_cr = P_cr / A; slenderness = K L / r with
r = sqrt(I / A).

Assumptions:
1. Linear elastic, isotropic, homogeneous material.
2. Perfectly straight, prismatic column, load applied exactly along the
   centroidal axis. Real columns have imperfections and fail below P_cr.
3. Buckling about the axis of the "I" supplied. The caller must pass the
   minimum I for an unsymmetric section; the function cannot check this.
4. End restraint is represented by the effective length factor K, an input.
5. Euler applies only to elastic buckling, so only slender columns.
   Inelastic buckling (Johnson parabola, Perry-Robertson, Euro code 3 curves)
   is out of scope; the function warns instead.

Sign convention: critical_load and critical_stress are positive magnitudes of
compressive capacity. This departs from the project's "compression negative"
convention on purpose, because they are capacities, not load effects.

Out of scope: Johnson parabola, Euro code 3 or AISC column curves,
imperfections, eccentric load, lateral-torsional buckling, plate or shell
buckling, choosing the minimum I automatically.

Physical inputs are Pint quantities from ecosystem.units; K is a plain number.
Outputs are in N and Pa.
"""
from __future__ import annotations

import math
import warnings
from dataclasses import dataclass

import pint

from ecosystem.units import require_quantity

# Theoretical effective length factors for ideal end conditions (Euler's
# solutions for a perfectly straight elastic column). Design guidance
# recommends larger values for fixed ends because real connections are never
# fully rigid (design values accepted by the owner from AISC 360 Commentary,
# 2026-12-18; see RECOMMENDED_K_AISC below).
THEORETICAL_K = {
    "pinned-pinned": 1.0,
    "fixed-free": 2.0,
    "fixed-pinned": 0.7,  # exact value 0.699
    "fixed-fixed": 0.5,
}

# Recommended design values, AISC 360 Commentary Table C-A-7.1
# ("Approximate Values of Effective Length Factor, K"), cases (a) to (f).
# Larger than theoretical because real end restraints are never ideal.
# Accepted by the owner, 2026-12-18 (checked against the NCEES FE Handbook
# reproduction; 360-16 versus 360-22 not compared separately).
RECOMMENDED_K_AISC = {
    "fixed-fixed": 0.65,  # (a), no sway
    "fixed-pinned": 0.80,  # (b), no sway
    "fixed-fixed-sway": 1.2,  # (c), rotation fixed both ends, sway free
    "pinned-pinned": 1.0,  # (d)
    "fixed-free": 2.1,  # (e), flagpole
    "pinned-fixed-rotation-sway": 2.0,  # (f), pinned one end, rotation fixed and sway free at the other
}
# Neither THEORETICAL_K nor RECOMMENDED_K_AISC is used inside euler_buckling;
# the user picks a value and passes it as K.

# Lower bound for the K warning: 0.5 is the theoretical fixed-fixed value,
# the stiffest ideal end condition, so a smaller K has no physical basis.
MIN_THEORETICAL_K = THEORETICAL_K["fixed-fixed"]


@dataclass(frozen=True)
class EulerBucklingResult:
    critical_load: pint.Quantity  # N, compressive capacity, positive magnitude
    critical_stress: pint.Quantity  # Pa, P_cr / A, compressive, positive magnitude
    slenderness: float  # K L / r, plain float
    transition_slenderness: float  # pi sqrt(2 E / sigma_y), plain float


def _require_k(K: object) -> float:
    """Validate the dimensionless effective length factor."""
    # bool is a subclass of int, so reject it explicitly.
    if isinstance(K, bool) or not isinstance(K, (int, float)):
        raise TypeError(f"K must be a plain int or float, got {type(K).__name__}")
    K = float(K)
    if not math.isfinite(K):
        raise ValueError(f"K must be finite, got {K}")
    if K <= 0:
        raise ValueError(f"K must be positive, got {K}")
    return K


def euler_buckling(
    E: pint.Quantity,
    I: pint.Quantity,
    A: pint.Quantity,
    L: pint.Quantity,
    K: float,
    sigma_y: pint.Quantity,
) -> EulerBucklingResult:
    """Euler critical load and stress of a column, with validity warnings.

    P_cr = pi^2 E I / (K L)^2; r = sqrt(I / A)

    Args:
        E: Young's modulus, [pressure].
        I: second moment of area about the buckling axis (the minimum I),
            [length]**4.
        A: cross-sectional area, [length]**2.
        L: column length between end restraints, [length].
        K: effective length factor, plain int or float (see THEORETICAL_K).
        sigma_y: yield stress, [pressure]. Used only for the validity checks.

    Returns:
        EulerBucklingResult. critical_load (N) and critical_stress (Pa) are
        positive magnitudes of compressive capacity.

    Raises:
        TypeError: a physical input is not a Pint quantity, or K is not a
            plain int or float (bool and Pint quantities are rejected).
        ValueError: wrong dimension, non-finite or non-positive input.

    Warns:
        UserWarning (any combination can fire):
        - K < 0.5, below the theoretical fixed-fixed value.
        - K L / r < pi sqrt(2 E / sigma_y): not slender enough for Euler,
          which overpredicts capacity.
        - sigma_cr > sigma_y: the column would yield before it buckles
          elastically.
    """
    E = require_quantity(E, "[pressure]", "E", positive=True)
    I = require_quantity(I, "[length] ** 4", "I", positive=True)
    A = require_quantity(A, "[length] ** 2", "A", positive=True)
    L = require_quantity(L, "[length]", "L", positive=True)
    K = _require_k(K)
    sigma_y = require_quantity(sigma_y, "[pressure]", "sigma_y", positive=True)

    if K < MIN_THEORETICAL_K:
        warnings.warn(
            f"K = {K:.3g} is below the theoretical fixed-fixed value "
            f"{MIN_THEORETICAL_K:g}; check the end conditions",
            UserWarning,
            stacklevel=2,
        )

    effective_length = K * L
    r_gyration = (I / A) ** 0.5
    critical_load = (math.pi**2 * E * I / effective_length**2).to("N")
    critical_stress = (critical_load / A).to("Pa")
    slenderness = float((effective_length / r_gyration).to("").magnitude)

    # Transition slenderness: the Johnson parabola meets the Euler curve at
    # (KL/r) = pi sqrt(2 E / sigma_y), where sigma_cr = sigma_y / 2. Below it
    # the column buckles inelastically and Euler overpredicts capacity.
    transition_slenderness = float(
        math.pi * math.sqrt((2 * E / sigma_y).to("").magnitude)
    )

    if slenderness < transition_slenderness:
        warnings.warn(
            f"KL/r = {slenderness:.3g} is below the transition slenderness "
            f"{transition_slenderness:.4g}; column is not slender enough for "
            "Euler, which overpredicts capacity",
            UserWarning,
            stacklevel=2,
        )

    # Elastic buckling needs sigma_cr <= sigma_y; above it the material yields
    # first.
    if critical_stress > sigma_y:
        warnings.warn(
            f"sigma_cr = {critical_stress.to('MPa').magnitude:.4g} MPa exceeds "
            f"sigma_y = {sigma_y.to('MPa').magnitude:.4g} MPa; column would "
            "yield before it buckles elastically",
            UserWarning,
            stacklevel=2,
        )

    return EulerBucklingResult(
        critical_load=critical_load,
        critical_stress=critical_stress,
        slenderness=slenderness,
        transition_slenderness=transition_slenderness,
    )
