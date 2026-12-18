"""Notch sensitivity (Neuber) and fatigue stress-concentration factor for steels.

q  = 1 / (1 + sqrt(a) / sqrt(r))                    (Shigley 11th ed. Eq. 6-34)
Kf = 1 + q (Kt - 1);  Kfs = 1 + q_s (Kts - 1)

Assumptions:
1. Kt is read by the user from a chart (Peterson, Shigley Table A-15). The
   code does not look up Kt.
2. Kf = 1 + q (Kt - 1); Kfs = 1 + q_s (Kts - 1). fatigue_kf serves both.
3. Neuber notch sensitivity: q = 1 / (1 + sqrt(a) / sqrt(r)), so
   Kf = 1 + (Kt - 1) / (1 + sqrt(a)/sqrt(r)) (11th ed. Eq. 6-34).
4. Neuber constant for steels, SI form (11th ed. Eqs. 6-35 and 6-36), Sut in
   MPa, sqrt(a) in sqrt(mm):
   - bending or axial (Eq. 6-35):
     sqrt(a) = 1.24 - 2.25e-3 S + 1.60e-6 S^2 - 4.11e-10 S^3, 340 <= Sut <= 1700 MPa
   - torsion (Eq. 6-36):
     sqrt(a) = 0.958 - 1.83e-3 S + 1.43e-6 S^2 - 4.11e-10 S^3, 340 <= Sut <= 1500 MPa
   Units are stripped in one private function only (_neuber_fit_mm05). The SI
   and kpsi fits differ by about 0.2% (bending) and 1% (torsion) at 600 MPa;
   that is the fit, not a bug.
5. Outside the fit range the fit value is returned with a warning. Just above
   the range the cubic crosses zero (Sut = 1749.5 MPa bending/axial,
   1617.5 MPa torsion). Where sqrt(a) <= 0 the code raises ValueError, because
   q would be >= 1 or undefined (owner decision 2026-12-18; the spec is silent).
6. For r < 0.25 mm Neuber's q is uncertain; the code warns and suggests q = 1.

Silent-failure risks (project 5):
1. Marin table values (Part A).
2. Neuber constant units. The SI fit takes Sut in MPa and returns sqrt(mm).
   Feeding it kpsi, or using sqrt(a) with r in inches, gives a q that still
   looks reasonable. Here sqrt(a) is a Pint quantity in mm**0.5 and r stays a
   Pint quantity, so sqrt(a)/sqrt(r) is reduced by Pint, never by hand.
   Tests B1 and B7 catch a wrong conversion.
3. Torsion counted twice (Parts A and C).
4. Kf on the mean stress (Part C).
5. S-N outside 10^3 to 10^6 cycles (Part C).
6. Miner's rule ignores load order (Part C).
7. Mixing Shigley editions: the 9th ed. kpsi Neuber fit is a different curve.

Out of scope: Kt lookup, Heywood/Peterson alternatives, size effects on q,
aluminium q curves.

Physical inputs are Pint quantities from ecosystem.units; Kt, q and Kf are
plain floats.
"""
from __future__ import annotations

import math
import warnings

import pint

from ecosystem.units import Q_, require_quantity

# Neuber constant sqrt(a) = c0 + c1 S + c2 S^2 + c3 S^3, S = Sut in MPa,
# sqrt(a) in mm**0.5, with (Sut_min_MPa, Sut_max_MPa) fit range.
# Shigley 11th ed. Eq. 6-35 (bending, axial) and Eq. 6-36 (torsion),
# owner-verified 2026-12-18.
_NEUBER_BENDING = ((1.24, -2.25e-3, 1.60e-6, -4.11e-10), (340.0, 1700.0))
_NEUBER_TORSION = ((0.958, -1.83e-3, 1.43e-6, -4.11e-10), (340.0, 1500.0))
NEUBER_FIT: dict[str, tuple[tuple[float, float, float, float], tuple[float, float]]] = {
    "bending": _NEUBER_BENDING,
    "axial": _NEUBER_BENDING,
    "torsion": _NEUBER_TORSION,
}

# Below this root radius Neuber's q is uncertain (spec v1.3, Part B).
_SHARP_NOTCH_MM = 0.25


def _require_loading(loading) -> str:
    if not isinstance(loading, str) or loading not in NEUBER_FIT:
        raise ValueError(
            f"loading must be one of {', '.join(repr(k) for k in NEUBER_FIT)}; "
            f"got {loading!r}"
        )
    return loading


def _require_float(value, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise TypeError(f"{name} must be a float, got {type(value).__name__}")
    value = float(value)
    if not math.isfinite(value):
        raise ValueError(f"{name} must be finite, got {value}")
    return value


def _neuber_fit_mm05(sut_mpa: float, loading: str) -> float:
    """The only place units are stripped: Sut in MPa in, sqrt(a) in mm**0.5 out.

    The Shigley SI fit is an empirical polynomial in Sut/MPa giving
    sqrt(a)/mm**0.5. The caller converts Sut to MPa before calling and attaches
    mm**0.5 to the result.
    """
    (c0, c1, c2, c3), _ = NEUBER_FIT[loading]
    s = sut_mpa
    return c0 + c1 * s + c2 * s**2 + c3 * s**3


def neuber_sqrt_a(sut, loading: str) -> pint.Quantity:
    """Neuber constant sqrt(a) for steels (Shigley 11th ed. Eqs. 6-35, 6-36).

    Args:
        sut: ultimate tensile strength, Pint pressure, > 0.
        loading: "bending", "axial" (same fit as bending) or "torsion".

    Returns:
        sqrt(a) as a Pint quantity in mm**0.5.

    Warns (UserWarning): Sut outside the fit range (340 to 1700 MPa
    bending/axial, 340 to 1500 MPa torsion).

    Raises:
        TypeError: sut is not a Pint quantity.
        ValueError: sut not a positive pressure; unknown loading; the fit
            gives sqrt(a) <= 0 (Sut >= 1749.5 MPa bending/axial,
            >= 1617.5 MPa torsion).
    """
    _require_loading(loading)
    sut_mpa = require_quantity(sut, "[pressure]", "sut", positive=True).to("MPa").magnitude
    sqrt_a_mm05 = _neuber_fit_mm05(sut_mpa, loading)
    lo, hi = NEUBER_FIT[loading][1]
    if sqrt_a_mm05 <= 0.0:
        raise ValueError(
            f"Neuber fit gives sqrt(a) = {sqrt_a_mm05:.5f} mm^0.5 <= 0 at "
            f"Sut = {sut_mpa:.1f} MPa ({loading}); the fit (valid {lo:.0f} to "
            f"{hi:.0f} MPa) has no meaning here. Use q = 1 (conservative)."
        )
    if not lo <= sut_mpa <= hi:
        warnings.warn(
            f"Neuber fit range check: Sut = {sut_mpa:.1f} MPa is outside the "
            f"{loading} fit range {lo:.0f} to {hi:.0f} MPa; "
            f"sqrt(a) = {sqrt_a_mm05:.5f} mm^0.5 is extrapolated",
            UserWarning,
            stacklevel=2,
        )
    return Q_(sqrt_a_mm05, "mm**0.5")


def notch_sensitivity(r, sut, loading: str) -> float:
    """Notch sensitivity q from Neuber (Shigley 11th ed. Eq. 6-34).

    q = 1 / (1 + sqrt(a) / sqrt(r)), r the notch root radius.

    Args:
        r: notch root radius, Pint length, > 0. Any length unit.
        sut: ultimate tensile strength, Pint pressure, > 0.
        loading: "bending", "axial" or "torsion" (torsion gives q_s).

    Warns (UserWarning): Sut outside the fit range; r < 0.25 mm.

    Raises:
        TypeError: r or sut not a Pint quantity.
        ValueError: r <= 0, sut <= 0, wrong dimension, unknown loading, or
            sqrt(a) <= 0 (see neuber_sqrt_a).
    """
    _require_loading(loading)
    require_quantity(r, "[length]", "r", positive=True)
    sqrt_a = neuber_sqrt_a(sut, loading)
    # Convert the caller's quantity, not the SI copy, to avoid m -> mm round-off
    # at the 0.25 mm threshold.
    r_mm = r.to("mm").magnitude
    # Pint reduces mm**0.5 / length**0.5 to a dimensionless ratio.
    ratio = (sqrt_a / r**0.5).to("dimensionless").magnitude
    q = 1.0 / (1.0 + ratio)
    if r_mm < _SHARP_NOTCH_MM:
        warnings.warn(
            f"Sharp notch check: r = {r_mm:.3f} mm < {_SHARP_NOTCH_MM} mm; very sharp "
            f"notch; q from Neuber ({q:.4f}) is uncertain, consider q = 1",
            UserWarning,
            stacklevel=2,
        )
    return q


def fatigue_kf(kt: float, q: float) -> float:
    """Fatigue stress-concentration factor Kf = 1 + q (Kt - 1).

    Also gives Kfs = 1 + q_s (Kts - 1) when passed Kts and q_s.

    Raises:
        TypeError: kt or q not a number (bool rejected).
        ValueError: non-finite; kt < 1; q outside [0, 1].
    """
    kt = _require_float(kt, "kt")
    q = _require_float(q, "q")
    if kt < 1.0:
        raise ValueError(f"kt must be >= 1, got {kt}")
    if not 0.0 <= q <= 1.0:
        raise ValueError(f"q must be in [0, 1], got {q}")
    return 1.0 + q * (kt - 1.0)
