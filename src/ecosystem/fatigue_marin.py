"""Endurance limit and Marin correction factors for high-cycle fatigue of steels.

Se' = 0.5 Sut (Sut <= 1400 MPa), else 700 MPa
Se  = ka kb kc kd ke kf Se'                         (Marin equation)

Source: Shigley's Mechanical Engineering Design, 11th ed. All constants were
checked by the owner against the 11th edition on 2026-12-18 (spec v1.3). The
9th-edition surface-factor constants differ; do not mix editions.

Assumptions:
1. Steels only. Shigley's endurance-limit relation and Marin curve fits are
   for steels; aluminium and other non-ferrous alloys have no true endurance
   limit.
2. Rotating-beam specimen endurance limit (Shigley 11th ed.):
   Se' = 0.5 Sut for Sut <= 1400 MPa, else Se' = 700 MPa (with a warning).
3. Marin equation: Se = ka kb kc kd ke kf Se'.
4. Fully reversed, constant-amplitude, high-cycle loading (about 10^6 cycles
   and above for "infinite" life).
5. Size factor kb is for round rotating sections. Non-rotating or non-round
   sections need an equivalent diameter (Shigley Eq. 6-23, Table 6-3). That
   is out of scope: the caller computes it and passes it as ``d``.
6. kd (temperature) and kf (miscellaneous) are supplied by the caller. The
   kd polynomial (Eq. 6-27) is out of scope.
7. Torsion: kc = 0.59 is one of two ways to handle torsion. Shigley uses it
   only for pure torsion; for combined loading use the von Mises combination
   in fatigue.py (Part C) with kc = 1. Use one, never both (see silent-failure
   risk 3).
8. Below d = 7.62 mm the size-effect data are scattered and Shigley
   recommends kb = 1 (11th ed. p. 312). The code returns 1 and warns.

Silent-failure risks (project 5):
1. Marin table values were checked against Shigley 11th ed. A wrong exponent
   gives a plausible Se 10 to 20% off, so keep the source comments.
2. Neuber constant units (Part B): the SI fit takes Sut in MPa and returns
   sqrt(mm).
3. Torsion counted twice: kc = 0.59 here plus the sqrt(3) von Mises factor in
   Part C double-penalises torsion. Pick one.
4. Kf on the mean stress (Part C).
5. S-N outside 10^3 to 10^6 cycles (Part C).
6. Miner's rule ignores load order (Part C).
7. Mixing Shigley editions. The 9th and 11th edition surface-factor constants
   differ (machined 4.51/-0.265 vs 3.04/-0.217): Se at 600 MPa changes by 8%.

Sign convention: Sut, Se', Se and d are positive magnitudes.

Out of scope: non-steels, the kd polynomial, equivalent diameters for
non-round sections, surface treatments (shot peening, nitriding), corrosion
fatigue.

Physical inputs are Pint quantities from ecosystem.units; Marin factors and
reliability are plain floats. Stress outputs are Pint quantities in pascals.
"""
from __future__ import annotations

import math
import warnings
from dataclasses import dataclass

import pint

from ecosystem.units import Q_, require_quantity

# Rotating-beam endurance limit, Shigley 11th ed., owner-verified 2026-12-18.
_SE_PRIME_RATIO = 0.5
_SUT_CAP_PA = 1400e6
_SE_PRIME_CAP_PA = 700e6

# Surface factor ka = a Sut^b, Sut in MPa, a in MPa.
# Shigley 11th ed. Table 6-2 (Eq. 6-18), owner-verified 2026-12-18.
# "machined" also covers cold-drawn. The 9th ed. values differ (machined was
# 4.51 / -0.265); do not mix editions.
SURFACE_FACTOR_CONSTANTS: dict[str, tuple[float, float]] = {
    "ground": (1.38, -0.067),
    "machined": (3.04, -0.217),
    "hot_rolled": (38.6, -0.650),
    "as_forged": (54.9, -0.758),
}

# Size factor kb, Shigley 11th ed. Eq. 6-19 and p. 312, d in mm, owner-verified
# 2026-12-18.
#   7.62 <= d <= 51 mm:  kb = (d / 7.62)^-0.107  (exact form, as in Example 6-4;
#                        the rounded 1.24 d^-0.107 gives 0.9978 at 7.62 mm)
#   51 < d <= 254 mm:    kb = 1.51 d^-0.157
#   0 < d < 7.62 mm:     kb = 1, data scattered (p. 312); the code warns.
_KB_D_REF_MM = 7.62
_KB_SMALL_EXPONENT = -0.107
_KB_SEAM_MM = 51.0
_KB_LARGE_COEFF = 1.51
_KB_LARGE_EXPONENT = -0.157
_KB_D_MAX_MM = 254.0

# Load factor kc, Shigley 11th ed. Eq. 6-25, owner-verified 2026-12-18.
# Shigley: 0.59 for pure torsion only; combined loading uses von Mises, kc = 1.
LOAD_FACTOR: dict[str, float] = {
    "bending": 1.0,
    "torsion": 0.59,
    "axial": 0.85,
}

# Reliability factor ke by reliability in percent, Shigley 11th ed. Table 6-4
# (8% standard deviation of the endurance limit), owner-verified 2026-12-18.
# No interpolation.
RELIABILITY_FACTOR: dict[float, float] = {
    50: 1.000,
    90: 0.897,
    95: 0.868,
    99: 0.814,
    99.9: 0.753,
    99.99: 0.702,
}

# Caller-supplied kd and kf must lie in (0, 1.2]. Spec decision D5-2.
_K_MAX = 1.2


@dataclass(frozen=True)
class EnduranceLimit:
    """Corrected endurance limit and the Marin factors that produced it."""

    se_prime: pint.Quantity  # Pa, rotating-beam specimen
    se: pint.Quantity  # Pa, corrected
    ka: float
    kb: float
    kc: float
    kd: float
    ke: float
    kf: float


def _require_sut(sut) -> float:
    """Validate Sut and return it in Pa."""
    return require_quantity(sut, "[pressure]", "sut", positive=True).magnitude


def _require_option(value, options, name: str) -> str:
    if not isinstance(value, str) or value not in options:
        raise ValueError(
            f"{name} must be one of {', '.join(repr(o) for o in options)}; got {value!r}"
        )
    return value


def _require_factor(value, name: str) -> float:
    """Validate a caller-supplied Marin factor: a finite float in (0, 1.2]."""
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise TypeError(f"{name} must be a float, got {type(value).__name__}")
    value = float(value)
    if not math.isfinite(value):
        raise ValueError(f"{name} must be finite, got {value}")
    if not 0.0 < value <= _K_MAX:
        raise ValueError(f"{name} must be in (0, {_K_MAX}], got {value}")
    return value


def specimen_endurance_limit(sut) -> pint.Quantity:
    """Rotating-beam specimen endurance limit Se' (Shigley 11th ed.), in Pa.

    Se' = 0.5 Sut for Sut <= 1400 MPa, else 700 MPa (with a UserWarning).

    Raises:
        TypeError: sut is not a Pint quantity.
        ValueError: sut is not a pressure, or sut <= 0.
    """
    sut_pa = _require_sut(sut)
    if sut_pa > _SUT_CAP_PA:
        warnings.warn(
            f"Se' cap: Sut = {sut_pa / 1e6:.1f} MPa > {_SUT_CAP_PA / 1e6:.0f} MPa, "
            f"Se' capped at {_SE_PRIME_CAP_PA / 1e6:.0f} MPa",
            UserWarning,
            stacklevel=2,
        )
        return Q_(_SE_PRIME_CAP_PA, "Pa")
    return Q_(_SE_PRIME_RATIO * sut_pa, "Pa")


def surface_factor(sut, finish: str) -> float:
    """Surface factor ka = a Sut^b, Sut in MPa (Shigley 11th ed. Table 6-2).

    finish: "ground", "machined" (also cold-drawn), "hot_rolled" or "as_forged".
    If ka > 1 (only for very low Sut, outside the fit's range) the value is
    returned as computed with a UserWarning.
    """
    sut_mpa = _require_sut(sut) / 1e6
    _require_option(finish, SURFACE_FACTOR_CONSTANTS, "finish")
    a, b = SURFACE_FACTOR_CONSTANTS[finish]
    ka = a * sut_mpa**b
    if ka > 1.0:
        warnings.warn(
            f"Surface factor check: ka = {ka:.4f} > 1 for finish {finish!r} at "
            f"Sut = {sut_mpa:.1f} MPa; Sut is below the range of the curve fit",
            UserWarning,
            stacklevel=2,
        )
    return ka


def size_factor(d, loading: str) -> float:
    """Size factor kb (Shigley 11th ed. Eq. 6-19).

    Bending and torsion, d in mm:
        kb = 1.0 with a UserWarning     for 0 < d < 7.62 mm (Shigley p. 312)
        kb = (d / 7.62)^-0.107          for 7.62 <= d <= 51 mm
        kb = 1.51 d^-0.157              for 51 < d <= 254 mm
    kb drops by 0.18% across 51 mm (0.81594 to 0.81449); that seam is in the
    source curve fits, not a bug.
    Axial: kb = 1.0 for any d; d may be None.

    d is the diameter of a round rotating section. For non-rotating or
    non-round sections pass an equivalent diameter d_equivalent (Shigley
    Eq. 6-23, Table 6-3); this function does not compute it.

    Raises:
        ValueError: unknown loading; d is None for bending or torsion;
            d > 254 mm for bending or torsion; d not a positive length.
        TypeError: d is not a Pint quantity (and not None for axial).
    """
    _require_option(loading, LOAD_FACTOR, "loading")
    if loading == "axial":
        if d is not None:
            require_quantity(d, "[length]", "d", positive=True)
        return 1.0
    if d is None:
        raise ValueError(f"d is required for {loading} loading (None allowed only for axial)")
    require_quantity(d, "[length]", "d", positive=True)
    # Convert the caller's quantity directly, not the SI value from
    # require_quantity: m -> mm round-off turns 51 mm into 51.00000000000001
    # and picks the wrong branch at the seam.
    d_mm = d.to("mm").magnitude
    if d_mm > _KB_D_MAX_MM:
        raise ValueError(
            f"d = {d_mm:.3f} mm is above the size-factor range limit "
            f"{_KB_D_MAX_MM} mm (Shigley 11th ed. Eq. 6-19)"
        )
    if d_mm < _KB_D_REF_MM:
        warnings.warn(
            f"Size factor check: d = {d_mm:.3f} mm < {_KB_D_REF_MM} mm, kb set to 1, "
            f"data scattered below {_KB_D_REF_MM} mm (Shigley 11th ed. p. 312)",
            UserWarning,
            stacklevel=2,
        )
        return 1.0
    if d_mm <= _KB_SEAM_MM:
        return (d_mm / _KB_D_REF_MM) ** _KB_SMALL_EXPONENT
    return _KB_LARGE_COEFF * d_mm**_KB_LARGE_EXPONENT


def load_factor(loading: str) -> float:
    """Load factor kc (Shigley 11th ed. Eq. 6-25): bending 1.0, axial 0.85, torsion 0.59.

    Torsion warns: kc = 0.59 is for pure torsion only. For combined loading
    Shigley uses the von Mises combination in Part C (fatigue.py) with kc = 1.
    Do not combine them.
    """
    _require_option(loading, LOAD_FACTOR, "loading")
    if loading == "torsion":
        warnings.warn(
            "Torsion load factor: using kc = 0.59, which Shigley applies to pure "
            "torsion only. For combined loading use the von Mises combination "
            "(fatigue.py) with kc = 1 instead. Do not combine both.",
            UserWarning,
            stacklevel=2,
        )
    return LOAD_FACTOR[loading]


def reliability_factor(reliability_percent: float) -> float:
    """Reliability factor ke (Shigley 11th ed. Table 6-4). Only tabulated values accepted.

    Raises:
        TypeError: not a number (bool rejected).
        ValueError: non-finite, or not one of the tabulated reliabilities.
    """
    if isinstance(reliability_percent, bool) or not isinstance(
        reliability_percent, (int, float)
    ):
        raise TypeError(
            f"reliability_percent must be a number, got {type(reliability_percent).__name__}"
        )
    if not math.isfinite(reliability_percent) or reliability_percent not in RELIABILITY_FACTOR:
        raise ValueError(
            f"reliability_percent must be one of "
            f"{', '.join(str(k) for k in RELIABILITY_FACTOR)} (no interpolation); "
            f"got {reliability_percent}"
        )
    return RELIABILITY_FACTOR[reliability_percent]


def endurance_limit(
    sut,
    *,
    finish: str,
    d,
    loading: str,
    kd: float,
    kf: float,
    reliability_percent: float,
) -> EnduranceLimit:
    """Corrected endurance limit Se = ka kb kc kd ke kf Se' (Marin equation).

    Args:
        sut: ultimate tensile strength, Pint pressure, > 0.
        finish: "ground", "machined", "hot_rolled" or "as_forged".
        d: diameter (or caller-computed d_equivalent for non-rotating or
            non-round sections), Pint length. May be None only for axial.
        loading: "bending", "torsion" or "axial".
        kd: temperature factor, float in (0, 1.2]. No default.
        kf: miscellaneous-effects factor, float in (0, 1.2]. No default.
        reliability_percent: one of the Table 6-4 keys (50 to 99.99).

    Warnings (UserWarning, result still returned): Sut > 1400 MPa (Se'
    capped); ka > 1; torsion loading (kc = 0.59 versus von Mises).
    """
    se_prime = specimen_endurance_limit(sut)
    ka = surface_factor(sut, finish)
    kb = size_factor(d, loading)
    kc = load_factor(loading)
    kd = _require_factor(kd, "kd")
    kf = _require_factor(kf, "kf")
    ke = reliability_factor(reliability_percent)
    se = Q_(ka * kb * kc * kd * ke * kf * se_prime.magnitude, "Pa")
    return EnduranceLimit(se_prime=se_prime, se=se, ka=ka, kb=kb, kc=kc, kd=kd, ke=ke, kf=kf)
