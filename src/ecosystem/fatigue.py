"""Fluctuating stress, mean-stress criteria, S-N life and Miner's rule (stress-life).

Source: Shigley's Mechanical Engineering Design, 11th ed., Sections 6-12 to 6-16.
Equations owner-verified against the 11th edition, 2026-12-18 (spec v1.3).

Assumptions:
1. Uniaxial or proportional (in-phase) loading. Non-proportional multiaxial
   fatigue is out of scope.
2. Combined loading uses Shigley's von Mises approach (Section 6-16,
   Eqs. 6-66, 6-67):
       sigma_a' = sqrt((Kf sigma_a)^2 + 3 (Kfs tau_a)^2), likewise for mean.
   Kf is applied to both alternating and mean (Shigley's conservative default).
   Do not apply kc = 0.59 in Se as well (torsion is already in von Mises); use
   kc = 1 unless axial stress dominates (then 0.85). Where axial and bending Kf
   differ, Shigley sums (Kf)_bending sigma_bending + (Kf)_axial sigma_axial before
   squaring: the caller does that sum and passes it as sigma_a with
   kf_sigma = 1. The von Mises mean is a positive magnitude, so a compressive
   mean loses its sign here (conservative). For first-cycle yield with combined
   loading use sigma'_max ~ sigma_a' + sigma_m' (Shigley's conservative
   shortcut), which is what Langer gives with these inputs.
3. Infinite-life criteria (Section 6-13), for sm >= 0:
   - Goodman (Eq. 6-41):   1/n = sa/Se + sm/Sut
   - Soderberg (Eq. 6-50): 1/n = sa/Se + sm/Sy
   - Gerber (Eq. 6-48):    n = 0.5 (Sut/sm)^2 (sa/Se) [-1 + sqrt(1 + (2 sm Se / (Sut sa))^2)]
   - ASME elliptic (Eq. 6-52): n = 1 / sqrt((sa/Se)^2 + (sm/Sy)^2)
   - Langer first-cycle yield (Eq. 6-43): n_y = Sy / (sa + |sm|)
   For sm < 0 (Eq. 6-42) every fatigue criterion gives n = Se/sa (mean stress
   ignored, conservative), with a warning. For sm == 0 Gerber divides by zero
   and Se/sa is returned directly; for sa == 0 Gerber's limit Sut/sm is used.
   Morrow and SWT infinite-life forms (Eqs. 6-46, 6-54) are out of scope.
4. S-N line (Eqs. 6-12 to 6-15, Fig. 6-21), valid 10^3 <= N <= 10^6:
       a = (f Sut)^2 / Se, b = -(1/3) log10(f Sut / Se), N = (sigma_rev / a)^(1/b)
   log is base 10. f is a required input; fatigue_strength_fraction gives the
   SI curve fit (Eq. 6-11). f Sut <= Se raises ValueError, because the line
   would slope the wrong way (owner decision 2026-12-18; spec silent).
5. Equivalent completely reversed stress for finite life (Section 6-14,
   Eqs. 6-59 to 6-62). Shigley's ranking for steels (best fit first): Walker,
   Morrow, SWT, Goodman. Goodman is "very inaccurate ... almost always in the
   very conservative sense". For sm < 0 Goodman and Morrow return sa (as
   Eq. 6-42) with a warning; SWT and Walker use their formulas as written,
   provided sigma_max = sm + sa > 0.
6. Palmgren-Miner linear damage (Eq. 6-69), D = sum(n_i / N_i), failure at
   D = 1. Load sequence effects are ignored, and so is damage to the endurance
   limit (stresses below Se count as zero even after overstress). Shigley
   Eq. 6-68: in tests failure occurs at sum = c with 0.7 < c < 2.2, so D is a
   scatter-band estimate, not a sharp limit. Manson's method is out of scope.

Sign convention: tension positive. sigma_a is a non-negative magnitude;
sigma_m is signed. Factors of safety are positive floats; inf means no failure
predicted by that criterion.

Silent-failure risks (project 5):
1. Marin table values (Part A).
2. Neuber constant units (Part B).
3. Torsion counted twice: kc = 0.59 in Se plus the sqrt(3) von Mises factor
   here double-penalises torsion. Pick one.
4. Kf on the mean stress. Shigley applies Kf to both components by default;
   some texts do not for ductile materials. This changes n by up to Kf.
5. S-N outside 10^3 to 10^6 cycles. Hand calcs often extrapolate silently. The
   code warns below 10^3; above 10^6 life is infinite only if sigma_rev <= Se.
6. Miner's rule ignores load order. High-then-low sequences fail earlier than
   D = 1 predicts.
7. Mixing Shigley editions (Parts A and B).

Out of scope: strain-life (low-cycle) fatigue, rainflow counting, crack growth
(LEFM), non-proportional multiaxial loading, welded-joint fatigue classes
(BS 7608, Eurocode 3), Morrow/SWT infinite-life safety factors, brittle
materials (Smith-Dolan), pure-shear shortcut (Ssu = 0.67 Sut).

Physical inputs are Pint quantities from ecosystem.units; f, gamma, Kf, damage
and cycle counts are plain floats. Stress outputs are Pint quantities in Pa.
"""
from __future__ import annotations

import math
import warnings
from collections.abc import Sequence
from dataclasses import dataclass

import pint

from ecosystem.units import Q_, require_quantity

# S-N line validity, Shigley 11th ed. Eqs. 6-12 to 6-15, owner-verified 2026-12-18.
_N_LOW = 1e3
_N_ENDURANCE = 1e6

# Fatigue strength fraction f = c0 + c1 S + c2 S^2, S = Sut in MPa,
# valid 500 to 1400 MPa. Shigley 11th ed. Eq. 6-11 (SI fit), owner-verified
# 2026-12-18. Range ends inclusive (owner decision 2026-12-18).
_F_COEFFS = (1.06, -4.1e-4, 1.5e-7)
_F_RANGE_MPA = (500.0, 1400.0)

# SAE fatigue strength coefficient sigma_f' = Sut + 345 MPa (steels, HB <= 500).
# Shigley 11th ed. Eq. 6-44, owner-verified 2026-12-18. "Very crude".
_SAE_OFFSET_PA = 345e6

# Walker exponent for steels gamma = -0.0002 Sut + 0.8818, Sut in MPa.
# Shigley 11th ed. Eq. 6-57, owner-verified 2026-12-18.
_WALKER_SLOPE_PER_MPA = -0.0002
_WALKER_INTERCEPT = 0.8818

CRITERIA = ("goodman", "soderberg", "gerber", "asme_elliptic")
METHODS = ("goodman", "morrow", "swt", "walker")


# --- validation helpers -------------------------------------------------------------


def _stress(value, name: str, *, positive: bool = False) -> float:
    return require_quantity(value, "[pressure]", name, positive=positive).magnitude


def _amplitude(value, name: str) -> float:
    s = _stress(value, name)
    if s < 0.0:
        raise ValueError(f"{name} is a magnitude and must be >= 0, got {s / 1e6:.3f} MPa")
    return s


def _number(value, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise TypeError(f"{name} must be a number, got {type(value).__name__}")
    value = float(value)
    if math.isnan(value):
        raise ValueError(f"{name} must not be nan")
    return value


def _finite(value, name: str) -> float:
    value = _number(value, name)
    if not math.isfinite(value):
        raise ValueError(f"{name} must be finite, got {value}")
    return value


def _option(value, options: tuple[str, ...], name: str) -> str:
    if not isinstance(value, str) or value not in options:
        raise ValueError(
            f"{name} must be one of {', '.join(repr(o) for o in options)}; got {value!r}"
        )
    return value


def _warn_compressive_mean(sm_pa: float, what: str) -> None:
    warnings.warn(
        f"Compressive mean check: sigma_m = {sm_pa / 1e6:.3f} MPa < 0; compressive mean "
        f"handling applied ({what}, Shigley 11th ed. Eq. 6-42)",
        UserWarning,
        stacklevel=3,
    )


# --- fluctuating stress --------------------------------------------------------------


@dataclass(frozen=True)
class FluctuatingStress:
    sigma_max: pint.Quantity
    sigma_min: pint.Quantity
    sigma_a: pint.Quantity  # (max - min) / 2, >= 0
    sigma_m: pint.Quantity  # (max + min) / 2, signed
    stress_ratio: float  # R = min / max; nan if max == 0


def from_max_min(sigma_max, sigma_min) -> FluctuatingStress:
    """Alternating and mean stress from the extremes of a cycle.

    sigma_a = (max - min)/2, sigma_m = (max + min)/2, R = min/max (nan if
    max == 0). Requires sigma_max >= sigma_min. Tension positive.
    """
    smax = _stress(sigma_max, "sigma_max")
    smin = _stress(sigma_min, "sigma_min")
    if smax < smin:
        raise ValueError(
            f"sigma_max ({smax / 1e6:.3f} MPa) must be >= sigma_min ({smin / 1e6:.3f} MPa)"
        )
    ratio = smin / smax if smax != 0.0 else math.nan
    return FluctuatingStress(
        sigma_max=Q_(smax, "Pa"),
        sigma_min=Q_(smin, "Pa"),
        sigma_a=Q_((smax - smin) / 2.0, "Pa"),
        sigma_m=Q_((smax + smin) / 2.0, "Pa"),
        stress_ratio=ratio,
    )


def von_mises_amplitudes(
    *, sigma_a, sigma_m, tau_a, tau_m, kf_sigma: float, kfs_tau: float
) -> tuple[pint.Quantity, pint.Quantity]:
    """Von Mises alternating and mean stresses (Shigley 11th ed. Eqs. 6-66, 6-67).

    sigma_a' = sqrt((Kf sigma_a)^2 + 3 (Kfs tau_a)^2)
    sigma_m' = sqrt((Kf sigma_m)^2 + 3 (Kfs tau_m)^2)

    Kf is applied to both alternating and mean (Shigley's conservative default).
    Use kc = 1 in Se with these (not 0.59). sigma_m' is a positive magnitude.

    Raises:
        ValueError: sigma_a or tau_a negative; Kf or Kfs < 1 or non-finite.
        TypeError: stresses not Pint quantities; Kf or Kfs not a number.
    """
    sa = _amplitude(sigma_a, "sigma_a")
    ta = _amplitude(tau_a, "tau_a")
    sm = _stress(sigma_m, "sigma_m")
    tm = _stress(tau_m, "tau_m")
    kf = _finite(kf_sigma, "kf_sigma")
    kfs = _finite(kfs_tau, "kfs_tau")
    for k, name in ((kf, "kf_sigma"), (kfs, "kfs_tau")):
        if k < 1.0:
            raise ValueError(f"{name} must be >= 1, got {k}")
    sa_vm = math.sqrt((kf * sa) ** 2 + 3.0 * (kfs * ta) ** 2)
    sm_vm = math.sqrt((kf * sm) ** 2 + 3.0 * (kfs * tm) ** 2)
    return Q_(sa_vm, "Pa"), Q_(sm_vm, "Pa")


# --- infinite-life safety factors -----------------------------------------------------


@dataclass(frozen=True)
class FatigueSafety:
    goodman: float
    soderberg: float
    gerber: float
    asme_elliptic: float
    langer: float  # first-cycle yield
    governing_fatigue: str  # name of the criterion the caller selected
    n_fatigue: float  # value for the selected criterion
    n_governing: float  # min(n_fatigue, langer)


def _inverse_sum(*terms: float) -> float:
    total = sum(terms)
    return math.inf if total == 0.0 else 1.0 / total


def _gerber(sa: float, sm: float, se: float, sut: float) -> float:
    """Gerber (Eq. 6-48), sm >= 0. sm == 0 gives Se/sa; sa == 0 gives Sut/sm."""
    if sm == 0.0:
        return _inverse_sum(sa / se)
    if sa == 0.0:
        return sut / sm  # limit of Eq. 6-48 as sa -> 0
    return 0.5 * (sut / sm) ** 2 * (sa / se) * (
        -1.0 + math.sqrt(1.0 + (2.0 * sm * se / (sut * sa)) ** 2)
    )


def safety_factors(sigma_a, sigma_m, *, se, sut, sy, criterion: str) -> FatigueSafety:
    """Infinite-life fatigue factors of safety and first-cycle yield.

    All four fatigue criteria and Langer are always computed so they can be
    compared; ``criterion`` selects which one is reported as n_fatigue.
    n_governing = min(n_fatigue, langer).

    Args:
        sigma_a: alternating stress, Pint pressure, >= 0.
        sigma_m: mean stress, Pint pressure, signed (tension positive).
        se: corrected endurance limit; sut: ultimate; sy: yield. Positive.
        criterion: "goodman", "soderberg", "gerber" or "asme_elliptic".

    Warns (UserWarning): sigma_m < 0 (Eq. 6-42 applied); Langer governs.

    Raises:
        ValueError: negative sigma_a; non-positive strengths; sy > sut;
            se >= sut; unknown criterion.
    """
    _option(criterion, CRITERIA, "criterion")
    sa = _amplitude(sigma_a, "sigma_a")
    sm = _stress(sigma_m, "sigma_m")
    se_pa = _stress(se, "se", positive=True)
    sut_pa = _stress(sut, "sut", positive=True)
    sy_pa = _stress(sy, "sy", positive=True)
    if sy_pa > sut_pa:
        raise ValueError(f"sy ({sy_pa / 1e6:.1f} MPa) must be <= sut ({sut_pa / 1e6:.1f} MPa)")
    if se_pa >= sut_pa:
        raise ValueError(f"se ({se_pa / 1e6:.1f} MPa) must be < sut ({sut_pa / 1e6:.1f} MPa)")

    langer = _inverse_sum(sa / sy_pa, abs(sm) / sy_pa)  # Eq. 6-43
    if sm < 0.0:
        _warn_compressive_mean(sm, "every fatigue criterion n = Se / sigma_a")
        n = _inverse_sum(sa / se_pa)  # Eq. 6-42
        values = dict.fromkeys(CRITERIA, n)
    else:
        values = {
            "goodman": _inverse_sum(sa / se_pa, sm / sut_pa),  # Eq. 6-41
            "soderberg": _inverse_sum(sa / se_pa, sm / sy_pa),  # Eq. 6-50
            "gerber": _gerber(sa, sm, se_pa, sut_pa),  # Eq. 6-48
            "asme_elliptic": (  # Eq. 6-52
                math.inf
                if sa == 0.0 and sm == 0.0
                else 1.0 / math.sqrt((sa / se_pa) ** 2 + (sm / sy_pa) ** 2)
            ),
        }
    n_fatigue = values[criterion]
    if langer < n_fatigue:
        warnings.warn(
            f"Governing check: first-cycle yield governs; Langer n_y = {langer:.4f} < "
            f"{criterion} n_f = {n_fatigue:.4f} (sigma_a = {sa / 1e6:.3f} MPa, "
            f"sigma_m = {sm / 1e6:.3f} MPa, Sy = {sy_pa / 1e6:.1f} MPa)",
            UserWarning,
            stacklevel=2,
        )
    return FatigueSafety(
        goodman=values["goodman"],
        soderberg=values["soderberg"],
        gerber=values["gerber"],
        asme_elliptic=values["asme_elliptic"],
        langer=langer,
        governing_fatigue=criterion,
        n_fatigue=n_fatigue,
        n_governing=min(n_fatigue, langer),
    )


# --- S-N line ------------------------------------------------------------------------


def fatigue_strength_fraction(sut) -> float:
    """Fatigue strength fraction f at 10^3 cycles (Shigley 11th ed. Eq. 6-11, SI fit).

    f = 1.06 - 4.1e-4 S + 1.5e-7 S^2, S = Sut in MPa, valid 500 to 1400 MPa
    (ends inclusive). Outside the range the fit value is returned with a
    warning; below 500 MPa Shigley's practice is f = 0.9.
    """
    s = _stress(sut, "sut", positive=True) / 1e6
    c0, c1, c2 = _F_COEFFS
    f = c0 + c1 * s + c2 * s**2
    lo, hi = _F_RANGE_MPA
    if not lo <= s <= hi:
        warnings.warn(
            f"Fatigue strength fraction range check: Sut = {s:.1f} MPa is outside "
            f"{lo:.0f} to {hi:.0f} MPa; f = {f:.4f} is extrapolated (below 500 MPa "
            f"Shigley uses f = 0.9)",
            UserWarning,
            stacklevel=2,
        )
    return f


@dataclass(frozen=True)
class SNCurve:
    a: pint.Quantity  # Pa
    b: float
    se: pint.Quantity
    sut: pint.Quantity
    f: float


def sn_curve(*, sut, se, f: float) -> SNCurve:
    """S-N line Sf = a N^b through (10^3, f Sut) and (10^6, Se).

    a = (f Sut)^2 / Se, b = -(1/3) log10(f Sut / Se) (Shigley 11th ed.
    Eqs. 6-13, 6-14).

    Raises:
        ValueError: non-positive strengths; se >= sut; f outside (0, 1);
            f Sut <= Se (line would not slope down).
        TypeError: f not a number.
    """
    sut_pa = _stress(sut, "sut", positive=True)
    se_pa = _stress(se, "se", positive=True)
    f = _finite(f, "f")
    if not 0.0 < f < 1.0:
        raise ValueError(f"f must be in (0, 1), got {f}")
    if se_pa >= sut_pa:
        raise ValueError(f"se ({se_pa / 1e6:.1f} MPa) must be < sut ({sut_pa / 1e6:.1f} MPa)")
    if f * sut_pa <= se_pa:
        raise ValueError(
            f"f Sut = {f * sut_pa / 1e6:.1f} MPa must exceed Se = {se_pa / 1e6:.1f} MPa; "
            f"otherwise the S-N line does not slope down"
        )
    a = (f * sut_pa) ** 2 / se_pa
    b = -math.log10(f * sut_pa / se_pa) / 3.0
    return SNCurve(a=Q_(a, "Pa"), b=b, se=Q_(se_pa, "Pa"), sut=Q_(sut_pa, "Pa"), f=f)


def _warn_low_cycle(n: float) -> None:
    warnings.warn(
        f"Low-cycle check: N = {n:.4g} < {_N_LOW:.0e}; low-cycle regime; S-N line not "
        f"valid, use strain-life",
        UserWarning,
        stacklevel=3,
    )


def fatigue_strength(curve: SNCurve, n_cycles: float) -> pint.Quantity:
    """Fatigue strength Sf at N cycles (Shigley 11th ed. Eq. 6-12).

    Sf = a N^b for 10^3 <= N <= 10^6; Se for N > 10^6; below 10^3 returns
    a N^b with a low-cycle warning.

    Raises:
        ValueError: n_cycles <= 0 or non-finite.
        TypeError: n_cycles not a number (bool rejected).
    """
    n = _finite(n_cycles, "n_cycles")
    if n <= 0.0:
        raise ValueError(f"n_cycles must be > 0, got {n}")
    if n > _N_ENDURANCE:
        return Q_(curve.se.to("Pa").magnitude, "Pa")
    if n < _N_LOW:
        _warn_low_cycle(n)
    return Q_(curve.a.to("Pa").magnitude * n**curve.b, "Pa")


def cycles_to_failure(curve: SNCurve, sigma_rev) -> float:
    """Cycles to failure N = (sigma_rev / a)^(1/b) (Shigley 11th ed. Eq. 6-15).

    Returns float("inf") if sigma_rev <= Se. Warns if N < 10^3.

    Raises:
        ValueError: sigma_rev negative (it is a magnitude).
    """
    s = _amplitude(sigma_rev, "sigma_rev")
    if s <= curve.se.to("Pa").magnitude:
        return math.inf
    n = (s / curve.a.to("Pa").magnitude) ** (1.0 / curve.b)
    if n < _N_LOW:
        _warn_low_cycle(n)
    return n


# --- equivalent reversed stress -------------------------------------------------------


def sae_fatigue_strength_coefficient(sut) -> pint.Quantity:
    """SAE approximation sigma_f' = Sut + 345 MPa (Shigley 11th ed. Eq. 6-44).

    Steels with HB <= 500. Shigley calls it "very crude".
    """
    return Q_(_stress(sut, "sut", positive=True) + _SAE_OFFSET_PA, "Pa")


def walker_gamma_steel(sut) -> float:
    """Walker exponent for steels gamma = -0.0002 Sut + 0.8818, Sut in MPa
    (Shigley 11th ed. Eq. 6-57). Warns if the result is outside (0, 1]."""
    s = _stress(sut, "sut", positive=True) / 1e6
    gamma = _WALKER_SLOPE_PER_MPA * s + _WALKER_INTERCEPT
    if not 0.0 < gamma <= 1.0:
        warnings.warn(
            f"Walker gamma check: gamma = {gamma:.4f} at Sut = {s:.1f} MPa is outside (0, 1]",
            UserWarning,
            stacklevel=2,
        )
    return gamma


# Which optional argument each method needs.
_METHOD_ARGUMENT = {"goodman": "sut", "morrow": "sigma_f", "swt": None, "walker": "gamma"}


def equivalent_reversed_stress(
    sigma_a, sigma_m, *, method: str, sut=None, sigma_f=None, gamma: float | None = None
) -> pint.Quantity:
    """Equivalent completely reversed stress sigma_ar (Shigley 11th ed. Eqs. 6-59 to 6-62).

    - "goodman" (6-59): sa / (1 - sm/Sut); needs sut.
    - "morrow"  (6-60): sa / (1 - sm/sigma_f); needs sigma_f
      (see sae_fatigue_strength_coefficient).
    - "swt"     (6-61): sqrt((sm + sa) sa); needs nothing.
    - "walker"  (6-62): (sm + sa)^(1 - gamma) sa^gamma; needs gamma in (0, 1]
      (see walker_gamma_steel).
    A missing required argument, or an argument the method does not use,
    raises ValueError (nothing is silently ignored).

    For sm < 0, Goodman and Morrow return sa (as Eq. 6-42) with a warning; SWT
    and Walker use their formulas as written but need sigma_max = sm + sa > 0.

    Raises:
        ValueError: as above; unknown method; negative sigma_a; sm >= sut
            (Goodman); sm >= sigma_f (Morrow); sigma_max <= 0 (SWT, Walker).
    """
    _option(method, METHODS, "method")
    given = {"sut": sut is not None, "sigma_f": sigma_f is not None, "gamma": gamma is not None}
    needed = _METHOD_ARGUMENT[method]
    for arg, present in given.items():
        if arg == needed and not present:
            raise ValueError(f"method {method!r} requires {arg}")
        if arg != needed and present:
            raise ValueError(f"method {method!r} does not use {arg}; remove it")

    sa = _amplitude(sigma_a, "sigma_a")
    sm = _stress(sigma_m, "sigma_m")

    if method in ("goodman", "morrow"):
        name = "sut" if method == "goodman" else "sigma_f"
        limit = _stress(sut if method == "goodman" else sigma_f, name, positive=True)
        if sm >= limit:
            raise ValueError(
                f"sigma_m ({sm / 1e6:.3f} MPa) must be < {name} ({limit / 1e6:.1f} MPa) "
                f"for method {method!r}"
            )
        if sm < 0.0:
            _warn_compressive_mean(sm, f"{method} sigma_ar = sigma_a")
            return Q_(sa, "Pa")
        return Q_(sa / (1.0 - sm / limit), "Pa")

    sigma_max = sm + sa
    if method == "walker":
        g = _finite(gamma, "gamma")
        if not 0.0 < g <= 1.0:
            raise ValueError(f"gamma must be in (0, 1], got {g}")
    if sigma_max <= 0.0:
        raise ValueError(
            f"sigma_max = sigma_m + sigma_a = {sigma_max / 1e6:.3f} MPa must be > 0 for "
            f"method {method!r}"
        )
    if method == "swt":
        return Q_(math.sqrt(sigma_max * sa), "Pa")
    return Q_(sigma_max ** (1.0 - g) * sa**g, "Pa")


# --- Miner ----------------------------------------------------------------------------


def miner_damage(blocks: Sequence[tuple[float, float]]) -> float:
    """Palmgren-Miner linear damage D = sum(n_i / N_i) (Shigley 11th ed. Eq. 6-69).

    blocks: (applied cycles n_i, life N_i) pairs. n_i finite and >= 0; N_i > 0
    and may be inf (contributes 0). Warns if D >= 1 (predicted failure).

    Load order is ignored, and so is damage to the endurance limit. Shigley
    Eq. 6-68: failure is observed at sum = c with 0.7 < c < 2.2, so D is a
    scatter-band estimate, not a sharp limit.

    Raises:
        ValueError: empty blocks; an entry that is not a pair; negative or
            non-finite n_i; N_i <= 0 or nan.
        TypeError: a count that is not a number (bool rejected).
    """
    if len(blocks) == 0:
        raise ValueError("blocks must contain at least one (n_i, N_i) pair")
    damage = 0.0
    for i, block in enumerate(blocks):
        if len(block) != 2:
            raise ValueError(f"blocks[{i}] must be a pair (n_i, N_i), got {block!r}")
        n_i = _finite(block[0], f"blocks[{i}] applied cycles n_i")
        life = _number(block[1], f"blocks[{i}] life N_i")
        if n_i < 0.0:
            raise ValueError(f"blocks[{i}] applied cycles n_i must be >= 0, got {n_i}")
        if life <= 0.0:
            raise ValueError(f"blocks[{i}] life N_i must be > 0, got {life}")
        damage += n_i / life
    if damage >= 1.0:
        warnings.warn(
            f"Miner check: D = {damage:.4f} >= 1, predicted failure (scatter band "
            f"0.7 < D < 2.2, Shigley Eq. 6-68)",
            UserWarning,
            stacklevel=2,
        )
    return damage
