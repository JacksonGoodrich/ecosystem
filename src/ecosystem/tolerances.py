"""1D tolerance stack-up: worst case and RSS, with a gap check.

Spec: docs/specs/project-04-tolerance-stackup.md, Part A.

Sign convention: pick a direction around the dimension loop. Each contributor
has direction +1 if its dimension points along the loop and -1 if against.
The stack result is sum(direction_i * x_i). Positive is a gap (clearance) in
the loop direction, negative is interference. The code never flips signs.

Deviations are signed, ISO style: 25.00 +0.10/-0.05 has upper_deviation
+0.10 mm and lower_deviation -0.05 mm. Per contributor:
    min_size  = nominal + lower_deviation
    max_size  = nominal + upper_deviation
    mean_size = nominal + (upper_deviation + lower_deviation) / 2
    half_band = (upper_deviation - lower_deviation) / 2
Statistical model: "normal" has sigma = half_band / k_sigma (default 3, so the
band is +/-3 sigma, Cp = 1); "uniform" spans min_size to max_size with
sigma = half_band / sqrt(3).

Assumptions:
1. One-dimensional, linear stack: every contributor adds with sensitivity +1
   or -1. No 2D/3D geometry, angles, GD&T or general sensitivity coefficients.
2. Contributors are statistically independent (no correlation between parts).
3. Asymmetric tolerances are converted to a shifted mean plus a symmetric half
   band before RSS. Worst case uses the true limits, so it is unaffected.
4. Classical RSS: half_band_stack = sqrt(sum(half_band_i^2)). This equals the
   +/-3 sigma band of the stack only if every contributor is normal with
   k_sigma = 3. Otherwise it is still reported but a warning is raised.
5. The RSS fraction out of spec assumes the stack is normally distributed,
   with mean sum(direction_i * mean_size_i) and sigma = sqrt(sum(sigma_i^2)).
   This is exact when every contributor is normal, and an approximation
   (central limit theorem) otherwise.
6. Processes are centred on the mid-tolerance. Mean shift from a biased
   process is out of scope.

Silent-failure risks:
1. Sampling error (Monte Carlo, Part B). A Monte Carlo number always looks
   precise. Read se_mean, se_std and fraction_out_ci with it.
2. +/-3 sigma of a non-normal stack. For case 18 (uniform parts), 3 sigma =
   0.324 mm, wider than the worst case (0.30 mm). The true 0.135/99.865
   percentiles are about +/-0.263 mm. Quote percentiles, not "3 sigma", for
   non-normal stacks.
3. RSS with unequal k_sigma or uniform parts. The classical RSS half band no
   longer equals 3 sigma. The code warns.
4. Direction errors. A wrong direction gives a plausible but wrong answer.
   Check the nominal stack by hand before trusting the bands.
5. Units. A tolerance meant in mm but typed in um gives a band 1000 times too
   small. Pint keeps it consistent but cannot read your drawing. Check that
   the worst-case nominal matches the drawing.
6. Reproducibility (Part B). Same seed and same NumPy version only.
7. Independence. Parts from the same batch or fixture can be correlated; RSS
   then underestimates the spread.

Out of scope: modified RSS (Bender 1.5 factor), mean shift and Cpk, correlated
contributors, 2D/3D stacks, GD&T, non-unit sensitivities.

Lengths are Pint quantities from ecosystem.units. Length outputs are in
metres; fractions and contributions are plain floats.
"""
from __future__ import annotations

import math
import warnings
from collections.abc import Sequence
from dataclasses import dataclass

import pint

from ecosystem.units import Q_, require_quantity

_DISTRIBUTIONS = ("normal", "uniform")

# Default k_sigma = 3: the tolerance band is +/-3 sigma (process capability
# Cp = 1). Spec, "Statistical model per contributor".
DEFAULT_K_SIGMA = 3.0

# The k_sigma for which the classical RSS half band equals the +/-3 sigma band
# of the stack. Spec, Part A assumption 4.
_RSS_K_SIGMA = 3.0


def _length(value, name: str) -> pint.Quantity:
    return require_quantity(value, "[length]", name)


def _mm(metres: float) -> str:
    return f"{metres * 1e3:.3f} mm"


@dataclass(frozen=True)
class Contributor:
    """One dimension in the loop. Lengths are stored in metres after validation."""

    name: str
    nominal: pint.Quantity  # [length], > 0
    upper_deviation: pint.Quantity  # [length], signed
    lower_deviation: pint.Quantity  # [length], signed, <= upper_deviation
    direction: int  # +1 or -1
    distribution: str = "normal"  # "normal" or "uniform"
    k_sigma: float = DEFAULT_K_SIGMA  # used only when distribution == "normal"

    def __post_init__(self) -> None:
        if not isinstance(self.name, str):
            raise TypeError(f"name must be a str, got {type(self.name).__name__}")
        label = f"contributor {self.name!r}"
        nominal = _length(self.nominal, f"{label} nominal")
        upper = _length(self.upper_deviation, f"{label} upper_deviation")
        lower = _length(self.lower_deviation, f"{label} lower_deviation")
        if nominal.magnitude <= 0:
            raise ValueError(f"{label}: nominal must be > 0, got {self.nominal}")
        if upper.magnitude < lower.magnitude:
            raise ValueError(
                f"{label}: upper_deviation {self.upper_deviation} is below "
                f"lower_deviation {self.lower_deviation}"
            )
        # Owner's decision (Project 4 run 1): a part cannot have a zero or
        # negative size. Catches a sign typo in a deviation.
        if nominal.magnitude + lower.magnitude <= 0:
            raise ValueError(
                f"{label}: min_size = nominal + lower_deviation = "
                f"{_mm(nominal.magnitude + lower.magnitude)} must be > 0"
            )

        direction = self.direction
        if isinstance(direction, bool) or not isinstance(direction, int) or direction not in (1, -1):
            raise ValueError(f"{label}: direction must be the int +1 or -1, got {direction!r}")

        if not isinstance(self.distribution, str) or self.distribution not in _DISTRIBUTIONS:
            raise ValueError(
                f"{label}: distribution must be 'normal' or 'uniform', got {self.distribution!r}"
            )

        k = self.k_sigma
        if isinstance(k, bool) or not isinstance(k, (int, float)):
            raise TypeError(f"{label}: k_sigma must be a float, got {type(k).__name__}")
        if not math.isfinite(k) or k <= 0:
            raise ValueError(f"{label}: k_sigma must be finite and > 0, got {k}")

        object.__setattr__(self, "nominal", nominal)
        object.__setattr__(self, "upper_deviation", upper)
        object.__setattr__(self, "lower_deviation", lower)
        object.__setattr__(self, "k_sigma", float(k))

    @classmethod
    def symmetric(
        cls,
        name: str,
        nominal: pint.Quantity,
        tolerance: pint.Quantity,
        direction: int,
        distribution: str = "normal",
        k_sigma: float = DEFAULT_K_SIGMA,
    ) -> "Contributor":
        """nominal +/- tolerance. tolerance must be >= 0."""
        tol = _length(tolerance, f"contributor {name!r} tolerance")
        if tol.magnitude < 0:
            raise ValueError(f"contributor {name!r}: tolerance must be >= 0, got {tolerance}")
        return cls(name, nominal, tol, -tol, direction, distribution, k_sigma)

    # Float helpers in metres, used by the stack functions.
    @property
    def _min_m(self) -> float:
        return self.nominal.magnitude + self.lower_deviation.magnitude

    @property
    def _max_m(self) -> float:
        return self.nominal.magnitude + self.upper_deviation.magnitude

    @property
    def _mean_m(self) -> float:
        return self.nominal.magnitude + (
            self.upper_deviation.magnitude + self.lower_deviation.magnitude
        ) / 2

    @property
    def _half_band_m(self) -> float:
        return (self.upper_deviation.magnitude - self.lower_deviation.magnitude) / 2

    @property
    def _sigma_m(self) -> float:
        if self.distribution == "uniform":
            # Standard deviation of a uniform distribution of half-width a is a / sqrt(3).
            return self._half_band_m / math.sqrt(3)
        return self._half_band_m / self.k_sigma

    @property
    def min_size(self) -> pint.Quantity:
        return Q_(self._min_m, "m")

    @property
    def max_size(self) -> pint.Quantity:
        return Q_(self._max_m, "m")

    @property
    def mean_size(self) -> pint.Quantity:
        return Q_(self._mean_m, "m")

    @property
    def half_band(self) -> pint.Quantity:
        return Q_(self._half_band_m, "m")

    @property
    def sigma(self) -> pint.Quantity:
        return Q_(self._sigma_m, "m")


@dataclass(frozen=True)
class WorstCaseResult:
    nominal: pint.Quantity  # sum(direction_i * nominal_i), m
    mean: pint.Quantity  # sum(direction_i * mean_size_i), m
    minimum: pint.Quantity  # smallest possible stack, m
    maximum: pint.Quantity  # largest possible stack, m
    half_band: pint.Quantity  # sum(half_band_i) = (maximum - minimum) / 2, m
    contributions: dict[str, float]  # half_band_i / sum(half_band_i)
    passes: bool | None  # None if no limits given


@dataclass(frozen=True)
class RSSResult:
    nominal: pint.Quantity  # m
    mean: pint.Quantity  # m
    half_band: pint.Quantity  # sqrt(sum(half_band_i^2)), m
    minimum: pint.Quantity  # mean - half_band, m
    maximum: pint.Quantity  # mean + half_band, m
    sigma: pint.Quantity  # sqrt(sum(sigma_i^2)), m
    contributions: dict[str, float]  # half_band_i^2 / sum(half_band_j^2)
    fraction_low: float | None  # P(stack < lower_limit); None if no lower limit
    fraction_high: float | None  # P(stack > upper_limit); None if no upper limit
    fraction_out: float | None  # sum of those that exist; None if no limits


def normal_cdf(z: float) -> float:
    """Standard normal CDF, 0.5 * erfc(-z / sqrt(2)).

    Uses math.erfc rather than 1 - erf(...) to keep accuracy in the tails.
    """
    return 0.5 * math.erfc(-z / math.sqrt(2))


def _check_contributors(contributors: Sequence[Contributor]) -> list[Contributor]:
    parts = list(contributors)
    if not parts:
        raise ValueError("contributors must not be empty")
    for item in parts:
        if not isinstance(item, Contributor):
            raise TypeError(
                f"every contributor must be a Contributor, got {type(item).__name__}"
            )
    seen: set[str] = set()
    for c in parts:
        if c.name in seen:
            raise ValueError(f"duplicate contributor name {c.name!r}")
        seen.add(c.name)
    return parts


def _check_limits(lower_limit, upper_limit) -> tuple[float | None, float | None]:
    """Return the limits in metres (None where not given)."""
    lo = None if lower_limit is None else _length(lower_limit, "lower_limit").magnitude
    hi = None if upper_limit is None else _length(upper_limit, "upper_limit").magnitude
    if lo is not None and hi is not None and lo >= hi:
        raise ValueError(
            f"lower_limit {lower_limit} must be below upper_limit {upper_limit}"
        )
    return lo, hi


def _contributions(parts: list[Contributor], weights: list[float]) -> dict[str, float]:
    total = sum(weights)
    if total == 0:
        return {c.name: 0.0 for c in parts}
    return {c.name: float(w / total) for c, w in zip(parts, weights)}


def _nominal_m(parts: list[Contributor]) -> float:
    return sum(c.direction * c.nominal.magnitude for c in parts)


def _mean_m(parts: list[Contributor]) -> float:
    return sum(c.direction * c._mean_m for c in parts)


def worst_case(
    contributors: Sequence[Contributor],
    *,
    lower_limit: pint.Quantity | None = None,
    upper_limit: pint.Quantity | None = None,
) -> WorstCaseResult:
    """Worst-case (arithmetic) stack.

    minimum = sum of min_size for direction +1 and -max_size for direction -1;
    maximum is the reverse. passes is True only if minimum >= lower_limit (when
    given) and maximum <= upper_limit (when given); None if neither is given.

    Raises:
        TypeError: a limit is not a Pint quantity, or an item is not a Contributor.
        ValueError: empty list, duplicate names, wrong dimension, non-finite,
            or lower_limit >= upper_limit.
    """
    parts = _check_contributors(contributors)
    lo, hi = _check_limits(lower_limit, upper_limit)

    minimum = sum(c._min_m if c.direction == 1 else -c._max_m for c in parts)
    maximum = sum(c._max_m if c.direction == 1 else -c._min_m for c in parts)
    half_bands = [c._half_band_m for c in parts]

    if lo is None and hi is None:
        passes = None
    else:
        passes = (lo is None or minimum >= lo) and (hi is None or maximum <= hi)

    return WorstCaseResult(
        nominal=Q_(_nominal_m(parts), "m"),
        mean=Q_(_mean_m(parts), "m"),
        minimum=Q_(minimum, "m"),
        maximum=Q_(maximum, "m"),
        half_band=Q_(sum(half_bands), "m"),
        contributions=_contributions(parts, half_bands),
        passes=passes,
    )


def _tail_fraction(distance_m: float, sigma_m: float) -> float:
    """P(normal stack is beyond a limit), where distance_m = (limit side) - mean,
    positive when the mean is outside the limit. With sigma = 0 the stack is the
    mean exactly: 1.0 if outside, 0.0 if inside or on the limit."""
    if sigma_m == 0:
        return 1.0 if distance_m > 0 else 0.0
    return normal_cdf(distance_m / sigma_m)


def rss(
    contributors: Sequence[Contributor],
    *,
    lower_limit: pint.Quantity | None = None,
    upper_limit: pint.Quantity | None = None,
) -> RSSResult:
    """Root-sum-square (statistical) stack.

    half_band = sqrt(sum(half_band_i^2)); range = mean -/+ half_band.
    sigma = sqrt(sum(sigma_i^2)).
    fraction_low = Phi((lower_limit - mean) / sigma);
    fraction_high = Phi((mean - upper_limit) / sigma), assuming a normal stack.

    Warns (UserWarning) if any contributor is not normal with k_sigma = 3,
    because the RSS half band is then not the +/-3 sigma band.

    Raises:
        TypeError, ValueError: as worst_case.
    """
    parts = _check_contributors(contributors)
    lo, hi = _check_limits(lower_limit, upper_limit)

    mean = _mean_m(parts)
    sq_half_bands = [c._half_band_m ** 2 for c in parts]
    half_band = math.sqrt(sum(sq_half_bands))
    sigma = math.sqrt(sum(c._sigma_m ** 2 for c in parts))

    reasons = []
    for c in parts:
        if c.distribution != "normal":
            reasons.append(f"contributor {c.name!r} is {c.distribution}")
        elif c.k_sigma != _RSS_K_SIGMA:
            reasons.append(f"contributor {c.name!r} has k_sigma = {c.k_sigma}")
    if reasons:
        warnings.warn(
            f"RSS half band {_mm(half_band)} is not the +/-3 sigma band because "
            f"{', '.join(reasons)}; 3 sigma = {_mm(3 * sigma)}. Check with Monte Carlo.",
            UserWarning,
            stacklevel=2,
        )

    fraction_low = None if lo is None else _tail_fraction(lo - mean, sigma)
    fraction_high = None if hi is None else _tail_fraction(mean - hi, sigma)
    present = [f for f in (fraction_low, fraction_high) if f is not None]
    fraction_out = sum(present) if present else None

    return RSSResult(
        nominal=Q_(_nominal_m(parts), "m"),
        mean=Q_(mean, "m"),
        half_band=Q_(half_band, "m"),
        minimum=Q_(mean - half_band, "m"),
        maximum=Q_(mean + half_band, "m"),
        sigma=Q_(sigma, "m"),
        contributions=_contributions(parts, sq_half_bands),
        fraction_low=fraction_low,
        fraction_high=fraction_high,
        fraction_out=fraction_out,
    )
