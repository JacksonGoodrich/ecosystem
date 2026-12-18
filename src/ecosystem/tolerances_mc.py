"""Monte Carlo 1D tolerance stack-up, with its sampling error reported.

Spec: docs/specs/project-04-tolerance-stackup.md, Part B.

Assumptions:
1. Same stack model, sign convention and contributor statistics as
   ecosystem.tolerances (Part A): stack = sum(direction_i * x_i); "normal"
   draws have mean mean_size and sigma half_band / k_sigma; "uniform" draws
   span min_size to max_size.
2. Independent sampling. One numpy.random.Generator from
   numpy.random.default_rng(seed). One vector of n_samples is drawn per
   contributor, in input order, and accumulated as
   stack += direction_i * draw_i. The global NumPy random state is never used.
3. Reproducibility holds for the same seed and the same sequence of calls,
   on the same NumPy build, environment and machine (NumPy random
   "Compatibility policy" page and NEP 19, checked 2026-12-18). Generator
   streams may change on X.Y feature releases. So tests compare two runs in
   the same session, never hard-coded sample values. Record the NumPy version
   and platform with any reported Monte Carlo result.
4. Sampling error is reported, not hidden:
   - standard error of the mean: se_mean = std / sqrt(n);
   - standard error of the standard deviation: se_std = std / sqrt(2 (n - 1)).
     This is exact only for normal data. For other shapes it is an
     approximation, because the true value depends on the kurtosis (for a
     uniform stack it overstates the error somewhat; for heavy tails it
     understates it);
   - fraction out of spec: Wilson score 95% interval, z = 1.959964.
5. Sample standard deviation uses ddof = 1.

Silent-failure risks:
1. Sampling error. A Monte Carlo number always looks precise. Always read
   se_mean, se_std and fraction_out_ci with it. A fraction from fewer than 10
   out-of-spec samples is unreliable even if it prints to 6 digits.
2. +/-3 sigma of a non-normal stack. For case 18 (uniform parts), 3 sigma =
   0.324 mm, wider than the worst case (0.30 mm). The true 0.135/99.865
   percentiles are about +/-0.263 mm. Quote p_low and p_high, not "3 sigma",
   for non-normal stacks.
3. RSS with unequal k_sigma or uniform parts: the classical RSS half band no
   longer equals 3 sigma (ecosystem.tolerances.rss warns).
4. Direction errors. A wrong direction gives a plausible but wrong answer.
   Check the nominal stack by hand before trusting the bands.
5. Units. A tolerance meant in mm but typed in um gives a band 1000 times too
   small. Pint cannot read your drawing.
6. Reproducibility. Same seed and same NumPy version only.
7. Independence. Parts from the same batch or fixture can be correlated; this
   Monte Carlo then underestimates the spread.

Out of scope: variance reduction (Latin hypercube, importance sampling),
correlated sampling, truncated normals, sensitivity analysis by regression.

Lengths are Pint quantities from ecosystem.units. Length outputs are in
metres; counts are int, fractions are float, samples a float array in metres.
"""
from __future__ import annotations

import math
import warnings
from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
import pint

from ecosystem.tolerances import Contributor, _check_contributors, _check_limits
from ecosystem.units import Q_

# Two-sided 95% standard normal quantile, Phi^-1(0.975) = 1.959964 (any
# standard normal table). Spec, Part B assumption 4.
Z_95 = 1.959964

# Percentiles equivalent to -/+3 sigma of a normal distribution:
# Phi(-3) = 0.0013499, so 0.135% and 99.865%. Spec, Part B interface.
P_LOW_PERCENT = 0.135
P_HIGH_PERCENT = 99.865

# Memory guard: 10 million float64 samples is 80 MB per array. Owner's
# judgement, see spec.
MAX_SAMPLES = 10_000_000

# Below 10,000 samples each 0.135% tail holds fewer than 14 samples
# (10,000 x 0.00135 = 13.5). Owner's judgement, see spec.
MIN_SAMPLES_FOR_PERCENTILES = 10_000

# Fewer than 10 out-of-spec samples gives a very wide relative interval on
# fraction_out. Owner's judgement, see spec.
MIN_OUT_OF_SPEC_EVENTS = 10


@dataclass(frozen=True)
class MonteCarloResult:
    n_samples: int
    seed: int
    mean: pint.Quantity  # m
    std: pint.Quantity  # m, ddof = 1
    se_mean: pint.Quantity  # m, std / sqrt(n)
    se_std: pint.Quantity  # m, std / sqrt(2 (n - 1)); exact for normal data only
    sample_min: pint.Quantity  # m
    sample_max: pint.Quantity  # m
    p_low: pint.Quantity  # m, 0.135th percentile (normal -3 sigma equivalent)
    p_high: pint.Quantity  # m, 99.865th percentile (normal +3 sigma equivalent)
    count_low: int | None  # samples < lower_limit; None if no lower limit
    count_high: int | None  # samples > upper_limit; None if no upper limit
    fraction_low: float | None
    fraction_high: float | None
    fraction_out: float | None  # sum of those that exist; None if no limits
    fraction_out_ci: tuple[float, float] | None  # Wilson 95% on fraction_out
    samples: np.ndarray | None  # stack values in metres, read-only; only if keep_samples


def _check_count(value, name: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise TypeError(f"{name} must be an int, got {type(value).__name__}")
    return value


def wilson_interval(count: int, n: int, z: float = Z_95) -> tuple[float, float]:
    """Wilson score interval for a binomial proportion count / n.

    p = count / n; d = 1 + z^2 / n; centre = (p + z^2 / (2 n)) / d;
    half = (z / d) sqrt(p (1 - p) / n + z^2 / (4 n^2)).
    Returns (max(0, centre - half), min(1, centre + half)).

    Raises:
        TypeError: count or n is not an int (bool rejected).
        ValueError: n < 1, or count outside 0 to n, or z not finite and > 0.
    """
    count = _check_count(count, "count")
    n = _check_count(n, "n")
    if n < 1:
        raise ValueError(f"n must be >= 1, got {n}")
    if not 0 <= count <= n:
        raise ValueError(f"count must be between 0 and n = {n}, got {count}")
    if not math.isfinite(z) or z <= 0:
        raise ValueError(f"z must be finite and > 0, got {z}")
    p = count / n
    d = 1 + z**2 / n
    centre = (p + z**2 / (2 * n)) / d
    half = (z / d) * math.sqrt(p * (1 - p) / n + z**2 / (4 * n**2))
    return max(0.0, centre - half), min(1.0, centre + half)


def monte_carlo(
    contributors: Sequence[Contributor],
    *,
    n_samples: int,
    seed: int,
    lower_limit: pint.Quantity | None = None,
    upper_limit: pint.Quantity | None = None,
    keep_samples: bool = False,
) -> MonteCarloResult:
    """Monte Carlo stack-up. Out of spec means stack < lower_limit or
    stack > upper_limit (strict).

    Args:
        contributors: Contributor objects from ecosystem.tolerances.
        n_samples: number of stack samples, 2 to 10,000,000. Required.
        seed: seed for numpy.random.default_rng, >= 0. Required.
        lower_limit, upper_limit: optional [length] limits on the stack.
        keep_samples: if True, return the stack samples (metres).

    Warns (UserWarning):
        n_samples < 10,000 (the percentiles rest on few samples), or limits
        given and fewer than 10 samples out of spec.

    Raises:
        TypeError: n_samples or seed not an int (bool, float, None rejected),
            keep_samples not a bool, a limit not a Pint quantity, an item not
            a Contributor.
        ValueError: n_samples out of range, seed < 0, empty list, duplicate
            names, limit dimension or order wrong.
    """
    n = _check_count(n_samples, "n_samples")
    seed = _check_count(seed, "seed")
    if n < 2:
        raise ValueError(f"n_samples must be >= 2, got {n}")
    if n > MAX_SAMPLES:
        raise ValueError(f"n_samples must be <= {MAX_SAMPLES:,} (memory guard), got {n:,}")
    if seed < 0:
        raise ValueError(f"seed must be >= 0, got {seed}")
    if not isinstance(keep_samples, bool):
        raise TypeError(f"keep_samples must be a bool, got {type(keep_samples).__name__}")
    parts = _check_contributors(contributors)
    lo, hi = _check_limits(lower_limit, upper_limit)

    if n < MIN_SAMPLES_FOR_PERCENTILES:
        warnings.warn(
            f"n_samples = {n} is below 10,000; the 0.135/99.865 percentiles rest "
            f"on fewer than 14 samples each.",
            UserWarning,
            stacklevel=2,
        )

    rng = np.random.default_rng(seed)
    stack = np.zeros(n)
    for c in parts:
        if c.distribution == "uniform":
            draw = rng.uniform(c.min_size.magnitude, c.max_size.magnitude, n)
        else:
            draw = rng.normal(c.mean_size.magnitude, c.sigma.magnitude, n)
        stack += c.direction * draw

    mean = float(stack.mean())
    std = float(stack.std(ddof=1))
    p_low, p_high = (float(v) for v in np.percentile(stack, [P_LOW_PERCENT, P_HIGH_PERCENT]))

    count_low = None if lo is None else int(np.count_nonzero(stack < lo))
    count_high = None if hi is None else int(np.count_nonzero(stack > hi))
    fraction_low = None if count_low is None else count_low / n
    fraction_high = None if count_high is None else count_high / n
    counts = [k for k in (count_low, count_high) if k is not None]
    if counts:
        count_out = sum(counts)
        fraction_out = count_out / n
        fraction_out_ci = wilson_interval(count_out, n)
        if count_out < MIN_OUT_OF_SPEC_EVENTS:
            warnings.warn(
                f"only {count_out} of {n} samples fell out of spec; "
                f"fraction_out = {fraction_out:.2g} has a 95% interval of "
                f"[{fraction_out_ci[0]:.2g}, {fraction_out_ci[1]:.2g}]. "
                f"Increase n_samples.",
                UserWarning,
                stacklevel=2,
            )
    else:
        fraction_out = None
        fraction_out_ci = None

    samples = None
    if keep_samples:
        stack.flags.writeable = False
        samples = stack

    return MonteCarloResult(
        n_samples=n,
        seed=seed,
        mean=Q_(mean, "m"),
        std=Q_(std, "m"),
        se_mean=Q_(std / math.sqrt(n), "m"),
        se_std=Q_(std / math.sqrt(2 * (n - 1)), "m"),
        sample_min=Q_(float(stack.min()), "m"),
        sample_max=Q_(float(stack.max()), "m"),
        p_low=Q_(p_low, "m"),
        p_high=Q_(p_high, "m"),
        count_low=count_low,
        count_high=count_high,
        fraction_low=fraction_low,
        fraction_high=fraction_high,
        fraction_out=fraction_out,
        fraction_out_ci=fraction_out_ci,
        samples=samples,
    )
