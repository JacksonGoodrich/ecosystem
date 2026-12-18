"""Histogram plot for ecosystem.tolerances_mc results. Plotting only.

Spec: docs/specs/project-04-tolerance-stackup.md, Part C.

Display units (conventions.md: mm only in reported results): stack values in
mm, density in 1/mm. The only arithmetic here is unit conversion and the
normal PDF of the RSS overlay.

The figure is built with matplotlib.figure.Figure, not pyplot, so no window
opens and no global figure state is kept (same as ecosystem.beams_plot).

The limits drawn are whatever the caller passes. The title's fraction out of
spec comes from the MonteCarloResult, which does not store its limits, so pass
the same limits to both monte_carlo and this function.
"""
from __future__ import annotations

import math

import numpy as np
import pint
from matplotlib.figure import Figure

from ecosystem.tolerances import RSSResult
from ecosystem.tolerances_mc import MonteCarloResult
from ecosystem.units import require_quantity

# Points in the RSS PDF curve. Odd, so the middle point is the mean exactly.
_PDF_POINTS = 401
# The PDF is drawn over mean -/+ 4 sigma (covers 99.994% of a normal).
_PDF_HALF_WIDTH_SIGMA = 4.0


def _limit_mm(value, name: str) -> float | None:
    if value is None:
        return None
    return require_quantity(value, "[length]", name).to("mm").magnitude


def plot_stack_histogram(
    mc: MonteCarloResult,
    *,
    rss_result: RSSResult | None = None,
    lower_limit: pint.Quantity | None = None,
    upper_limit: pint.Quantity | None = None,
    bins: int = 100,
) -> Figure:
    """Histogram (probability density) of Monte Carlo stack samples, in mm.

    Draws vertical lines at the MC mean, the 0.135th and 99.865th percentiles,
    and each limit given. If rss_result is given, overlays the normal PDF with
    its mean and sigma (omitted if that sigma is zero). The title gives
    n_samples, seed, and fraction_out with its Wilson 95% interval when the
    Monte Carlo run had limits.

    Args:
        mc: MonteCarloResult from monte_carlo(..., keep_samples=True).
        rss_result: optional RSSResult for the normal PDF overlay.
        lower_limit, upper_limit: optional [length] limits to draw.
        bins: number of histogram bins, a positive int.

    Returns:
        The matplotlib Figure. Library code never calls show().

    Raises:
        TypeError: mc or rss_result of the wrong type, bins not an int (bool
            rejected), a limit not a Pint quantity.
        ValueError: mc.samples is None, bins < 1, lower_limit >= upper_limit,
            or a limit of the wrong dimension.
    """
    if not isinstance(mc, MonteCarloResult):
        raise TypeError(f"mc must be a MonteCarloResult, got {type(mc).__name__}")
    if rss_result is not None and not isinstance(rss_result, RSSResult):
        raise TypeError(
            f"rss_result must be an RSSResult or None, got {type(rss_result).__name__}"
        )
    if isinstance(bins, bool) or not isinstance(bins, int):
        raise TypeError(f"bins must be an int, got {type(bins).__name__}")
    if bins < 1:
        raise ValueError(f"bins must be >= 1, got {bins}")
    lo_mm = _limit_mm(lower_limit, "lower_limit")
    hi_mm = _limit_mm(upper_limit, "upper_limit")
    if lo_mm is not None and hi_mm is not None and lo_mm >= hi_mm:
        raise ValueError(f"lower_limit {lower_limit} must be below upper_limit {upper_limit}")
    if mc.samples is None:
        raise ValueError(
            "mc.samples is None: run monte_carlo with keep_samples=True to plot a histogram"
        )

    samples_mm = mc.samples * 1e3  # samples are stored in metres

    fig = Figure(figsize=(8, 5), layout="constrained")
    ax = fig.subplots()
    ax.hist(samples_mm, bins=bins, density=True, alpha=0.6, label="Monte Carlo")

    if rss_result is not None:
        mean_mm = rss_result.mean.to("mm").magnitude
        sigma_mm = rss_result.sigma.to("mm").magnitude
        if sigma_mm > 0:
            x = np.linspace(mean_mm - _PDF_HALF_WIDTH_SIGMA * sigma_mm,
                            mean_mm + _PDF_HALF_WIDTH_SIGMA * sigma_mm, _PDF_POINTS)
            pdf = np.exp(-0.5 * ((x - mean_mm) / sigma_mm) ** 2) / (
                sigma_mm * math.sqrt(2 * math.pi)
            )
            ax.plot(x, pdf, color="black", linewidth=1.2, label="RSS normal PDF")

    ax.axvline(mc.mean.to("mm").magnitude, color="tab:green", linewidth=1.5, label="MC mean")
    ax.axvline(mc.p_low.to("mm").magnitude, color="tab:orange", linestyle="--",
               label="0.135th percentile")
    ax.axvline(mc.p_high.to("mm").magnitude, color="tab:orange", linestyle=":",
               label="99.865th percentile")
    if lo_mm is not None:
        ax.axvline(lo_mm, color="tab:red", linewidth=1.5, label="lower limit")
    if hi_mm is not None:
        ax.axvline(hi_mm, color="tab:red", linewidth=1.5, linestyle="-.", label="upper limit")

    title = f"Monte Carlo stack: n = {mc.n_samples:,}, seed {mc.seed}"
    if mc.fraction_out is not None:
        ci_lo, ci_hi = mc.fraction_out_ci
        title += (f"\nfraction out of spec = {mc.fraction_out:.3g} "
                  f"(95% interval {ci_lo:.3g} to {ci_hi:.3g})")
    ax.set_title(title)
    ax.set_xlabel("Stack result (mm)")
    ax.set_ylabel("Probability density")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize="small")
    return fig
