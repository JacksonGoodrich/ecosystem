"""Tests for ecosystem.tolerances_plot. Spec: docs/specs/project-04-tolerance-stackup.md, Part C.

Uses oracle case 17 (mean 0.625 mm, sigma 0.053359 mm) with limits 0.50 to
0.80 mm (case 19). The plot does no calculation beyond unit conversion and the
normal PDF, so these tests check structure, labels and errors, plus that the
PDF overlay peaks at 1 / (sigma sqrt(2 pi)) = 1 / (0.053359 x 2.5066) = 7.4765 per mm.
"""
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import pytest  # noqa: E402
from matplotlib.figure import Figure  # noqa: E402

from ecosystem.tolerances import Contributor, rss  # noqa: E402
from ecosystem.tolerances_mc import monte_carlo  # noqa: E402
from ecosystem.tolerances_plot import plot_stack_histogram  # noqa: E402
from ecosystem.units import Q_  # noqa: E402

LOWER = Q_(0.50, "mm")
UPPER = Q_(0.80, "mm")


def case17():
    mm = lambda x: Q_(x, "mm")  # noqa: E731
    return [
        Contributor("A", mm(50.00), mm(0.20), mm(0.00), +1),
        Contributor("B", mm(20.00), mm(0.05), mm(-0.10), -1),
        Contributor.symmetric("C", mm(29.50), mm(0.10), -1),
    ]


@pytest.fixture(scope="module")
def mc_with_samples():
    return monte_carlo(case17(), n_samples=50_000, seed=7, keep_samples=True,
                       lower_limit=LOWER, upper_limit=UPPER)


def legend_labels(fig):
    legend = fig.axes[0].get_legend()
    assert legend is not None
    return [t.get_text() for t in legend.get_texts()]


# C1, C5
def test_returns_figure(mc_with_samples):
    fig = plot_stack_histogram(mc_with_samples)
    try:
        assert isinstance(fig, Figure)
        assert len(fig.axes) == 1
    finally:
        plt.close(fig)


# C2
def test_axis_labels(mc_with_samples):
    fig = plot_stack_histogram(mc_with_samples)
    try:
        ax = fig.axes[0]
        assert "mm" in ax.get_xlabel()
        assert ax.get_xlabel() == "Stack result (mm)"
        assert ax.get_ylabel() == "Probability density"
    finally:
        plt.close(fig)


# C3
def test_no_samples_raises():
    mc = monte_carlo(case17(), n_samples=20_000, seed=7)
    with pytest.raises(ValueError, match="keep_samples=True"):
        plot_stack_histogram(mc)


# C4
def test_limit_labels(mc_with_samples):
    fig = plot_stack_histogram(mc_with_samples, lower_limit=LOWER, upper_limit=UPPER)
    try:
        labels = legend_labels(fig)
        assert "lower limit" in labels
        assert "upper limit" in labels
    finally:
        plt.close(fig)


def test_title_has_run_details(mc_with_samples):
    fig = plot_stack_histogram(mc_with_samples, lower_limit=LOWER, upper_limit=UPPER)
    try:
        title = fig.axes[0].get_title()
        assert "50,000" in title
        assert "seed 7" in title
        assert "95%" in title
    finally:
        plt.close(fig)


def test_reference_lines(mc_with_samples):
    """Mean and percentile lines sit at the MC values, in mm."""
    fig = plot_stack_histogram(mc_with_samples)
    try:
        ax = fig.axes[0]
        labels = legend_labels(fig)
        assert "lower limit" not in labels
        lines = {ln.get_label(): ln for ln in ax.get_lines()}
        mean_x = lines["MC mean"].get_xdata()[0]
        assert mean_x == pytest.approx(mc_with_samples.mean.to("mm").magnitude, rel=1e-12)
        assert lines["0.135th percentile"].get_xdata()[0] == pytest.approx(
            mc_with_samples.p_low.to("mm").magnitude, rel=1e-12)
        assert lines["99.865th percentile"].get_xdata()[0] == pytest.approx(
            mc_with_samples.p_high.to("mm").magnitude, rel=1e-12)
    finally:
        plt.close(fig)


def test_rss_overlay(mc_with_samples):
    """Peak density 1 / (sigma sqrt(2 pi)) = 7.4765 per mm at the mean 0.625 mm."""
    fig = plot_stack_histogram(mc_with_samples, rss_result=rss(case17()))
    try:
        lines = {ln.get_label(): ln for ln in fig.axes[0].get_lines()}
        pdf = lines["RSS normal PDF"]
        y = pdf.get_ydata()
        x = pdf.get_xdata()
        assert max(y) == pytest.approx(7.4765, rel=1e-3)
        assert x[list(y).index(max(y))] == pytest.approx(0.625, rel=1e-3)
    finally:
        plt.close(fig)


@pytest.mark.parametrize(
    "kwargs, exc",
    [
        (dict(bins=0), ValueError),
        (dict(bins=10.0), TypeError),
        (dict(bins=True), TypeError),
        (dict(lower_limit=0.5), TypeError),
        (dict(lower_limit=UPPER, upper_limit=LOWER), ValueError),
        (dict(rss_result="rss"), TypeError),
    ],
)
def test_validation(mc_with_samples, kwargs, exc):
    with pytest.raises(exc):
        plot_stack_histogram(mc_with_samples, **kwargs)


def test_wrong_result_type():
    with pytest.raises(TypeError):
        plot_stack_histogram("not a result")
