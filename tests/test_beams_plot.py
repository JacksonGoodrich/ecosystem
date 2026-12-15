"""Tests for ecosystem.beams_plot (spec Part 2, tests 26 to 30).

Case 1 (oracle): P = 1000 N, L = 0.5 m, E = 200 GPa, I = 1.0667e-7 m^4.
    Tip deflection = -1.9531e-3 m = -1.9531 mm. Wall moment = -500 N m.
"""
import pytest
from matplotlib.figure import Figure

from ecosystem.beams import cantilever_tip_load, cantilever_tip_load_profile
from ecosystem.beams_plot import plot_beam_profile
from ecosystem.units import Q_

REL = 1e-3


def case1_inputs():
    return {
        "P": Q_(1000, "N"),
        "L": Q_(0.5, "m"),
        "E": Q_(200, "GPa"),
        "I": Q_(1.0667e-7, "m**4"),
    }


@pytest.fixture
def figure():
    return plot_beam_profile(cantilever_tip_load_profile(**case1_inputs()))


# 26
def test_returns_figure_with_two_axes(figure):
    assert isinstance(figure, Figure)
    assert len(figure.axes) == 2


# 27
def test_axis_labels(figure):
    top, bottom = figure.axes
    assert top.get_ylabel() == "Deflection (mm)"
    assert bottom.get_ylabel() == "Bending moment (N m)"
    assert bottom.get_xlabel() == "x (m)"


# 28
def test_plotted_data_in_display_units(figure):
    """The data curve is the first line on each panel (the zero line is
    drawn after it). Tip deflection -1.9531e-3 m = -1.9531 mm.
    Moment at x = 0 is -P L = -500 N m."""
    top, bottom = figure.axes
    assert min(top.lines[0].get_ydata()) == pytest.approx(-1.9531, rel=REL)
    assert bottom.lines[0].get_xdata()[0] == pytest.approx(0, abs=1e-12)
    assert bottom.lines[0].get_ydata()[0] == pytest.approx(-500, rel=REL)


# 29
def test_save_to_file(tmp_path):
    path = tmp_path / "beam.png"
    plot_beam_profile(cantilever_tip_load_profile(**case1_inputs()), path=path)
    assert path.exists()
    assert path.stat().st_size > 0


# 30
def test_wrong_input_type_rejected():
    with pytest.raises(TypeError):
        plot_beam_profile(cantilever_tip_load(**case1_inputs()))
