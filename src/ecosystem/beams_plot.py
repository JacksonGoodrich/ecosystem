"""Plots for ecosystem.beams results. Plotting only: no calculations here.

Display units (conventions.md: mm only in reported results): x in m,
deflection in mm, bending moment in N m. Values are plotted signed, positive
upward, so downward deflection and hogging moment sit below the axis. Some
textbooks draw the bending moment diagram on the tension side instead; this
module does not.

The figure is built with matplotlib.figure.Figure, not pyplot, so no window
opens and no global figure state is kept.
"""
from __future__ import annotations

import os

from matplotlib.figure import Figure

from ecosystem.beams import BeamProfile


def plot_beam_profile(
    profile: BeamProfile, path: str | os.PathLike | None = None
) -> Figure:
    """Deflected shape (top) and bending moment diagram (bottom) for a beam.

    Args:
        profile: a BeamProfile from cantilever_tip_load_profile or
            simply_supported_central_load_profile.
        path: optional file path; if given, the figure is saved there as PNG.
            The parent folder must already exist.

    Returns:
        The matplotlib Figure, for the caller to show or save.

    Raises:
        TypeError: profile is not a BeamProfile.
    """
    if not isinstance(profile, BeamProfile):
        raise TypeError(
            f"profile must be a BeamProfile, got {type(profile).__name__}"
        )

    x_m = profile.x.to("m").magnitude
    deflection_mm = profile.deflection.to("mm").magnitude
    moment_n_m = profile.moment.to("N*m").magnitude

    fig = Figure(figsize=(7, 6), layout="constrained")
    top, bottom = fig.subplots(2, 1, sharex=True)

    # Data curve first, then the zero line, so lines[0] is the data.
    top.plot(x_m, deflection_mm)
    top.axhline(0, color="black", linewidth=0.8)
    top.set_ylabel("Deflection (mm)")
    top.grid(True, alpha=0.3)

    bottom.plot(x_m, moment_n_m)
    bottom.axhline(0, color="black", linewidth=0.8)
    bottom.set_ylabel("Bending moment (N m)")
    bottom.set_xlabel("x (m)")
    bottom.grid(True, alpha=0.3)

    fig.suptitle(profile.title)

    if path is not None:
        fig.savefig(path, format="png")
    return fig
