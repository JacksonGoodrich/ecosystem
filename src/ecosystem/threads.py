"""ISO metric thread geometry (external thread, basic size).

Assumptions:
1. ISO general purpose metric thread, 60 degree profile (ISO 68-1), external
   thread at basic size. Tolerance classes and the rounded root are ignored.
2. Pitch diameter d2 from the basic profile (ISO 724:1993, d2 = d - 0.6495 P).
   Minor diameter d3 is the external-thread root diameter used by ISO 898-1 for
   the stress area, d3 = d1 - H/6, where d1 = d - 1.0825 P is ISO 724's basic
   minor diameter. (ISO 724 itself lists d1, not d3: 10.106 mm for M12, against
   d3 = 9.853 mm.)
   - d2 = d - (3 sqrt(3) / 8) P = d - 0.649519 P
   - d3 = d - (17 sqrt(3) / 24) P = d - 1.226869 P
   The exact sqrt(3) forms are used in code.
3. Tensile stress area (ISO 898-1): A_s = (pi / 4) ((d2 + d3) / 2)^2, which
   equals (pi / 4) (d - 0.938194 P)^2.
4. Nominal (shank) area A_d = pi d^2 / 4, used for the unthreaded shank in
   joint stiffness (ecosystem.joints).

Out of scope: fine-pitch lookup table, internal thread dimensions, thread
stripping, UNC/UNF.

Physical inputs are Pint quantities from ecosystem.units. Outputs are in SI
base units (m, m^2).
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import pint

from ecosystem.units import Q_, require_quantity

# ISO 261 / ISO 262 coarse pitch, first-choice sizes M3 to M36 plus M14.
# Nominal diameter in mm -> pitch in mm. Checked against ISO 262:1998 Table 1
# by the owner, 2026-12-18 (M14 is a 2nd-choice size there).
COARSE_PITCH_MM: dict[int, float] = {
    3: 0.5, 4: 0.7, 5: 0.8, 6: 1.0, 8: 1.25, 10: 1.5, 12: 1.75,
    14: 2.0, 16: 2.0, 20: 2.5, 24: 3.0, 30: 3.5, 36: 4.0,
}

# Profile coefficients, exact forms of 0.649519 (d2, ISO 724) and 1.226869
# (d3, ISO 898-1 root diameter).
_D2_COEFF = 3 * math.sqrt(3) / 8
_D3_COEFF = 17 * math.sqrt(3) / 24

# Tolerance for matching a diameter to a table key, from the spec: within
# 1e-6 mm, so unit conversion round-off passes but M13 does not snap to M12.
_SIZE_MATCH_TOL_MM = 1e-6

# Sanity limit on an explicit pitch: P < d / 4. No real ISO thread is that
# coarse; the largest coarse ratio in the table is M3 at P/d = 0.167.
_MAX_PITCH_RATIO = 0.25


@dataclass(frozen=True)
class ThreadGeometry:
    d: pint.Quantity  # [length], nominal (major) diameter
    pitch: pint.Quantity  # [length]
    pitch_diameter: pint.Quantity  # [length], d2
    minor_diameter: pint.Quantity  # [length], d3
    tensile_stress_area: pint.Quantity  # [area], A_s
    nominal_area: pint.Quantity  # [area], A_d = pi d^2 / 4


def coarse_pitch(d: pint.Quantity) -> pint.Quantity:
    """Look up the ISO coarse pitch for nominal diameter d.

    Args:
        d: nominal diameter, [length]. Must match a size in COARSE_PITCH_MM
            to within 1e-6 mm.

    Returns:
        Pitch in m.

    Raises:
        TypeError: d is not a Pint quantity.
        ValueError: wrong dimension, non-positive, or not a tabulated size.
            There is no rounding to the nearest size.
    """
    d = require_quantity(d, "[length]", "d", positive=True)
    d_mm = d.to("mm").magnitude
    for size_mm, pitch_mm in COARSE_PITCH_MM.items():
        if abs(d_mm - size_mm) <= _SIZE_MATCH_TOL_MM:
            return Q_(pitch_mm, "mm").to_base_units()
    sizes = ", ".join(f"M{size}" for size in sorted(COARSE_PITCH_MM))
    raise ValueError(
        f"no coarse pitch tabulated for d = {d_mm:g} mm; available sizes: {sizes}"
    )


def thread_geometry(
    d: pint.Quantity, pitch: pint.Quantity | None = None
) -> ThreadGeometry:
    """Basic-profile geometry of an ISO metric external thread.

    d2 = d - (3 sqrt(3) / 8) P; d3 = d - (17 sqrt(3) / 24) P;
    A_s = (pi / 4) ((d2 + d3) / 2)^2; A_d = pi d^2 / 4

    Args:
        d: nominal (major) diameter, [length].
        pitch: thread pitch, [length]. None uses coarse_pitch(d).

    Returns:
        ThreadGeometry, lengths in m and areas in m^2.

    Raises:
        TypeError: an input is not a Pint quantity.
        ValueError: wrong dimension, non-positive, d not tabulated when pitch
            is None, or pitch >= d / 4.
    """
    d = require_quantity(d, "[length]", "d", positive=True)
    if pitch is None:
        pitch = coarse_pitch(d)
    else:
        pitch = require_quantity(pitch, "[length]", "pitch", positive=True)
        if pitch >= _MAX_PITCH_RATIO * d:
            raise ValueError(
                f"pitch = {pitch.to('mm').magnitude:g} mm is not less than "
                f"d / 4 = {(d / 4).to('mm').magnitude:g} mm; no ISO thread is "
                "that coarse"
            )

    pitch_diameter = (d - _D2_COEFF * pitch).to_base_units()
    minor_diameter = (d - _D3_COEFF * pitch).to_base_units()
    tensile_stress_area = (
        math.pi / 4 * ((pitch_diameter + minor_diameter) / 2) ** 2
    ).to_base_units()
    nominal_area = (math.pi / 4 * d**2).to_base_units()

    return ThreadGeometry(
        d=d,
        pitch=pitch,
        pitch_diameter=pitch_diameter,
        minor_diameter=minor_diameter,
        tensile_stress_area=tensile_stress_area,
        nominal_area=nominal_area,
    )
