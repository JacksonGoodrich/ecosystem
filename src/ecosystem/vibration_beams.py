"""Euler-Bernoulli beam natural frequencies, first three modes.

Spec: docs/specs/project-06-vibration.md, Part C (v1.1).

    omega_n = (beta_n L)^2 sqrt(E I / (rho A L^4))    rad/s
    f_n     = omega_n / (2 pi)                        Hz

Assumptions:
1. Euler-Bernoulli beam: uniform, prismatic, linear elastic, slender. Shear
   deformation and rotary inertia neglected (Timoshenko effects).
2. Bending in one plane; I is about the bending axis the caller chooses, and
   the frequencies are for bending in that plane only.
3. No axial load, no added masses, no foundation.
4. omega_n = (beta_n L)^2 sqrt(E I / (rho A L^4)).

Eigenvalues beta_n L are stored to 12 significant figures (spec v1.1 table,
re-checked with brentq on the scaled equations; test C9). Pinned-pinned uses
n pi exactly. Scaled characteristic equations (divided by cosh x):
    cantilever (fixed-free):    cos x + 1 / cosh x = 0
    fixed_fixed, free_free:     cos x - 1 / cosh x = 0
    fixed_pinned:               tan x - tanh x = 0
    pinned_pinned:              sin x = 0
[DECISION D6-2] Free-free rigid-body modes (zero frequency) are not returned.

Slenderness warning [DECISION D6-3]: warn if L_n / r_g < 50 for the highest
mode requested, where r_g = sqrt(I / A) and L_n = pi L / (beta_n L) is the
half-wavelength of mode n (per-mode reading, owner decision 2026-12-18; the
spec is ambiguous). The limit of 50 is the owner's judgement, not a standard.
Below it shear and rotary inertia become significant and Euler-Bernoulli
overpredicts frequency.

Silent-failure risks (project 6):
1. rad/s versus Hz. omega fields are angular (rad/s), f fields cyclic (Hz),
   with f = omega / (2 pi) computed explicitly. Never call .to("Hz") on omega.
2. Mass per unit length. Passing rho without A, or total mass, gives a wrong
   but finite frequency. The interface forces both rho and A.
3. Wrong bending axis. I about the weak axis gives a lower, plausible
   frequency. You get bending in the plane whose I you pass.
4. Damping near resonance (Part B).
5. Base versus force excitation (Part B).
6. Free-free rigid modes. Two zero-frequency modes exist and are not listed.
   FEA (project 18) will show them; do not mistake them for errors.

Out of scope: Timoshenko beams, tip masses, axial-load stiffening, plates,
shells, multi-span beams, mode shapes.

Physical inputs are Pint quantities from ecosystem.units. Outputs are in SI.
"""
from __future__ import annotations

import math
import warnings
from dataclasses import dataclass

import pint

from ecosystem.units import Q_, require_quantity

# beta_n L for modes 1 to 3, 12 s.f. (spec v1.1, Part C).
BETA_L: dict[str, tuple[float, float, float]] = {
    "cantilever": (1.87510406871, 4.69409113297, 7.85475743824),
    "pinned_pinned": (math.pi, 2.0 * math.pi, 3.0 * math.pi),
    "fixed_fixed": (4.73004074486, 7.85320462410, 10.9956078380),
    "free_free": (4.73004074486, 7.85320462410, 10.9956078380),
    "fixed_pinned": (3.92660231205, 7.06858274563, 10.2101761228),
}

_MAX_MODES = 3

# Slenderness limit on half-wavelength / r_g, owner's judgement [DECISION D6-3].
_SLENDERNESS_LIMIT = 50.0


@dataclass(frozen=True)
class BeamModes:
    """Natural frequencies of a uniform beam, SI units.

    omega: angular frequency per mode, rad/s. f: cyclic frequency, Hz.
    mass_per_length: rho A, kg/m.
    """

    boundary: str
    beta_L: tuple[float, ...]
    omega: tuple[pint.Quantity, ...]
    f: tuple[pint.Quantity, ...]
    mass_per_length: pint.Quantity


def beam_natural_frequencies(*, E, I, rho, A, L, boundary: str,
                             n_modes: int = 3) -> BeamModes:
    """n_modes from 1 to 3.

    Args:
        E: Young's modulus, [pressure], > 0.
        I: second moment of area about the bending axis, [length]^4, > 0.
        rho: density, [mass]/[length]^3, > 0.
        A: cross-section area, [length]^2, > 0.
        L: span, [length], > 0.
        boundary: one of "cantilever", "pinned_pinned", "fixed_fixed",
            "free_free", "fixed_pinned".
        n_modes: number of modes, int from 1 to 3.

    Raises:
        TypeError: a physical input is not a Pint quantity.
        ValueError: non-positive or wrong-dimension input, unknown boundary,
            n_modes not an int from 1 to 3.

    Warns:
        UserWarning: L_n / r_g < 50 for the highest mode requested.
    """
    if not isinstance(boundary, str) or boundary not in BETA_L:
        raise ValueError(
            f"boundary must be one of {', '.join(repr(k) for k in BETA_L)}; "
            f"got {boundary!r}"
        )
    if isinstance(n_modes, bool) or not isinstance(n_modes, int):
        raise ValueError(f"n_modes must be an int from 1 to 3, got {n_modes!r}")
    if not 1 <= n_modes <= _MAX_MODES:
        raise ValueError(f"n_modes must be from 1 to 3, got {n_modes}")

    e_pa = require_quantity(E, "[pressure]", "E", positive=True).magnitude
    i_m4 = require_quantity(I, "[length]**4", "I", positive=True).magnitude
    rho_kg_m3 = require_quantity(rho, "[mass] / [length]**3", "rho", positive=True).magnitude
    a_m2 = require_quantity(A, "[length]**2", "A", positive=True).magnitude
    l_m = require_quantity(L, "[length]", "L", positive=True).magnitude

    beta_l = BETA_L[boundary][:n_modes]

    r_g_m = math.sqrt(i_m4 / a_m2)
    half_wave_m = math.pi * l_m / beta_l[-1]
    ratio = half_wave_m / r_g_m
    if ratio < _SLENDERNESS_LIMIT:
        warnings.warn(
            f"slenderness L_n / r_g = {ratio:.3g} < {_SLENDERNESS_LIMIT:g} for mode "
            f"{n_modes}: shear and rotary inertia become significant; "
            "Euler-Bernoulli overpredicts frequency",
            UserWarning,
            stacklevel=2,
        )

    mu_kg_m = rho_kg_m3 * a_m2
    scale_rad_s = math.sqrt(e_pa * i_m4 / (mu_kg_m * l_m**4))
    omegas = [bl * bl * scale_rad_s for bl in beta_l]

    return BeamModes(
        boundary=boundary,
        beta_L=tuple(beta_l),
        omega=tuple(Q_(w, "rad/s") for w in omegas),
        f=tuple(Q_(w / (2.0 * math.pi), "Hz") for w in omegas),
        mass_per_length=Q_(mu_kg_m, "kg/m"),
    )
