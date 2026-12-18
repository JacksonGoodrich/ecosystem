"""Tests for ecosystem.vibration_beams. Spec: docs/specs/project-06-vibration.md, Part C (v1.1).

Oracle case 25 (hand calc, AI-derived; on the verification backlog).
Steel, E = 200 GPa, b = 20 mm, h = 40 mm, I = 20 x 40^3 / 12 = 1.0667e-7 m^4,
rho = 7850 kg/m^3, A = 8.0e-4 m^2, rho A = 6.28 kg/m. EI = 21333 N m^2.
    Cantilever, L = 0.5 m: sqrt(EI / (rho A L^4)) = sqrt(21333 / (6.28 x 0.0625)) = 233.14 rad/s
        omega_1 = 1.875104^2 x 233.14 = 819.71 rad/s;  f_1 = 130.46 Hz
        f_2     = 4.694091^2 x 233.14 / 2 pi = 817.58 Hz
    Pinned-pinned, L = 1.0 m: sqrt(21333 / 6.28) = 58.284 rad/s
        omega_1 = pi^2 x 58.284 = 575.24 rad/s;  f_1 = 91.552 Hz;  f_2 = 4 f_1 = 366.21 Hz

Slenderness warning, owner decision 2026-12-18 (spec v1.1 is ambiguous):
per-mode reading. Warn if L_n / r_g < 50 for the highest mode requested,
with L_n = pi L / (beta_n L) the half-wavelength of mode n. For case 25,
r_g = sqrt(I / A) = 11.547 mm:
    cantilever L 0.5 m: L_n / r_g = 72.5, 29.0, 17.3   (modes 1, 2, 3)
    pinned-pinned L 1.0 m: L_n / r_g = 86.6, 43.3, 28.9
so the case 25 oracle runs with the default n_modes = 3 warn.
"""
import math
import warnings

import pytest
from scipy.optimize import brentq

from ecosystem.units import Q_
from ecosystem.vibration_beams import BETA_L, BeamModes, beam_natural_frequencies

REL = 1e-3

SECTION = dict(
    E=Q_(200, "GPa"),
    I=Q_(1.0667e-7, "m**4"),
    rho=Q_(7850, "kg/m**3"),
    A=Q_(8.0e-4, "m**2"),
)

SLENDER_MSG = "shear and rotary inertia"


def _modes(L, boundary, **kw) -> BeamModes:
    """Case 25 section; any slenderness warning is swallowed."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        return beam_natural_frequencies(**SECTION, L=L, boundary=boundary, **kw)


def _hz(modes: BeamModes) -> list[float]:
    return [f.to("Hz").magnitude for f in modes.f]


@pytest.fixture
def no_warnings():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        yield


# C1, C2: oracle case 25 --------------------------------------------------------


def test_c1_case25_cantilever():
    """omega_1 = 1.875104^2 x 233.14 = 819.71 rad/s, f_1 = 130.46 Hz, f_2 = 817.58 Hz.
    Mode 3 L_n / r_g = 17.3 < 50, so it warns."""
    with pytest.warns(UserWarning, match=SLENDER_MSG):
        modes = beam_natural_frequencies(**SECTION, L=Q_(0.5, "m"), boundary="cantilever")
    assert modes.boundary == "cantilever"
    assert len(modes.omega) == len(modes.f) == len(modes.beta_L) == 3
    assert modes.omega[0].to("rad/s").magnitude == pytest.approx(819.71, rel=REL)
    assert modes.f[0].to("Hz").magnitude == pytest.approx(130.46, rel=REL)
    assert modes.f[1].to("Hz").magnitude == pytest.approx(817.58, rel=REL)
    assert modes.mass_per_length.to("kg/m").magnitude == pytest.approx(6.28, rel=REL)


def test_c1_cantilever_mode1_only_no_warning(no_warnings):
    """n_modes = 1: L_1 / r_g = pi x 0.5 / 1.875104 / 0.011547 = 72.5 >= 50, no warning."""
    modes = beam_natural_frequencies(
        **SECTION, L=Q_(0.5, "m"), boundary="cantilever", n_modes=1
    )
    assert len(modes.f) == 1
    assert modes.f[0].to("Hz").magnitude == pytest.approx(130.46, rel=REL)


def test_c2_case25_pinned_pinned():
    """omega_1 = pi^2 x 58.284 = 575.24 rad/s; f_1 = 91.552 Hz; f_2 = 366.21 Hz = 4 f_1.
    Mode 3 L_n / r_g = 28.9 < 50, so it warns."""
    with pytest.warns(UserWarning, match=SLENDER_MSG):
        modes = beam_natural_frequencies(**SECTION, L=Q_(1.0, "m"), boundary="pinned_pinned")
    assert modes.omega[0].to("rad/s").magnitude == pytest.approx(575.24, rel=REL)
    f = _hz(modes)
    assert f[0] == pytest.approx(91.552, rel=REL)
    assert f[1] == pytest.approx(366.21, rel=REL)
    assert f[1] == pytest.approx(4 * f[0], rel=1e-12)
    assert f[2] == pytest.approx(9 * f[0], rel=1e-12)


def test_c2_pinned_pinned_one_mode_no_warning(no_warnings):
    """n_modes = 1: L_1 / r_g = 1.0 / 0.011547 = 86.6, no warning."""
    beam_natural_frequencies(**SECTION, L=Q_(1.0, "m"), boundary="pinned_pinned", n_modes=1)


def test_c2_pinned_pinned_two_modes_warns():
    """n_modes = 2: L_2 / r_g = 0.5 / 0.011547 = 43.3 < 50, warns."""
    with pytest.warns(UserWarning, match=SLENDER_MSG):
        beam_natural_frequencies(
            **SECTION, L=Q_(1.0, "m"), boundary="pinned_pinned", n_modes=2
        )


# C3 to C7 ----------------------------------------------------------------------


def test_c3_mode_ratio():
    """f_2 / f_1 = (4.694091 / 1.875104)^2 = 6.2669."""
    f = _hz(_modes(Q_(0.5, "m"), "cantilever"))
    assert f[1] / f[0] == pytest.approx(6.2669, rel=REL)


@pytest.mark.parametrize(
    "boundary", ["cantilever", "pinned_pinned", "fixed_fixed", "free_free", "fixed_pinned"]
)
def test_c4_length_squared_scaling(boundary):
    """omega ~ 1 / L^2: doubling L divides every f by 4."""
    short = _hz(_modes(Q_(0.5, "m"), boundary))
    long = _hz(_modes(Q_(1.0, "m"), boundary))
    for fs, fl in zip(short, long):
        assert fl == pytest.approx(fs / 4, rel=1e-12)


def test_c5_fixed_fixed_equals_free_free():
    """Both have characteristic equation cos x cosh x = 1 (elastic modes)."""
    ff = _modes(Q_(1.0, "m"), "fixed_fixed")
    fr = _modes(Q_(1.0, "m"), "free_free")
    assert _hz(ff) == pytest.approx(_hz(fr), rel=1e-12)
    assert fr.boundary == "free_free"


def test_c6_mixed_units():
    """E 200 GPa, rho 7.85 g/cm^3, I 106667 mm^4, A 800 mm^2, L 500 mm gives C1."""
    with pytest.warns(UserWarning, match=SLENDER_MSG):
        modes = beam_natural_frequencies(
            E=Q_(200, "GPa"),
            I=Q_(20 * 40**3 / 12, "mm**4"),
            rho=Q_(7.85, "g/cm**3"),
            A=Q_(20 * 40, "mm**2"),
            L=Q_(500, "mm"),
            boundary="cantilever",
        )
    assert modes.omega[0].to("rad/s").magnitude == pytest.approx(819.71, rel=REL)
    assert modes.f[0].to("Hz").magnitude == pytest.approx(130.46, rel=REL)
    assert modes.f[1].to("Hz").magnitude == pytest.approx(817.58, rel=REL)


@pytest.mark.parametrize("boundary", sorted(BETA_L))
def test_c7_two_pi(boundary):
    """f = omega / 2 pi for every mode, computed explicitly (rad/s is not Hz)."""
    modes = _modes(Q_(1.0, "m"), boundary)
    for omega, f in zip(modes.omega, modes.f):
        assert f.to("Hz").magnitude == pytest.approx(
            omega.to("rad/s").magnitude / (2 * math.pi), rel=1e-12
        )


def test_result_is_frozen_and_tuples():
    modes = _modes(Q_(1.0, "m"), "cantilever")
    assert isinstance(modes.beta_L, tuple)
    assert isinstance(modes.omega, tuple)
    assert isinstance(modes.f, tuple)
    with pytest.raises(AttributeError):
        modes.boundary = "free_free"


# C8: slenderness warning --------------------------------------------------------


@pytest.mark.parametrize("n_modes", [1, 3])
def test_c8_slenderness_warning(n_modes):
    """40 x 40 mm, L 0.3 m: r_g = 40 / sqrt 12 = 11.547 mm, L / r_g = 26.
    Mode 1 L_1 / r_g = pi x 300 / 1.875104 / 11.547 = 43.5 < 50, so even one mode warns."""
    with pytest.warns(UserWarning, match=SLENDER_MSG):
        beam_natural_frequencies(
            E=Q_(200, "GPa"),
            I=Q_(40**4 / 12, "mm**4"),
            rho=Q_(7850, "kg/m**3"),
            A=Q_(40 * 40, "mm**2"),
            L=Q_(0.3, "m"),
            boundary="cantilever",
            n_modes=n_modes,
        )


# C9: eigenvalues ----------------------------------------------------------------

SCALED = {
    "cantilever": lambda x: math.cos(x) + 1 / math.cosh(x),
    "fixed_fixed": lambda x: math.cos(x) - 1 / math.cosh(x),
    "free_free": lambda x: math.cos(x) - 1 / math.cosh(x),
    "fixed_pinned": lambda x: math.tan(x) - math.tanh(x),
    "pinned_pinned": math.sin,
}
BRACKETS = {
    "cantilever": [(1, 3), (4, 6), (7, 9)],
    "fixed_fixed": [(4, 5.5), (7, 8.5), (10, 12)],
    "free_free": [(4, 5.5), (7, 8.5), (10, 12)],
    "fixed_pinned": [(3.5, 4.5), (6.5, 7.5), (10, 10.5)],
    "pinned_pinned": [(3, 3.5), (6, 6.5), (9, 9.5)],
}
TABLE_7SF = {
    "cantilever": (1.875104, 4.694091, 7.854757),
    "pinned_pinned": (math.pi, 2 * math.pi, 3 * math.pi),
    "fixed_fixed": (4.730041, 7.853205, 10.995608),
    "free_free": (4.730041, 7.853205, 10.995608),
    "fixed_pinned": (3.926602, 7.068583, 10.210176),
}


def test_c9_keys():
    assert set(BETA_L) == set(TABLE_7SF)
    assert all(len(v) == 3 for v in BETA_L.values())


@pytest.mark.parametrize("boundary", sorted(TABLE_7SF))
def test_c9a_scaled_residual(boundary):
    """Every stored value satisfies its scaled characteristic equation to abs 1e-9."""
    for x in BETA_L[boundary]:
        assert abs(SCALED[boundary](x)) < 1e-9


@pytest.mark.parametrize("boundary", sorted(TABLE_7SF))
def test_c9b_matches_table(boundary):
    """Each stored value matches the 7 s.f. table to abs 1e-6."""
    for stored, table in zip(BETA_L[boundary], TABLE_7SF[boundary]):
        assert stored == pytest.approx(table, abs=1e-6)


@pytest.mark.parametrize("boundary", sorted(TABLE_7SF))
def test_c9c_inside_bracket(boundary):
    for x, (lo, hi) in zip(BETA_L[boundary], BRACKETS[boundary]):
        assert lo < x < hi


@pytest.mark.parametrize("boundary", ["cantilever", "fixed_fixed", "fixed_pinned"])
def test_c9_matches_brentq(boundary):
    """Independent check: brentq on the scaled equation agrees with storage."""
    for x, (lo, hi) in zip(BETA_L[boundary], BRACKETS[boundary]):
        root = brentq(SCALED[boundary], lo, hi, xtol=1e-15)
        assert x == pytest.approx(root, abs=1e-10)


def test_c9_pinned_pinned_exact():
    assert BETA_L["pinned_pinned"] == (math.pi, 2 * math.pi, 3 * math.pi)


def test_beta_l_reported_matches_storage():
    modes = _modes(Q_(1.0, "m"), "fixed_pinned", n_modes=2)
    assert modes.beta_L == BETA_L["fixed_pinned"][:2]


# C10: validation ----------------------------------------------------------------


@pytest.mark.parametrize("name", ["E", "I", "rho", "A"])
@pytest.mark.parametrize("factor", [0, -1])
def test_c10_non_positive_section(name, factor):
    kw = dict(SECTION)
    kw[name] = kw[name] * factor
    with pytest.raises(ValueError):
        beam_natural_frequencies(**kw, L=Q_(1.0, "m"), boundary="cantilever")


@pytest.mark.parametrize("L", [Q_(0, "m"), Q_(-1, "m")])
def test_c10_non_positive_length(L):
    with pytest.raises(ValueError):
        beam_natural_frequencies(**SECTION, L=L, boundary="cantilever")


@pytest.mark.parametrize(
    "name, bad",
    [
        ("E", Q_(200, "GPa*m")),
        ("I", Q_(1e-7, "m**3")),
        ("rho", Q_(7850, "kg/m**2")),
        ("A", Q_(8e-4, "m")),
    ],
)
def test_c10_wrong_dimension(name, bad):
    kw = dict(SECTION)
    kw[name] = bad
    with pytest.raises(ValueError):
        beam_natural_frequencies(**kw, L=Q_(1.0, "m"), boundary="cantilever")


@pytest.mark.parametrize("boundary", ["Cantilever", "fixed-free", "simply_supported", "", None, 1])
def test_c10_unknown_boundary(boundary):
    with pytest.raises(ValueError):
        beam_natural_frequencies(**SECTION, L=Q_(1.0, "m"), boundary=boundary)


@pytest.mark.parametrize("n_modes", [0, 4, -1, 2.0, True, "2", None])
def test_c10_bad_n_modes(n_modes):
    with pytest.raises(ValueError):
        beam_natural_frequencies(
            **SECTION, L=Q_(1.0, "m"), boundary="cantilever", n_modes=n_modes
        )


def test_c10_bare_float():
    kw = dict(SECTION)
    kw["E"] = 200e9
    with pytest.raises(TypeError):
        beam_natural_frequencies(**kw, L=Q_(1.0, "m"), boundary="cantilever")
    with pytest.raises(TypeError):
        beam_natural_frequencies(**SECTION, L=1.0, boundary="cantilever")


def test_c11_case55_frequency_parameters_bottega_ex_10_11():
    """Oracle case 55, Bottega Example 10.11, Table E10.11, lambda = 0.

    omega_n / omega_0 with omega_0 = sqrt(E I / (rho A L^4)) is (beta_n L)^2:
        1.875104^2 = 3.5160   (book 3.516)
        4.694091^2 = 22.034   (book 22.03)
        7.854757^2 = 61.697   (book 61.70)
    Case 25 cantilever, L = 0.5 m:
        omega_0 = sqrt(21333 / (6.28 x 0.0625)) = 233.14 rad/s
    """
    L = Q_(0.5, "m")
    modes = _modes(L, "cantilever")
    omega_0 = (
        (SECTION["E"] * SECTION["I"] / (SECTION["rho"] * SECTION["A"] * L**4)) ** 0.5
    ).to("1/s").magnitude
    ratios = [w.to("rad/s").magnitude / omega_0 for w in modes.omega]
    assert ratios == pytest.approx([3.516, 22.03, 61.70], rel=REL)
