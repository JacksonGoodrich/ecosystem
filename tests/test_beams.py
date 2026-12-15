"""Tests for ecosystem.beams. Spec: docs/specs/project-01-beam-deflection.md.

Common section (oracle-cases.md): b = 20 mm, h = 40 mm, E = 200 GPa.
    I = b h^3 / 12 = 0.020 * 0.040^3 / 12 = 1.0667e-7 m^4

Sign conventions: y up, downward deflection negative, sagging moment
positive, tension positive. P is a positive magnitude acting downward.
"""
import warnings

import pytest

from ecosystem.beams import (
    cantilever_tip_load,
    rectangular_second_moment,
    simply_supported_central_load,
)
from ecosystem.units import Q_, ureg

REL = 1e-3

E_STEEL = Q_(200, "GPa")
I_SECTION = rectangular_second_moment(Q_(20, "mm"), Q_(40, "mm"))


def case1_inputs():
    """Oracle case 1: cantilever, tip load."""
    return {"P": Q_(1000, "N"), "L": Q_(0.5, "m"), "E": E_STEEL, "I": I_SECTION}


def case2_inputs():
    """Oracle case 2: simply supported, central load."""
    return {
        "P": Q_(2000, "N"),
        "L": Q_(1.0, "m"),
        "E": E_STEEL,
        "I": I_SECTION,
        "c": Q_(20, "mm"),
    }


# 1
def test_rectangular_second_moment():
    """I = 0.020 * 0.040^3 / 12 = 0.020 * 6.4e-5 / 12 = 1.0667e-7 m^4."""
    second_moment = rectangular_second_moment(Q_(20, "mm"), Q_(40, "mm"))
    assert second_moment.to("m**4").magnitude == pytest.approx(1.0667e-7, rel=REL)


# 2
def test_cantilever_oracle_deflection():
    """delta = 1000 * 0.5^3 / (3 * 200e9 * 1.0667e-7) = 125 / 64000
    = 1.9531e-3 m, downward, so -1.9531e-3 m."""
    result = cantilever_tip_load(**case1_inputs())
    assert result.tip_deflection.to("m").magnitude == pytest.approx(-1.9531e-3, rel=REL)


# 3
def test_cantilever_oracle_moment():
    """M(x=0) = P L = 1000 * 0.5 = 500 N m, hogging, so -500 N m."""
    result = cantilever_tip_load(**case1_inputs())
    assert result.wall_moment.to("N*m").magnitude == pytest.approx(-500, rel=REL)


# 4
def test_simply_supported_oracle_deflection():
    """delta = 2000 * 1.0^3 / (48 * 200e9 * 1.0667e-7) = 2000 / 1.024e6
    = 1.9531e-3 m, downward, so -1.9531e-3 m."""
    result = simply_supported_central_load(**case2_inputs())
    assert result.max_deflection.to("m").magnitude == pytest.approx(-1.9531e-3, rel=REL)


# 5
def test_simply_supported_oracle_moment():
    """M = P L / 4 = 2000 * 1.0 / 4 = 500 N m, sagging, so +500 N m."""
    result = simply_supported_central_load(**case2_inputs())
    assert result.max_moment.to("N*m").magnitude == pytest.approx(500, rel=REL)


# 6
def test_simply_supported_oracle_stresses():
    """sigma = M c / I = 500 * 0.020 / 1.0667e-7 = 93.75e6 Pa.
    Sagging: bottom fibre (y = -c) in tension +93.75 MPa,
    top fibre (y = +c) in compression -93.75 MPa."""
    result = simply_supported_central_load(**case2_inputs())
    assert result.stress_bottom.to("Pa").magnitude == pytest.approx(93.75e6, rel=REL)
    assert result.stress_top.to("Pa").magnitude == pytest.approx(-93.75e6, rel=REL)


# 7
def test_cantilever_mixed_input_units():
    """Case 1 in other units: 1 kN = 1000 N, 500 mm = 0.5 m,
    200000 MPa = 200e9 Pa, 106666.67 mm^4 = 1.0667e-7 m^4.
    Same answers as tests 2 and 3."""
    result = cantilever_tip_load(
        P=Q_(1, "kN"),
        L=Q_(500, "mm"),
        E=Q_(200000, "MPa"),
        I=Q_(106666.67, "mm**4"),
    )
    assert result.tip_deflection.to("m").magnitude == pytest.approx(-1.9531e-3, rel=REL)
    assert result.wall_moment.to("N*m").magnitude == pytest.approx(-500, rel=REL)


# 8
def test_cantilever_output_units_are_metres():
    result = cantilever_tip_load(**case1_inputs())
    assert result.tip_deflection.units == ureg.meter


# 9
def test_cantilever_deflection_scales_with_length_cubed():
    """delta ~ L^3, so doubling L multiplies delta by 2^3 = 8."""
    base = cantilever_tip_load(**case1_inputs())
    doubled_inputs = case1_inputs()
    doubled_inputs["L"] = Q_(1.0, "m")
    doubled = cantilever_tip_load(**doubled_inputs)
    ratio = (doubled.tip_deflection / base.tip_deflection).to("").magnitude
    assert ratio == pytest.approx(8.000, rel=REL)


# 10
def test_bare_float_load_rejected():
    inputs = case1_inputs()
    inputs["P"] = 1000.0
    with pytest.raises(TypeError):
        cantilever_tip_load(**inputs)


# 11
def test_load_with_wrong_dimension_rejected():
    inputs = case1_inputs()
    inputs["P"] = Q_(1000, "Pa")
    with pytest.raises(ValueError):
        cantilever_tip_load(**inputs)


# 12
NON_POSITIVE_UNITS = {"P": "N", "L": "m", "E": "Pa", "I": "m**4", "c": "m"}


@pytest.mark.parametrize("bad", [0, -1])
@pytest.mark.parametrize("name", ["P", "L", "E", "I"])
def test_cantilever_non_positive_input_rejected(name, bad):
    inputs = case1_inputs()
    inputs[name] = Q_(bad, NON_POSITIVE_UNITS[name])
    with pytest.raises(ValueError):
        cantilever_tip_load(**inputs)


@pytest.mark.parametrize("bad", [0, -1])
@pytest.mark.parametrize("name", ["P", "L", "E", "I", "c"])
def test_simply_supported_non_positive_input_rejected(name, bad):
    inputs = case2_inputs()
    inputs[name] = Q_(bad, NON_POSITIVE_UNITS[name])
    with pytest.raises(ValueError):
        simply_supported_central_load(**inputs)


@pytest.mark.parametrize("bad", [0, -1])
@pytest.mark.parametrize("name", ["b", "h"])
def test_rectangular_non_positive_input_rejected(name, bad):
    inputs = {"b": Q_(20, "mm"), "h": Q_(40, "mm")}
    inputs[name] = Q_(bad, "mm")
    with pytest.raises(ValueError):
        rectangular_second_moment(**inputs)


# 13
def test_cantilever_large_deflection_warns_and_returns():
    """E = 0.2 GPa is 1000x lower than case 1, so delta = 1000 * 1.9531e-3
    = 1.9531 m, delta / L = 1.9531 / 0.5 = 3.9 > 0.1."""
    inputs = case1_inputs()
    inputs["E"] = Q_(0.2, "GPa")
    with pytest.warns(UserWarning, match="small-deflection"):
        result = cantilever_tip_load(**inputs)
    assert result.tip_deflection.to("m").magnitude == pytest.approx(-1.9531, rel=REL)


def test_simply_supported_large_deflection_warns_and_returns():
    """Extra test (agreed with owner): E = 0.2 GPa, so delta = 1000 * 1.9531e-3
    = 1.9531 m, delta / L = 1.9531 / 1.0 = 1.95 > 0.1."""
    inputs = case2_inputs()
    inputs["E"] = Q_(0.2, "GPa")
    with pytest.warns(UserWarning, match="small-deflection"):
        result = simply_supported_central_load(**inputs)
    assert result.max_deflection.to("m").magnitude == pytest.approx(-1.9531, rel=REL)


# 14
def test_no_warning_at_oracle_cases():
    """Case 1: delta / L = 1.9531e-3 / 0.5 = 0.0039. Case 2: 0.0020. Both < 0.1."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        cantilever_tip_load(**case1_inputs())
        simply_supported_central_load(**case2_inputs())


# ---------------------------------------------------------------------------
# Part 2: profiles along the span (spec tests 15 to 25)
# E I = 200e9 * 1.0667e-7 = 21333 N m^2.
# With n_points = 101, x = L/4 is index 25 and x = L/2 is index 50.
# ---------------------------------------------------------------------------
from ecosystem.beams import (  # noqa: E402
    BeamProfile,
    cantilever_tip_load_profile,
    simply_supported_central_load_profile,
)

ZERO_ABS = 1e-12
QUARTER = 25
MID = 50


def case2_profile_inputs():
    """Case 2 without c, which the profile does not need."""
    inputs = case2_inputs()
    del inputs["c"]
    return inputs


def _si(quantity, unit):
    return quantity.to(unit).magnitude


# 15
def test_cantilever_profile_ends():
    """v(0) = 0 (fixed end). v(L) = -1000 * 0.5^3 / (3 * 21333) = -1.9531e-3 m.
    M(0) = -P L = -1000 * 0.5 = -500 N m. M(L) = -P (L - L) = 0."""
    profile = cantilever_tip_load_profile(**case1_inputs())
    v = _si(profile.deflection, "m")
    m = _si(profile.moment, "N*m")
    assert v[0] == pytest.approx(0, abs=ZERO_ABS)
    assert v[-1] == pytest.approx(-1.9531e-3, rel=REL)
    assert m[0] == pytest.approx(-500, rel=REL)
    assert m[-1] == pytest.approx(0, abs=ZERO_ABS)


# 16
def test_cantilever_profile_mid_span():
    """x = 0.25 m: v = -1000 * 0.25^2 * (1.5 - 0.25) / (6 * 21333)
    = -78.125 / 128000 = -6.1035e-4 m. M = -1000 * (0.5 - 0.25) = -250 N m."""
    profile = cantilever_tip_load_profile(**case1_inputs())
    assert _si(profile.x, "m")[MID] == pytest.approx(0.25, rel=REL)
    assert _si(profile.deflection, "m")[MID] == pytest.approx(-6.1035e-4, rel=REL)
    assert _si(profile.moment, "N*m")[MID] == pytest.approx(-250, rel=REL)


# 17
def test_cantilever_profile_matches_part1():
    """v(L) from the curve must equal the Part 1 tip deflection."""
    profile = cantilever_tip_load_profile(**case1_inputs())
    result = cantilever_tip_load(**case1_inputs())
    assert _si(profile.deflection, "m")[-1] == pytest.approx(
        _si(result.tip_deflection, "m"), rel=REL
    )


# 18
def test_simply_supported_profile_ends_and_centre():
    """v(0) = v(L) = 0 (supports). v(L/2) = -2000 * 1^3 / (48 * 21333)
    = -1.9531e-3 m. M(0) = M(L) = 0. M(L/2) = 2000 * 1.0 / 4 = +500 N m."""
    profile = simply_supported_central_load_profile(**case2_profile_inputs())
    v = _si(profile.deflection, "m")
    m = _si(profile.moment, "N*m")
    assert v[0] == pytest.approx(0, abs=ZERO_ABS)
    assert v[-1] == pytest.approx(0, abs=ZERO_ABS)
    assert v[MID] == pytest.approx(-1.9531e-3, rel=REL)
    assert m[0] == pytest.approx(0, abs=ZERO_ABS)
    assert m[-1] == pytest.approx(0, abs=ZERO_ABS)
    assert m[MID] == pytest.approx(500, rel=REL)


# 19
def test_simply_supported_profile_quarter_span():
    """x = 0.25 m: v = -2000 * 0.25 * (3 * 1^2 - 4 * 0.25^2) / (48 * 21333)
    = -500 * 2.75 / 1.024e6 = -1.3428e-3 m. M = 2000 * 0.25 / 2 = +250 N m."""
    profile = simply_supported_central_load_profile(**case2_profile_inputs())
    assert _si(profile.x, "m")[QUARTER] == pytest.approx(0.25, rel=REL)
    assert _si(profile.deflection, "m")[QUARTER] == pytest.approx(-1.3428e-3, rel=REL)
    assert _si(profile.moment, "N*m")[QUARTER] == pytest.approx(250, rel=REL)


# 20
def test_simply_supported_profile_symmetric():
    """Central load on a symmetric span: v(x) = v(L - x), M(x) = M(L - x)."""
    profile = simply_supported_central_load_profile(**case2_profile_inputs())
    v = _si(profile.deflection, "m")
    m = _si(profile.moment, "N*m")
    assert list(v) == pytest.approx(list(v[::-1]), rel=REL, abs=ZERO_ABS)
    assert list(m) == pytest.approx(list(m[::-1]), rel=REL, abs=ZERO_ABS)


# 21
def test_simply_supported_profile_matches_part1():
    """The most negative v on the curve is at x = L/2 and equals the Part 1
    max deflection."""
    profile = simply_supported_central_load_profile(**case2_profile_inputs())
    result = simply_supported_central_load(**case2_inputs())
    v = _si(profile.deflection, "m")
    assert v.argmin() == MID
    assert v.min() == pytest.approx(_si(result.max_deflection, "m"), rel=REL)


# 22
@pytest.mark.parametrize(
    "func, inputs",
    [
        (cantilever_tip_load_profile, case1_inputs),
        (simply_supported_central_load_profile, case2_profile_inputs),
    ],
)
def test_profile_units_and_shape(func, inputs):
    profile = func(**inputs(), n_points=11)
    assert isinstance(profile, BeamProfile)
    assert profile.x.units == ureg.meter
    assert profile.deflection.units == ureg.meter
    assert profile.moment.units == ureg.newton * ureg.meter
    assert profile.x.magnitude.shape == (11,)
    assert profile.deflection.magnitude.shape == (11,)
    assert profile.moment.magnitude.shape == (11,)
    assert isinstance(profile.title, str) and profile.title


# 23
PROFILE_FUNCS = [
    (cantilever_tip_load_profile, case1_inputs),
    (simply_supported_central_load_profile, case2_profile_inputs),
]


@pytest.mark.parametrize("func, inputs", PROFILE_FUNCS)
@pytest.mark.parametrize("bad", [2, 4, 1])
def test_profile_bad_n_points_value(func, inputs, bad):
    with pytest.raises(ValueError):
        func(**inputs(), n_points=bad)


@pytest.mark.parametrize("func, inputs", PROFILE_FUNCS)
@pytest.mark.parametrize("bad", [101.0, True])
def test_profile_bad_n_points_type(func, inputs, bad):
    with pytest.raises(TypeError):
        func(**inputs(), n_points=bad)


# 24
@pytest.mark.parametrize("func, inputs", PROFILE_FUNCS)
@pytest.mark.parametrize("bad", [0, -1])
@pytest.mark.parametrize("name", ["P", "L", "E", "I"])
def test_profile_non_positive_input_rejected(func, inputs, name, bad):
    kwargs = inputs()
    kwargs[name] = Q_(bad, NON_POSITIVE_UNITS[name])
    with pytest.raises(ValueError):
        func(**kwargs)


# 25
@pytest.mark.parametrize("func, inputs", PROFILE_FUNCS)
def test_profile_large_deflection_warns(func, inputs):
    """E = 0.2 GPa gives max |v| = 1.9531 m. Case 1: / 0.5 = 3.9.
    Case 2: / 1.0 = 1.95. Both > 0.1."""
    kwargs = inputs()
    kwargs["E"] = Q_(0.2, "GPa")
    with pytest.warns(UserWarning, match="small-deflection"):
        func(**kwargs)


def test_profile_no_warning_at_oracle_cases():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        cantilever_tip_load_profile(**case1_inputs())
        simply_supported_central_load_profile(**case2_profile_inputs())
