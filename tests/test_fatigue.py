"""Tests for ecosystem.fatigue. Spec: docs/specs/project-05-fatigue.md, Part C (v1.3).

Equations: Shigley 11th ed., owner-verified 2026-12-18.
- Criteria (Eqs. 6-41 to 6-52), Langer (Eq. 6-43), compressive mean (Eq. 6-42).
- S-N line (Eqs. 6-12 to 6-15): a = (f Sut)^2 / Se, b = -(1/3) log10(f Sut / Se),
  N = (sigma_rev / a)^(1/b).
- Equivalent reversed stress (Eqs. 6-59 to 6-62), Miner (Eq. 6-69).

Oracle case 8 / 21 criteria: sa 100, sm 150, Se 200, Sut 500, Sy 450 MPa.
    Goodman   1/(0.5 + 0.3) = 1.2500
    Soderberg 1/(0.5 + 0.3333) = 1.2000
    Gerber    0.5(500/150)^2(0.5)[-1 + sqrt(1 + (2 x 150 x 200 / (500 x 100))^2)] = 1.5612
    ASME      1/sqrt(0.25 + 0.1111) = 1.6641
    Langer    450/250 = 1.8000
Oracle case 22: Sut 600, Se 200 MPa, f 0.9.
    a = 540^2 / 200 = 1458 MPa; b = -(1/3) log10(2.7) = -0.143788
    N(350) = (350/1458)^(1/b) = 20,405; N(300) = 59,613
    Goodman: 200 / (1 - 150/600) = 266.67 MPa, N = 135,235
    Miner: 5,000/20,405 + 10,000/59,613 = 0.24503 + 0.16775 = 0.41278
Textbook cases 52 and 54 (Shigley 11th ed. Examples 6-2, 6-15, 6-18, p. 354)
are checked against exact values (rel 1e-3) and the book's rounded answers
(rel 1e-2).

Owner decisions 2026-12-18 (not in spec v1.3): sn_curve raises ValueError when
f Sut <= Se; fatigue_strength_fraction does not warn at exactly 500 or 1400 MPa.
"""
import dataclasses
import math
import warnings

import pytest

from ecosystem.fatigue import (
    FatigueSafety,
    FluctuatingStress,
    SNCurve,
    cycles_to_failure,
    equivalent_reversed_stress,
    fatigue_strength,
    fatigue_strength_fraction,
    from_max_min,
    miner_damage,
    sae_fatigue_strength_coefficient,
    safety_factors,
    sn_curve,
    von_mises_amplitudes,
    walker_gamma_steel,
)
from ecosystem.units import Q_

REL = 1e-3
BOOK_REL = 1e-2


def mpa(x):
    return Q_(x, "MPa")


def ksi(x):
    return Q_(x, "ksi")


@pytest.fixture
def no_warnings():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        yield


def case21(criterion="goodman", sa=100, sm=150, se=200, sut=500, sy=450) -> FatigueSafety:
    return safety_factors(mpa(sa), mpa(sm), se=mpa(se), sut=mpa(sut), sy=mpa(sy), criterion=criterion)


@pytest.fixture
def case22() -> SNCurve:
    return sn_curve(sut=mpa(600), se=mpa(200), f=0.9)


# C1 to C5: safety factors --------------------------------------------------------


def test_c1_oracle_case8_goodman(no_warnings):
    """1/n = 100/200 + 150/500 = 0.8, n = 1.25. Sy 450 MPa (case 21); Langer 1.8
    does not govern."""
    r = case21("goodman")
    assert r.goodman == pytest.approx(1.25, rel=REL)
    assert r.governing_fatigue == "goodman"
    assert r.n_fatigue == r.goodman
    assert r.n_governing == r.goodman


def test_c2_case21_all_criteria(no_warnings):
    """Goodman 1.2500, Soderberg 1.2000, Gerber 1.5612, ASME 1.6641, Langer 1.8000."""
    r = case21("gerber")
    assert r.goodman == pytest.approx(1.2500, rel=REL)
    assert r.soderberg == pytest.approx(1.2000, rel=REL)
    assert r.gerber == pytest.approx(1.5612, rel=REL)
    assert r.asme_elliptic == pytest.approx(1.6641, rel=REL)
    assert r.langer == pytest.approx(1.8000, rel=REL)
    assert r.n_fatigue == r.gerber
    assert r.n_governing == r.gerber


@pytest.mark.parametrize("criterion", ["goodman", "soderberg", "gerber", "asme_elliptic"])
def test_c2_selected_criterion(no_warnings, criterion):
    r = case21(criterion)
    assert r.governing_fatigue == criterion
    assert r.n_fatigue == getattr(r, criterion)


def test_c3_gerber_self_check(no_warnings):
    """Gerber parabola: n sa/Se + (n sm/Sut)^2 = 1."""
    n = case21().gerber
    assert n * 100 / 200 + (n * 150 / 500) ** 2 == pytest.approx(1.0, rel=1e-9)


def test_c4_ordering(no_warnings):
    r = case21()
    assert r.soderberg <= r.goodman <= r.gerber


def test_c5_zero_mean(no_warnings):
    """sm = 0: every fatigue criterion gives Se/sa = 200/100 = 2.0; Langer 450/100 = 4.5."""
    r = case21(sm=0)
    for n in (r.goodman, r.soderberg, r.gerber, r.asme_elliptic):
        assert n == pytest.approx(2.0, rel=1e-12)
    assert r.langer == pytest.approx(4.5, rel=REL)


def test_zero_alternating_mean_only():
    """sa = 0, sm 150: Goodman 500/150 = 3.3333, Soderberg 450/150 = 3.0,
    Gerber (limit sa -> 0) Sut/sm = 3.3333, ASME Sy/sm = 3.0, Langer 450/150 = 3.0.
    Langer 3.0 < Goodman 3.3333, so first-cycle yield governs."""
    with pytest.warns(UserWarning, match="first-cycle yield governs"):
        r = case21(sa=0)
    assert r.goodman == pytest.approx(3.3333, rel=REL)
    assert r.soderberg == pytest.approx(3.0, rel=REL)
    assert r.gerber == pytest.approx(3.3333, rel=REL)
    assert r.asme_elliptic == pytest.approx(3.0, rel=REL)
    assert r.langer == pytest.approx(3.0, rel=REL)


def test_zero_stress_is_infinite(no_warnings):
    r = case21(sa=0, sm=0)
    for n in (r.goodman, r.soderberg, r.gerber, r.asme_elliptic, r.langer, r.n_governing):
        assert n == math.inf


def test_langer_governs_warns():
    """sa 20, sm 400: Goodman 1/(20/200 + 400/500) = 1/0.9 = 1.1111;
    Langer 450/420 = 1.07143 < 1.1111, so first-cycle yield governs."""
    with pytest.warns(UserWarning, match="first-cycle yield governs"):
        r = case21("goodman", sa=20, sm=400)
    assert r.goodman == pytest.approx(1.1111, rel=REL)
    assert r.langer == pytest.approx(1.07143, rel=REL)
    assert r.n_governing == r.langer


# C15: compressive mean -----------------------------------------------------------


def test_c15_compressive_mean():
    """sm -100, sa 100, Se 200 (Eq. 6-42): every fatigue criterion = 200/100 = 2.0;
    Langer (Eq. 6-43) = 450/(100 + 100) = 2.25."""
    with pytest.warns(UserWarning, match="compressive mean"):
        r = case21("gerber", sm=-100)
    for n in (r.goodman, r.soderberg, r.gerber, r.asme_elliptic):
        assert n == pytest.approx(2.0, rel=1e-12)
    assert r.langer == pytest.approx(2.25, rel=REL)
    assert r.n_fatigue == pytest.approx(2.0, rel=1e-12)
    assert r.n_governing == pytest.approx(2.0, rel=1e-12)


# C6 to C11: S-N line, life, Miner -----------------------------------------------


def test_c6_case22_sn_curve(no_warnings, case22):
    """a = (0.9 x 600)^2 / 200 = 1458 MPa; b = -(1/3) log10(540/200) = -0.143788."""
    assert str(case22.a.units) == "pascal"
    assert case22.a.magnitude == pytest.approx(1458e6, rel=REL)
    assert case22.b == pytest.approx(-0.143788, rel=REL)
    assert case22.f == 0.9
    assert case22.se.magnitude == pytest.approx(200e6, rel=1e-12)
    assert case22.sut.magnitude == pytest.approx(600e6, rel=1e-12)


def test_c7_case22_life(no_warnings, case22):
    """N = (350/1458)^(1/-0.143788) = 20,405 cycles."""
    assert cycles_to_failure(case22, mpa(350)) == pytest.approx(20405, rel=REL)


def test_c8_case22_goodman_equivalent(no_warnings, case22):
    """sigma_rev = 200 / (1 - 150/600) = 266.67 MPa; N = 135,235."""
    s = equivalent_reversed_stress(mpa(200), mpa(150), method="goodman", sut=mpa(600))
    assert str(s.units) == "pascal"
    assert s.magnitude == pytest.approx(266.67e6, rel=REL)
    assert cycles_to_failure(case22, s) == pytest.approx(135235, rel=REL)


def test_fatigue_strength_line_end_points(no_warnings, case22):
    """By construction Sf(10^3) = f Sut = 540 MPa and Sf(10^6) = Se = 200 MPa.
    Beyond 10^6 Sf = Se."""
    assert fatigue_strength(case22, 1e3).magnitude == pytest.approx(540e6, rel=1e-9)
    assert fatigue_strength(case22, 1e6).magnitude == pytest.approx(200e6, rel=1e-9)
    assert fatigue_strength(case22, 1e8).magnitude == pytest.approx(200e6, rel=1e-12)


def test_fatigue_strength_low_cycle_warns(case22):
    """N = 100: Sf = 1458 x 100^-0.143788 = 754.6 MPa, with a warning."""
    with pytest.warns(UserWarning, match="low-cycle"):
        sf = fatigue_strength(case22, 100)
    assert sf.magnitude == pytest.approx(1458e6 * 100**-0.143788, rel=REL)


def test_fatigue_strength_inverts_life(no_warnings, case22):
    n = cycles_to_failure(case22, mpa(350))
    assert fatigue_strength(case22, n).magnitude == pytest.approx(350e6, rel=1e-9)


def test_c9_case22_miner(no_warnings, case22):
    """D = 5,000/20,405 + 10,000/59,613 = 0.24503 + 0.16775 = 0.41278."""
    n350 = cycles_to_failure(case22, mpa(350))
    n300 = cycles_to_failure(case22, mpa(300))
    assert n300 == pytest.approx(59613, rel=REL)
    assert miner_damage([(5000, n350), (10000, n300)]) == pytest.approx(0.41278, rel=REL)


def test_c10_infinite_life(no_warnings, case22):
    """150 MPa < Se 200 MPa: N = inf, contributes 0 to Miner. Exactly Se is also inf."""
    assert cycles_to_failure(case22, mpa(150)) == math.inf
    assert cycles_to_failure(case22, mpa(200)) == math.inf
    assert cycles_to_failure(case22, mpa(0)) == math.inf
    n350 = cycles_to_failure(case22, mpa(350))
    assert miner_damage([(5000, n350), (1e9, math.inf)]) == pytest.approx(
        5000 / 20405.46, rel=REL
    )


def test_c11_low_cycle_warning(case22):
    """600 MPa: N = (600/1458)^(1/b) = 480.59 < 10^3, warns.
    500 MPa: N = 1708, no warning."""
    with pytest.warns(UserWarning, match="low-cycle"):
        n = cycles_to_failure(case22, mpa(600))
    assert n == pytest.approx(480.59, rel=REL)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert cycles_to_failure(case22, mpa(500)) == pytest.approx(1708, rel=REL)


def test_miner_failure_warns():
    """D = 30,000 / 20,405 = 1.4702 >= 1, predicted failure."""
    with pytest.warns(UserWarning, match="predicted failure"):
        d = miner_damage([(30000, 20405.46)])
    assert d == pytest.approx(1.4702, rel=REL)


def test_miner_scatter_documented():
    """Shigley Eq. 6-68 scatter (0.7 < c < 2.2) is stated in the docstring."""
    assert "2.2" in miner_damage.__doc__ and "0.7" in miner_damage.__doc__


# C8b to C8d: equivalent reversed stress, four methods ------------------------------


@pytest.mark.parametrize(
    "method, kwargs, exact_ksi, book_ksi, life",
    [
        # 48 / (1 - 24/100) = 63.158 ksi
        ("goodman", {"sut": ksi(100)}, 63.158, 63, 14227),
        # 48 / (1 - 24/150) = 57.143 ksi
        ("morrow", {"sigma_f": ksi(150)}, 57.143, 57, 36124),
        # sqrt(72 x 48) = 58.788 ksi
        ("swt", {}, 58.788, 59, 27736),
        # 72^0.26 x 48^0.74 = 53.337 ksi
        ("walker", {"gamma": 0.74}, 53.337, 53, 68631),
    ],
)
def test_c8b_case52_example_6_15(no_warnings, method, kwargs, exact_ksi, book_ksi, life):
    """Shigley Ex. 6-15: sa 48, sm 24, Sut 100, Se 40 ksi, f 0.84.
    a = 84^2/40 = 176.4 ksi, b = -(1/3) log10(2.1) = -0.107406.
    Book lives differ by up to 6% because the book rounds sigma_ar first."""
    curve = sn_curve(sut=ksi(100), se=ksi(40), f=0.84)
    assert curve.a.to("ksi").magnitude == pytest.approx(176.4, rel=REL)
    assert curve.b == pytest.approx(-0.107406, rel=REL)
    s = equivalent_reversed_stress(ksi(48), ksi(24), method=method, **kwargs)
    assert s.to("ksi").magnitude == pytest.approx(exact_ksi, rel=REL)
    assert s.to("ksi").magnitude == pytest.approx(book_ksi, rel=BOOK_REL)
    assert cycles_to_failure(curve, s) == pytest.approx(life, rel=REL)


def test_c8c_helpers(no_warnings):
    """sigma_f' = 600 + 345 = 945 MPa; gamma = -0.0002 x 600 + 0.8818 = 0.7618."""
    sf = sae_fatigue_strength_coefficient(mpa(600))
    assert str(sf.units) == "pascal"
    assert sf.magnitude == pytest.approx(945e6, rel=REL)
    assert walker_gamma_steel(mpa(600)) == pytest.approx(0.7618, rel=REL)


def test_walker_gamma_outside_range_warns():
    """Sut 5000 MPa: gamma = -0.0002 x 5000 + 0.8818 = -0.1182, outside (0, 1]."""
    with pytest.warns(UserWarning, match="gamma"):
        assert walker_gamma_steel(mpa(5000)) == pytest.approx(-0.1182, rel=REL)


@pytest.mark.parametrize(
    "method, kwargs",
    [
        ("morrow", {}),  # missing sigma_f
        ("swt", {"sut": mpa(600)}),  # unused sut
        ("goodman", {}),  # missing sut
        ("goodman", {"sut": mpa(600), "sigma_f": mpa(945)}),  # unused sigma_f
        ("goodman", {"sut": mpa(600), "gamma": 0.7}),  # unused gamma
        ("morrow", {"sigma_f": mpa(945), "sut": mpa(600)}),  # unused sut
        ("walker", {}),  # missing gamma
        ("walker", {"gamma": 0.7, "sut": mpa(600)}),  # unused sut
        ("swt", {"gamma": 0.7}),  # unused gamma
    ],
)
def test_c8d_method_arguments(method, kwargs):
    with pytest.raises(ValueError, match=method):
        equivalent_reversed_stress(mpa(200), mpa(150), method=method, **kwargs)


def test_walker_gamma_one_is_sa(no_warnings):
    """gamma = 1: (sm + sa)^0 sa^1 = sa = 200 MPa."""
    s = equivalent_reversed_stress(mpa(200), mpa(150), method="walker", gamma=1.0)
    assert s.magnitude == pytest.approx(200e6, rel=1e-12)


@pytest.mark.parametrize(
    "method, kwargs", [("goodman", {"sut": mpa(600)}), ("morrow", {"sigma_f": mpa(945)})]
)
def test_compressive_mean_goodman_morrow_return_sa(method, kwargs):
    """sm < 0: Goodman and Morrow return sa (Eq. 6-42 consistency), with a warning."""
    with pytest.warns(UserWarning, match="compressive mean"):
        s = equivalent_reversed_stress(mpa(100), mpa(-50), method=method, **kwargs)
    assert s.magnitude == pytest.approx(100e6, rel=1e-12)


def test_compressive_mean_swt_walker_as_written(no_warnings):
    """sa 100, sm -50: SWT sqrt(50 x 100) = 70.711 MPa;
    Walker (gamma 0.5) 50^0.5 x 100^0.5 = 70.711 MPa."""
    swt = equivalent_reversed_stress(mpa(100), mpa(-50), method="swt")
    walker = equivalent_reversed_stress(mpa(100), mpa(-50), method="walker", gamma=0.5)
    assert swt.magnitude == pytest.approx(70.711e6, rel=REL)
    assert walker.magnitude == pytest.approx(70.711e6, rel=REL)


# C8e to C8g: textbook case 54 ------------------------------------------------------


def test_c8e_case54_example_6_2(no_warnings):
    """Ex 6-2: Sut 90, Se 45 ksi, f 0.86. a = 77.4^2/45 = 133.13 ksi;
    b = -(1/3) log10(1.72) = -0.078509; Sf(10^4) = 64.600 ksi [book 65];
    N at 55 ksi = (55/133.13)^(1/b) = 77,614 [book 77,500]."""
    curve = sn_curve(sut=ksi(90), se=ksi(45), f=0.86)
    assert curve.a.to("ksi").magnitude == pytest.approx(133.13, rel=REL)
    assert curve.b == pytest.approx(-0.078509, rel=REL)
    sf = fatigue_strength(curve, 1e4).to("ksi").magnitude
    assert sf == pytest.approx(64.600, rel=REL)
    assert sf == pytest.approx(65, rel=BOOK_REL)
    n = cycles_to_failure(curve, ksi(55))
    assert n == pytest.approx(77614, rel=REL)
    assert n == pytest.approx(77500, rel=BOOK_REL)


def test_c8f_case54_example_6_18(no_warnings):
    """Ex 6-18: Sut 151, Se 67.5 ksi, f 0.795, Morrow with sigma_f' = 201 ksi.
    a = (0.795 x 151)^2 / 67.5 = 213.49 ksi; b = -0.083347.
    Cycle 1: sa 70, sm 10: 70/(1 - 10/201) = 73.665 ksi, N = 350,421 [book 351,000].
    Cycle 2: sa 10, sm 50: 10/(1 - 50/201) = 13.311 ksi < Se, N = inf.
    D per block = 1/350,421; blocks to failure = 350,421."""
    curve = sn_curve(sut=ksi(151), se=ksi(67.5), f=0.795)
    assert curve.a.to("ksi").magnitude == pytest.approx(213.49, rel=REL)
    assert curve.b == pytest.approx(-0.083347, rel=REL)
    s1 = equivalent_reversed_stress(ksi(70), ksi(10), method="morrow", sigma_f=ksi(201))
    s2 = equivalent_reversed_stress(ksi(10), ksi(50), method="morrow", sigma_f=ksi(201))
    assert s1.to("ksi").magnitude == pytest.approx(73.665, rel=REL)
    assert s2.to("ksi").magnitude == pytest.approx(13.311, rel=REL)
    n1 = cycles_to_failure(curve, s1)
    n2 = cycles_to_failure(curve, s2)
    assert n1 == pytest.approx(350421, rel=REL)
    assert n1 == pytest.approx(351000, rel=BOOK_REL)
    assert n2 == math.inf
    d_block = miner_damage([(1, n1), (1, n2)])
    assert 1 / d_block == pytest.approx(350421, rel=REL)


def test_c8g_case54_page_354(no_warnings):
    """Sut 80, Se 40 ksi, f 0.9: a = 72^2/40 = 129.6 ksi; b = -(1/3) log10(1.8) = -0.085091;
    N at 60 ksi = 8,522 [book 8,520]."""
    curve = sn_curve(sut=ksi(80), se=ksi(40), f=0.9)
    assert curve.a.to("ksi").magnitude == pytest.approx(129.6, rel=REL)
    assert curve.b == pytest.approx(-0.085091, rel=REL)
    n = cycles_to_failure(curve, ksi(60))
    assert n == pytest.approx(8522, rel=REL)
    assert n == pytest.approx(8520, rel=BOOK_REL)


# C12, C13: fluctuating stress -------------------------------------------------------


def test_c12_from_max_min(no_warnings):
    """max 250, min -50: sa = 300/2 = 150, sm = 200/2 = 100 MPa, R = -50/250 = -0.2."""
    r = from_max_min(mpa(250), mpa(-50))
    assert isinstance(r, FluctuatingStress)
    assert str(r.sigma_a.units) == "pascal"
    assert r.sigma_a.magnitude == pytest.approx(150e6, rel=REL)
    assert r.sigma_m.magnitude == pytest.approx(100e6, rel=REL)
    assert r.sigma_max.magnitude == pytest.approx(250e6, rel=REL)
    assert r.sigma_min.magnitude == pytest.approx(-50e6, rel=REL)
    assert r.stress_ratio == pytest.approx(-0.2, rel=REL)


def test_c13_fully_reversed(no_warnings):
    """max 100, min -100: sa 100, sm 0, R = -1."""
    r = from_max_min(mpa(100), mpa(-100))
    assert r.sigma_a.magnitude == pytest.approx(100e6, rel=REL)
    assert r.sigma_m.magnitude == 0.0
    assert r.stress_ratio == -1.0


def test_stress_ratio_nan_when_max_zero(no_warnings):
    """max 0, min -100: sa 50, sm -50, R undefined (nan)."""
    r = from_max_min(mpa(0), mpa(-100))
    assert math.isnan(r.stress_ratio)
    assert r.sigma_m.magnitude == pytest.approx(-50e6, rel=REL)


# C14: von Mises --------------------------------------------------------------------


def test_c14_von_mises(no_warnings):
    """sigma_a' = sqrt((1.8 x 50)^2 + 3 (1.5 x 30)^2) = sqrt(8100 + 6075) = 119.06 MPa.
    sigma_m' with sm 40, tm 20: sqrt(72^2 + 3 x 30^2) = sqrt(5184 + 2700) = 88.792 MPa."""
    sa_vm, sm_vm = von_mises_amplitudes(
        sigma_a=mpa(50), sigma_m=mpa(40), tau_a=mpa(30), tau_m=mpa(20), kf_sigma=1.8, kfs_tau=1.5
    )
    assert str(sa_vm.units) == "pascal"
    assert sa_vm.magnitude == pytest.approx(119.06e6, rel=REL)
    assert sm_vm.magnitude == pytest.approx(88.792e6, rel=REL)


def test_von_mises_keyword_only():
    with pytest.raises(TypeError):
        von_mises_amplitudes(mpa(50), mpa(40), mpa(30), mpa(20), 1.8, 1.5)


# C16: f helper ---------------------------------------------------------------------


@pytest.mark.parametrize(
    "sut, expected",
    [
        (600, 0.8680),  # 1.06 - 0.246 + 0.054
        (1000, 0.8000),  # 1.06 - 0.41 + 0.15
        (1400, 0.7800),  # 1.06 - 0.574 + 0.294; range end, no warning (owner decision)
        (500, 0.8925),  # 1.06 - 0.205 + 0.0375; range end, no warning
    ],
)
def test_c16_f_helper(no_warnings, sut, expected):
    assert fatigue_strength_fraction(mpa(sut)) == pytest.approx(expected, rel=REL)


@pytest.mark.parametrize("sut, expected", [(450, 0.905875), (1500, 0.7825)])
def test_c16_f_helper_outside_range_warns(sut, expected):
    with pytest.warns(UserWarning, match="500 to 1400 MPa"):
        assert fatigue_strength_fraction(mpa(sut)) == pytest.approx(expected, rel=REL)


# C17: validation -------------------------------------------------------------------


def test_c17_from_max_min_order():
    with pytest.raises(ValueError, match="sigma_max"):
        from_max_min(mpa(-50), mpa(250))


@pytest.mark.parametrize(
    "kwargs, match",
    [
        ({"sa": -10}, "sigma_a"),
        ({"sy": 550}, "sy"),
        ({"se": 500}, "se"),
        ({"se": 600}, "se"),
        ({"se": 0}, "se"),
        ({"sut": -500}, "sut"),
        ({"sy": 0}, "sy"),
        ({"criterion": "morrow"}, "goodman.*soderberg.*gerber.*asme_elliptic"),
    ],
)
def test_c17_safety_factor_errors(kwargs, match):
    with pytest.raises(ValueError, match=match):
        case21(**kwargs)


def test_c17_criterion_required():
    with pytest.raises(TypeError):
        safety_factors(mpa(100), mpa(150), se=mpa(200), sut=mpa(500), sy=mpa(450))


@pytest.mark.parametrize(
    "kwargs, match",
    [
        ({"f": 0.0}, "f"),
        ({"f": 1.0}, "f"),
        ({"f": -0.1}, "f"),
        ({"f": float("nan")}, "f"),
        ({"se": mpa(600)}, "se"),
        ({"se": mpa(700)}, "se"),
        ({"f": 0.3}, "f Sut"),  # 0.3 x 600 = 180 MPa <= Se 200 MPa (owner decision)
    ],
)
def test_c17_sn_curve_errors(kwargs, match):
    args = {"sut": mpa(600), "se": mpa(200), "f": 0.9}
    args.update(kwargs)
    with pytest.raises(ValueError, match=match):
        sn_curve(**args)


@pytest.mark.parametrize("f", [True, "0.9", None])
def test_c17_sn_curve_f_type(f):
    with pytest.raises(TypeError):
        sn_curve(sut=mpa(600), se=mpa(200), f=f)


@pytest.mark.parametrize(
    "sa, sm, method, kwargs, match",
    [
        (200, 600, "goodman", {"sut": mpa(600)}, "sigma_m"),
        (200, 700, "goodman", {"sut": mpa(600)}, "sigma_m"),
        (200, 945, "morrow", {"sigma_f": mpa(945)}, "sigma_m"),
        (50, -60, "swt", {}, "sigma_max"),
        (50, -50, "walker", {"gamma": 0.7}, "sigma_max"),
        (200, 150, "walker", {"gamma": 0.0}, "gamma"),
        (200, 150, "walker", {"gamma": 1.1}, "gamma"),
        (200, 150, "walker", {"gamma": float("nan")}, "gamma"),
        (-10, 150, "swt", {}, "sigma_a"),
        (200, 150, "basquin", {}, "goodman.*morrow.*swt.*walker"),
    ],
)
def test_c17_equivalent_errors(sa, sm, method, kwargs, match):
    with pytest.raises(ValueError, match=match):
        equivalent_reversed_stress(mpa(sa), mpa(sm), method=method, **kwargs)


def test_c17_cycles_to_failure_errors(case22):
    with pytest.raises(ValueError, match="sigma_rev"):
        cycles_to_failure(case22, mpa(-10))
    with pytest.raises(TypeError):
        cycles_to_failure(case22, 350e6)


@pytest.mark.parametrize("n", [-1, 0, float("nan")])
def test_c17_fatigue_strength_cycle_errors(case22, n):
    with pytest.raises(ValueError, match="n_cycles"):
        fatigue_strength(case22, n)


def test_c17_fatigue_strength_bool(case22):
    with pytest.raises(TypeError):
        fatigue_strength(case22, True)


@pytest.mark.parametrize(
    "blocks, exc",
    [
        ([(-1, 1000)], ValueError),  # negative applied cycles
        ([(10, -1000)], ValueError),  # negative life
        ([(10, 0)], ValueError),  # zero life
        ([(float("nan"), 1000)], ValueError),
        ([(10, float("nan"))], ValueError),
        ([(float("inf"), 1000)], ValueError),  # applied cycles must be finite
        ([], ValueError),  # empty
        ([(True, 1000)], TypeError),
        ([(10, False)], TypeError),
        ([("10", 1000)], TypeError),
        ([(10,)], ValueError),  # not a pair
    ],
)
def test_c17_miner_errors(blocks, exc):
    with pytest.raises(exc):
        miner_damage(blocks)


@pytest.mark.parametrize(
    "kwargs, exc",
    [
        ({"sigma_a": mpa(-1)}, ValueError),
        ({"tau_a": mpa(-1)}, ValueError),
        ({"kf_sigma": 0.9}, ValueError),
        ({"kfs_tau": 0.5}, ValueError),
        ({"kf_sigma": float("inf")}, ValueError),
        ({"kf_sigma": True}, TypeError),
        ({"sigma_a": 50e6}, TypeError),
    ],
)
def test_c17_von_mises_errors(kwargs, exc):
    args = dict(sigma_a=mpa(50), sigma_m=mpa(40), tau_a=mpa(30), tau_m=mpa(20), kf_sigma=1.8, kfs_tau=1.5)
    args.update(kwargs)
    with pytest.raises(exc):
        von_mises_amplitudes(**args)


def test_c17_bare_float_type_errors():
    with pytest.raises(TypeError):
        safety_factors(100e6, mpa(150), se=mpa(200), sut=mpa(500), sy=mpa(450), criterion="goodman")
    with pytest.raises(TypeError):
        sn_curve(sut=600e6, se=mpa(200), f=0.9)
    with pytest.raises(TypeError):
        from_max_min(250e6, mpa(-50))
    with pytest.raises(TypeError):
        fatigue_strength_fraction(600.0)


# Frozen results ----------------------------------------------------------------------


def test_results_are_frozen(no_warnings, case22):
    with pytest.raises(dataclasses.FrozenInstanceError):
        case22.b = 0.0
    with pytest.raises(dataclasses.FrozenInstanceError):
        case21().goodman = 0.0
    with pytest.raises(dataclasses.FrozenInstanceError):
        from_max_min(mpa(250), mpa(-50)).sigma_a = mpa(1)
