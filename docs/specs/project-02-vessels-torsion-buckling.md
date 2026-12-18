# Spec: Project 2, pressure vessel, torsion and Euler buckling

Save as `docs/specs/project-02-vessels-torsion-buckling.md` in the repo.
Spec version: 1.3 (2026-12-18): source attributions corrected after verification;
new oracle cases 47 to 49 (Shigley Examples 3-11, 4-16, 4-18) with tests V1 to V3
(see "Version 1.3 additions" at the end of Part C). No change to existing code
behaviour.
Version 1.2 (2026-12-15): added RECOMMENDED_K_AISC to Part C. 1.1: Part A thin-wall warning tolerance (r/t >= 9.95 does not warn).

This spec has three parts. Run Claude Code **once per part**, in order, and
commit between runs so each diff stays small enough to review.

| Run | Part | Files the agent may create |
|-----|------|----------------------------|
| 1 | A: thin-wall cylinder | `src/ecosystem/vessels.py`, `tests/test_vessels.py` |
| 2 | B: circular sections and torsion | `src/ecosystem/sections.py`, `tests/test_sections.py`, `src/ecosystem/torsion.py`, `tests/test_torsion.py` |
| 3 | C: Euler buckling | `src/ecosystem/buckling.py`, `tests/test_buckling.py` |

Prompt for each run: "Implement Part X of docs/specs/project-02-vessels-torsion-buckling.md.
Follow the instructions for the agent in that file."

## Before run 1 (you, not the agent)
Paste the "Oracle additions" section at the bottom of this file into
`docs/oracle-cases.md` as cases 10 to 12, and commit. The agent must not edit
that file.

## Instructions for the agent
1. Read `CLAUDE.md`, `docs/conventions.md` and `docs/oracle-cases.md` first.
2. Implement **only the part named in the prompt**.
3. Before writing any code, restate the problem, list your assumptions, and list
   anything in this spec you find ambiguous. If something is ambiguous, stop and
   ask. Do not guess.
4. Write the test file first, then the module.
5. Run the tests with the agent test command in `CLAUDE.md`. All tests, old and
   new, must pass.
6. Do not edit `src/ecosystem/units.py`, `src/ecosystem/beams.py`, any existing
   test, or any oracle value. Do not add dependencies.
7. Change only the files listed for that part. Report the final test output and
   a short summary of any decisions you made that this spec did not cover.

## Rules common to all parts
- All physical inputs are Pint quantities from `ecosystem.units`. Validate each
  with `require_quantity(..., positive=True)` unless this spec says otherwise.
- All outputs are Pint quantities in SI base units (m, m^2, m^4, N, N m, Pa, rad).
- Results are returned as frozen dataclasses.
- Validity warnings are `UserWarning`. The function still returns the result.
  Each warning message names the check that failed and the value, for example
  "r/t = 5.0 is below 10; thin-wall assumption may not hold".
- Use `pytest.approx(..., rel=1e-3)` on SI magnitudes unless stated. Put the hand
  calculation for each oracle test in its docstring.
- Every judgement threshold gets a code comment saying where it comes from.

---

## Part A: thin-wall closed-end cylinder (`vessels.py`)

### Assumptions (put these in the module docstring)
1. Linear elastic, isotropic, homogeneous material. No yield check.
2. Thin wall: stress uniform through the thickness. Valid for r/t >= 10
   (limit from the owner's course notes, "Pressure Vessels: Combined
   Stresses", which use the inner radius; the owner chose to apply it to the
   mean radius, 2026-12-18).
3. Closed ends, so the axial stress comes from the pressure on the end caps.
4. Long cylinder: stresses are taken away from the heads and any openings.
   Discontinuity stresses at the heads are ignored.
5. Internal gauge pressure only. No external pressure, no self-weight, no
   fluid head.
6. `r` is the **mean** radius (mid-thickness).

### Sign conventions
- `p` is a positive magnitude of internal gauge pressure. Zero or negative
  raises `ValueError`.
- Stresses are signed, tension positive. Under internal pressure both are
  positive.
- Radial stress is not returned (it varies from -p to 0 and is neglected in
  thin-wall theory). Say so in the docstring.

### Interface
```python
@dataclass(frozen=True)
class ThinCylinderResult:
    hoop_stress: Quantity    # [pressure], signed, tension positive
    axial_stress: Quantity   # [pressure], signed, tension positive
    r_over_t: float          # dimensionless ratio, plain float

def thin_cylinder_stresses(p, r, t) -> ThinCylinderResult:
    """sigma_hoop = p r / t; sigma_axial = p r / (2 t)"""
```
Dimensions: `p` "[pressure]", `r` "[length]", `t` "[length]".

### Validity checks
- If `t >= 2 r`, the inner radius is zero or negative: raise `ValueError`.
- If `r / t < 10`, issue the thin-wall `UserWarning`, with a tolerance: any r/t
  that rounds to 10 at 2 significant figures counts as 10 and does not warn.
  So the warning fires only for `r / t < 9.95` (9.95 rounds half up to 10,
  9.94 rounds to 9.9). The tolerance also stops floating-point error at exactly
  10 from warning. Exactly 10 does not warn.

### Tests (write these first)
| # | Test | Inputs | Expected |
|---|------|--------|----------|
| A1 | Oracle case 3, hoop | p = 2 MPa, r = 0.5 m, t = 5 mm | +200 MPa |
| A2 | Oracle case 3, axial | same | +100 MPa |
| A3 | Hoop is twice axial | same | ratio 2.000 |
| A4 | r/t returned | same | 100.0 |
| A5 | Mixed units | p = 20 bar, r = 500 mm, t = 0.005 m | same as A1, A2 |
| A6 | Output units | case 3 | `hoop_stress` in Pa (check `.units`) |
| A7 | 1/t scaling | case 3 with t halved to 2.5 mm | hoop x 2.000 |
| A8 | Bare float rejected | p = 2e6 (float) | `TypeError` |
| A9 | Wrong dimension | p given in N | `ValueError` |
| A10 | Non-positive inputs | p, r, t each zero then negative (parametrise) | `ValueError` |
| A11 | Thick wall warns | p = 2 MPa, r = 50 mm, t = 10 mm (r/t = 5) | `UserWarning`; hoop = 10 MPa still returned |
| A12 | Boundary does not warn | r = 50 mm, t = 5 mm (r/t = 10.0) | no warning |
| A13 | No warning at oracle case | case 3 | no warning |
| A14 | Impossible geometry | r = 10 mm, t = 20 mm | `ValueError` |
| A15 | Tolerance, rounds to 10 | r = 49.8 mm, t = 5 mm (r/t = 9.96) | no warning |
| A16 | Tolerance, rounds below 10 | r = 49.7 mm, t = 5 mm (r/t = 9.94) | `UserWarning` |

Hand calcs:
- A1, A2: hoop = 2e6 x 0.5 / 0.005 = 200e6 Pa. Axial = 2e6 x 0.5 / (2 x 0.005) = 100e6 Pa.
- A11: hoop = 2e6 x 0.05 / 0.010 = 10e6 Pa.

### Out of scope
Thick-wall (Lamé), spheres, heads, external pressure, nozzle reinforcement,
code checks (ASME VIII, PD 5500, EN 13445), corrosion allowance, weld efficiency.

---

## Part B: circular sections and shaft torsion (`sections.py`, `torsion.py`)

### B1: `sections.py`
```python
@dataclass(frozen=True)
class CircularSection:
    d_outer: Quantity   # [length]
    d_inner: Quantity   # [length]; 0 m for a solid section
    area: Quantity      # [length]^2
    I: Quantity         # [length]^4, second moment about a diameter
    J: Quantity         # [length]^4, polar second moment
    r_gyration: Quantity  # [length], sqrt(I / A)

def solid_circle(d) -> CircularSection:
    """A = pi d^2 / 4; I = pi d^4 / 64; J = pi d^4 / 32"""

def hollow_circle(d_outer, d_inner) -> CircularSection:
    """A = pi (do^2 - di^2) / 4; I = pi (do^4 - di^4) / 64; J = 2 I"""
```
- `hollow_circle` raises `ValueError` if `d_inner >= d_outer`. `d_inner` must be
  positive; a solid section uses `solid_circle`.

Tests:
| # | Test | Inputs | Expected |
|---|------|--------|----------|
| S1 | Solid, d = 20 mm | | A = 3.1416e-4 m^2, I = 7.8540e-9 m^4, J = 1.5708e-8 m^4, r = 5.000e-3 m |
| S2 | Hollow, 40 / 30 mm | | A = 5.4978e-4 m^2, I = 8.5903e-8 m^4, J = 1.7181e-7 m^4 |
| S3 | J = 2 I | both above | exact to rel 1e-12 |
| S4 | Hollow tends to solid | d_outer = 20 mm, d_inner = 1 nm | matches S1 to rel 1e-6 |
| S5 | Bad hollow | d_inner = d_outer, and d_inner > d_outer | `ValueError` |
| S6 | Bare float, wrong dimension, non-positive | as in Part A | `TypeError` / `ValueError` |

Hand calcs: S1 I = pi x 0.02^4 / 64 = 7.854e-9 m^4; r = d/4 = 5 mm.
S2 J = pi (0.04^4 - 0.03^4) / 32 = pi x 1.75e-6 / 32 = 1.7181e-7 m^4.

### B2: `torsion.py`

#### Assumptions (module docstring)
1. Linear elastic, isotropic, homogeneous. No yield check.
2. Circular cross-section (solid or hollow), so plane sections stay plane and
   do not warp. Not valid for any other shape.
3. Prismatic shaft, constant torque along the length, no stress raisers
   (keyways, shoulders, holes).
4. Small twist.
5. Shear modulus `G` is an input. It is not derived from E and Poisson's ratio,
   so no hidden ν is assumed.

#### Sign conventions
- Torque `T` is a positive magnitude. Zero or negative raises `ValueError`.
- Shear stress and twist are returned as positive magnitudes. Twist is in
  radians; degrees are for display only. Say in the docstring that a signed
  convention (right-hand rule about +x) will be needed once loads are combined.

#### Interface
```python
@dataclass(frozen=True)
class TorsionResult:
    max_shear_stress: Quantity  # [pressure], at the outer surface, magnitude
    twist: Quantity             # radian, magnitude
    J: Quantity                 # [length]^4

def shaft_torsion(T, L, G, d_outer, d_inner=None) -> TorsionResult:
    """tau_max = T (d_outer / 2) / J; theta = T L / (G J).
    d_inner None gives a solid shaft. Uses ecosystem.sections."""
```
Dimensions: `T` "[force] * [length]", `L` "[length]", `G` "[pressure]".

Silent-failure flag: Pint treats N m of torque and J of energy as the same
dimension. A torque passed in joules will be accepted. Note this in the
docstring; there is no test for it.

#### Tests
| # | Test | Inputs | Expected |
|---|------|--------|----------|
| T1 | Oracle case 7, stress | T = 100 N m, d = 20 mm, L = 0.5 m, G = 80 GPa | 63.66 MPa |
| T2 | Oracle case 7, twist | same | 0.03979 rad |
| T3 | Twist in degrees for display | same, `.to("degree")` | 2.280 degrees |
| T4 | Oracle case 10 (hollow), stress | T = 500 N m, 40 / 30 mm, L = 1.0 m, G = 80 GPa | 58.21 MPa |
| T5 | Oracle case 10, twist | same | 0.03638 rad |
| T6 | Mixed units | case 7 as T = 0.1 kN m, d = 0.02 m, L = 500 mm, G = 80000 MPa | same as T1, T2 |
| T7 | d^3 scaling | case 7 with d doubled | stress / 8.000 |
| T8 | Twist proportional to L | case 7 with L doubled | twist x 2.000 |
| T9 | Twist units | case 7 | `twist` units are radian |
| T10 | Bad inputs | bare float, wrong dimension, each of T, L, G, d zero then negative | `TypeError` / `ValueError` |
| T11 | Bad hollow | d_inner >= d_outer | `ValueError` |

Hand calcs:
- T1, T2: tau = 16 x 100 / (pi x 0.02^3) = 63.66e6 Pa. J = 1.5708e-8 m^4.
  theta = 100 x 0.5 / (80e9 x 1.5708e-8) = 50 / 1256.6 = 0.03979 rad = 2.280 degrees.
- T4, T5: J = 1.7181e-7 m^4. tau = 500 x 0.020 / 1.7181e-7 = 58.21e6 Pa.
  theta = 500 x 1.0 / (80e9 x 1.7181e-7) = 500 / 13745 = 0.03638 rad.

#### Out of scope
Non-circular sections, stepped shafts, stress concentrations, combined
bending and torsion, power and speed inputs, yield or fatigue checks.

---

## Part C: Euler buckling (`buckling.py`)

### Assumptions (module docstring)
1. Linear elastic, isotropic, homogeneous material.
2. Perfectly straight, prismatic column, load applied exactly along the
   centroidal axis. Real columns have imperfections and fail below P_cr.
3. Buckling about the axis of the `I` supplied. The caller must pass the
   **minimum** I for an unsymmetric section; the function cannot check this.
4. End restraint is represented by the effective length factor `K`, an input.
5. Euler applies only to elastic buckling, so only slender columns.
   Inelastic buckling (Johnson parabola, Perry-Robertson, Eurocode 3 curves) is
   out of scope; the function warns instead.

### Effective length factor K
`K` is a required input because the right value depends on how rigid the real
end connections are, which only the user can judge. Provide this module
constant for reference, with a comment that these are **theoretical** values for
ideal end conditions and that design guidance recommends larger values for
fixed ends because real connections are never fully rigid (design values
accepted by the owner from AISC 360 Commentary, 2026-12-18):
```python
THEORETICAL_K = {
    "pinned-pinned": 1.0,
    "fixed-free": 2.0,
    "fixed-pinned": 0.7,   # exact value 0.699
    "fixed-fixed": 0.5,
}

# Recommended design values, AISC 360 Commentary Table C-A-7.1
# ("Approximate Values of Effective Length Factor, K"), cases (a) to (f).
# Larger than theoretical because real end restraints are never ideal.
# Accepted by the owner, 2026-12-18 (checked against the NCEES FE Handbook
# reproduction; 360-16 versus 360-22 not compared separately).
RECOMMENDED_K_AISC = {
    "fixed-fixed": 0.65,                # (a), no sway
    "fixed-pinned": 0.80,               # (b), no sway
    "fixed-fixed-sway": 1.2,            # (c), rotation fixed both ends, sway free
    "pinned-pinned": 1.0,               # (d)
    "fixed-free": 2.1,                  # (e), flagpole
    "pinned-fixed-rotation-sway": 2.0,  # (f), pinned one end, rotation fixed and sway free at the other
}
```
Neither dictionary is used inside euler_buckling; the user picks a value and passes it as K.

Validation of `K`: it is dimensionless, so accept a plain `int` or `float`
(this is the one non-Pint input). Reject `bool` and non-numbers with
`TypeError`. Reject non-finite or `K <= 0` with `ValueError`. If `K < 0.5`,
issue a `UserWarning` that K is below the theoretical fixed-fixed value.

### Sign conventions
`critical_load` and `critical_stress` are **positive magnitudes of compressive
capacity**. This departs from the project's "compression negative" convention
on purpose, because they are capacities, not load effects. State this in the
docstring and the dataclass field comments.

### Interface
```python
@dataclass(frozen=True)
class EulerBucklingResult:
    critical_load: Quantity           # [force], compressive capacity, positive
    critical_stress: Quantity         # [pressure], P_cr / A, positive
    slenderness: float                # K L / r, plain float
    transition_slenderness: float     # pi sqrt(2 E / sigma_y), plain float

def euler_buckling(E, I, A, L, K, sigma_y) -> EulerBucklingResult:
    """P_cr = pi^2 E I / (K L)^2; r = sqrt(I / A)"""
```
Dimensions: `E` "[pressure]", `I` "[length] ** 4", `A` "[length] ** 2",
`L` "[length]", `sigma_y` "[pressure]".

### Validity warnings (both can fire together)
1. If `slenderness < transition_slenderness`, warn that the column is not
   slender enough for Euler and that Euler overpredicts capacity. Source of the
   threshold: the Johnson parabola meets the Euler curve at
   (KL/r) = pi sqrt(2 E / sigma_y), where sigma_cr = sigma_y / 2.
2. If `critical_stress > sigma_y`, warn that the column would yield before it
   buckles elastically.

### Tests
Common bar: solid round steel, d = 20 mm (use `solid_circle`), E = 200 GPa,
sigma_y = 250 MPa. A = 3.1416e-4 m^2, I = 7.854e-9 m^4, r = 5 mm,
transition slenderness = pi sqrt(2 x 200e9 / 250e6) = 40 pi = 125.66.

| # | Test | Inputs | Expected |
|---|------|--------|----------|
| C1 | Oracle case 6, load | L = 1.0 m, K = 1.0 | 15.50 kN (15503 N) |
| C2 | Oracle case 6, stress and slenderness | same | 49.35 MPa; KL/r = 200.0; transition 125.66 |
| C3 | No warning at oracle case | same | no warning |
| C4 | Fixed-free | L = 1.0 m, K = 2.0 | 3.876 kN, KL/r = 400 |
| C5 | Fixed-fixed warns | L = 1.0 m, K = 0.5 | 62.01 kN, KL/r = 100, slenderness `UserWarning` only (sigma_cr = 197.4 MPa < 250) |
| C6 | Short column, both warnings | L = 0.2 m, K = 1.0 | KL/r = 40; P_cr = 387.6 kN; sigma_cr = 1234 MPa; both warnings (check with `match`) |
| C7 | 1/(KL)^2 scaling | case 6 with L doubled | P_cr / 4.000 |
| C8 | THEORETICAL_K values | | the four values above |
| C8b | RECOMMENDED_K_AISC values | | the six values above, and each is >= the matching theoretical value where both exist |
| C9 | Mixed units | case 6 as E = 200000 MPa, I = 7854 mm^4, A = 314.16 mm^2, L = 1000 mm, sigma_y = 0.25 GPa | same as C1 |
| C10 | Bad K | `True`, `"1"`, a Pint quantity | `TypeError`; 0, -1, `float("nan")`, `float("inf")` give `ValueError` |
| C11 | K below 0.5 warns | case 6 with K = 0.4 | `UserWarning` |
| C12 | Bad physical inputs | bare float, wrong dimension, each of E, I, A, L, sigma_y zero then negative | `TypeError` / `ValueError` |

Hand calcs:
- C1, C2: P_cr = pi^2 x 200e9 x 7.854e-9 / 1.0^2 = 9.8696 x 1570.8 = 15503 N.
  sigma_cr = 15503 / 3.1416e-4 = 49.35e6 Pa. KL/r = 1.0 / 0.005 = 200.
- C4: (KL)^2 = 4, so P_cr = 15503 / 4 = 3876 N.
- C5: (KL)^2 = 0.25, so P_cr = 62013 N; sigma_cr = 197.4 MPa; KL/r = 100 < 125.66.
- C6: (KL)^2 = 0.04, so P_cr = 387,578 N; sigma_cr = 1233.7 MPa > 250 MPa.

### Version 1.3 additions (tests only; oracle cases 47 to 49 are in docs/oracle-cases.md)
Put V1 in `tests/test_torsion.py` and V2, V3 in `tests/test_buckling.py`.
Tests only; do not change any module.

| # | Test | Inputs | Expected |
|---|------|--------|----------|
| V1 | Oracle case 47 (Shigley Ex. 3-11) | T = 100 lbf in, d_outer = 1 in, d_inner = 0.9 in, any positive L and G | max shear stress 1480.9 psi (10.211 MPa); J = 1.4053e-8 m^4 |
| V2 | Oracle case 48 (Shigley Ex. 4-16 check) | solid d = 40 mm (I = 1.2566e-7 m^4, A = 1.2566e-3 m^2), L = 1.5 m, K = 1, E = 207 GPa, sigma_y = 500 MPa | transition 90.40 (book 90.4); KL/r = 150.0; P_cr = 114.1 kN; no warnings |
| V3 | Oracle case 49 (Shigley Ex. 4-18) | d = 20 mm (I = 7.854e-9 m^4, A = 3.1416e-4 m^2), L = 0.375 m, same material | KL/r = 75.0; slenderness warning fires; yield warning does **not** (sigma_cr = 363.2 MPa < 500 MPa) |

Use `pytest.warns` with `match` for V3's slenderness warning, and check that no
yield warning is in the recorded list. Pass inputs in the book's units through
Pint (lbf, inch) so V1 also exercises US-to-SI conversion.

### Out of scope
Johnson parabola, Eurocode 3 or AISC column curves, imperfections, eccentric
load, lateral-torsional buckling, plate or shell buckling, choosing the minimum
I automatically.

---

## Done when (each run)
- All tests pass with the agent test command.
- `git diff` shows only the files listed for that part.
- You have checked one oracle number against your own hand calculation.

---

## Oracle additions (paste into docs/oracle-cases.md before run 1)

## Case 10: Torsion of a hollow circular shaft
- Formulas: J = pi (do^4 - di^4) / 32; tau_max = T (do / 2) / J; theta = T L / (G J)
- Inputs: T = 500 N m, do = 40 mm, di = 30 mm, L = 1.0 m, G = 80 GPa
- **Expected: J = 1.7181e-7 m^4; tau_max = 58.21 MPa; twist = 0.03638 rad (2.084 degrees)**
- Source: hand calc, 2026-12-15.

## Case 11: Euler buckling, end conditions
- Same bar as case 6 (d = 20 mm, L = 1.0 m, E = 200 GPa)
- **Expected: fixed-free (K = 2.0) P_cr = 3.876 kN; fixed-fixed (K = 0.5) P_cr = 62.01 kN**
- Test point: with sigma_y = 250 MPa the transition slenderness is 125.66, so
  fixed-fixed (KL/r = 100) should warn and fixed-free should not.

## Case 12: Short column, Euler not valid
- Same bar, L = 0.2 m, K = 1.0, sigma_y = 250 MPa
- **Expected: KL/r = 40; P_cr = 387.6 kN; sigma_cr = 1234 MPa (above yield)**
- Test point: both the slenderness and the yield warnings should fire.
