# Spec: Project 3, bolt preload with uncertainty

Save as `docs/specs/project-03-bolt-preload.md` in the repo.
Spec version: 1.3 (2026-12-18): verification notes and source labels only. d3 is
attributed to ISO 898-1 (not ISO 724); pitch table, alpha_A table, Part C
external-load relations and the preload rule marked as checked; project numbers
updated to the 26-project roadmap (fatigue is project 5, bolted flange is
project 14). No change to formulas, values or tests.
Version 1.2 (2026-12-15): Part C equations checked against Shigley 9th ed. Sections 8-4 and 8-5; tests C18 to C21 and oracle case 16 (Shigley Example 8-2) added
Version 1.1: K table and ISO 898-1 values verified by owner against primary sources; Bowman K values added

This spec has three parts. Run Claude Code **once per part**, in order, and
commit between runs so each diff stays small enough to review. Project 14
(bolted flange) will import from all three modules, so keep the interfaces
exactly as written.

| Run | Part | Files the agent may create |
|-----|------|----------------------------|
| 1 | A: ISO metric thread geometry | `src/ecosystem/threads.py`, `tests/test_threads.py` |
| 2 | B: torque, preload, uncertainty and bolt stress | `src/ecosystem/bolts.py`, `tests/test_bolts.py` |
| 3 | C: joint stiffness and external load | `src/ecosystem/joints.py`, `tests/test_joints.py` |

Prompt for each run: "Implement Part X of docs/specs/project-03-bolt-preload.md.
Follow the instructions for the agent in that file."

## Before run 1 (you, not the agent)
Paste the "Oracle additions" section at the bottom of this file into
`docs/oracle-cases.md` as cases 13 to 16, and commit. The agent must not edit
that file. (If project 2's cases 10 to 12 are not in yet, paste those first.)

## Instructions for the agent
1. Read `CLAUDE.md`, `docs/conventions.md` and `docs/oracle-cases.md` first.
2. Implement **only the part named in the prompt**.
3. Before writing any code, restate the problem, list your assumptions, and list
   anything in this spec you find ambiguous. If something is ambiguous, stop and
   ask. Do not guess.
4. Write the test file first, then the module.
5. Run the tests with the agent test command in `CLAUDE.md`. All tests, old and
   new, must pass.
6. Do not edit `src/ecosystem/units.py`, any other existing module, any existing
   test, or any oracle value. Do not add dependencies.
7. Change only the files listed for that part. Report the final test output and
   a short summary of any decisions you made that this spec did not cover.

## Rules common to all parts
- All physical inputs are Pint quantities from `ecosystem.units`. Validate each
  with `require_quantity(..., positive=True)` unless this spec says otherwise.
- Dimensionless inputs (nut factor K, uncertainty u, tightening factor alpha_A)
  are plain `float`. Reject non-finite values with `ValueError`.
- All outputs are Pint quantities in SI base units (m, m^2, N, N m, Pa, N/m),
  except dimensionless results, which are plain `float`.
- Results are returned as frozen dataclasses.
- Warnings are `UserWarning`. The function still returns the result. Each
  message names the check and the values, for example
  "nut factor K = 0.200 carries +/-25% uncertainty; preload at this torque
  ranges 24.0 kN to 40.0 kN".
- Use `pytest.approx(..., rel=1e-3)` on SI magnitudes unless stated. Put the hand
  calculation for each oracle test in its docstring.
- Every judgement threshold and every reference value gets a code comment saying
  where it comes from. Where this spec says a value is from a secondary source,
  copy that note into the comment.

## Sign conventions (all parts)
- Preload `F_i`, tightening torque `T` and external separating load `P` are
  **positive magnitudes**. Zero or negative raises `ValueError`.
- Bolt force and bolt stress are tension positive (always positive here).
- Clamp force on the members is returned as a **positive magnitude** named
  `clamp_force` (compression in the members). The joint has separated when
  `clamp_force` reaches zero. This matches project 2, where P_cr is returned as
  a positive compressive capacity.

---

## Part A: ISO metric thread geometry (`threads.py`)

### Assumptions (module docstring)
1. ISO general purpose metric thread, 60 degree profile (ISO 68-1), external
   thread at basic size. Tolerance classes and the rounded root are ignored.
2. Pitch diameter d2 from the basic profile (ISO 724:1993, d2 = d - 0.6495 P).
   Minor diameter d3 is the external-thread root diameter used by ISO 898-1 for
   the stress area, d3 = d1 - H/6, where d1 = d - 1.0825 P is ISO 724's basic
   minor diameter. (ISO 724 itself lists d1, not d3: 10.106 mm for M12, against
   d3 = 9.853 mm.)
   - d2 = d - (3 sqrt(3) / 8) P = d - 0.649519 P
   - d3 = d - (17 sqrt(3) / 24) P = d - 1.226869 P
   Use the exact `sqrt(3)` forms in code, not the rounded decimals.
3. Tensile stress area (ISO 898-1): A_s = (pi / 4) ((d2 + d3) / 2)^2, which
   equals (pi / 4) (d - 0.938194 P)^2.
4. Nominal (shank) area A_d = pi d^2 / 4, used for the unthreaded shank in
   Part C.

### Coarse pitch table
```python
# ISO 261 / ISO 262 coarse pitch, first-choice sizes M3 to M36 plus M14.
# Nominal diameter in mm -> pitch in mm. Checked against ISO 262:1998 Table 1
# by the owner, 2026-12-18 (M14 is a 2nd-choice size there).
COARSE_PITCH_MM: dict[int, float] = {
    3: 0.5, 4: 0.7, 5: 0.8, 6: 1.0, 8: 1.25, 10: 1.5, 12: 1.75,
    14: 2.0, 16: 2.0, 20: 2.5, 24: 3.0, 30: 3.5, 36: 4.0,
}
```

### Interface
```python
@dataclass(frozen=True)
class ThreadGeometry:
    d: Quantity                    # [length], nominal (major) diameter
    pitch: Quantity                # [length]
    pitch_diameter: Quantity       # [length], d2
    minor_diameter: Quantity       # [length], d3
    tensile_stress_area: Quantity  # [area], A_s
    nominal_area: Quantity         # [area], A_d = pi d^2 / 4

def coarse_pitch(d) -> Quantity:
    """Look up the ISO coarse pitch for nominal diameter d."""

def thread_geometry(d, pitch=None) -> ThreadGeometry:
    """pitch=None uses coarse_pitch(d)."""
```
- `coarse_pitch`: convert d to mm. It must be within 1e-6 mm of a key in
  `COARSE_PITCH_MM`, otherwise raise `ValueError` naming the available sizes.
  Do not round to the nearest size silently.
- `thread_geometry`: if `pitch` is given, validate it as a positive
  "[length]". If `pitch >= d / 4`, raise `ValueError` (no real ISO thread has a
  pitch that coarse; the largest coarse ratio in the table is M3 at P/d = 0.167).

### Tests (write these first)
| # | Test | Inputs | Expected |
|---|------|--------|----------|
| A1 | Oracle case 13, d2 | d = 12 mm, coarse | 10.863 mm |
| A2 | Oracle case 13, d3 | same | 9.853 mm |
| A3 | Oracle case 13, A_s | same | 84.27 mm^2 |
| A4 | Agrees with oracle case 4 | same | A_s = 84.3 mm^2 within rel 1e-3 |
| A5 | Two A_s forms agree | parametrise over every table size | (pi/4)((d2+d3)/2)^2 == (pi/4)(d - 0.938194 P)^2, rel 1e-6 |
| A6 | Published A_s values (ISO 898-1 tables) | M8, M10, M16, M20, M24, M30, M36 | 36.6, 58.0, 157, 245, 353, 561, 817 mm^2, rel 3e-3 (the published values are rounded to 3 s.f.) |
| A7 | Coarse lookup | d = 12 mm | pitch 1.75 mm |
| A8 | Lookup in other units | d = 0.012 m | pitch 1.75 mm |
| A9 | Unknown size | d = 13 mm | `ValueError` |
| A10 | Explicit fine pitch | d = 12 mm, P = 1.25 mm | A_s = 92.07 mm^2 (hand: pi/4 (12 - 0.938194 x 1.25)^2) |
| A11 | Nominal area | d = 12 mm | 113.10 mm^2 |
| A12 | Output units | M12 | `tensile_stress_area` in m^2 |
| A13 | Bare float rejected | d = 0.012 | `TypeError` |
| A14 | Non-positive d or pitch | zero, negative (parametrise) | `ValueError` |
| A15 | Absurd pitch | d = 12 mm, P = 3 mm | `ValueError` |

A10 hand calc: 12 - 1.17274 = 10.82726 mm; squared = 117.2296; x pi/4 = 92.07 mm^2.

### Out of scope
Fine-pitch lookup table, internal thread dimensions, thread stripping, UNC/UNF.

---

## Part B: torque, preload, uncertainty and bolt stress (`bolts.py`)

### Assumptions (module docstring)
1. Short-form torque relation T = K F_i d, with d the **nominal** diameter.
   K (the nut factor) lumps thread friction, bearing-face friction and thread
   geometry into one empirical number. It is not a friction coefficient.
2. K is uncertain. It is modelled as a worst-case band
   K_min = K (1 - u), K_max = K (1 + u), default u = 0.25. No probability
   distribution is assumed (Monte Carlo is project 4).
3. At a fixed torque, preload is inversely proportional to K, so the preload
   band is **not symmetric** about the nominal value:
   F_min = T / (K_max d), F_max = T / (K_min d).
4. Tightening factor alpha_A = F_max / F_min = (1 + u) / (1 - u) (VDI 2230
   definition). Conversely u = (alpha_A - 1) / (alpha_A + 1).
5. Bolt stress is axial only: sigma = F / A_s. **The torsional stress from
   thread friction during tightening is ignored.** Real assembly stress is
   higher (VDI 2230 combines the two by von Mises), so this check is
   unconservative during tightening. State this in the docstring of
   `check_bolt_stress`.
6. Static, room temperature. No embedding (relaxation) losses, no thermal
   preload change, no prevailing-torque nuts.

### Reference values (copy the comments exactly)
```python
# Torque factor K by bolt condition, for use with T = K F_i d.
# Shigley's Mechanical Engineering Design, Table 8-15 (with Eq. 8-27).
# Verified by the owner against the book, 2026-12-15.
# Bowman entries are proprietary products; kept for completeness.
NUT_FACTOR_SHIGLEY: dict[str, float] = {
    "non-plated, black finish": 0.30,
    "zinc-plated": 0.20,
    "lubricated": 0.18,
    "cadmium-plated": 0.16,
    "with Bowman Anti-Seize": 0.12,
    "with Bowman-Grip nuts": 0.09,
}

# Tightening factor alpha_A = F_max / F_min, (low, high), from VDI 2230 Part 1
# Table A8 as summarised by Bossard technical sheet F-045, and matched by a
# reproduction of Table A8 the owner accepted as verified, 2026-12-18.
TIGHTENING_FACTOR_VDI2230: dict[str, tuple[float, float]] = {
    "elongation or ultrasound controlled": (1.1, 1.2),
    "yield-point controlled": (1.2, 1.4),
    "angle controlled": (1.2, 1.4),
    "torque wrench or signalling wrench": (1.4, 1.6),
    "torque controlled, estimated friction": (1.6, 2.0),
    "impact wrench or hand tightening": (2.5, 4.0),
}

# ISO 898-1 bolt strengths in MPa: (stress under proof load S_p nominal,
# Rp0.2 min, Rm min). ISO 898-1 mechanical properties table. Verified by the
# owner against the ISO 898-1 table, 2026-12-15. 8.8 changes at d = 16 mm.
PROPERTY_CLASS_ISO898_MPA: dict[str, tuple[float, float, float]] = {
    "8.8 (d <= 16 mm)": (580.0, 640.0, 800.0),
    "8.8 (d > 16 mm)": (600.0, 660.0, 830.0),
    "10.9": (830.0, 940.0, 1040.0),
    "12.9": (970.0, 1100.0, 1220.0),
}
```
These dicts are reference data only. No function looks values up from them;
the caller passes K and S_p explicitly.

### Interface
```python
@dataclass(frozen=True)
class PreloadResult:
    torque: Quantity        # [force]*[length], nominal tightening torque
    preload: Quantity       # [force], nominal preload (at K)
    preload_min: Quantity   # [force], at K_max and the nominal torque
    preload_max: Quantity   # [force], at K_min and the nominal torque
    k: float
    k_min: float
    k_max: float
    tightening_factor: float  # alpha_A = preload_max / preload_min

def torque_from_preload(preload, d, k, *, k_uncertainty=0.25) -> PreloadResult:
    """Design direction: target preload in, torque to specify out.
    preload_min/max are what that torque actually delivers across the K band."""

def preload_from_torque(torque, d, k, *, k_uncertainty=0.25) -> PreloadResult:
    """Check direction: applied torque in, preload band out."""

def k_uncertainty_from_tightening_factor(alpha_a: float) -> float:
    """u = (alpha_A - 1) / (alpha_A + 1). Raise ValueError unless alpha_A >= 1."""

def tensile_stress(force, area) -> Quantity:
    """sigma = F / A. Both positive."""

def proof_load(tensile_stress_area, proof_strength) -> Quantity:
    """F_p = A_s S_p."""

def recommended_preload(tensile_stress_area, proof_strength, *,
                        permanent: bool = False) -> Quantity:
    """Shigley Section 8-8 guidance: F_i = 0.75 F_p for reusable joints,
    0.90 F_p for permanent joints. (Accepted by the owner, 2026-12-18; section
    number not recorded.)"""

@dataclass(frozen=True)
class BoltStressResult:
    stress: Quantity          # [pressure], at nominal preload
    stress_min: Quantity      # at preload_min
    stress_max: Quantity      # at preload_max
    utilisation: float        # stress / proof_strength
    utilisation_max: float    # stress_max / proof_strength

def check_bolt_stress(preload: PreloadResult, tensile_stress_area,
                      proof_strength) -> BoltStressResult:
    ...
```
Dimensions: `torque` "[force] * [length]" (note: Pint treats N m of torque and
J of energy as the same dimension; that is accepted), `d` "[length]",
`preload`/`force` "[force]", areas "[area]", `proof_strength` "[pressure]".

### Validation and warnings
- `k`: finite and > 0, else `ValueError`.
- `k_uncertainty`: finite, 0 <= u < 1, else `ValueError`. u = 0 is allowed
  (alpha_A = 1).
- **Both** `torque_from_preload` and `preload_from_torque` always issue one
  `UserWarning` whose message contains the K value, the uncertainty as a
  percentage, and the preload range in kN. This is the oracle case 4
  requirement. Tests that call these functions must wrap them in
  `pytest.warns(UserWarning, match="uncertainty")`, or use a fixture that
  does, so the test output stays clean.
- `check_bolt_stress` warns if `stress_max > proof_strength` (strictly greater;
  equal does not warn). Message names both stresses in MPa.

### Tests (write these first)
| # | Test | Inputs | Expected |
|---|------|--------|----------|
| B1 | Oracle case 4, torque | F_i = 30 kN, d = 12 mm, K = 0.2 | T = 72.0 N m |
| B2 | Oracle case 4, stress | B1 result, A_s = 84.3 mm^2, S_p = 580 MPa | stress = 355.9 MPa |
| B3 | Oracle case 4, warning | B1 inputs | `UserWarning` matching "uncertainty" and containing "25%" |
| B4 | Oracle case 14, band from torque | T = 72 N m, d = 12 mm, K = 0.2, u = 0.25 | preload 30.0 kN, min 24.0 kN, max 40.0 kN |
| B5 | Oracle case 14, alpha_A | same | 1.667 |
| B6 | Oracle case 14, K band | same | k_min 0.15, k_max 0.25 |
| B7 | Asymmetry | same | (max - nominal) = 10.0 kN > (nominal - min) = 6.0 kN |
| B8 | Round trip | torque_from_preload then preload_from_torque with its torque | same preload, rel 1e-9 |
| B9 | Oracle case 14, stress band | B4 band, A_s = 84.3 mm^2, S_p = 580 MPa | 284.7, 355.9, 474.5 MPa; utilisation 0.614, utilisation_max 0.818 |
| B10 | No proof warning in B9 | same | no warning from `check_bolt_stress` (use `warnings.catch_warnings` with `simplefilter("error")` around that call only) |
| B11 | Proof warning | F_i = 40 kN, d = 12 mm, K = 0.2, u = 0.25, A_s = 84.3 mm^2, S_p = 580 MPa | stress_max = 632.7 MPa > 580: warns |
| B12 | alpha_A to u, VDI check | alpha_A = 1.4, 1.6, 2.5, 4.0 | u = 0.1667, 0.2308, 0.4286, 0.6000 (matches Bossard's +/-17%, +/-23%, +/-43%, +/-60% scatter) |
| B13 | u = 0 | T = 72 N m, K = 0.2, u = 0 | min = max = 30.0 kN, alpha_A = 1.0 |
| B14 | Proof load | A_s = 84.3 mm^2, S_p = 580 MPa | 48.89 kN |
| B15 | Recommended preload | same | 36.67 kN reusable, 44.00 kN permanent |
| B16 | Mixed units | F_i = 30000 N, d = 0.012 m, A_s = 0.843 cm^2 | same as B1, B2 |
| B17 | Torque scales with d | B1 with d = 24 mm | 144.0 N m |
| B18 | Bad K | K = 0, -0.2, nan (parametrise) | `ValueError` |
| B19 | Bad u | u = -0.1, 1.0, 1.5 (parametrise) | `ValueError` |
| B20 | Bad alpha_A | 0.9 | `ValueError` |
| B21 | Bare float, wrong dimension | F_i = 30000 (float); F_i in N m | `TypeError`; `ValueError` |
| B22 | Output units | B1 | torque in kg m^2/s^2 base units (check `.check("[force]*[length]")`), stress in Pa |

Hand calcs:
- B1: T = 0.2 x 30 000 N x 0.012 m = 72.0 N m.
- B2: 30 000 / 84.3e-6 = 355.87 MPa.
- B4: F_min = 72 / (0.25 x 0.012) = 24 000 N; F_max = 72 / (0.15 x 0.012) = 40 000 N.
- B5: 40.0 / 24.0 = 1.667 = (1.25 / 0.75).
- B9: 24 000 / 84.3e-6 = 284.70 MPa; 40 000 / 84.3e-6 = 474.50 MPa;
  355.87 / 580 = 0.614; 474.50 / 580 = 0.818.
- B11: F_max = 40 000 x 0.2 / 0.15 = 53 333 N; / 84.3e-6 = 632.7 MPa.
- B12: (1.6 - 1) / (1.6 + 1) = 0.6 / 2.6 = 0.2308.
- B14: 84.3e-6 x 580e6 = 48 894 N. B15: 0.75 x 48 894 = 36 671 N; 0.90 x = 44 005 N.

### Out of scope
Long-form VDI 2230 torque equation (separate thread and bearing friction),
torsional stress during tightening, Monte Carlo, embedding losses, fatigue,
looking up K or S_p by name.

---

## Part C: joint stiffness and external load (`joints.py`)

### Assumptions (module docstring)
Follows Shigley's Mechanical Engineering Design, 9th ed. (Budynas and
Nisbett), Section 8-4 (bolt stiffness, Eq. 8-17) and Section 8-5 (member
stiffness, Eqs. 8-18, 8-19, 8-22). Checked against the owner's copy. The
external-load relations (items 5 and 6) follow Section 8-7, Eqs. 8-24 and
8-25, checked 2026-12-18 (Shigley writes the member load as negative; this
module reports its magnitude as clamp_force). The factors n_p, n_L, n_0 were
accepted by the owner, 2026-12-18.
1. Linear elastic bolt and members. One bolt, one concentric tensile external
   load P, static.
2. Bolt stiffness: the unthreaded shank (length l_d, area A_d) and the
   threaded part within the grip (length l_t, area A_s) act as springs in
   series: k_b = A_d A_s E / (A_d l_t + A_s l_d) (Shigley Eq. 8-17). Head and nut compliance are
   ignored, so k_b is overestimated (slightly unconservative for the bolt).
3. Member stiffness: two identical frusta in series, each of thickness l / 2
   (l = grip length), 30 degree half-angle, both members the **same
   material**, washer-face diameter D (default 1.5 d). Each frustum:
   k = pi E d tan(a) / ln[ ((2 t tan(a) + D - d)(D + d)) / ((2 t tan(a) + D + d)(D - d)) ]
   with a = 30 degrees and t = l / 2 (Shigley Eq. 8-19). Then k_m = k / 2
   (two identical springs in series, Eq. 8-18). Use the exact
   `math.tan(math.radians(30))`, not 0.5774.
4. External load introduced at the bolt head and nut faces (VDI 2230 load
   introduction factor n = 1). This gives the largest bolt share of the
   external load, which is conservative for the bolt and unconservative for
   separation.
5. Joint constant C = k_b / (k_b + k_m).
6. Before separation: bolt force F_b = F_i + C P; clamp force
   F_m = F_i - (1 - C) P. Separation load P_0 = F_i / (1 - C).
7. No gasket, no thermal load, no embedding loss, no prying, no bending.

### Interface
```python
def bolt_stiffness(nominal_area, tensile_stress_area, unthreaded_length,
                   threaded_length, e_bolt) -> Quantity:  # [force]/[length]

def frustum_stiffness(e, d, washer_diameter, thickness) -> Quantity:

def member_stiffness(e_member, d, grip_length, washer_diameter=None) -> Quantity:
    """Two identical 30-degree frusta of thickness grip_length/2 in series.
    washer_diameter=None uses 1.5 d."""

def joint_constant(k_bolt, k_member) -> float:

@dataclass(frozen=True)
class JointLoadResult:
    bolt_force: Quantity       # [force], tension positive
    clamp_force: Quantity      # [force], positive magnitude; 0 once separated
    separation_load: Quantity  # [force], P_0
    joint_constant: float      # C
    separated: bool
    yield_factor: float        # n_p = S_p A_s / F_b
    load_factor: float         # n_L = (S_p A_s - F_i) / (C P)
    separation_factor: float   # n_0 = F_i / (P (1 - C))

def joint_under_load(preload, external_load, k_bolt, k_member,
                     tensile_stress_area, proof_strength) -> JointLoadResult:
```

### Validation and warnings
- `unthreaded_length` and `threaded_length` may each be zero (fully threaded
  bolt, or a shank that fills the grip) but not negative, and not both zero.
  Validate them with `positive=False` and check the sign yourself.
- `washer_diameter` must be greater than `d`, else `ValueError` (the log term
  is undefined at D = d).
- `joint_under_load`: if `external_load >= separation_load`, the joint has
  separated. Issue a `UserWarning`, set `separated=True`, `clamp_force = 0 N`,
  `bolt_force = external_load` (the bolt carries all of P). The factors are
  still computed from their formulas and reported.
- After separation, yield_factor uses bolt_force = external_load.
- Warn if `yield_factor < 1` (bolt force exceeds proof load).

### Tests (write these first)
Oracle case 15 inputs: M12, A_d = 113.10 mm^2 (pi x 12^2 / 4), A_s = 84.3 mm^2,
l_d = 20 mm, l_t = 20 mm, grip l = 40 mm, E = 200 GPa for bolt and members,
D = 1.5 d = 18 mm, F_i = 30 kN, P = 10 kN, S_p = 580 MPa.

| # | Test | Inputs | Expected |
|---|------|--------|----------|
| C1 | Oracle case 15, k_b | case 15 | 4.830e8 N/m |
| C2 | Springs in series identity | case 15 | 1/k_b == l_d/(A_d E) + l_t/(A_s E), rel 1e-9 |
| C3 | Fully threaded | l_d = 0, l_t = 40 mm | k_b = A_s E / l_t = 4.215e8 N/m |
| C4 | Oracle case 15, k_m | case 15 | 2.1595e9 N/m |
| C5 | Cross-check vs Shigley closed form | case 15 | k_m == 0.5774 pi E d / (2 ln(5 (0.5774 l + 0.5 d) / (0.5774 l + 2.5 d))), rel 1e-3 (they differ by about 6e-5 because of the rounded 0.5774) |
| C6 | Member series identity | case 15 | member_stiffness == frustum_stiffness(t = l/2) / 2 |
| C7 | Oracle case 15, C | case 15 | 0.1828 |
| C8 | Oracle case 15, forces | case 15 | F_b = 31.83 kN, clamp = 21.83 kN, P_0 = 36.71 kN |
| C9 | Equilibrium | case 15 | F_b - clamp_force == P (before separation), rel 1e-9 |
| C10 | Oracle case 15, factors | case 15 | n_p = 1.536, n_L = 10.34, n_0 = 3.671 |
| C11 | Separation | case 15 with P = 50 kN | warns; separated True; clamp 0 N; F_b = 50 kN |
| C12 | Just below separation | P = 36.0 kN | separated False, no separation warning |
| C13 | Rigid members limit | k_m = 1e6 x k_b | C < 1e-5, F_b within 1e-4 of F_i |
| C14 | Washer too small | D = d | `ValueError` |
| C15 | Both lengths zero; negative length | parametrise | `ValueError` |
| C16 | Mixed units | E = 200 000 MPa, lengths in m | same as C1, C4 |
| C17 | Output units | case 15 | stiffness `.check("[force]/[length]")`, magnitude in N/m |
| C18 | Oracle case 16, k_b (Shigley Ex. 8-2d) | A_d = pi/4 (0.5 in)^2, A_s = 0.1599 in^2, l_d = 0.25 in, l_t = 1.095 in, E = 30e6 psi | 3.69e6 lbf/in, rel 2e-3 (book value is rounded to 3 s.f.; exact is 3.694e6) |
| C19 | Oracle case 16, k_m all steel (Ex. 8-2b) | d = 0.5 in, grip 1.345 in, E = 30e6 psi, washer default (0.75 in) | 14.64e6 lbf/in, rel 1e-3 |
| C20 | Oracle case 16, mixed frusta (Ex. 8-2a) | `frustum_stiffness` three times, d = 0.5 in: (E = 30e6 psi, D = 0.75 in, t = 0.595 in); (E = 14.5e6 psi, D = 1.437 in, t = 0.0775 in); (E = 14.5e6 psi, D = 0.75 in, t = 0.6725 in) | 30.80e6, 285.5e6, 14.15e6 lbf/in; combined in series in the test: 9.378e6 lbf/in; all rel 1e-3 |
| C21 | US units in, SI out | C19 | result magnitude in N/m equals 2.5636e9, rel 1e-3 |

C18 to C21 compare in US units with `.to("lbf/inch")`. Pass psi as
`Q_(30e6, "psi")`. They are the only Part C tests whose expected values do not
come from the spec author, so treat a failure there as a real error, not a
rounding argument.

Hand calcs (case 15):
- A_d = pi x 0.012^2 / 4 = 1.13097e-4 m^2.
- C1: k_b = (1.13097e-4 x 84.3e-6 x 200e9) / (1.13097e-4 x 0.020 + 84.3e-6 x 0.020)
  = 1.90682e3 / 3.94794e-6 = 4.8299e8 N/m.
- C3: 84.3e-6 x 200e9 / 0.040 = 4.215e8 N/m.
- C4: tan 30 = 0.577350; t = 0.020 m; 2 t tan(a) = 0.0230940 m.
  Numerator (0.0230940 + 0.018 - 0.012)(0.030) = 8.72820e-4;
  denominator (0.0230940 + 0.030)(0.006) = 3.18564e-4; ratio 2.73987; ln = 1.00791.
  Frustum k = pi x 200e9 x 0.012 x 0.577350 / 1.00791 = 4.3190e9 N/m.
  k_m = 4.3190e9 / 2 = 2.1595e9 N/m.
- C7: C = 4.8299e8 / (4.8299e8 + 2.1595e9) = 0.18278.
- C8: F_b = 30 000 + 0.18278 x 10 000 = 31 828 N;
  clamp = 30 000 - 0.81722 x 10 000 = 21 828 N; P_0 = 30 000 / 0.81722 = 36 710 N.
- C10: n_p = 48 894 / 31 828 = 1.536; n_L = (48 894 - 30 000) / 1 827.8 = 10.34;
  n_0 = 30 000 / 8 172.2 = 3.671.

### Out of scope
Members of different materials or thicknesses, gaskets, load introduction
factor n < 1, eccentric loading, fatigue (project 5), multiple bolts (project 14 handles
the flange bolt circle).

---

## Done when (each run)
- All tests pass, old and new, using the agent test command.
- Only the listed files changed (`git status` shows nothing else).
- The agent's summary lists every decision this spec did not cover.
- You have read the diff and checked at least one hand calc against the test.

---

## Oracle additions (paste into docs/oracle-cases.md before run 1)

## Case 13: ISO metric thread geometry, M12 coarse
- Formulas (ISO 724 for d2; ISO 898-1 for d3 and A_s): d2 = d - 0.649519 P; d3 = d - 1.226869 P;
  A_s = (pi / 4) ((d2 + d3) / 2)^2
- Inputs: d = 12 mm, P = 1.75 mm
- **Expected: d2 = 10.863 mm; d3 = 9.853 mm; A_s = 84.27 mm^2**
- Source: hand calc; d2 and d3 match published ISO 724 values, A_s matches the
  ISO 898-1 table value of 84.3 mm^2. Tolerance rel 1e-3.
- Exercises: thread geometry, mm/m conversion.

## Case 14: Preload band from torque with K uncertainty
- Formulas: F = T / (K d); K band K (1 +/- u); alpha_A = F_max / F_min
- Inputs: T = 72 N m, d = 12 mm, K = 0.2, u = 0.25, A_s = 84.3 mm^2, S_p = 580 MPa (8.8)
- **Expected: F = 30.0 kN nominal, 24.0 kN min, 40.0 kN max; alpha_A = 1.667;
  stress 284.7 / 355.9 / 474.5 MPa; utilisation 0.614 nominal, 0.818 max**
- Test point: the band is asymmetric (+10 kN, -6 kN). A naive +/-25% on F
  (22.5 to 37.5 kN) is wrong.
- Source: hand calc, case 4 run in reverse. Tolerance rel 1e-3.

## Case 15: Bolted joint stiffness and external load (Shigley method)
- Formulas: k_b = A_d A_s E / (A_d l_t + A_s l_d); k_m = two 30 degree frusta
  in series; C = k_b / (k_b + k_m); F_b = F_i + C P; F_m = F_i - (1 - C) P;
  P_0 = F_i / (1 - C)
- Inputs: M12, A_s = 84.3 mm^2, l_d = l_t = 20 mm, grip 40 mm, E = 200 GPa
  throughout, D = 18 mm, F_i = 30 kN, P = 10 kN, S_p = 580 MPa
- **Expected: k_b = 4.830e8 N/m; k_m = 2.160e9 N/m; C = 0.1828;
  F_b = 31.83 kN; clamp force = 21.83 kN; P_0 = 36.71 kN; n_p = 1.536;
  n_L = 10.34; n_0 = 3.671**
- Source: hand calc by the spec author, using Shigley 9th ed. Eqs. 8-17,
  8-19 and 8-22 (checked against the book). The same formulas reproduce
  Shigley Example 8-2 (case 16) to within rounding. Separation relations
  checked against Section 8-7 (Eqs. 8-24, 8-25) 2026-12-18; factors accepted
  by the owner.
- Tolerance rel 1e-3.

## Case 16: Shigley Example 8-2, bolt and member stiffness (US units)
- Source: Shigley's Mechanical Engineering Design, 9th ed., Example 8-2,
  pp. 430-432. Independent of AI.
- Joint: 1/2 in-20 UNF x 1 1/2 in SAE grade 5 bolt, washer-faced, 1/2 N plain
  washer (0.095 in), plates 0.5 in steel over 0.75 in cast iron. Grip
  l = 1.345 in (each frustum 0.6725 in). Washer face D = 0.75 in.
- (a) Steel top plate (30 Mpsi), gray cast iron bottom (14.5 Mpsi), three
  frusta: k1 = 30.80e6 (steel, t = 0.595 in, D = 0.75 in),
  k2 = 285.5e6 (cast iron, t = 0.0775 in, D = 1.437 in),
  k3 = 14.15e6 lbf/in (cast iron, t = 0.6725 in, D = 0.75 in).
  **Expected: k_m = 9.378e6 lbf/in**
- (b) All steel, Eq. 8-22: **Expected: k_m = 14.64e6 lbf/in** (2.564e9 N/m)
- (d) Bolt: A_d = 0.1963 in^2, A_t = 0.1599 in^2, l_d = 0.25 in, l_t = 1.095 in.
  **Expected: k_b = 3.69e6 lbf/in**
- Tolerance: rel 1e-3, except k_b at rel 2e-3 (book rounds to 3 s.f.).
- Exercises: US to SI conversion through Pint, frusta in series, mixed
  materials.
