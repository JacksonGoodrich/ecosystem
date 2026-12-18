# Spec: Project 1, beam deflection module

Save as `docs/specs/project-01-beam-deflection.md` in the repo.
Spec version: 1.2 (2026-12-18): verification notes only (oracle cases 1 and 2 checked
against Shigley Table A-9; delta/L threshold accepted as owner's judgement). No
code or test change.
Version 1.1 (2026-12-15): adds Part 2, deflection and moment plots.
Part 1 (everything up to "Part 2") is implemented and unchanged.

## Instructions for the agent
1. Read `CLAUDE.md`, `docs/conventions.md` and `docs/oracle-cases.md` first.
2. Before writing any code, restate the problem, list your assumptions, and list
   anything in this spec you find ambiguous. If something is ambiguous, stop and
   ask. Do not guess.
3. Write `tests/test_beams.py` first, then `src/ecosystem/beams.py`.
4. Run the tests with the agent test command in `CLAUDE.md`. All tests, old and
   new, must pass.
5. Do not edit `src/ecosystem/units.py`, any existing test, or any oracle value.
   Do not add dependencies.
6. Change only the two files above. Report the final test output and a short
   summary of any decisions you made that this spec did not cover.

## Problem
A module for two textbook Euler-Bernoulli beam load cases:
- A cantilever with a point load at the free tip.
- A simply supported beam with a point load at mid-span.

Plus a helper for the second moment of area of a solid rectangular section.

## Assumptions (put these in the module docstring)
1. Linear elastic, isotropic, homogeneous material. No yield check is made.
2. Euler-Bernoulli beam theory: plane sections stay plane, shear deformation
   neglected. Valid for slender beams (span/depth above about 10).
3. Small deflection and small rotation.
4. Prismatic beam: E and I constant along the span.
5. Section symmetric about the bending axis, so the extreme-fibre distance `c`
   is the same top and bottom.
6. Self-weight neglected.
7. Cantilever: fully fixed at x = 0, free at x = L, load at x = L.
   Simply supported: pin at x = 0, roller at x = L, load at x = L/2.

## Sign conventions (from conventions.md)
- Axes: x along the beam, y up.
- The load `P` is a **positive magnitude acting downward (-y)**. Negative or
  zero `P` raises `ValueError`. Do not accept a signed load.
- Deflection is signed: downward is **negative**.
- Bending moment is signed: **sagging positive, hogging negative**.
- Bending stress is signed: **tension positive, compression negative**, from
  `sigma = -M y / I` with y measured up from the neutral axis.

Consequences, which the tests must check:
- Cantilever, downward tip load: tip deflection negative, wall moment
  **negative** (hogging). The oracle file quotes the magnitude, 500 N m.
- Simply supported, downward central load: deflection negative, mid-span moment
  **positive** (sagging), bottom fibre in tension (positive), top fibre in
  compression (negative).

## Interface

All inputs are Pint quantities from `ecosystem.units`. Validate every input
with `require_quantity(..., positive=True)`. All outputs are Pint quantities in
SI base units (m, m^4, N m, Pa).

```python
def rectangular_second_moment(b, h) -> Quantity:
    """I = b h^3 / 12 about the axis parallel to b. b: width, h: depth. [length]^4"""

@dataclass(frozen=True)
class CantileverTipLoadResult:
    tip_deflection: Quantity   # [length], signed
    wall_moment: Quantity      # [force]*[length], signed

def cantilever_tip_load(P, L, E, I) -> CantileverTipLoadResult:
    """delta = -P L^3 / (3 E I); M(x=0) = -P L"""

@dataclass(frozen=True)
class SimplySupportedCentralLoadResult:
    max_deflection: Quantity   # [length], signed, at x = L/2
    max_moment: Quantity       # [force]*[length], signed, at x = L/2
    stress_bottom: Quantity    # [pressure], signed, extreme fibre at y = -c
    stress_top: Quantity       # [pressure], signed, extreme fibre at y = +c

def simply_supported_central_load(P, L, E, I, c) -> SimplySupportedCentralLoadResult:
    """delta = -P L^3 / (48 E I); M = +P L / 4; sigma_bottom = +M c / I; sigma_top = -M c / I"""
```

Dimensions to check: `P` "[force]", `L` "[length]", `E` "[pressure]",
`I` "[length] ** 4", `c` "[length]", `b` and `h` "[length]".

## Small-deflection warning
If `abs(deflection) / L > 0.1`, issue a `UserWarning` saying the small-deflection
assumption may not hold. Still return the result. The 0.1 limit is a
judgement threshold, not from a standard; state that in a code comment
("owner's judgement, accepted 2026-12-18").

## Tests (write these first)
Use `pytest.approx(..., rel=1e-3)` on SI magnitudes unless stated. Put the hand
calculation for each oracle test in its docstring.

Common section: b = 20 mm, h = 40 mm, E = 200 GPa.
Hand calc: I = 0.020 x 0.040^3 / 12 = 1.0667e-7 m^4.

| # | Test | Inputs | Expected |
|---|------|--------|----------|
| 1 | Rectangular I | b = 20 mm, h = 40 mm | 1.0667e-7 m^4 |
| 2 | Oracle case 1, deflection | P = 1000 N, L = 0.5 m | -1.9531e-3 m |
| 3 | Oracle case 1, moment | same | -500 N m |
| 4 | Oracle case 2, deflection | P = 2000 N, L = 1.0 m, c = 20 mm | -1.9531e-3 m |
| 5 | Oracle case 2, moment | same | +500 N m |
| 6 | Oracle case 2, stresses | same | bottom +93.75 MPa, top -93.75 MPa |
| 7 | Mixed input units | case 1 given as P = 1 kN, L = 500 mm, E = 200000 MPa, I = 106666.67 mm^4 | same as tests 2 and 3 |
| 8 | Output units | case 1 | `tip_deflection` units are metres (check `.units`) |
| 9 | L^3 scaling | case 1 with L doubled | deflection x 8.000 |
| 10 | Bare float rejected | P = 1000.0 (float) | `TypeError` |
| 11 | Wrong dimension | P given in Pa | `ValueError` |
| 12 | Non-positive inputs | each of P, L, E, I, c set to zero, then negative (parametrise) | `ValueError` |
| 13 | Large deflection warning | case 1 with E = 0.2 GPa (delta = 1.953 m, delta/L = 3.9) | `UserWarning` raised, result still returned |
| 14 | No warning at oracle case | case 1 | no warning |

Hand calcs for the oracle tests:
- Case 1: delta = 1000 x 0.5^3 / (3 x 200e9 x 1.0667e-7) = 125 / 64000 = 1.9531e-3 m, downward, so -1.953 mm. M = 1000 x 0.5 = 500 N m, hogging, so -500 N m.
- Case 2: delta = 2000 x 1.0^3 / (48 x 200e9 x 1.0667e-7) = 2000 / 1.024e6 = 1.9531e-3 m, downward, so -1.953 mm. M = 2000 x 1.0 / 4 = +500 N m. sigma = 500 x 0.020 / 1.0667e-7 = 93.75e6 Pa.

## Out of scope
UDLs, other supports or load positions, deflected shape along x, shear force,
shear stress, yield or code checks, plotting, unsymmetric sections. Do not add
these.

## Done when
- All tests pass with the agent test command.
- `git diff` shows only `src/ecosystem/beams.py` and `tests/test_beams.py`.
- You have checked one oracle number against your own hand calculation.

---

# Part 2: deflection and bending moment plots

Status: approved by owner, 2026-12-15.

## Instructions for the agent
1. Same rules as Part 1: read `CLAUDE.md`, `docs/conventions.md` and
   `docs/oracle-cases.md`; restate, list assumptions and ambiguities, and ask
   before guessing.
2. Write the tests first, then the code.
3. Part 1 code, Part 1 tests, `units.py` and oracle values must not change.
   New functions are added to `beams.py`; new tests are appended to
   `tests/test_beams.py` without editing existing tests.
4. Files touched: `src/ecosystem/beams.py` (additions only),
   `src/ecosystem/beams_plot.py` (new), `tests/test_beams.py` (additions only),
   `tests/test_beams_plot.py` (new). No new dependencies (matplotlib is allowed).

## Problem
Part 1 gives only the maximum values. Part 2 adds:
- Calculation: deflection v(x) and bending moment M(x) at points along the
  span, for the same two load cases. This lifts "deflected shape along x"
  from the Part 1 out-of-scope list.
- Plotting: one figure per load case with two stacked panels sharing the
  x axis: deflected shape (top) and bending moment diagram (bottom).

Calculation and plotting stay in separate modules (CLAUDE.md).

## Assumptions
Part 1 assumptions 1 to 7 and sign conventions apply unchanged.

## Formulas (Euler-Bernoulli, same conventions as Part 1)
Cantilever, fixed at x = 0, downward tip load P at x = L, 0 <= x <= L:
- v(x) = -P x^2 (3L - x) / (6 E I)
- M(x) = -P (L - x)
- Checks: v(0) = 0, v(L) = -P L^3 / (3 E I) (Part 1 result), M(0) = -P L,
  M(L) = 0.

Simply supported, downward load P at x = L/2, for 0 <= x <= L/2:
- v(x) = -P x (3L^2 - 4x^2) / (48 E I)
- M(x) = +P x / 2
- For L/2 < x <= L use symmetry: v(x) = v(L - x), M(x) = M(L - x).
- Checks: v(0) = v(L) = 0, v(L/2) = -P L^3 / (48 E I) (Part 1 result),
  M(0) = M(L) = 0, M(L/2) = +P L / 4.

## Interface: calculation (`beams.py`)

```python
@dataclass(frozen=True)
class BeamProfile:
    x: Quantity            # m, 1D array from 0 to L inclusive, evenly spaced
    deflection: Quantity   # m, signed, same shape as x
    moment: Quantity       # N*m, signed, same shape as x
    title: str             # e.g. "Cantilever, tip load"

def cantilever_tip_load_profile(P, L, E, I, n_points=101) -> BeamProfile
def simply_supported_central_load_profile(P, L, E, I, n_points=101) -> BeamProfile
```
- P, L, E, I: validated exactly as in Part 1 (`require_quantity`, positive).
  The simply supported profile does not need `c`.
- `n_points`: plain `int` (a count, not a physical quantity). Must be odd and
  at least 3, so x = L/2 is always a sample point. `bool` or non-int raises
  `TypeError`; even or below 3 raises `ValueError`.
- Same small-deflection `UserWarning` as Part 1 (max |v| / L > 0.1).

## Interface: plotting (`beams_plot.py`)

```python
def plot_beam_profile(profile: BeamProfile, path=None) -> matplotlib.figure.Figure
```
- Builds a `matplotlib.figure.Figure` directly (not via `pyplot`), so no
  window opens and no global state is kept. The caller can show or save it.
- If `path` (str or `pathlib.Path`) is given, saves the figure there as PNG.
  A missing parent folder is an error (let matplotlib's error propagate; do
  not create folders).
- `profile` not a `BeamProfile` raises `TypeError`.
- Top panel: deflection in mm against x in m. Y label "Deflection (mm)".
- Bottom panel: bending moment in N m against x in m. Y label
  "Bending moment (N m)". X label "x (m)" on the bottom panel.
- Both panels: horizontal line at zero; figure title is `profile.title`.
- Plotting convention: values plotted as signed, positive upward. So downward
  deflection is below the axis and the cantilever hogging moment is below the
  axis. (Some textbooks draw the BMD on the tension side instead; this spec
  does not.)
- Unit conversion to mm happens only in the plotting module (conventions.md).

## Tests (write these first)
`pytest.approx(..., rel=1e-3)` on SI magnitudes; `abs=1e-12` where the
expected value is zero. Hand calculations in each docstring.
Section and E as Part 1: E I = 200e9 x 1.0667e-7 = 21333 N m^2.

Calculation tests (append to `tests/test_beams.py`):

| # | Test | Inputs | Expected |
|---|------|--------|----------|
| 15 | Cantilever profile ends | case 1 | v(0) = 0, v(L) = -1.9531e-3 m, M(0) = -500 N m, M(L) = 0 |
| 16 | Cantilever profile mid-span | case 1, x = 0.25 m | v = -6.1035e-4 m, M = -250 N m |
| 17 | Cantilever profile matches Part 1 | case 1 | v(L) equals `cantilever_tip_load` tip deflection |
| 18 | SS profile ends and centre | case 2 | v(0) = v(L) = 0, v(L/2) = -1.9531e-3 m, M(0) = M(L) = 0, M(L/2) = +500 N m |
| 19 | SS profile quarter span | case 2, x = 0.25 m | v = -1.3428e-3 m, M = +250 N m |
| 20 | SS profile symmetry | case 2 | v and M arrays equal their reverses |
| 21 | SS profile matches Part 1 | case 2 | min v equals `simply_supported_central_load` max deflection, at x = L/2 |
| 22 | Output units and shape | both | x and deflection in m, moment in N*m, all length n_points |
| 23 | Bad n_points | 2, 4, 1, 101.0, True | ValueError for 2, 4, 1; TypeError for 101.0 and True |
| 24 | Non-positive inputs | P, L, E, I zero and negative, both profile functions | ValueError |
| 25 | Large deflection warning | case 1 and case 2 with E = 0.2 GPa | UserWarning |

Hand calcs:
- 16: v(0.25) = -1000 x 0.25^2 x (1.5 - 0.25) / (6 x 21333) = -78.125 / 128000
  = -6.1035e-4 m. M = -1000 x (0.5 - 0.25) = -250 N m.
- 19: v(0.25) = -2000 x 0.25 x (3 - 0.25) / (48 x 21333) = -1375 / 1.024e6
  = -1.3428e-3 m. M = 2000 x 0.25 / 2 = +250 N m.
- With n_points = 101 and L = 0.5 m or 1.0 m, x = L/4 and L/2 are sample
  points (indices 25 and 50).

Plot tests (`tests/test_beams_plot.py`):

| # | Test | Expected |
|---|------|----------|
| 26 | Returns a Figure with two axes | `isinstance(fig, Figure)`, `len(fig.axes) == 2` |
| 27 | Axis labels | exact strings given above |
| 28 | Plotted data in display units | top panel line y data min = -1.9531 (mm) for case 1; bottom panel y data at x = 0 is -500 |
| 29 | Save to file | `tmp_path / "beam.png"` exists and is non-empty |
| 30 | Wrong input type | passing a `CantileverTipLoadResult` raises TypeError |

## Out of scope (Part 2)
Shear force diagrams, slope plots, interactive windows (`plt.show()`), CLI or
GUI, other load cases, combined loads, annotations beyond the zero line.

## Done when (Part 2)
- All tests, Part 1 and Part 2, pass with the agent test command.
- `git diff` shows only the four files listed above, and `beams.py` changes
  are additions only.
- One profile value has been checked against a hand calculation, and a saved
  PNG has been looked at by the owner.
