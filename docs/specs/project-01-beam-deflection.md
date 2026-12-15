# Spec: Project 1, beam deflection module

Save as `docs/specs/project-01-beam-deflection.md` in the repo.
Spec version: 1.0 (2026-12-15)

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
judgement threshold, not from a standard; state that in a code comment.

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
