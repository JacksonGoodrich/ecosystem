# Engineering & Agentic Coding Conventions

Edit anything marked **[EDIT]** to match your own habits. Keep this file short; if a rule isn't earning its place, delete it.

## Units and numbers
- SI throughout (m, kg, s, N, Pa, K). Show mm / MPa / GPa only in reported results, never inside calculations.
- Use **Pint** for all unit-bearing quantities in Python. No bare floats for physical quantities at function boundaries.
- State the unit in every variable name that is not a Pint quantity (e.g. `length_m`, `stress_pa`).
- Report results with sensible significant figures (3 s.f. unless told otherwise) and always with units.
- Angles in radians internally; convert to degrees only for display.

## Sign conventions and coordinates
- **[EDIT]** Right-handed Cartesian axes. x along the member axis, y vertical (up), z out of the page.
- **[EDIT]** Tension positive, compression negative.
- **[EDIT]** Sagging bending moment positive; downward deflection negative (y-up).
- **[EDIT]** Counter-clockwise moments and rotations positive about +z.
- If a source (textbook, standard, solver) uses a different convention, state the conversion explicitly.

## Assumptions
Every calculation or model must list, before the result:
1. Material model (linear elastic? isotropic? temperature-dependent?)
2. Geometry idealisation (beam, shell, solid; thin-wall valid if r/t > 10)
3. Boundary conditions and loads, including where and how applied
4. Validity limits (small deflection, elastic range, slenderness, etc.)
5. Any empirical factors (e.g. nut factor K) and their uncertainty

## Code style (Python)
- Python 3.11+, type hints on public functions, docstrings with units and assumptions.
- One module per calculation; pure functions where possible (inputs in, results out, no hidden state).
- Dependencies: numpy, scipy, matplotlib, pint, pytest. Ask before adding others.
- No silent fallbacks: raise a clear error on invalid input (negative length, zero thickness, out-of-range ratio).
- Keep calculation code separate from plotting, I/O and UI.

## Testing
- Write tests first or alongside the code, using the cases in `oracle-cases.md`.
- Compare floats with a stated relative tolerance (default 1e-3 for closed-form cases).
- Every bug fix gets a regression test, and an entry in `failure-log.md`.
- A result is not "done" until it matches a hand calculation or oracle case.

## CAD conventions (CadQuery / build123d)
- Model in mm (CAD convention); convert to SI when passing to analysis. State this at the boundary.
- Parametric: named dimensions at the top of the script, no magic numbers in features.
- Export STEP for exchange, STL for printing. Record the script version used.
- Fillets and chamfers last, since ordering is where generated geometry fails most.

## FEA conventions (Gmsh / CalculiX / FreeCAD)
- Always run a mesh convergence study (at least three refinement levels) before trusting a number.
- Report the quantity of interest, element type and order, and element count at each level.
- Check reaction forces against applied loads (equilibrium sanity check).
- Compare against a closed-form solution wherever one exists.
- Treat stress at point loads, sharp corners and constraints as singularities; do not report peak values there.
- Units in the solver deck must be consistent (mm-N-MPa or SI), declared at the top of the file.

## Project structure
```
project-name/
  README.md
  CLAUDE.md          # conventions + how to run tests (for Claude Code)
  src/
  tests/
  data/
  docs/
```

## Working with AI
- Give a written spec before asking for code (see `prompt-templates.md`).
- Ask the AI to state its assumptions and uncertainties, not just the answer.
- Verify with an independent method before accepting any result.
- Commit to Git before every agent run so changes can be reverted cleanly.
