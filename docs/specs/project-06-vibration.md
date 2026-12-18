# Spec: Project 6, vibration hand calcs (SDOF, harmonic response, beam frequencies)

Save as `docs/specs/project-06-vibration.md` in the repo.
Spec version: 1.2 (2026-12-18). Decisions marked **[DECISION Dn]** were accepted by
the owner on 2026-12-18 (all recommended options; see `tier1-decisions.md`).

Version 1.2 additions (2026-12-18, after implementation; tests only, no module
change): every formula is now checked against Bottega, *Engineering Vibrations*
(see "Verification sources" near the end). Textbook oracle cases 55 to 57 and
tests A14, A15, B13 and C11 are added. Cases 23 to 25 now cite their sources.
The L / r_g < 50 limit is accepted as owner's judgement (D6-3).
Run "Version 1.2 tests" below once; the project is otherwise complete.

Version 1.1 changes (2026-12-18, before any run; no formula or oracle value changed):
- Test A8: the critical case is built with `sdof_from_zeta(m, k, 1.0)`. In v1.0,
  c = 1264.9 N s/m gave zeta = 0.9999913, which the code treats as underdamped,
  so the critical formula was never exercised (the test still passed).
- Part C eigenvalues: stored as brentq roots or 12 s.f. literals, with the
  brackets given here. Test C9 uses scaled characteristic equations. In v1.0 the
  residual of cos x cosh x = 1 at the 7 s.f. root 10.995608 is 4.8e-3, so the
  abs 1e-9 check could not pass.

Three parts. Run Claude Code **once per part**, in order, and commit between runs.
Project 10 (control) reuses Part A's system as a plant, and project 18 (modal
FEA) checks against Part C, so keep the interfaces as written.

| Run | Part | Files the agent may create |
|-----|------|----------------------------|
| 1 | A: SDOF properties and free vibration | `src/ecosystem/vibration_sdof.py`, `tests/test_vibration_sdof.py` |
| 2 | B: harmonic forced response and transmissibility | `src/ecosystem/vibration_forced.py`, `tests/test_vibration_forced.py` |
| 3 | C: Euler-Bernoulli beam natural frequencies | `src/ecosystem/vibration_beams.py`, `tests/test_vibration_beams.py` |

Prompt: "Implement Part X of docs/specs/project-06-vibration.md. Follow the
instructions for the agent in that file."

## Before run 1 (you, not the agent)
Check that cases 23 to 25 are in `docs/oracle-cases.md` (they are in the reorganised file of 2026-12-18, under this project's
heading). If not, paste the "Oracle additions" section at the bottom.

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
   test, `docs/oracle-cases.md` or any oracle value. Do not add dependencies.
   (Part C may import `scipy.optimize` for its self-check tests.)
7. Change only the files listed for that part. Report the final test output and
   a short summary of any decisions you made that this spec did not cover.

## Rules common to all parts
- Physical inputs are Pint quantities via `require_quantity`. Mass `"[mass]"`,
  stiffness `"[force] / [length]"`, damping `"[force] * [time] / [length]"`,
  angular frequency `"1 / [time]"`, time `"[time]"`.
- Ratios (zeta, r, magnification, transmissibility) are plain `float`.
- Outputs in SI. Results are frozen dataclasses. Warnings are `UserWarning`.
- `pytest.approx(..., rel=1e-3)` unless stated. Hand calc in each oracle test
  docstring.

## The rad/s versus Hz trap (read this first)
Pint treats `radian` as dimensionless, so `rad/s` and `Hz` are both `1/s`.
`Q_(63.2, "rad/s").to("Hz")` returns 63.2 Hz with no error, which is wrong by
2 pi. Therefore:
- Every result that is a frequency has **two separate fields**: `omega_*` in
  rad/s (angular) and `f_*` in Hz (cyclic), with `f = omega / (2 pi)` computed
  explicitly in code.
- Every input frequency is **angular** and named `omega`. The docstring says
  "angular frequency, rad/s; do not pass Hz".
- Never call `.to("Hz")` on an angular frequency. Test A9 checks the 2 pi.

## Sign conventions and definitions
- Displacement x positive in the direction of positive force. Free-response
  initial conditions `x0`, `v0` are signed.
- Phase lag `phi` of response behind force is in [0, pi] radians, positive
  meaning the response lags. Returned in radians; degrees for display only.
- Damping ratio `zeta = c / (2 sqrt(k m))`. Underdamped `0 <= zeta < 1`,
  critically damped `zeta == 1` (within rel 1e-9), overdamped `zeta > 1`.

---

## Part A: SDOF properties and free vibration (`vibration_sdof.py`)

### Assumptions (module docstring)
1. Linear spring, linear viscous damper, rigid lumped mass, one translational
   degree of freedom.
2. Spring mass neglected (no Rayleigh correction).
3. Damping is viscous. Structural (hysteretic) or Coulomb damping is out of scope.

### Interface
```python
@dataclass(frozen=True)
class SDOFSystem:
    m: Quantity
    k: Quantity
    c: Quantity            # may be 0 (undamped)
    omega_n: Quantity      # rad/s, sqrt(k/m)
    f_n: Quantity          # Hz
    c_critical: Quantity   # 2 sqrt(k m)
    zeta: float
    omega_d: Quantity | None   # rad/s, None unless 0 <= zeta < 1
    f_d: Quantity | None
    log_decrement: float | None  # 2 pi zeta / sqrt(1 - zeta^2), None unless underdamped

def sdof(m, k, c) -> SDOFSystem: ...
def sdof_from_zeta(m, k, zeta: float) -> SDOFSystem:
    """Builds c = 2 zeta sqrt(k m), then calls sdof."""          # [DECISION D6-1]
def springs_in_series(*ks) -> Quantity: ...   # 1 / sum(1/k_i)
def springs_in_parallel(*ks) -> Quantity: ... # sum(k_i)
def zeta_from_log_decrement(delta: float) -> float:
    """zeta = delta / sqrt(4 pi^2 + delta^2) (exact inverse)."""
def free_response(system: SDOFSystem, *, x0, v0, t) -> Quantity:
    """Displacement at time(s) t. t may be a scalar quantity or a 1D NumPy array
    quantity (see note). Uses the closed-form solution for each damping regime."""
```
Free response closed forms (Rao, Inman; standard results):
- underdamped: `x = e^(-zeta wn t) [x0 cos(wd t) + (v0 + zeta wn x0)/wd sin(wd t)]`
- critical: `x = [x0 + (v0 + wn x0) t] e^(-wn t)`
- overdamped: `s1,2 = -wn (zeta -/+ sqrt(zeta^2 - 1))`, `x = A e^(s1 t) + B e^(s2 t)`,
  `A = (v0 - s2 x0) / (s1 - s2)`, `B = x0 - A`
Treat `abs(zeta - 1) < 1e-9` as critical, so the formula switch does not divide by
`sqrt(zeta^2 - 1)` near zero.

**Array note.** `require_quantity` uses `math.isfinite` and rejects arrays. For `t`
only, validate locally: check it is a Pint quantity of `"[time]"`, convert to
seconds, check `np.all(np.isfinite(...))` and `np.all(t >= 0)`. Do not edit
`units.py`. (Project 11 proposes a shared array helper.)

### Validation and warnings
- `ValueError`: `m <= 0`, `k <= 0`, `c < 0`, `zeta < 0`, `delta <= 0`, negative `t`,
  fewer than one spring in the series or parallel helpers.
- `UserWarning`: `zeta > 0.3` in `sdof` is fine; no warning. `zeta == 0` gives
  `log_decrement = 0.0` and no warning.

### Tests
| ID | What | Expected |
|----|------|----------|
| A1 | Case 23 natural frequency | omega_n 63.246 rad/s, f_n 10.066 Hz |
| A2 | Case 23 damping | c_critical 1264.9 N s/m, zeta 0.079057 |
| A3 | Case 23 damped | omega_d 63.048 rad/s, f_d 10.034 Hz, log decrement 0.49829 |
| A4 | Inverse log decrement | `zeta_from_log_decrement(0.49829)` = 0.079057 |
| A5 | `sdof_from_zeta` | m 10 kg, k 40 kN/m, zeta 0.079057 gives c = 100 N s/m |
| A6 | Springs | two 80 kN/m in series = 40 kN/m; in parallel = 160 kN/m |
| A7 | Free response, underdamped | case 23, x0 1 mm, v0 0, t 0.05 s: x = -0.77942 mm |
| A8 | Free response, critical and overdamped | same m, k, x0, t: critical built with `sdof_from_zeta(m, k, 1.0)` gives 0.17619 mm; `sdof_from_zeta(m, k, 2.0)` gives 0.46171 mm. Also assert the critical system's `omega_d is None` and `log_decrement is None`, which proves the critical branch ran |
| A9 | 2 pi check | `f_n.magnitude == pytest.approx(omega_n.magnitude / (2 * math.pi), rel=1e-12)` |
| A10 | Initial conditions | free_response at t = 0 returns x0 in every regime (rel 1e-12) |
| A11 | Undamped | c = 0: zeta 0, omega_d == omega_n, log_decrement 0 |
| A12 | Array t | t = [0, 0.05] s returns a length-2 quantity in metres matching A10 and A7 |
| A13 | Validation | each error above; bare float `TypeError` |
| A14 | Case 56, log decrement (v1.2) | `zeta_from_log_decrement(math.log(20))` = 0.4304 (Bottega Ex. 2.12) |
| A15 | Case 56, free decay (v1.2) | m 4 kg, k 400 N/m, c 16 N s/m, x0 0.5 m, v0 0: omega_n 10 rad/s, zeta 0.2; `free_response` at t = 3 x (2 pi / omega_d) = 0.01066 m (Bottega Ex. 2.13) |

### Out of scope
Multi-DOF systems, rotational SDOF (it is the same maths; add later if needed),
Coulomb and hysteretic damping, Rayleigh spring-mass correction.

---

## Part B: harmonic forced response and transmissibility (`vibration_forced.py`)

### Assumptions (module docstring)
1. Steady-state response only; the transient has decayed.
2. Force `F(t) = F0 sin(omega t)` applied to the mass. Base excitation
   `y(t) = Y sin(omega t)`. Rotating unbalance `m_e e omega^2 sin(omega t)`,
   with `m` the **total** mass including `m_e` (Rao's convention).
3. Same linear SDOF model as Part A.

### Formulas (standard; Rao "Mechanical Vibrations" Ch. 3, on backlog for page refs)
With `r = omega / omega_n`:
- Magnification `M = 1 / sqrt((1 - r^2)^2 + (2 zeta r)^2)`; `X = M F0 / k`.
- Phase lag `phi = atan2(2 zeta r, 1 - r^2)`, in [0, pi].
- Force transmissibility (to the ground) and base-excitation displacement
  transmissibility share one formula:
  `TR = sqrt(1 + (2 zeta r)^2) M`.
- Rotating unbalance: `X = (m_e e / m) r^2 M`.
- Peak magnification for `zeta < 1/sqrt(2)`: at `r = sqrt(1 - 2 zeta^2)`,
  `M_peak = 1 / (2 zeta sqrt(1 - zeta^2))`.

### Interface
```python
@dataclass(frozen=True)
class HarmonicResponse:
    r: float
    magnification: float
    phase: Quantity         # radians
    amplitude: Quantity     # metres
    transmissibility: float
    transmitted_force: Quantity | None   # N, None only for base excitation

def force_response(system: SDOFSystem, *, F0, omega) -> HarmonicResponse: ...
def base_response(system: SDOFSystem, *, Y, omega) -> HarmonicResponse:
    """amplitude is the absolute mass displacement X = TR * Y."""
def unbalance_response(system: SDOFSystem, *, me_e, omega) -> HarmonicResponse:
    """me_e is the unbalance m_e * e in kg m."""
def peak_magnification(system: SDOFSystem) -> tuple[float, float] | None:
    """(r_peak, M_peak) or None if zeta >= 1/sqrt(2)."""
```

### Validation and warnings
- `ValueError`: `F0 <= 0`, `Y <= 0`, `me_e <= 0`, `omega <= 0`.
- `UserWarning`: `zeta == 0` and `abs(r - 1) < 0.02` ("undamped resonance:
  amplitude tends to infinity"). At exactly `r == 1` with `zeta == 0`, raise
  `ValueError`, because the result is infinite.

### Tests
| ID | What | Expected |
|----|------|----------|
| B1 | Case 24 ratio | r = 0.79057 |
| B2 | Case 24 response | M 2.5298, X 6.3246 mm, phase 0.32175 rad (18.435 deg) |
| B3 | Case 24 transmissibility | TR 2.5495, transmitted force 254.95 N |
| B4 | Resonance | r = 1: M = 1 / (2 zeta) = 6.3246, phase = pi/2 exactly (rel 1e-12) |
| B5 | Peak | r_peak 0.99373, M_peak 6.3444 |
| B6 | Isolation crossover | r = sqrt(2): TR = 1.0000 for any zeta (test zeta 0.079 and 0.5) |
| B7 | Isolation region | r = 2: TR 0.34768; r = 3: TR 0.13811 (case 23 zeta) |
| B8 | Limits | r -> 0 (omega = 1e-3 rad/s): M -> 1, phase -> 0; r = 100: phase -> pi (abs 0.01) |
| B9 | Unbalance | case 23, m_e e = 0.002 kg m, omega 50 rad/s: X = 0.31623 mm (r^2 M = 1.5811) |
| B10 | Base equals force TR | `base_response` amplitude / Y equals `force_response` TR, same r |
| B11 | Undamped resonance | zeta 0, r = 1 raises `ValueError`; r = 1.01 warns |
| B12 | Validation | each error above |
| B13 | Case 57, unbalance (v1.2) | m 4 kg, k 64 N/m, c 6.4 N s/m, me_e 0.1232 kg m: omega 6 rad/s gives amplitude 0.04998 m; omega 60 rad/s gives 0.03092 m (Bottega Ex. 3.15, 3.16) |

### Out of scope
Non-harmonic and transient forcing (Duhamel, shock spectra), multi-DOF, vibration
absorbers, frequency sweeps and plots (a plot helper can follow as an optional
Part D if wanted).

---

## Part C: Euler-Bernoulli beam natural frequencies (`vibration_beams.py`)

### Assumptions (module docstring)
1. Euler-Bernoulli beam: uniform, prismatic, linear elastic, slender. Shear
   deformation and rotary inertia neglected (Timoshenko effects).
2. Bending in one plane; I is about the bending axis the caller chooses.
3. No axial load, no added masses, no foundation.
4. `omega_n = (beta_n L)^2 sqrt(E I / (rho A L^4))`.

### Eigenvalue table `(beta_n L)`, first three modes
Values to 7 significant figures, for reading only. Each is a root of the
characteristic equation in the last column. The code must not store these
7 s.f. values (see below).

| Boundary condition key | Mode 1 | Mode 2 | Mode 3 | Characteristic equation |
|------------------------|--------|--------|--------|-------------------------|
| `"cantilever"` (fixed-free) | 1.875104 | 4.694091 | 7.854757 | cos x cosh x = -1 |
| `"pinned_pinned"` | pi | 2 pi | 3 pi | sin x = 0 |
| `"fixed_fixed"` | 4.730041 | 7.853205 | 10.995608 | cos x cosh x = 1 |
| `"free_free"` (elastic modes) | 4.730041 | 7.853205 | 10.995608 | cos x cosh x = 1 |
| `"fixed_pinned"` | 3.926602 | 7.068583 | 10.210176 | tan x = tanh x |

**Storage.** Either solve once at import with `scipy.optimize.brentq`
(`xtol=1e-15`) on the scaled equations below, or store literals to 12
significant figures. Pinned-pinned uses `n * math.pi` exactly. 10 s.f. literals
are not enough: they leave residuals up to 6e-9 in the scaled form.

Scaled characteristic equations (divide by cosh x so the residual stays of
order 1; the roots are the same) and brackets:

| Key | Scaled equation f(x) = 0 | Brackets, modes 1 to 3 | Roots to 12 s.f. |
|-----|--------------------------|------------------------|------------------|
| `cantilever` | cos x + 1 / cosh x | (1, 3), (4, 6), (7, 9) | 1.87510406871, 4.69409113297, 7.85475743824 |
| `fixed_fixed`, `free_free` | cos x - 1 / cosh x | (4, 5.5), (7, 8.5), (10, 12) | 4.73004074486, 7.85320462410, 10.9956078380 |
| `fixed_pinned` | tan x - tanh x | (3.5, 4.5), (6.5, 7.5), (10, 10.5) | 3.92660231205, 7.06858274563, 10.2101761228 |
| `pinned_pinned` | sin x | exact: pi, 2 pi, 3 pi | |

The fixed-pinned brackets stay clear of the tan poles at 3 pi/2, 5 pi/2 and
7 pi/2 (4.712, 7.854, 10.996). The 12 s.f. roots were checked by Claude in
Python on 2026-12-18: scaled residuals are below 3e-11.
**[DECISION D6-2]**: free-free rigid-body modes (zero frequency) are not returned.

### Interface
```python
@dataclass(frozen=True)
class BeamModes:
    boundary: str
    beta_L: tuple[float, ...]
    omega: tuple[Quantity, ...]   # rad/s
    f: tuple[Quantity, ...]       # Hz
    mass_per_length: Quantity     # rho A

def beam_natural_frequencies(*, E, I, rho, A, L, boundary: str,
                             n_modes: int = 3) -> BeamModes:
    """n_modes from 1 to 3."""
```
Inputs: `E` [pressure], `I` [length]^4, `rho` [mass]/[length]^3, `A` [length]^2,
`L` [length]. Callers can pass `I` from `ecosystem.sections` (project 2) or the
rectangle helper in `ecosystem.beams` (project 1).

### Validation and warnings
- `ValueError`: non-positive inputs, unknown boundary, `n_modes` outside 1 to 3
  or not an `int`.
- `UserWarning`: slenderness check. With `r_g = sqrt(I / A)`, warn if
  `L / r_g < 50` for the highest mode requested ("shear and rotary inertia
  become significant; Euler-Bernoulli overpredicts frequency"). The 50 is
  owner's judgement; record it as such. **[DECISION D6-3]**

### Tests
| ID | What | Expected |
|----|------|----------|
| C1 | Case 25 cantilever | L 0.5 m: omega_1 819.71 rad/s, f_1 130.46 Hz, f_2 817.58 Hz |
| C2 | Case 25 pinned-pinned | L 1.0 m: f_1 91.552 Hz, f_2 366.21 Hz (exactly 4 f_1) |
| C3 | Mode ratio | cantilever f_2 / f_1 = (4.694091 / 1.875104)^2 = 6.2669 |
| C4 | L^2 scaling | doubling L divides every f by 4 |
| C5 | Fixed-fixed vs free-free | same frequencies for the same beam |
| C6 | Mixed units | case 25 with E in GPa, rho in g/cm^3, dims in mm gives C1 |
| C7 | 2 pi | f = omega / 2 pi for every mode |
| C8 | Slenderness warning | cantilever 40 x 40 mm, L 0.3 m (L / r_g = 26): warns |
| C9 | Eigenvalues | (a) every value the module stores satisfies its **scaled** equation above to abs 1e-9; (b) each stored value matches the 7 s.f. table to abs 1e-6; (c) each stored value lies inside its bracket. Do not test the unscaled cos x cosh x form: its slope near x = 11 is about 3e4, so it amplifies rounding |
| C10 | Validation | each error above |
| C11 | Case 55, frequency parameters (v1.2) | case 25 cantilever: omega_n / sqrt(E I / (rho A L^4)) = 3.516, 22.03, 61.70 for modes 1 to 3 (Bottega Ex. 10.11, Table E10.11, lambda = 0) |

### Out of scope
Timoshenko beams, tip masses (Rayleigh method), axial-load stiffening, plates,
shells, multi-span beams, mode shapes (could be a later Part D).

---

## Silent-failure risks (keep in module docstrings)
1. **rad/s versus Hz.** See the section above. A 2 pi error looks plausible.
2. **Mass per unit length.** Passing `rho` in kg/m^3 but forgetting `A`, or
   passing total mass, gives a wrong but finite frequency. The interface forces
   both `rho` and `A`.
3. **Wrong bending axis.** Using I about the weak axis gives a lower, plausible
   frequency. The docstring tells the caller which plane they get.
4. **Damping near resonance.** M at r = 1 is set entirely by zeta, which is
   usually the least certain input. Quote resonant amplitudes with that caveat.
5. **Base versus force excitation.** Both use the TR formula but mean different
   things (force to ground, or absolute motion). Name the case in any report.
6. **Free-free rigid modes.** Two zero-frequency modes exist and are not listed.
   FEA (project 18) will show them; do not mistake them for errors.

## Done when (each run)
- All tests pass, old and new, with the agent test command.
- Only the files listed for that run changed (`git status`).
- The agent's summary lists any decision the spec did not cover.
- You have read the diff and committed.

---

## Version 1.2 tests (one Claude Code run, after cases 55 to 57 are pasted)
Prompt: "Read docs/specs/project-06-vibration.md, section 'Version 1.2 tests'.
Add tests A14 and A15 to tests/test_vibration_sdof.py, B13 to
tests/test_vibration_forced.py and C11 to tests/test_vibration_beams.py. Do not
change any module or existing test. Put the Bottega example number and the hand
calc in each docstring. Use rel 1e-3. Run the full suite with the agent test
command. If a new test fails, do not change the expected value or the module:
report the test, expected and actual values and your best guess at the cause,
then stop."
Commit: `Tests: Bottega textbook oracle cases 55 to 57 (project 6)`.

## Verification sources (Bottega, Engineering Vibrations; checked 2026-12-18)
| Item | Bottega reference |
|------|-------------------|
| omega_n = sqrt(k/m), zeta = c / (2 sqrt(k m)) | Eqs. 3.13, 3.14 |
| Free response, three regimes | Eqs. 3.16 to 3.18 (A1 = x0, A2 = v0 + w x0 for critical); Eq. 5.44 |
| omega_d = omega_n sqrt(1 - zeta^2) | Eq. 5.39 denominator |
| Log decrement and inverse | Section 2.2.3, Eqs. 2.84, 2.85 |
| Magnification M, phase lag | Section 3.3.3, Eqs. 3.50, 3.51, 3.54; Figs. 3.8, 3.9. Eq. 3.51 is printed as a plain arctan; atan2 gives the book's 0 to pi lag |
| Peak magnification | Eq. 3.55 (r_pk); M_peak by substitution into Eq. 3.50 |
| Force transmissibility | Section 3.3.4, Eqs. 3.72, 3.76, 3.77; TR = 1 at r = sqrt(2), Eq. 3.82 |
| Base excitation, absolute motion | Section 3.5.1, Eqs. 3.114 to 3.121 give relative motion U0 = h0 r^2 Gamma; X / Y = sqrt(1 + (2 zeta r)^2) Gamma derived from x = x_F + u (Claude, checked numerically) |
| Rotating unbalance, m = total mass | Section 3.5.2, Eqs. 3.138 to 3.143 |
| Beam frequency form, cantilever beta L | Section 10.4, Example 10.11, Table E10.11 (lambda = 0); other rows rest on the numerical roots |
| L / r_g < 50 | Owner's judgement, accepted 2026-12-18 |

## Oracle additions (paste into docs/oracle-cases.md; 23 to 25 before run 1, 55 to 57 before the v1.2 tests)

## Case 23: SDOF free vibration
- Source: hand calc (AI-derived). Formulas verified against Bottega Eqs. 2.84, 3.13 to 3.18, 2026-12-18.
- Inputs: m = 10 kg, k = 40 kN/m, c = 100 N s/m.
- Hand calc:
  - omega_n = sqrt(40000/10) = **63.246 rad/s**; f_n = 63.246 / 2 pi = **10.066 Hz**
  - c_c = 2 sqrt(40000 x 10) = **1264.9 N s/m**; zeta = 100 / 1264.9 = **0.079057**
  - omega_d = 63.246 sqrt(1 - 0.079057^2) = **63.048 rad/s** (10.034 Hz)
  - log decrement = 2 pi (0.079057) / sqrt(1 - 0.0062500) = **0.49829**
  - Free response, x0 = 1 mm, v0 = 0, t = 0.05 s: **x = -0.77942 mm**
- Tolerance: rel 1e-3.

## Case 24: Harmonic forced response and transmissibility
- Source: hand calc (AI-derived). Formulas verified against Bottega Eqs. 3.50, 3.51, 3.55, 3.77, 2026-12-18.
- System: case 23. F0 = 100 N, omega = 50 rad/s.
- Hand calc:
  - r = 50 / 63.246 = **0.79057**; static deflection F0/k = 2.5 mm
  - M = 1 / sqrt((1 - 0.625)^2 + (2 x 0.079057 x 0.79057)^2) = 1 / sqrt(0.140625 + 0.015625) = **2.5298**
  - X = 2.5298 x 2.5 = **6.3246 mm**; phase = atan2(0.125, 0.375) = **0.32175 rad (18.435 deg)**
  - TR = sqrt(1 + 0.015625) x 2.5298 = **2.5495**; transmitted force **254.95 N**
  - At resonance M = 1/(2 zeta) = **6.3246**; TR = 1 at r = sqrt(2) for any zeta
- Tolerance: rel 1e-3.

## Case 25: Beam natural frequencies (Euler-Bernoulli)
- Source: hand calc (AI-derived; beta_n L values re-derived from characteristic equations). Form and cantilever row verified against Bottega Ex. 10.11, 2026-12-18.
- Section: as cases 1 and 2 (steel, E = 200 GPa, b = 20 mm, h = 40 mm, I = 1.0667e-7 m^4), rho = 7850 kg/m^3, A = 8.0e-4 m^2, rho A = 6.28 kg/m.
- Cantilever, L = 0.5 m: omega_1 = 1.875104^2 sqrt(200e9 x 1.0667e-7 / (6.28 x 0.5^4)) = **819.71 rad/s, f_1 = 130.46 Hz**; f_2 = **817.58 Hz**
- Pinned-pinned, L = 1.0 m: omega_1 = pi^2 sqrt(21333 / 6.28) = **575.24 rad/s, f_1 = 91.552 Hz**; f_2 = **366.21 Hz**
- Cross-check for project 18 (modal FEA). Tolerance: rel 1e-3.

## Case 55: Cantilever frequency parameters (Bottega Example 10.11, lambda = 0)
- Source: Bottega, *Engineering Vibrations*, Section 10.4, Example 10.11,
  Table E10.11, row lambda = 0 (no axial load). omega_0 = sqrt(E I / (m L^4)),
  m = mass per unit length (from Eqs. 10.44 and (j-3) of the example).
- Book values: omega_1 / omega_0 = **3.516**, omega_2 / omega_0 = **22.03**,
  omega_3 / omega_0 = **61.70**.
- Hand calc: (beta_n L)^2 = 1.875104^2 = 3.5160, 4.694091^2 = 22.034,
  7.854757^2 = 61.697. All within rel 2.1e-4 of the book (mode 2: 2.04e-4).
- Test: any cantilever (case 25 beam is fine). Check
  omega_n / sqrt(E I / (rho A L^4)) against the book values, rel 1e-3.
- **Status:** textbook-sourced, 2026-12-18.

## Case 56: Log decrement and free decay (Bottega Examples 2.12 and 2.13)
- Source: Bottega, *Engineering Vibrations*, Section 2.2.3, Eqs. 2.84, 2.85, 2.90.
- Example 2.12: a 95% decay in one cycle, so x2 = 0.05 x1.
  - delta = ln(1/0.05) = **2.996** (2.995732)
  - zeta = delta / sqrt(4 pi^2 + delta^2) = **0.4304** (0.430371)
  - Test: `zeta_from_log_decrement(math.log(20))` = 0.4304, rel 1e-3.
- Example 2.13: m = 4 kg, k = 400 N/m, c = 16 N s/m, x0 = 0.5 m, v0 = 0.
  - omega_n = **10 rad/s**, zeta = **0.2**, T_d = 2 pi / omega_d = 0.64127 s
  - x(3 T_d) = 0.5 exp(-3 x 0.2 x 10 x 0.64127) = **0.01066 m** (0.0106649)
  - Test: `free_response(sdof(4 kg, 400 N/m, 16 N s/m), x0=0.5 m, v0=0 m/s,
    t=3 * T_d)` = 0.01066 m, rel 1e-3. Take T_d from `2 pi / system.omega_d`.
- **Status:** textbook-sourced, 2026-12-18.

## Case 57: Rotating unbalance (Bottega Examples 3.15 and 3.16)
- Source: Bottega Section 3.5.2, Eqs. 3.142, 3.143, 3.147. m is the total
  mass, including m_e (Eq. 3.138), the same as the spec's convention.
- System: m = 4 kg, k = 64 N/m, c = 6.4 N s/m, so omega_n = 4 rad/s and zeta = 0.2.
- Example 3.15: Omega = 6 rad/s, r = 1.5, r^2 M = **1.623** (1.62274). With
  X = 5 cm, m_e e = 4 x 0.05 / 1.623 = **0.1232 kg m** (0.123248).
  Transmitted force k X sqrt(1 + (2 zeta r)^2) = **3.732 N** (3.73181).
  - Test: `unbalance_response(system, me_e=0.1232 kg m, omega=6 rad/s)`:
    amplitude 0.04998 m (book 0.05 m, which inverts the rounded 0.1232), rel 1e-3.
- Example 3.16: Omega = 60 rad/s, r = 15, r^2 M = **1.004** (1.00410).
  X = 0.1232 x 1.004 / 4 = **0.03092 m** (0.0309264).
  - Test: same system, omega = 60 rad/s: amplitude 0.03092 m, rel 1e-3.
- Note: `unbalance_response` returns transmitted_force = TR x m_e e omega^2
  (owner decision 2026-12-18, recorded in tests/test_vibration_forced.py), so
  the force is testable. With the rounded m_e e = 0.1232 it gives 3.7303 N,
  rel 3.9e-4 from the book's 3.732 N, inside rel 1e-3. No test checks it yet.
- **Status:** textbook-sourced, 2026-12-18.
