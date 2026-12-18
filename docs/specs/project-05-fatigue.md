# Spec: Project 5, high-cycle fatigue (stress-life, Shigley Chapter 6)

Save as `docs/specs/project-05-fatigue.md` in the repo.
Spec version: 1.4 (2026-12-18). v1.4: owner decisions D5-5 to D5-7 from the
implementation runs recorded (sqrt(a) <= 0 raises; f Sut <= Se raises; f fit range ends
inclusive). No change to code or oracle values.
Earlier: 1.3 (2026-12-18). v1.3: kb uses Shigley's (d/7.62)^-0.107 form and
kb = 1 below 7.62 mm (11th ed. p. 312); textbook oracle cases 53 (Part A, Examples 6-3,
6-4, 6-6) and 54 (Part C, Examples 6-2, 6-18, Miner p. 354); new `fatigue_strength`
function; Miner scatter note (Eq. 6-68). Case 20 recomputed (Se = 159.98 MPa).
Earlier: 1.2 (2026-12-18). v1.2: Part C checked against Shigley 11th ed.
Sections 6-12 to 6-16 (owner-supplied pages); equation numbers updated; Langer uses
|sigma_m|; equivalent reversed stress gains SWT, Morrow and Walker (Eqs. 6-59 to 6-62);
new textbook oracle case 52 (Example 6-15).
Earlier: 1.1 (2026-12-18). v1.1: Part A and B constants replaced with the owner's
Shigley **11th edition** values (Table 6-2, Eq. 6-19, Table 6-4, Eqs. 6-35/6-36); oracle
cases 20 and 21 recomputed; test C11 corrected to 480.59. S-N line and f (Eq. 6-11, SI fit) verified.
Earlier: 1.0 (2026-12-18). Decisions marked **[DECISION Dn]** were accepted by
the owner on 2026-12-18 (all recommended options; see `tier1-decisions.md`).

This spec has three parts. Run Claude Code **once per part**, in order, and
commit between runs.

| Run | Part | Files the agent may create |
|-----|------|----------------------------|
| 1 | A: endurance limit and Marin factors | `src/ecosystem/fatigue_marin.py`, `tests/test_fatigue_marin.py` |
| 2 | B: stress concentration and notch sensitivity | `src/ecosystem/fatigue_notch.py`, `tests/test_fatigue_notch.py` |
| 3 | C: fluctuating stress, mean-stress criteria, S-N life, Miner | `src/ecosystem/fatigue.py`, `tests/test_fatigue.py` |

Prompt for each run: "Implement Part X of docs/specs/project-05-fatigue.md.
Follow the instructions for the agent in that file."

Suggested commit messages: `Project 5 run 1: endurance limit and Marin factors`,
`Project 5 run 2: notch sensitivity`, `Project 5 run 3: mean-stress criteria and S-N life`.

## Before run 1 (you, not the agent)
1. **Replace cases 20 and 21** in `docs/oracle-cases.md` with the v1.1 versions in the
   "Oracle additions" section at the bottom (the repo copy holds the 9th-edition values:
   Se 174.21 MPa and the kpsi Neuber fit). Case 22 is unchanged.
2. Part A and B constants were checked by the owner against Shigley 11th ed.
   on 2026-12-18 (v1.1), and Part C on the same day (v1.2). Also paste
   **cases 52, 53 and 54** (Shigley 11th ed. worked examples) from the bottom of this file.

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
7. Change only the files listed for that part. Report the final test output and
   a short summary of any decisions you made that this spec did not cover.

## Rules common to all parts
- Stresses and strengths are Pint quantities, validated with
  `require_quantity(value, "[pressure]", name)`. Diameters and radii use
  `"[length]"`. Strengths must be positive.
- Marin factors, Kt, q, Kf, f, reliability and damage are plain `float`.
  Reject non-finite values with `ValueError`. Cycle counts are plain `int` or
  `float` (life can be fractional); reject `bool`.
- All stress outputs are Pint quantities in pascals. Results are frozen
  dataclasses.
- Warnings are `UserWarning`; the function still returns. Each message names
  the check and the values, in MPa or mm for display.
- `pytest.approx(..., rel=1e-3)` on SI magnitudes. Hand calculation in each
  oracle test's docstring.
- Every table value and empirical constant gets a code comment with its source
  (for example "Shigley 11th ed. Table 6-2, owner-verified 2026-12-18").
  Part C items not yet checked say "AI-recalled, on verification backlog".

## Sign conventions (all parts)
- Normal stress: tension positive, compression negative (`conventions.md`).
- Alternating stress `sigma_a` is a **non-negative magnitude**. Mean stress
  `sigma_m` is **signed**.
- Factors of safety are positive floats. `float("inf")` means no failure
  predicted by that criterion (for example zero alternating and zero mean stress).
- **Compressive mean stress.** Shigley 11th ed. Eq. 6-42: for `sigma_m < 0`, every
  fatigue criterion returns `n_f = Se / sigma_a` (mean stress ignored, conservative;
  Gerber in particular is "entirely too conservative" for negative mean).
  First-cycle yield always uses Langer, Eq. 6-43: `n_y = Sy / (sigma_a + |sigma_m|)`. The code applies
  this and warns that it is doing so. **[DECISION D5-4]**

---

## Part A: endurance limit and Marin factors (`fatigue_marin.py`)

### Assumptions (module docstring)
1. Steels only. Shigley's endurance-limit relation and Marin curve fits are for
   steels; aluminium and other non-ferrous alloys have no true endurance limit.
2. Rotating-beam specimen endurance limit (Shigley 11th ed., owner-verified):
   `Se' = 0.5 Sut` for `Sut <= 1400 MPa`, else `Se' = 700 MPa`.
3. Marin equation: `Se = ka kb kc kd ke kf Se'`.
4. Fully reversed, constant-amplitude, high-cycle loading (about 10^6 cycles
   and above for "infinite" life).

### Marin factor sources (Shigley 11th ed., owner-verified 2026-12-18)
- **Surface factor** `ka = a Sut^b`, Sut in MPa (Shigley 11th ed. Table 6-2, Eq. 6-18).
  These differ from the 9th edition (machined was 4.51 / -0.265); do not mix editions:

| Finish | a (MPa) | b |
|--------|---------|---|
| `"ground"` | 1.38 | -0.067 |
| `"machined"` (also cold-drawn) | 3.04 | -0.217 |
| `"hot_rolled"` | 38.6 | -0.650 |
| `"as_forged"` | 54.9 | -0.758 |

  If the computed `ka > 1.0`, return it as computed but warn (it can only
  happen for very low Sut and means the fit is outside its range).
- **Size factor** `kb` (11th ed. Eq. 6-19, p. 312), d in mm:
  - bending and torsion: `(d / 7.62)^-0.107` for `7.62 <= d <= 51 mm` (use this
    exact form, as Shigley Example 6-4 does; the rounded `1.24 d^-0.107` gives
    0.9978 at 7.62 mm instead of 1); `1.51 d^-0.157` for `51 < d <= 254 mm`.
  - `0 < d < 7.62 mm`: `kb = 1.0` and warn (Shigley p. 312: "the data is quite
    scattered ... a value of kb = 1 is recommended").
  - `d > 254 mm` or `d <= 0`: raise `ValueError`.
  - axial: `kb = 1.0` (any d; d may be omitted).
  - Non-rotating or non-round sections need an equivalent diameter (Shigley
    Eq. 6-23, Table 6-3). **Out of scope**: the caller passes `d_equivalent`
    and the docstring says so. **[DECISION D5-1]**
- **Load factor** `kc` (11th ed. Eq. 6-25, owner-verified; Shigley: use 0.59 only for
  pure torsion, and kc = 1 with von Mises for combined loading): bending 1.0, axial 0.85, torsion 0.59.
- **Temperature factor** `kd` and **miscellaneous factor** `kf`: plain floats
  the caller must pass, no defaults. Range `0 < k <= 1.2`, else `ValueError`.
  (The kd polynomial, Eq. 6-27, is out of scope.) **[DECISION D5-2]**
- **Reliability factor** `ke` (11th ed. Table 6-4, 8% standard deviation of the
  endurance limit). Accept only these keys (percent):
  50: 1.000, 90: 0.897, 95: 0.868, 99: 0.814, 99.9: 0.753, 99.99: 0.702.
  Any other value raises `ValueError` (no interpolation).

### Interface
```python
@dataclass(frozen=True)
class EnduranceLimit:
    se_prime: Quantity   # Pa, rotating-beam specimen
    se: Quantity         # Pa, corrected
    ka: float
    kb: float
    kc: float
    kd: float
    ke: float
    kf: float

def specimen_endurance_limit(sut) -> Quantity: ...
def surface_factor(sut, finish: str) -> float: ...
def size_factor(d, loading: str) -> float:        # loading: "bending" | "torsion" | "axial"
    """d may be None only when loading == "axial"."""
def load_factor(loading: str) -> float: ...
def reliability_factor(reliability_percent: float) -> float: ...

def endurance_limit(sut, *, finish: str, d, loading: str,
                    kd: float, kf: float,
                    reliability_percent: float) -> EnduranceLimit: ...
```
All keyword arguments are required. Unknown strings raise `ValueError` listing
the valid options.

### Validation and warnings
- `ValueError`: `sut <= 0`; unknown finish or loading; `d <= 0` or `d > 254 mm`
  for bending or torsion; `kd` or `kf` outside (0, 1.2]; unlisted reliability.
- `UserWarning`: `sut > 1400 MPa` ("Se' capped at 700 MPa"); `ka > 1`;
  `d < 7.62 mm` ("kb set to 1, data scattered below 7.62 mm");
  `loading == "torsion"` with a note that Shigley's `kc = 0.59` approach is one
  of two options (the other is von Mises combination in Part C, which uses
  `kc = 1`). Do not combine both.

### Tests (write these first)
| ID | What | Expected |
|----|------|----------|
| A1 | Case 20 Se' | Sut 600 MPa: Se' = 300 MPa |
| A2 | Case 20 ka | machined, Sut 600 MPa: ka = 0.75860 |
| A3 | Case 20 kb | d 30 mm bending: kb = (30/7.62)^-0.107 = 0.86361 |
| A4 | Case 20 Se | full Marin: Se = 159.98 MPa |
| A5 | Se' cap | Sut 1500 MPa: Se' = 700 MPa and warning |
| A6 | kb branches | d 5 mm: 1.0 with warning; d 7.62 mm: 1.0 exactly; d 51 mm: 0.81594; d 100 mm: 0.73279; d 254 mm: 0.63302 |
| A7 | kb discontinuity | d just above 51 mm gives 0.81449 vs 0.81594 at 51 mm (the two fits differ by 0.18% there; documents that it is a curve-fit seam, not a bug) |
| A8 | Axial | `size_factor(None, "axial") == 1.0`; `load_factor("axial") == 0.85` |
| A9 | Reliability | each table key returns its value; 97 and 99.999 raise `ValueError` |
| A10 | Mixed units | Case 20 with Sut = 87.02 ksi and d = 1.1811 in gives Se = 159.98 MPa (rel 1e-3) |
| A11 | Validation | each `ValueError` above, parametrised; bare float raises `TypeError` |
| A13 | Case 53 textbook (Shigley Ex. 6-3, 6-4, 6-6) | Ex 6-3: machined, Sut 520 MPa: ka = 0.78253 (book 0.78). Ex 6-4: d 32 mm bending: kb = 0.85767 (book 0.86). Ex 6-6: Sut 105 ksi, machined, axial, kd = kf = 1, 99%: Se = 26.456 ksi = 182.41 MPa (book 26.5 ksi). rel 1e-3 on exact; rel 1e-2 on book |
| A12 | Frozen | assigning to a result field raises `FrozenInstanceError` |

### Out of scope
Non-steels, the kd polynomial, equivalent diameters for non-round sections,
surface treatments (shot peening, nitriding), corrosion fatigue.

---

## Part B: stress concentration and notch sensitivity (`fatigue_notch.py`)

### Assumptions (module docstring)
1. `Kt` is read by the user from a chart (Peterson, Shigley Table A-15). The code
   does not look up Kt.
2. `Kf = 1 + q (Kt - 1)`; `Kfs = 1 + q_s (Kts - 1)`.
3. Neuber notch sensitivity: `q = 1 / (1 + sqrt(a) / sqrt(r))`, so
   `Kf = 1 + (Kt - 1) / (1 + sqrt(a)/sqrt(r))` (11th ed. Eq. 6-34, owner-verified).
4. Neuber constant for steels, **SI form** (11th ed. Eqs. 6-35 and 6-36,
   owner-verified 2026-12-18), Sut in MPa, sqrt(a) in sqrt(mm):
   - bending or axial (Eq. 6-35): `sqrt(a) = 1.24 - 2.25e-3 S + 1.60e-6 S^2 - 4.11e-10 S^3`,
     valid 340 <= Sut <= 1700 MPa
   - torsion (Eq. 6-36): `sqrt(a) = 0.958 - 1.83e-3 S + 1.43e-6 S^2 - 4.11e-10 S^3`,
     valid 340 <= Sut <= 1500 MPa
   The SI fit is used (not the kpsi fit) so that no hidden unit conversion is needed.
   The code strips units **inside one private function**: Sut to MPa magnitude,
   result attached as mm**0.5, with a comment. The SI and kpsi fits differ by
   about 0.2% (bending) and 1% (torsion) at 600 MPa; that is the fit, not a bug.

### Interface
```python
def neuber_sqrt_a(sut, loading: str) -> Quantity:
    """Returns sqrt(a) as a Pint quantity with units of mm**0.5."""

def notch_sensitivity(r, sut, loading: str) -> float:
    """q from Neuber. r is the notch root radius."""

def fatigue_kf(kt: float, q: float) -> float:
    """Kf = 1 + q (Kt - 1). Requires kt >= 1, 0 <= q <= 1."""
```
`loading` is `"bending"`, `"axial"` or `"torsion"` (bending and axial share a fit).

### Validation and warnings
- `ValueError`: `kt < 1`; `q` outside [0, 1]; `r <= 0`; `sut <= 0`; the fit gives
  `sqrt(a) <= 0`. The cubic crosses zero just above each fit range (Sut >= 1749.5 MPa
  bending/axial, >= 1617.5 MPa torsion), where q would be >= 1 or undefined; the message
  suggests q = 1. **[DECISION D5-5]**
- `UserWarning`: Sut outside the fit range (340 to 1700 MPa bending/axial,
  340 to 1500 MPa torsion; range ends inclusive) while `sqrt(a) > 0`; `r < 0.25 mm`
  ("very sharp notch; q from Neuber is uncertain, consider q = 1").

### Tests
| ID | What | Expected |
|----|------|----------|
| B1 | Case 21 sqrt(a) bending | Sut 600 MPa: 0.377224 mm^0.5 |
| B2 | Case 21 q bending | r = 3 mm: q = 0.82116 |
| B3 | Case 21 Kf | Kt = 2.0: Kf = 1.82116 |
| B4 | Case 21 torsion | sqrt(a) = 0.286024 mm^0.5; q_s = 0.85827 |
| B5 | Limits | `fatigue_kf(1.0, 0.7) == 1.0`; `fatigue_kf(2.5, 1.0) == 2.5`; `fatigue_kf(2.5, 0.0) == 1.0` |
| B6 | Trend | q rises with r (r = 0.5, 1, 3, 10 mm strictly increasing) and with Sut |
| B7 | Units | r = 0.11811 in gives the same q as 3 mm; Sut = 87.023 ksi gives the same sqrt(a) as 600 MPa |
| B8 | Warnings and errors | as listed, parametrised |

### Out of scope
Kt lookup, Heywood/Peterson alternatives, size effects on q, aluminium q curves.

---

## Part C: fluctuating stress, mean-stress criteria, S-N life, Miner (`fatigue.py`)

### Assumptions (module docstring)
1. Uniaxial or proportional (in-phase) loading. Non-proportional multiaxial
   fatigue is out of scope.
2. Combined loading uses Shigley's von Mises approach (11th ed. Section 6-16,
   Eqs. 6-66, 6-67, owner-verified):
   `sigma_a' = sqrt((Kf sigma_a)^2 + 3 (Kfs tau_a)^2)` and likewise for mean.
   Shigley: do not apply `kc = 0.59` (already in von Mises); use `kc = 1` unless
   axial stress dominates (then 0.85). Axial and bending Kf may differ: Shigley
   sums `(Kf)_bending sigma_bending + (Kf)_axial sigma_axial` before squaring; the
   caller does that sum and passes it as `sigma_a` with `kf_sigma = 1`, or passes a
   single Kf. For first-cycle yield with combined loading use
   `sigma'_max ~ sigma_a' + sigma_m'` (Shigley's conservative shortcut), which is
   what Langer with these inputs gives.
3. Infinite-life criteria (Shigley 11th ed. Section 6-13, owner-verified 2026-12-18),
   all for `sm >= 0`:
   - Goodman (Eq. 6-41): `1/n = sa/Se + sm/Sut`
   - Soderberg (Eq. 6-50): `1/n = sa/Se + sm/Sy`
   - Gerber (Eq. 6-48): `n = 0.5 (Sut/sm)^2 (sa/Se) [-1 + sqrt(1 + (2 sm Se / (Sut sa))^2)]`
   - ASME elliptic (Eq. 6-52): `n = 1 / sqrt((sa/Se)^2 + (sm/Sy)^2)`
   - Langer first-cycle yield (Eq. 6-43): `n_y = Sy / (sa + |sm|)`
   - For `sm < 0`: Eq. 6-42, `n = Se / sa` for every fatigue criterion.
   Morrow and SWT infinite-life forms (Eqs. 6-46, 6-54) are out of scope.
   For `sm == 0`, Gerber's formula divides by zero: return `Se / sa` directly.
4. S-N line (Shigley 11th ed. Eqs. 6-12 to 6-15 and Fig. 6-21, owner-verified),
   valid 10^3 <= N <= 10^6:
   `a = (f Sut)^2 / Se`, `b = -(1/3) log10(f Sut / Se)`, `N = (sigma_rev / a)^(1/b)`.
   `log` is base 10 (the line spans three decades, 10^3 to 10^6).
   The fatigue strength fraction `f` is a **required input**. A helper gives the
   **SI** curve fit (11th ed. Eq. 6-11, owner-verified 2026-12-18):
   `f = 1.06 - 4.1e-4 S + 1.5e-7 S^2` (S in MPa, valid 500 < S < 1400 MPa).
   Below 500 MPa Shigley's practice is f = 0.9; the helper warns outside the range
   and still returns the fit value. **[DECISION D5-3]** The range ends are inclusive:
   Sut of exactly 500 or 1400 MPa does not warn (the fit is continuous there).
   **[DECISION D5-7]**
   `sn_curve` requires `f Sut > Se`; otherwise `b >= 0` and the line slopes the wrong
   way (1/b is infinite at equality), so it raises `ValueError`. **[DECISION D5-6]**
5. Equivalent completely reversed stress for finite life (Shigley 11th ed.
   Section 6-14, Eqs. 6-59 to 6-62, owner-verified). `method` is required:
   - `"goodman"` (6-59): `sigma_ar = sa / (1 - sm/Sut)`. Shigley: "very inaccurate ...
     almost always in the very conservative sense".
   - `"morrow"` (6-60): `sigma_ar = sa / (1 - sm/sigma_f)`; `sigma_f` required.
     Helper `sae_fatigue_strength_coefficient(sut)` gives Eq. 6-44,
     `sigma_f' = Sut + 345 MPa` (steels, HB <= 500; "very crude").
   - `"swt"` (6-61): `sigma_ar = sqrt((sm + sa) sa)`; needs no material property.
   - `"walker"` (6-62): `sigma_ar = (sm + sa)^(1 - gamma) sa^gamma`; `gamma` required.
     Helper `walker_gamma_steel(sut)` gives Eq. 6-57, `gamma = -0.0002 Sut + 0.8818`
     (Sut in MPa).
   Shigley's ranking for steels (best fit first): Walker, Morrow, SWT, Goodman.
   For `sm < 0`, return `sa` for Goodman and Morrow (consistent with Eq. 6-42) and warn;
   SWT and Walker use their formula as written, provided `sm + sa > 0`
   (`sigma_max <= 0` raises `ValueError`).
6. Palmgren-Miner linear damage (11th ed. Eq. 6-69), `D = sum(n_i / N_i)`, failure
   at `D = 1`. Load sequence effects are ignored, and so is damage to the endurance
   limit (stresses below Se count as zero even after overstress); say so. Shigley
   Eq. 6-68: experimentally failure occurs at `sum = c` with `0.7 < c < 2.2`, so D is
   a scatter-band estimate, not a sharp limit. Manson's method is out of scope.

### Interface
```python
@dataclass(frozen=True)
class FluctuatingStress:
    sigma_max: Quantity
    sigma_min: Quantity
    sigma_a: Quantity        # (max - min) / 2, >= 0
    sigma_m: Quantity        # (max + min) / 2, signed
    stress_ratio: float      # R = min / max; nan if max == 0

def from_max_min(sigma_max, sigma_min) -> FluctuatingStress:
    """Requires sigma_max >= sigma_min."""

def von_mises_amplitudes(*, sigma_a, sigma_m, tau_a, tau_m,
                         kf_sigma: float, kfs_tau: float) -> tuple[Quantity, Quantity]:
    """Returns (sigma_a', sigma_m') with Kf applied to both alternating and mean
    (Shigley's conservative default)."""

@dataclass(frozen=True)
class FatigueSafety:
    goodman: float
    soderberg: float
    gerber: float
    asme_elliptic: float
    langer: float            # first-cycle yield
    governing_fatigue: str   # name of the criterion the caller selected
    n_fatigue: float         # value for the selected criterion
    n_governing: float       # min(n_fatigue, langer)

def safety_factors(sigma_a, sigma_m, *, se, sut, sy,
                   criterion: str) -> FatigueSafety:
    """criterion is required: "goodman" | "soderberg" | "gerber" | "asme_elliptic".
    All five values are always computed so the user can compare them."""

def fatigue_strength_fraction(sut) -> float:   # helper, warns outside 500-1400 MPa

@dataclass(frozen=True)
class SNCurve:
    a: Quantity      # Pa
    b: float
    se: Quantity
    sut: Quantity
    f: float

def sn_curve(*, sut, se, f: float) -> SNCurve: ...
def fatigue_strength(curve: SNCurve, n_cycles: float) -> Quantity:
    """Sf = a N^b (Eq. 6-12) for 10^3 <= N <= 10^6; Se for N > 10^6;
    below 10^3 returns a N^b and warns (low-cycle regime)."""
def cycles_to_failure(curve: SNCurve, sigma_rev) -> float:
    """float("inf") if sigma_rev <= se."""
def equivalent_reversed_stress(sigma_a, sigma_m, *, method: str, sut=None,
                               sigma_f=None, gamma: float | None = None) -> Quantity:
    """method: "goodman" (needs sut) | "morrow" (needs sigma_f) | "swt" |
    "walker" (needs gamma). Missing required argument for the method -> ValueError;
    an argument the method does not use -> ValueError (no silent ignoring)."""
def sae_fatigue_strength_coefficient(sut) -> Quantity:   # Eq. 6-44, Sut + 345 MPa
def walker_gamma_steel(sut) -> float:                    # Eq. 6-57, warns if result outside (0, 1]
def miner_damage(blocks: Sequence[tuple[float, float]]) -> float:
    """blocks: (applied cycles n_i, life N_i). N_i may be inf (contributes 0)."""
```

### Validation and warnings
- `ValueError`: `sigma_max < sigma_min`; negative `sigma_a`; `sy > sut`;
  `se >= sut`; `f` outside (0, 1); `f Sut <= Se` (D5-6); unknown criterion or method; `sigma_m >= sut`
  (Goodman) or `sigma_m >= sigma_f` (Morrow); `sigma_max <= 0` for SWT/Walker;
  `gamma` outside (0, 1]; missing or unused method argument; negative cycles.
- `UserWarning`:
  - `cycles_to_failure` result below 10^3 ("low-cycle regime; S-N line not
    valid, use strain-life"). Between 10^3 and 10^6 no warning.
  - `sigma_m < 0` (compressive mean handling applied, see sign conventions).
  - `n_governing` comes from Langer ("first-cycle yield governs").
  - `miner_damage` result >= 1 ("predicted failure").

### Tests
| ID | What | Expected |
|----|------|----------|
| C1 | Oracle case 8 | Goodman n = 1.25 (sa 100, sm 150, Se 200, Sut 500 MPa) |
| C2 | Case 21 all criteria | Sy 450 MPa: Goodman 1.2500, Soderberg 1.2000, Gerber 1.5612, ASME 1.6641, Langer 1.8000 |
| C3 | Gerber self-check | n sa/Se + (n sm/Sut)^2 = 1 (rel 1e-9) |
| C4 | Ordering | Soderberg <= Goodman <= Gerber for sm > 0 (case 21) |
| C5 | Zero mean | sm = 0: Goodman = Soderberg = Gerber = ASME = Se / sa |
| C6 | Case 22 S-N | f 0.9, Sut 600, Se 200 MPa: a = 1458 MPa, b = -0.143788 |
| C7 | Case 22 life | sigma_rev 350 MPa: N = 20,405 cycles |
| C8 | Case 22 Goodman equivalent | sa 200, sm 150, Sut 600: sigma_rev 266.67 MPa, N = 135,235 |
| C8b | Case 52 (Shigley Ex. 6-15), inputs in ksi | sa 48, sm 24, Sut 100, Se 40 ksi, f 0.84: a = 176.4 ksi, b = -0.107406; sigma_ar Goodman 63.158, Morrow (sigma_f 150 ksi) 57.143, SWT 58.788, Walker (gamma 0.74) 53.337 ksi; N = 14,227 / 36,124 / 27,736 / 68,631 (rel 1e-3). Also assert the book's rounded sigma_ar (63, 57, 59, 53 ksi) within rel 1e-2 |
| C8c | Helpers | `sae_fatigue_strength_coefficient(600 MPa)` = 945 MPa; `walker_gamma_steel(600 MPa)` = 0.7618 |
| C8d | Method arguments | `method="morrow"` without `sigma_f`, and `method="swt"` with `sut` given, both raise `ValueError` |
| C8e | Case 54 textbook (Shigley Ex. 6-2, ksi) | Sut 90, Se 45 ksi, f 0.86: a = 133.13 ksi, b = -0.078509; Sf at 10^4 = 64.600 ksi (book 65); N at 55 ksi = 77,614 (book 77,500) |
| C8f | Case 54 textbook (Shigley Ex. 6-18, Morrow + Miner) | Sut 151, Se 67.5 ksi, f 0.795, sigma_f 201 ksi: a = 213.49 ksi, b = -0.083347; cycle 1 (sa 70, sm 10): sigma_ar 73.665 ksi, N = 350,421 (book 351,000); cycle 2 (sa 10, sm 50): sigma_ar 13.311 ksi < Se, N = inf; D per block = 1/350,421, so blocks to failure = 350,421 |
| C8g | Case 54 textbook (Shigley p. 354) | Sut 80, Se 40 ksi, f 0.9: a = 129.6 ksi, b = -0.085091; N at 60 ksi = 8,522 (book 8,520) |
| C9 | Case 22 Miner | 5,000 cycles at 350 MPa plus 10,000 at 300 MPa (N = 59,613): D = 0.41278 |
| C10 | Infinite life | sigma_rev = 150 MPa < Se: N = inf; contributes 0 to Miner |
| C11 | Low-cycle warning | sigma_rev 600 MPa: N = 480.59 (below 10^3) warns; 500 MPa gives N = 1708 and no warning |
| C12 | from_max_min | max 250, min -50 MPa: sa 150, sm 100, R = -0.2 |
| C13 | Fully reversed | max 100, min -100: sm 0, R = -1 |
| C14 | Von Mises combination | sa 50, ta 30 (kf 1.8, kfs 1.5): sigma_a' = sqrt(90^2 + 3 x 45^2) = 119.06 MPa |
| C15 | Compressive mean | sm -100, sa 100, Se 200, Sut 500, Sy 450: all four fatigue criteria = 2.0, Langer = 450/200 = 2.25, warning |
| C16 | f helper | Sut 600 MPa: 0.8680; 1000 MPa: 0.8000; 1400 MPa: 0.7800; 450 and 1500 MPa warn. Hand calc at 600: 1.06 - 0.246 + 0.054 = 0.868 |
| C17 | Validation | each error above, parametrised |

Hand calc C8b (Goodman): 48 / (1 - 24/100) = 48 / 0.76 = 63.158 ksi;
a = (0.84 x 100)^2 / 40 = 176.4 ksi; b = -(1/3) log10(84/40) = -0.107406;
N = (63.158/176.4)^(1/-0.107406) = 14,227. The book's 15,000 comes from rounding
sigma_ar to 63 ksi first (N is very sensitive: 1/b = -9.31).

Hand calc C14: 1.8 x 50 = 90 MPa, 1.5 x 30 = 45 MPa, 3 x 45^2 = 6075,
8100 + 6075 = 14175, sqrt = **119.06 MPa**.

### Out of scope
Strain-life (low-cycle) fatigue, rainflow counting (project 11 territory),
crack growth (LEFM), non-proportional multiaxial loading, welded-joint
fatigue classes (BS 7608, Eurocode 3), Morrow/SWT infinite-life safety factors,
brittle materials (Smith-Dolan, Section 6-15), pure-shear shortcut (Ssu = 0.67 Sut).

---

## Silent-failure risks (keep in module docstrings)
1. **Marin table values** were checked against Shigley 11th ed. A wrong exponent
   gives a plausible Se 10 to 20% off, so keep the source comments.
2. **Neuber constant units.** The SI fit takes Sut in MPa and returns sqrt(mm).
   Feeding it kpsi, or using sqrt(a) with r in inches, gives a q that still looks
   reasonable. Tests B1 and B7 catch it.
3. **Torsion counted twice.** Using `kc = 0.59` and also the von Mises factor
   sqrt(3) double-penalises torsion. Pick one.
4. **Kf on the mean stress.** Shigley applies Kf to both components by
   default; some texts do not for ductile materials. This changes n by up to Kf.
5. **S-N outside 10^3 to 10^6 cycles.** The line is extrapolated silently by
   most hand calcs. The code warns below 10^3; above 10^6 it returns infinity
   only if sigma_rev <= Se.
6. **Miner's rule** ignores load order. High-then-low sequences fail earlier
   than D = 1 predicts.
7. **Mixing Shigley editions.** The 9th and 11th edition surface-factor constants
   differ (machined 4.51/-0.265 vs 3.04/-0.217): Se at 600 MPa changes by 8%.

## Done when (each run)
- All tests pass, old and new, with the agent test command.
- Only the files listed for that run changed (`git status`).
- The agent's summary lists any decision the spec did not cover.
- You have read the diff and committed.

---

## Oracle additions (paste into docs/oracle-cases.md before run 1)

## Case 20: Corrected endurance limit (Marin)
- Source: hand calc (AI-derived), constants from Shigley 11th ed. Table 6-2, Eq. 6-19, Table 6-4 (owner-verified 2026-12-18).
- Inputs: steel, Sut = 600 MPa, machined, d = 30 mm, rotating bending, kd = kf = 1, 99% reliability.
- Hand calc:
  - Se' = 0.5 x 600 = **300 MPa**
  - ka = 3.04 x 600^-0.217 = **0.75860**
  - kb = (30/7.62)^-0.107 = **0.86361**
  - kc = 1 (bending), ke = 0.814 (99%)
  - Se = 0.75860 x 0.86361 x 1 x 1 x 0.814 x 1 x 300 = **159.98 MPa**
- Tolerance: rel 1e-3.

## Case 21: Notch sensitivity and mean-stress criteria
- Source: hand calc (AI-derived). Neuber fits owner-verified (11th ed. Eqs. 6-35, 6-36); criteria forms still on the backlog.
- Notch: Sut = 600 MPa, r = 3 mm, Kt = 2.0, bending (SI fit).
  - sqrt(a) = 1.24 - 2.25e-3(600) + 1.60e-6(600)^2 - 4.11e-10(600)^3
    = 1.24 - 1.35 + 0.576 - 0.088776 = **0.377224 mm^0.5**
  - q = 1 / (1 + 0.377224 / sqrt(3)) = 1 / (1 + 0.217790) = **0.82116**; Kf = 1 + 0.82116(1) = **1.82116**
  - Torsion: sqrt(a) = 0.958 - 1.098 + 0.5148 - 0.088776 = **0.286024 mm^0.5**, q_s = 1 / (1 + 0.165136) = **0.85827**
- Criteria: sa = 100, sm = 150, Se = 200, Sut = 500, Sy = 450 MPa.
  - Goodman 1/(0.5 + 0.3) = **1.2500**; Soderberg 1/(0.5 + 0.3333) = **1.2000**
  - Gerber 0.5(500/150)^2(0.5)[-1 + sqrt(1 + (2 x 150 x 200 / (500 x 100))^2)] = **1.5612**
  - ASME elliptic 1/sqrt(0.25 + 0.1111) = **1.6641**; Langer 450/250 = **1.8000**
- Tolerance: rel 1e-3.

## Case 22: S-N life and Miner's rule
- Source: hand calc (AI-derived; on the verification backlog).
- Inputs: Sut = 600 MPa, Se = 200 MPa, f = 0.9.
  - a = (0.9 x 600)^2 / 200 = **1458 MPa**; b = -(1/3) log10(540/200) = **-0.143788**
  - N at 350 MPa = (350/1458)^(1/-0.143788) = **20,405 cycles**
  - N at 300 MPa = **59,613 cycles**
  - Goodman equivalent: sa 200, sm 150 -> sigma_rev = 200 / (1 - 150/600) = **266.67 MPa**, N = **135,235**
  - Miner: 5,000/20,405 + 10,000/59,613 = 0.24503 + 0.16775 = **D = 0.41278**
- Tolerance: rel 1e-3.

## Case 52: Equivalent reversed stress and life, four criteria (textbook)
- Source: Shigley's Mechanical Engineering Design, 11th ed., Example 6-15 (pp. 344-345),
  owner-supplied pages 2026-12-18. Book answers are rounded; exact values below are
  recomputed from the book's inputs.
- Inputs: sa = 48 ksi, sm = 24 ksi, Sut = 100 ksi, Se = 40 ksi, f = 0.84 (book Fig. 6-23),
  sigma_f' = Sut + 50 = 150 ksi (Eq. 6-44), gamma = 0.74 (book Example 6-13).
- S-N: a = 84^2 / 40 = **176.4 ksi**; b = -(1/3) log10(2.1) = **-0.107406**.
- sigma_ar and N (exact; book value in brackets):
  - Goodman 48/0.76 = **63.158 ksi**, N = **14,227** [63 ksi, 15,000]
  - Morrow 48/(1 - 24/150) = **57.143 ksi**, N = **36,124** [57 ksi, 37,000]
  - SWT sqrt(72 x 48) = **58.788 ksi**, N = **27,736** [59 ksi, 27,000]
  - Walker 72^0.26 x 48^0.74 = **53.337 ksi**, N = **68,631** [53 ksi, 73,000]
- Tolerance: rel 1e-3 on exact values; rel 1e-2 on the book's rounded sigma_ar.
  Book lives differ by up to 6% because the book rounds sigma_ar before Eq. 6-15.

## Case 53: Marin factors (textbook)
- Source: Shigley's Mechanical Engineering Design, 11th ed., Examples 6-3 (p. 311),
  6-4 (pp. 313-314) and 6-6 (p. 319), owner-supplied pages 2026-12-18.
- Ex 6-3: machined, Sut = 520 MPa: ka = 3.04 x 520^-0.217 = **0.78253** [book 0.78].
- Ex 6-4(a): rotating bending, d = 32 mm: kb = (32/7.62)^-0.107 = **0.85767** [book 0.86].
  (Part (b), non-rotating d_e = 0.37d, is out of scope: D5-1.)
- Ex 6-6: Sut = 105 ksi (the book's 650 F value; the temperature step is out of scope),
  machined, axial, kd = 1, kf = 1, 99%:
  - Se' = 0.5 x 105 = 52.5 ksi; Sut = 723.95 MPa; ka = 3.04 x 723.95^-0.217 = 0.72831
    (book uses the kpsi constants: 2.0 x 105^-0.217 = 0.7285, shown as 0.73)
  - Se = 0.72831 x 1 x 0.85 x 1 x 0.814 x 1 x 52.5 = **26.456 ksi = 182.41 MPa** [book 26.5 ksi]
- Tolerance: rel 1e-3 on exact values; rel 1e-2 on book values.

## Case 54: S-N line and Miner's rule (textbook)
- Source: Shigley 11th ed. Example 6-2 (p. 308), Example 6-18 (pp. 352-353) and the
  Miner illustration on p. 354, owner-supplied pages 2026-12-18.
- Ex 6-2: Sut = 90, Se = 45 ksi, f = 0.86. a = 77.4^2/45 = **133.13 ksi**;
  b = -(1/3) log10(1.72) = **-0.078509**; Sf(10^4) = **64.600 ksi** [65];
  N at 55 ksi = (55/133.13)^(1/b) = **77,614** [77,500].
- Ex 6-18: Sut = 151, Se = 67.5 ksi, f = 0.795, Morrow with sigma_f' = 201 ksi.
  a = **213.49 ksi**, b = **-0.083347**. Cycle 1: sa 70, sm 10, sigma_ar = 70/(1 - 10/201)
  = **73.665 ksi**, N = **350,421** [351,000]. Cycle 2: sa 10, sm 50, sigma_ar = **13.311 ksi**
  < Se, infinite. Cycle 3 has negative mean and sa below Se: no damage.
  Blocks to failure = 1 / (1/350,421) = **350,421** [351,000].
- p. 354: Sut = 80, Se = 40 ksi, f = 0.9: a = **129.6 ksi**, b = **-0.085091**,
  N at 60 ksi = **8,522** [8,520].
- Tolerance: rel 1e-3 on exact values; rel 1e-2 on book values.
