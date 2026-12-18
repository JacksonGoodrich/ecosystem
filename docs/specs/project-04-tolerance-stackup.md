# Spec: Project 4, 1D tolerance stack-up (worst case, RSS, Monte Carlo)

Save as `docs/specs/project-04-tolerance-stackup.md` in the repo.
Spec version: 1.1 (2026-12-18): Part B assumption 3 reworded to match the NumPy
compatibility policy; new oracle cases 50 and 51 (Fischer Examples 7.1/8.1 and
7.2/8.2) with tests A22 and A23. No change to existing code behaviour.
Version 1.0 (2026-12-16)

This spec has two required parts and one optional part. Run Claude Code
**once per part**, in order, and commit after each run so each diff stays
small enough to review.

| Run | Part | Files the agent may create |
|-----|------|----------------------------|
| 1 | A: contributors, worst case, RSS, gap check | `src/ecosystem/tolerances.py`, `tests/test_tolerances.py` |
| 2 | B: Monte Carlo with sampling error | `src/ecosystem/tolerances_mc.py`, `tests/test_tolerances_mc.py` |
| 3 (optional) | C: histogram plot and demo study | `src/ecosystem/tolerances_plot.py`, `tests/test_tolerances_plot.py`, `studies/project-04-stackup-demo.py` |

Prompt for each run: "Implement Part X of docs/specs/project-04-tolerance-stackup.md.
Follow the instructions for the agent in that file."

Suggested commit messages: `Project 4 run 1: tolerance stack-up worst case and RSS`,
`Project 4 run 2: Monte Carlo stack-up`, `Project 4 run 3: stack-up histogram plot`.

## Before run 1 (you, not the agent)
Paste the "Oracle additions" section at the bottom of this file into
`docs/oracle-cases.md` as cases 17 to 19, and commit. The agent must not edit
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
6. Do not edit `src/ecosystem/units.py`, any other existing module, any existing
   test, `docs/oracle-cases.md` or any oracle value. Do not add dependencies.
   (numpy is already allowed; Part B needs it. Part C needs matplotlib.)
7. Change only the files listed for that part. Report the final test output and
   a short summary of any decisions you made that this spec did not cover.

## Rules common to all parts
- All lengths are Pint quantities from `ecosystem.units`, validated with
  `require_quantity(value, "[length]", name)`. Mixed input units (mm, um, inch)
  must work; Pint converts them.
- Dimensionless inputs (`k_sigma`) are plain `float`. Integers that count
  things (`n_samples`, `seed`, `direction`) are plain `int`; reject `bool`
  explicitly (in Python `True` is an `int`).
- All length outputs are Pint quantities in metres. Fractions and
  contributions are plain `float`.
- Results are returned as frozen dataclasses.
- Warnings are `UserWarning`. The function still returns the result. Each
  message names the check and the values.
- Use `pytest.approx(..., rel=1e-3)` on SI magnitudes for closed-form results
  (Part A). Monte Carlo tests use the statistical tolerances given in Part B,
  never `rel=1e-3`. Put the hand calculation for each oracle test in its
  docstring.
- Every judgement threshold and every reference value gets a code comment saying
  where it comes from, or "owner's judgement, see spec" where this spec says so.

## Sign conventions and definitions (all parts)
- **Loop direction.** The user picks a direction around the dimension loop.
  Each contributor has `direction = +1` if its dimension points along the loop
  and `-1` if against. The stack result is `sum(direction_i * x_i)`.
- **Result sign.** A positive stack result is a gap (clearance) measured in the
  loop direction; negative is interference. The code never flips signs.
- **Deviations.** Each contributor has a nominal size and signed deviations in
  the ISO style: `upper_deviation` and `lower_deviation` (for example
  25.00 +0.10/-0.05 has upper +0.10 and lower -0.05; 25.00 +0.20/+0.10 is also
  valid). `upper_deviation >= lower_deviation` is required; equal is allowed
  (a zero-width, perfect part).
- **Derived quantities per contributor** (in SI):
  - `min_size = nominal + lower_deviation`, `max_size = nominal + upper_deviation`
  - `mean_size = nominal + (upper_deviation + lower_deviation) / 2`
  - `half_band = (upper_deviation - lower_deviation) / 2`
  So 25 +0.10/-0.05 becomes mean 25.025 with half band 0.075.
- **Statistical model per contributor** (used by RSS sigma and Monte Carlo):
  - `"normal"`: mean `mean_size`, sigma = `half_band / k_sigma` (default
    `k_sigma = 3`, so the tolerance band is +/-3 sigma, Cp = 1).
  - `"uniform"`: uniform between `min_size` and `max_size`,
    sigma = `half_band / sqrt(3)`.

---

## Part A: contributors, worst case, RSS and gap check (`tolerances.py`)

### Assumptions (module docstring)
1. One-dimensional, linear stack: every contributor adds with sensitivity +1 or
   -1. No 2D/3D geometry, angles, GD&T or general sensitivity coefficients.
2. Contributors are statistically independent (no correlation between parts).
3. Asymmetric tolerances are converted to a shifted mean plus a symmetric half
   band before RSS. Worst case uses the true limits, so it is unaffected.
4. Classical RSS: `half_band_stack = sqrt(sum(half_band_i^2))`. This equals the
   +/-3 sigma band of the stack only if every contributor is normal with
   `k_sigma = 3`. Otherwise it is still reported but a warning is raised.
5. The RSS fraction out of spec assumes the **stack** is normally distributed,
   with mean `sum(direction_i * mean_size_i)` and
   `sigma = sqrt(sum(sigma_i^2))`. This is exact when every contributor is
   normal, and an approximation (central limit theorem) otherwise.
6. Processes are centred on the mid-tolerance. Mean shift from a biased process
   is out of scope.

### Interface
```python
@dataclass(frozen=True)
class Contributor:
    name: str
    nominal: Quantity            # length, must be > 0
    upper_deviation: Quantity    # length, signed
    lower_deviation: Quantity    # length, signed, <= upper_deviation
    direction: int               # +1 or -1
    distribution: str = "normal" # "normal" or "uniform"
    k_sigma: float = 3.0         # used only when distribution == "normal"

    # __post_init__ validates every field and stores the three lengths in SI
    # (use object.__setattr__, since the class is frozen).

    @classmethod
    def symmetric(cls, name, nominal, tolerance, direction,
                  distribution="normal", k_sigma=3.0) -> "Contributor":
        """nominal +/- tolerance. tolerance must be >= 0."""

    # Read-only properties, all Pint quantities in metres except sigma's unit
    # (also metres): min_size, max_size, mean_size, half_band, sigma.


@dataclass(frozen=True)
class WorstCaseResult:
    nominal: Quantity        # sum(direction_i * nominal_i)
    mean: Quantity           # sum(direction_i * mean_size_i)
    minimum: Quantity        # smallest possible stack
    maximum: Quantity        # largest possible stack
    half_band: Quantity      # sum(half_band_i) = (maximum - minimum) / 2
    contributions: dict[str, float]  # half_band_i / sum(half_band_i)
    passes: bool | None      # None if no limits given


@dataclass(frozen=True)
class RSSResult:
    nominal: Quantity
    mean: Quantity
    half_band: Quantity      # sqrt(sum(half_band_i^2))
    minimum: Quantity        # mean - half_band
    maximum: Quantity        # mean + half_band
    sigma: Quantity          # sqrt(sum(sigma_i^2))
    contributions: dict[str, float]  # half_band_i^2 / sum(half_band_j^2)
    fraction_low: float | None   # P(stack < lower_limit), None if no lower limit
    fraction_high: float | None  # P(stack > upper_limit), None if no upper limit
    fraction_out: float | None   # sum of the two that exist; None if no limits


def worst_case(contributors: Sequence[Contributor], *,
               lower_limit: Quantity | None = None,
               upper_limit: Quantity | None = None) -> WorstCaseResult: ...

def rss(contributors: Sequence[Contributor], *,
        lower_limit: Quantity | None = None,
        upper_limit: Quantity | None = None) -> RSSResult: ...

def normal_cdf(z: float) -> float:
    """Standard normal CDF, 0.5 * math.erfc(-z / sqrt(2)). Public so Part B and
    tests can reuse it. Use math.erfc, not 1 - something, to keep tail accuracy."""
```

Worst case: `minimum = sum` over contributors of `min_size` if direction is +1,
else `-max_size`; `maximum` is the reverse. `passes` is True only if
`minimum >= lower_limit` (when given) and `maximum <= upper_limit` (when given).

RSS fractions: `fraction_low = normal_cdf((lower_limit - mean) / sigma)`,
`fraction_high = normal_cdf((mean - upper_limit) / sigma)`. If `sigma == 0`,
the fraction is 1.0 or 0.0 depending on whether the mean is outside the limit.

Contributions: if the denominator is zero (all contributors zero-width), every
contribution is 0.0. Keys are contributor names, in input order.

### Validation and warnings
Raise `ValueError` for:
- empty contributor list, or duplicate contributor names;
- `nominal <= 0`; `upper_deviation < lower_deviation`; `tolerance < 0` in
  `symmetric`; non-finite lengths (via `require_quantity`);
- `direction` not exactly +1 or -1, or a `bool`;
- `distribution` not `"normal"` or `"uniform"`;
- `k_sigma` not finite or `<= 0`;
- `lower_limit >= upper_limit` when both are given.
Raise `TypeError` for a bare float where a length is expected, a non-`Contributor`
item in the list, or a non-`str` name.

Warn (`UserWarning`) in `rss` when any contributor is not normal with
`k_sigma == 3`: "RSS half band 0.160 mm is not the +/-3 sigma band because
contributor 'X' is uniform (or k_sigma = 2.0); 3 sigma = 0.xxx mm. Check with
Monte Carlo." Report values in mm in messages only.

### Tests (write these first)
Hand calcs in docstrings. Oracle values from `docs/oracle-cases.md`.

| ID | What | Expected |
|----|------|----------|
| A1 | Case 5 worst case | nominal 77.00 mm, half_band 0.30 mm, min 76.70, max 77.30 |
| A2 | Case 5 RSS | half_band 0.18708 mm, sigma 0.062361 mm, mean 77.00 mm, no warning |
| A3 | Case 17 worst case | nominal 0.500, mean 0.625, min 0.350, max 0.900 mm, half_band 0.275 mm |
| A4 | Case 17 RSS | half_band 0.16008 mm, min 0.46492, max 0.78508, sigma 0.053359 mm |
| A5 | Case 17 contributions | WC: 0.3636, 0.2727, 0.3636. RSS: 0.3902, 0.2195, 0.3902. Each set sums to 1 (rel 1e-12) |
| A6 | Case 19 RSS fractions | fraction_low 0.0095748, fraction_high 0.00051968, fraction_out 0.010094 (rel 1e-3) |
| A7 | Gap check | Case 17 with limits 0.30 to 1.00 mm: passes True. With 0.50 to 0.80 mm: passes False |
| A8 | One-sided limit | Case 17 with only `upper_limit = 0.80 mm`: fraction_low None, fraction_out = fraction_high |
| A9 | No limits | passes, fraction_low, fraction_high, fraction_out all None |
| A10 | Mixed units | Case 5 with part 2 given as 4.0 cm +/- 150 um gives the same results as A1/A2 |
| A11 | Single contributor | RSS half_band equals worst-case half_band |
| A12 | Scaling | 4 identical parts 10 +/- 0.1 mm: WC 0.4 mm, RSS 0.2 mm (sqrt(4) * 0.1) |
| A13 | Uniform contributor | Case 18 parts in `rss`: sigma 0.10801 mm, half_band still 0.18708 mm, warning raised |
| A14 | k_sigma = 2 | One part 10 +/- 0.2, k_sigma 2: sigma 0.1 mm, warning raised |
| A15 | Zero-width part | 10 +0/-0 is accepted; contributes 0 to every band; all-zero stack has contributions 0.0 |
| A16 | Direction sign | Swapping every direction negates nominal, mean, min/max swap; half bands unchanged |
| A17 | `symmetric` | `Contributor.symmetric("a", 25 mm, 0.1 mm, +1)` equals the explicit +0.1/-0.1 form |
| A18 | Frozen | assigning to a result or contributor field raises `FrozenInstanceError` |
| A19 | Validation | each `ValueError` and `TypeError` case listed above, one parametrised test |
| A20 | normal_cdf | `normal_cdf(0) == 0.5`; `normal_cdf(-3) = 0.0013499` (rel 1e-4); `normal_cdf(3) = 0.99865` |
| A21 | sigma = 0 with limits | all zero-width parts, stack 0.5 mm, limits 0.6 to 1.0 mm: fraction_low 1.0, fraction_high 0.0 |
| A22 | Oracle case 50 (Fischer Ex. 7.2/8.2) | entered in drawing form: nominal 10.000, mean 10.425, WC min 6.000, max 14.850, half band 4.425 mm; RSS half band 2.4710 mm (book 2.47); RSS contributions 0.14014, 0.040946, 0.65513, 0.16378 |
| A23 | Oracle case 51 (Fischer Ex. 7.1/8.1) | nominal 1.800 mm; WC half band 1.200 (min 0.600, max 3.000); RSS half band 0.73485 mm (book 0.74) |

Version 1.1: A22 and A23 are tests only (append to `tests/test_tolerances.py`;
do not change any module). Oracle cases 50 and 51 are in docs/oracle-cases.md.

### Out of scope
Modified RSS (Bender 1.5 factor), mean shift and Cpk, correlated contributors,
2D/3D stacks, GD&T, non-unit sensitivities.

---

## Part B: Monte Carlo with sampling error (`tolerances_mc.py`)

### Assumptions (module docstring)
1. Same stack model and contributor statistics as Part A (imports
   `Contributor`, `normal_cdf` from `ecosystem.tolerances`).
2. Independent sampling. One `numpy.random.Generator` created with
   `numpy.random.default_rng(seed)`. Draw one vector of `n_samples` per
   contributor, **in input order**, and accumulate
   `stack += direction_i * draw_i`. Never touch the global NumPy random state
   (`np.random.seed`, `np.random.normal`, and so on are forbidden).
3. Reproducibility holds for the same seed and the same sequence of calls,
   **on the same NumPy build, environment and machine** (NumPy random
   "Compatibility policy" page and NEP 19, checked 2026-12-18). `Generator`
   streams may change on X.Y feature releases. So tests compare two runs in the
   same session, never hard-coded sample values. Record the NumPy version and
   platform with any reported Monte Carlo result.
4. Sampling error is reported, not hidden:
   - standard error of the mean: `se_mean = std / sqrt(n)`;
   - standard error of the standard deviation: `se_std = std / sqrt(2 (n - 1))`.
     This formula is exact only for normal data; for other shapes it is an
     approximation (it depends on kurtosis). State this in the docstring.
   - fraction out of spec: Wilson score 95% interval, z = 1.959964.
5. Sample standard deviation uses `ddof = 1`.

### Interface
```python
@dataclass(frozen=True)
class MonteCarloResult:
    n_samples: int
    seed: int
    mean: Quantity               # metres
    std: Quantity                # metres, ddof = 1
    se_mean: Quantity
    se_std: Quantity
    sample_min: Quantity
    sample_max: Quantity
    p_low: Quantity              # 0.135th percentile (normal -3 sigma equivalent)
    p_high: Quantity             # 99.865th percentile (normal +3 sigma equivalent)
    count_low: int | None
    count_high: int | None
    fraction_low: float | None
    fraction_high: float | None
    fraction_out: float | None
    fraction_out_ci: tuple[float, float] | None   # Wilson 95% on fraction_out
    samples: np.ndarray | None   # stack values in metres (plain float array), only if keep_samples


def monte_carlo(contributors: Sequence[Contributor], *,
                n_samples: int,
                seed: int,
                lower_limit: Quantity | None = None,
                upper_limit: Quantity | None = None,
                keep_samples: bool = False) -> MonteCarloResult: ...

def wilson_interval(count: int, n: int, z: float = 1.959964) -> tuple[float, float]:
    """Wilson score interval for a binomial proportion count/n.
    p = count/n; d = 1 + z^2/n; centre = (p + z^2/(2n)) / d;
    half = (z/d) * sqrt(p(1-p)/n + z^2/(4 n^2)). Returns (max(0, centre-half),
    min(1, centre+half))."""
```

`n_samples` and `seed` are keyword-only and **required**, with no defaults.
Out of spec means `stack < lower_limit` or `stack > upper_limit` (strict).

### Validation and warnings
Raise `ValueError` for: `n_samples < 2`; `n_samples > 10_000_000` (memory guard,
owner's judgement); `seed < 0`; and every Part A input check (empty list,
duplicate names, limit order). Raise `TypeError` for `n_samples` or `seed`
that is not an `int` (including `bool`, `float` and `None`).

Warn (`UserWarning`):
- `n_samples < 10_000`: "n_samples = 5000 is below 10,000; the 0.135/99.865
  percentiles rest on fewer than 14 samples each." (owner's judgement)
- limits given and `count_low + count_high < 10`: "only 3 of 200000 samples
  fell out of spec; fraction_out = 1.5e-05 has a 95% interval of [a, b].
  Increase n_samples." (owner's judgement: fewer than 10 events gives a very
  wide relative interval)

### Tests (write these first)
**Statistical tolerances.** These checks pass by a margin set in standard
errors, not by luck. Use `n_samples = 200_000` and a fixed seed unless stated.
- Mean: `abs(mean - expected) <= 5 * se_mean`.
- Std: `abs(std - expected) <= 5 * se_std`.
- Percentiles: `abs(p - expected) <= 0.1 * sigma_expected` (about 5 standard
  errors at n = 200,000; the percentile SE there is about 0.02 sigma).
- Fraction: `abs(fraction - expected) <= 5 * sqrt(p (1 - p) / n)`.

| ID | What | Expected |
|----|------|----------|
| B1 | Reproducible | Two calls, same seed: `np.array_equal` on samples, identical mean and std |
| B2 | Seed matters | Seeds 1 and 2 give different samples |
| B3 | Case 5 mean and std | mean 77.000 mm, std 0.062361 mm, within 5 SE |
| B4 | Case 5 percentiles | p_low 76.813 mm, p_high 77.187 mm (77 -/+ 0.18708), within 0.1 sigma |
| B5 | Case 18 uniform | mean 77.000, std 0.10801 mm within 5 SE; sample_min >= 76.70 and sample_max <= 77.30 mm; p_low > 76.70 and p_high < 77.30 |
| B6 | Case 17 mean shift | mean 0.625 mm and std 0.053359 mm, within 5 SE |
| B7 | Case 19 fraction | Case 17, limits 0.50 to 0.80 mm: fraction_out 0.010094 within 5 SE (5 SE = 0.00112); Wilson interval contains fraction_out |
| B8 | Wilson known values | (0, 100) -> (0.0, 0.036993); (10, 100) -> (0.055229, 0.17437), rel 1e-4 |
| B9 | se formulas | se_mean == std / sqrt(n) and se_std == std / sqrt(2(n-1)), rel 1e-12 |
| B10 | Small-n warning | n_samples = 5000 warns; 10_000 does not |
| B11 | Rare-event warning | Case 5 with limits 76.5 to 77.5 mm (8 sigma): count 0, warning raised, fraction_out_ci upper bound > 0 |
| B12 | No limits | counts, fractions and interval are None; no rare-event warning |
| B13 | keep_samples | False gives `samples is None`; True gives float array of length n, in metres (mean near 0.077) |
| B14 | Zero-width part | Adding 10 +0/-0 mm (direction +1) shifts mean by exactly 10 mm and leaves std unchanged (same seed, rel 1e-9) |
| B15 | Global RNG untouched | `np.random.seed(0); a = np.random.random()`; then `np.random.seed(0)`, run monte_carlo, `b = np.random.random()`: `a == b` |
| B16 | Validation | each `ValueError` / `TypeError` case above, parametrised |
| B17 | RSS agreement | For case 17 (all normal), MC std agrees with `rss(...).sigma` within 5 SE |

### Out of scope
Variance-reduction methods (Latin hypercube, importance sampling), correlated
sampling, truncated normals, sensitivity analysis by regression.

---

## Part C (optional): histogram plot and demo (`tolerances_plot.py`)

### Interface
```python
def plot_stack_histogram(mc: MonteCarloResult, *,
                         rss_result: RSSResult | None = None,
                         lower_limit: Quantity | None = None,
                         upper_limit: Quantity | None = None,
                         bins: int = 100) -> matplotlib.figure.Figure: ...
```
- Converts to mm for display only. x-axis label "Stack result (mm)",
  y-axis "Probability density". Histogram with `density=True`.
- Vertical lines: MC mean, `p_low` and `p_high`, and each limit given.
- If `rss_result` is given, overlay the normal PDF with its mean and sigma.
- Title includes n_samples, seed and fraction_out with its 95% interval when
  limits exist.
- Raises `ValueError` if `mc.samples is None` (tell the user to pass
  `keep_samples=True`).
- No `plt.show()` in library code; return the figure.

`studies/project-04-stackup-demo.py`: runs case 17 through all three methods,
prints a comparison table in mm (worst case, RSS, MC) and saves the histogram to
`outputs/project-04/case17_histogram.png`. Not tested; run it by hand.

### Tests
| ID | What |
|----|------|
| C1 | Use the Agg backend (`matplotlib.use("Agg")` at the top of the test file). Returns a `Figure` |
| C2 | x-axis label contains "mm" |
| C3 | `samples is None` raises `ValueError` |
| C4 | With both limits, legend labels include "lower limit" and "upper limit" |
| C5 | Close every figure after each test (`plt.close(fig)`) |

---

## Silent-failure risks (keep in module docstrings)
1. **Sampling error.** A Monte Carlo number always looks precise. Always read
   `se_mean`, `se_std` and `fraction_out_ci` with it. A fraction from fewer
   than 10 out-of-spec samples is unreliable even if it prints to 6 digits.
2. **+/-3 sigma of a non-normal stack.** For case 18 (uniform parts),
   3 sigma = 0.324 mm, which is wider than the worst case (0.30 mm). The true
   0.135/99.865 percentiles are about +/-0.263 mm. Quote percentiles, not
   "3 sigma", for non-normal stacks.
3. **RSS with unequal k_sigma or uniform parts.** The classical RSS half band
   no longer equals 3 sigma. The code warns.
4. **Direction errors.** A wrong `direction` gives a plausible but wrong answer.
   Check the nominal stack by hand before trusting the bands.
5. **Units.** A tolerance entered as 0.1 with mm intended but um typed gives a
   band 1000 times too small. Pint keeps it consistent, but it cannot read your
   drawing. Check that the worst-case nominal matches the drawing.
6. **Reproducibility.** Same seed + same NumPy version only. Record both with
   any reported result.
7. **Independence.** Parts from the same batch or fixture can be correlated;
   RSS and this Monte Carlo then underestimate the spread.

## Done when (each run)
- All tests pass, old and new, with the agent test command.
- Only the files listed for that run changed (`git status` to check).
- The agent's summary lists any decision the spec did not cover.
- You have read the diff and committed.

---

## Oracle additions (paste into docs/oracle-cases.md before run 1)

## Case 17: 1D stack with mixed directions and asymmetric tolerances (gap)
- Source: hand calc (AI-derived; on the verification backlog).
- Assembly: gap = A - B - C.
  - A, housing internal width: 50.00 +0.20 / -0.00 mm, direction +1
  - B, spacer: 20.00 +0.05 / -0.10 mm, direction -1
  - C, bearing width: 29.50 +/- 0.10 mm, direction -1
- Hand calc:
  - Nominal gap = 50.00 - 20.00 - 29.50 = 0.500 mm
  - Worst case: max = 50.20 - 19.90 - 29.40 = **0.900 mm**; min = 50.00 - 20.05 - 29.60 = **0.350 mm**
  - Mean sizes: A 50.10, B 19.975, C 29.50. Mean gap = 50.10 - 19.975 - 29.50 = **0.625 mm**
  - Half bands: A 0.10, B 0.075, C 0.10. Worst-case half band 0.275 mm (check: 0.625 +/- 0.275 = 0.350 to 0.900)
  - RSS half band = sqrt(0.10^2 + 0.075^2 + 0.10^2) = sqrt(0.025625) = **0.16008 mm**; RSS range 0.46492 to 0.78508 mm
  - Stack sigma (all normal, k = 3) = 0.16008 / 3 = **0.053359 mm**
  - Contributions, worst case: 0.10/0.275 = 0.3636, 0.075/0.275 = 0.2727, 0.3636
  - Contributions, RSS: 0.01/0.025625 = 0.3902, 0.005625/0.025625 = 0.2195, 0.3902
- Exercises: direction signs, asymmetric deviations and mean shift, contributions.
- Tolerance: rel 1e-3.

## Case 18: Monte Carlo with uniform contributors
- Source: hand calc (AI-derived; on the verification backlog).
- Parts: as case 5 (25.00 +/- 0.10, 40.00 +/- 0.15, 12.00 +/- 0.05 mm, all +1), but each **uniform** over its band.
- Hand calc: sigma_i = tol_i / sqrt(3). Stack variance = (0.10^2 + 0.15^2 + 0.05^2) / 3 = 0.035 / 3 = 0.011667 mm^2.
  **Stack sigma = 0.10801 mm**; mean 77.00 mm.
- Bounds: every sample lies within the worst case, 76.70 to 77.30 mm.
- Teaching point: 3 sigma = 0.324 mm exceeds the worst case (0.30 mm). The sample 0.135/99.865 percentiles came out near +/-0.263 mm in a 200,000-sample check (indicative only, not a test value).
- Tolerance: within 5 standard errors (see Part B of the project 4 spec).

## Case 19: Fraction out of spec from RSS (normal stack)
- Source: hand calc (AI-derived; on the verification backlog). Normal CDF values can be checked against any standard normal table.
- Stack: case 17 (mean 0.625 mm, sigma 0.053359 mm). Limits: 0.50 to 0.80 mm.
- Hand calc:
  - z_low = (0.50 - 0.625) / 0.053359 = -2.3426; P(below) = Phi(-2.3426) = **0.0095748**
  - z_high = (0.80 - 0.625) / 0.053359 = 3.2796; P(above) = 1 - Phi(3.2796) = **0.00051968**
  - **Fraction out of spec = 0.010094** (about 1.01%, or 10,100 ppm)
- Monte Carlo check: with all-normal parts the stack is exactly normal, so a 200,000-sample run should agree within 5 sqrt(p(1-p)/n) = 0.00112 (about 2,019 samples expected out of spec).
- Tolerance: rel 1e-3 for RSS; statistical for Monte Carlo.
