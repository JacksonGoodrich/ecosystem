# Oracle Cases (Known-Answer Tests)

Grouped by project, for reading. **Case numbers are permanent IDs**, not
positions: tests and specs refer to them ("oracle case 17"), so a case keeps its
number even where it sits out of numeric order. New cases take the next free
number (55) and go under their project heading.

Each case lists inputs, the expected result and its source. A **Status** line
says whether it has been checked against a primary source; the full record is
in `verification-backlog.md`. Default test tolerance: rel 1e-3.

Reorganised 2026-12-18 from the project 1 to 11 specs and the verification
additions (cases 47 to 51). Project 5 cases updated to Shigley 11th ed. and
textbook cases 52 to 54 added, 2026-12-18.

## Contents
- Project 1: beam deflection: cases 1, 2
- Project 2: pressure vessel, torsion, Euler buckling: cases 3, 6, 7, 10, 11, 12, 47, 48, 49
- Project 3: bolt preload: cases 4, 13, 14, 15, 16
- Project 4: tolerance stack-up: cases 5, 17, 18, 19, 50, 51
- Project 5: fatigue: cases 8, 20, 21, 22, 52, 53, 54
- Project 6: vibration: cases 23, 24, 25
- Project 7: heat transfer: cases 9, 26, 27, 28, 29, 30
- Project 8: applied thermodynamics: cases 31, 32, 33, 34, 35
- Project 9: fluids: cases 36, 37, 38, 39
- Project 10: control: cases 40, 41, 42
- Project 11: signal processing: cases 43, 44, 45, 46

---

# Project 1: beam deflection

**Common material and section** (used in cases 1 and 2): steel, E = 200 GPa. Rectangular section b = 20 mm wide, h = 40 mm deep, bending about the strong axis.
I = b h^3 / 12 = 1.0667e-7 m^4 (106,667 mm^4).

## Case 1: Cantilever, tip point load
- Formula: delta = P L^3 / (3 E I)
- Inputs: P = 1000 N, L = 0.5 m, common section above
- **Expected: tip deflection = 1.953 mm** (1.9531e-3 m)
- Also: max bending moment at the wall = P L = 500 N m
- **Status:** verified, Shigley Table A-9 case 1 (2026-12-18).

## Case 2: Simply supported beam, central point load
- Formulas: delta_max = P L^3 / (48 E I); M_max = P L / 4; sigma = M c / I
- Inputs: P = 2000 N, L = 1.0 m, common section above, c = h/2 = 20 mm
- **Expected: delta_max = 1.953 mm; M_max = 500 N m; sigma_max = 93.75 MPa**
- **Status:** verified, Shigley Table A-9 case 5 (2026-12-18).


---

# Project 2: pressure vessel, torsion, Euler buckling

## Case 3: Thin-wall cylindrical pressure vessel
- Formulas: hoop = p r / t; axial = p r / (2 t) (thin-wall valid for r/t > 10)
- Inputs: p = 2 MPa, mean radius r = 0.5 m, t = 5 mm (r/t = 100)
- **Expected: hoop stress = 200 MPa; axial stress = 100 MPa**
- **Status:** verified, course notes Eqs. 12.1 and 12.2 (2026-12-18).

## Case 6: Euler buckling, pinned-pinned column
- Formula: P_cr = pi^2 E I / L^2
- Inputs: solid round steel bar, d = 20 mm, L = 1.0 m, E = 200 GPa, I = pi d^4 / 64 = 7.854e-9 m^4
- **Expected: P_cr = 15.50 kN** (slenderness L/r = 200, so Euler is valid)
- Test point: for a short column (L/r well below about 100) the code should warn that Euler overpredicts.
- **Status:** accepted by owner (2026-12-18); Shigley Eq. 4-42.

## Case 7: Torsion of a solid circular shaft
- Formulas: tau = 16 T / (pi d^3); theta = T L / (G J); J = pi d^4 / 32
- Inputs: T = 100 N m, d = 20 mm, L = 0.5 m, G = 80 GPa
- **Expected: tau_max = 63.66 MPa; twist = 0.03979 rad (2.28 degrees)**
- **Status:** accepted by owner (2026-12-18).

## Case 10: Torsion of a hollow circular shaft
- Formulas: J = pi (do^4 - di^4) / 32; tau_max = T (do / 2) / J; theta = T L / (G J)
- Inputs: T = 500 N m, do = 40 mm, di = 30 mm, L = 1.0 m, G = 80 GPa
- **Expected: J = 1.7181e-7 m^4; tau_max = 58.21 MPa; twist = 0.03638 rad (2.084 degrees)**
- Source: hand calc, 2026-12-15.
- **Status:** formulas verified, Shigley Eqs. 3-35, 3-37, 3-39; textbook companion: case 47.

## Case 11: Euler buckling, end conditions
- Same bar as case 6 (d = 20 mm, L = 1.0 m, E = 200 GPa)
- **Expected: fixed-free (K = 2.0) P_cr = 3.876 kN; fixed-fixed (K = 0.5) P_cr = 62.01 kN**
- Test point: with sigma_y = 250 MPa the transition slenderness is 125.66, so
  fixed-fixed (KL/r = 100) should warn and fixed-free should not.
- **Status:** formulas verified, Shigley Eqs. 4-42 to 4-45; companion: case 48.

## Case 12: Short column, Euler not valid
- Same bar, L = 0.2 m, K = 1.0, sigma_y = 250 MPa
- **Expected: KL/r = 40; P_cr = 387.6 kN; sigma_cr = 1234 MPa (above yield)**
- Test point: both the slenderness and the yield warnings should fire.
- **Status:** formulas verified, Shigley Eq. 4-45; companion: case 49.

## Case 47: Hollow round tube in torsion (Shigley Example 3-11)
- Source: Shigley, Mechanical Engineering Design, Example 3-11 (owner's extract, p. 131); Eqs. 3-37 and 3-39.
- Tube: do = 1 in, di = 0.9 in. Book result: **tau_max = 14.809 T** (T in lbf in, tau in psi).
- Test input: T = 100 lbf in -> tau_max = 1480.9 psi (10.211 MPa); J = 0.033762 in^4 (1.4053e-8 m^4).
- Exercises: hollow J, imperial input through Pint. Tolerance: rel 1e-3.
- Teaching point (book): the thin-wall estimate, Eq. 3-45, gives 14.108 T, 4.7% low.
- **Status:** textbook, Shigley Example 3-11.

## Case 48: Euler column check (Shigley Example 4-16 values, as reused in 4-17 and 4-18)
- Source: Shigley Examples 4-16 to 4-18 (owner's extract, p. 214 and 215).
- Solid round steel, **d = 40 mm, l = 1.5 m, C = 1 (K = 1), E = 207 GPa, S_y = 500 MPa**.
- Book: **(l/k)_1 = 90.4**; l/k = 1.5 / 0.010 = **150**, so Euler applies.
- AI calc: P_cr = pi^2 E I / l^2 = 114.1 kN (above the 88 kN requirement); sigma_cr = 90.8 MPa.
- Test point: no slenderness warning, no yield warning. Tolerance: rel 1e-3 (90.40 to 3 s.f.).
- **Status:** textbook, Shigley Examples 4-16 to 4-18.

## Case 49: Column below the transition (Shigley Example 4-18)
- Source: Shigley Example 4-18.
- **d = 20 mm, l = 375 mm**, same material and C = 1.
- Book: **l/k = 75 < (l/k)_1 = 90.4**, so the book switches to the Johnson parabola (d = 19.0 mm -> 20 mm).
- AI calc: Euler P_cr = 114.1 kN; sigma_cr = 363.2 MPa, below S_y.
- Test point: the slenderness warning fires but the yield warning does not.
  (Case 12 fires both, so this separates the two warnings.) Johnson is out of
  project 2's scope, so the book's d = 19.0 mm is not a test value.
- **Status:** textbook, Shigley Example 4-18.


---

# Project 3: bolt preload

## Case 4: Bolt preload from tightening torque
- Formula: T = K F d (K is an empirical nut factor, typically 0.15 to 0.25 with large scatter; treat results as approximate)
- Inputs: M12 bolt (d = 12 mm, tensile stress area A_s = 84.3 mm^2), K = 0.2, preload F = 30 kN
- **Expected: torque = 72.0 N m; bolt tensile stress = 355.9 MPa**
- Test point: the code should warn that K carries roughly +/- 25% uncertainty.
- **Status:** inputs verified (Shigley Table 8-15 K, ISO 898-1 A_s); arithmetic hand calc.

## Case 13: ISO metric thread geometry, M12 coarse
- Formulas (ISO 724 for d2; ISO 898-1 for d3 and A_s): d2 = d - 0.649519 P; d3 = d - 1.226869 P;
  A_s = (pi / 4) ((d2 + d3) / 2)^2
- Inputs: d = 12 mm, P = 1.75 mm
- **Expected: d2 = 10.863 mm; d3 = 9.853 mm; A_s = 84.27 mm^2**
- Source: hand calc; d2 matches ISO 724, d3 is the ISO 898-1 root diameter,
  and A_s matches the ISO 898-1 table value of 84.3 mm^2. Tolerance rel 1e-3.
- Exercises: thread geometry, mm/m conversion.
- **Status:** verified: d2 = 10.863 in ISO 724:1993 Table 1; A_s = 84.3 in ISO 898-1:2013 Tables 4 and 5 (2026-12-18). Note ISO 724 lists d1 = 10.106, not d3; d3 is the ISO 898-1 root diameter.

## Case 14: Preload band from torque with K uncertainty
- Formulas: F = T / (K d); K band K (1 +/- u); alpha_A = F_max / F_min
- Inputs: T = 72 N m, d = 12 mm, K = 0.2, u = 0.25, A_s = 84.3 mm^2, S_p = 580 MPa (8.8)
- **Expected: F = 30.0 kN nominal, 24.0 kN min, 40.0 kN max; alpha_A = 1.667;
  stress 284.7 / 355.9 / 474.5 MPa; utilisation 0.614 nominal, 0.818 max**
- Test point: the band is asymmetric (+10 kN, -6 kN). A naive +/-25% on F
  (22.5 to 37.5 kN) is wrong.
- Source: hand calc, case 4 run in reverse. Tolerance rel 1e-3.
- **Status:** accepted by owner (2026-12-18).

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
- **Status:** accepted by owner (2026-12-18).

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
- **Status:** textbook, Shigley Example 8-2 (2026-12-15).


---

# Project 4: tolerance stack-up

## Case 5: Tolerance stack-up (1D, three parts in series)
- Parts: 25.00 +/- 0.10, 40.00 +/- 0.15, 12.00 +/- 0.05 mm, all adding in the same direction
- **Expected: nominal = 77.00 mm; worst case = +/- 0.30 mm; RSS = +/- 0.187 mm** (sqrt(0.10^2 + 0.15^2 + 0.05^2) = 0.18708)
- Monte Carlo check: treat each tolerance as +/- 3 sigma (sigma = tol/3); the stack standard deviation should converge to 0.0624 mm (0.18708 / 3) and the +/- 3 sigma band to about +/- 0.187 mm.
- **Status:** method verified against Fischer Ch. 7 and 8; textbook companions: cases 50, 51.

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
- **Status:** accepted by owner (2026-12-18).

## Case 18: Monte Carlo with uniform contributors
- Source: hand calc (AI-derived; on the verification backlog).
- Parts: as case 5 (25.00 +/- 0.10, 40.00 +/- 0.15, 12.00 +/- 0.05 mm, all +1), but each **uniform** over its band.
- Hand calc: sigma_i = tol_i / sqrt(3). Stack variance = (0.10^2 + 0.15^2 + 0.05^2) / 3 = 0.035 / 3 = 0.011667 mm^2.
  **Stack sigma = 0.10801 mm**; mean 77.00 mm.
- Bounds: every sample lies within the worst case, 76.70 to 77.30 mm.
- Teaching point: 3 sigma = 0.324 mm exceeds the worst case (0.30 mm). The sample 0.135/99.865 percentiles came out near +/-0.263 mm in a 200,000-sample check (indicative only, not a test value).
- Tolerance: within 5 standard errors (see Part B of the project 4 spec).
- **Status:** accepted by owner (2026-12-18).

## Case 19: Fraction out of spec from RSS (normal stack)
- Source: hand calc (AI-derived; on the verification backlog). Normal CDF values can be checked against any standard normal table.
- Stack: case 17 (mean 0.625 mm, sigma 0.053359 mm). Limits: 0.50 to 0.80 mm.
- Hand calc:
  - z_low = (0.50 - 0.625) / 0.053359 = -2.3426; P(below) = Phi(-2.3426) = **0.0095748**
  - z_high = (0.80 - 0.625) / 0.053359 = 3.2796; P(above) = 1 - Phi(3.2796) = **0.00051968**
  - **Fraction out of spec = 0.010094** (about 1.01%, or 10,100 ppm)
- Monte Carlo check: with all-normal parts the stack is exactly normal, so a 200,000-sample run should agree within 5 sqrt(p(1-p)/n) = 0.00112 (about 2,019 samples expected out of spec).
- Tolerance: rel 1e-3 for RSS; statistical for Monte Carlo.
- **Status:** verified, NIST z-table (2026-12-18).

## Case 50: Asymmetric tolerances and mean shift (Fischer Examples 7.2 and 8.2)
- Chain from A to B; dimension 3 spans the gap, so it is positive.
  | Item | Drawing | Fischer's equal-bilateral form | Direction |
  |------|---------|-------------------------------|-----------|
  | 1 | 12 +1 / -0.85 | **12.075 +/- 0.925** | -1 |
  | 2 | 17 +1 / -0 | **17.5 +/- 0.5** | -1 |
  | 3 | 57 +3 / -1 | **58 +/- 2** | +1 |
  | 4 | limit 19 / 17 | **18 +/- 1** | -1 |
- Enter them in project 4 in drawing form (nominal 12, upper +1, lower -0.85;
  and so on; item 4 as nominal 18, +1 / -1).
- Book results: **distance 10.425**, worst case **+/- 4.425**, so **min 6.0,
  max 14.85**; sum of squared tolerances **6.11**, RSS **+/- 2.47**.
- Project 4 expected: `nominal` 10.000 mm (drawing nominals, an AI calc);
  `mean` 10.425 mm; worst case min 6.000, max 14.850, half band 4.425 mm;
  RSS half band 2.4710 mm (book 2.47), so RSS range 7.9540 to 12.896 mm.
- RSS contributions (AI calc): 0.14014, 0.040946, 0.65513, 0.16378.
- Exercises: mean shift from asymmetric and unilateral tolerances, a limit
  dimension, mixed directions. Tolerance: rel 1e-3 on calculated values; book
  values are rounded, so compare 2.47 at rel 2e-3.
- **Status:** textbook, Fischer Examples 7.2 and 8.2.

## Case 51: Groove width in a pin (Fischer Examples 7.1 and 8.1)
- Overall length **45 +/- 0.5** (+1); groove to head **30 +/- 0.2** (-1); tip to
  groove **13.2 +/- 0.5** (-1).
- Book results: **nominal gap 1.8**, worst case **+/- 1.2** (**min 0.6, max 3.0**);
  sum of squares **0.54**, RSS **+/- 0.74** (exact 0.73485).
- Exercises: the same arithmetic as oracle case 5 (RSS of symmetric
  tolerances), now against printed textbook numbers. Tolerance: rel 1e-3 on
  0.73485; rel 1e-2 against the printed 0.74.
- Book note: with only three contributors Fischer advises against the
  statistical method. That is a good teaching point for the docstring.
- **Status:** textbook, Fischer Examples 7.1 and 8.1.


---

# Project 5: fatigue

Spec v1.3. Constants and equation numbers are from Shigley's 11th edition (the owner's copy);
9th-edition values differ (for example the surface factor), so do not mix editions.

## Case 8: Goodman fatigue factor of safety
- Formula: 1/n = sigma_a / S_e + sigma_m / S_ut
- Inputs: sigma_a = 100 MPa, sigma_m = 150 MPa, S_e = 200 MPa, S_ut = 500 MPa
- **Expected: n = 1.25**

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
- **Status:** equations and constants verified against Shigley 11th ed. (owner, 2026-12-18); arithmetic AI-derived and re-run in Python. Textbook cross-check: case 53.

## Case 21: Notch sensitivity and mean-stress criteria
- Source: hand calc (AI-derived). Neuber fits (11th ed. Eqs. 6-35, 6-36) and criteria forms (Eqs. 6-41 to 6-52) owner-verified.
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
- **Status:** Neuber fits (Eqs. 6-35, 6-36) and criteria (Eqs. 6-41 to 6-52) verified against Shigley 11th ed. (owner, 2026-12-18); arithmetic AI-derived and re-run in Python.

## Case 22: S-N life and Miner's rule
- Source: hand calc (AI-derived); equations owner-verified (11th ed. Eqs. 6-13 to 6-15, 6-69).
- Inputs: Sut = 600 MPa, Se = 200 MPa, f = 0.9.
  - a = (0.9 x 600)^2 / 200 = **1458 MPa**; b = -(1/3) log10(540/200) = **-0.143788**
  - N at 350 MPa = (350/1458)^(1/-0.143788) = **20,405 cycles**
  - N at 300 MPa = **59,613 cycles**
  - Goodman equivalent: sa 200, sm 150 -> sigma_rev = 200 / (1 - 150/600) = **266.67 MPa**, N = **135,235**
  - Miner: 5,000/20,405 + 10,000/59,613 = 0.24503 + 0.16775 = **D = 0.41278**
- Tolerance: rel 1e-3.
- **Status:** S-N Eqs. 6-13 to 6-15 and Miner Eq. 6-69 verified against Shigley 11th ed. (owner, 2026-12-18); arithmetic AI-derived and re-run in Python. Textbook cross-check: case 54.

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
- **Status:** textbook (Shigley 11th ed.), verified 2026-12-18.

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
- **Status:** textbook (Shigley 11th ed.), verified 2026-12-18.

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
- **Status:** textbook (Shigley 11th ed.), verified 2026-12-18.

---

# Project 6: vibration

## Case 23: SDOF free vibration
- Source: hand calc (AI-derived; standard formulas, Rao Ch. 2; on the verification backlog).
- Inputs: m = 10 kg, k = 40 kN/m, c = 100 N s/m.
- Hand calc:
  - omega_n = sqrt(40000/10) = **63.246 rad/s**; f_n = 63.246 / 2 pi = **10.066 Hz**
  - c_c = 2 sqrt(40000 x 10) = **1264.9 N s/m**; zeta = 100 / 1264.9 = **0.079057**
  - omega_d = 63.246 sqrt(1 - 0.079057^2) = **63.048 rad/s** (10.034 Hz)
  - log decrement = 2 pi (0.079057) / sqrt(1 - 0.0062500) = **0.49829**
  - Free response, x0 = 1 mm, v0 = 0, t = 0.05 s: **x = -0.77942 mm**
- Tolerance: rel 1e-3.

## Case 24: Harmonic forced response and transmissibility
- Source: hand calc (AI-derived; on the verification backlog).
- System: case 23. F0 = 100 N, omega = 50 rad/s.
- Hand calc:
  - r = 50 / 63.246 = **0.79057**; static deflection F0/k = 2.5 mm
  - M = 1 / sqrt((1 - 0.625)^2 + (2 x 0.079057 x 0.79057)^2) = 1 / sqrt(0.140625 + 0.015625) = **2.5298**
  - X = 2.5298 x 2.5 = **6.3246 mm**; phase = atan2(0.125, 0.375) = **0.32175 rad (18.435 deg)**
  - TR = sqrt(1 + 0.015625) x 2.5298 = **2.5495**; transmitted force **254.95 N**
  - At resonance M = 1/(2 zeta) = **6.3246**; TR = 1 at r = sqrt(2) for any zeta
- Tolerance: rel 1e-3.

## Case 25: Beam natural frequencies (Euler-Bernoulli)
- Source: hand calc (AI-derived; beta_n L values re-derived from characteristic equations; on the verification backlog).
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

---

# Project 7: heat transfer

## Case 9: 1D steady conduction through a plane wall
- Formula: Q = k A (T_hot - T_cold) / L
- Inputs: k = 16 W/(m K), A = 0.5 m^2, L = 20 mm, delta T = 100 K
- **Expected: Q = 40,000 W (40 kW)**

## Case 26: Thermal resistance networks (plane composite wall, insulated pipe)
- Source: hand calc (AI-derived; on the verification backlog).
- Wall, per 1 m^2: T_in 20 degC, h_in 10 W/m^2K; brick L 0.1 m, k 0.72 W/mK;
  insulation L 0.05 m, k 0.04 W/mK; h_out 25 W/m^2K, T_out -5 degC.
  - R = 0.1 + 0.13889 + 1.25 + 0.04 = **1.5289 K/W**; q = 25 / 1.5289 = **16.352 W**
  - Node temperatures: inner surface **18.365 degC**, interface **16.094 degC**, outer surface **-4.3459 degC**
- Pipe, per 1 m length: steel r 25 to 30 mm, k 45; insulation to r 55 mm, k 0.05;
  h_i 500, h_o 10 W/m^2K; T_i 150 degC, T_o 20 degC.
  - R_i = 0.012732, R_steel = 6.4483e-4, R_ins = **1.9294**, R_o = 0.28937; R_total = **2.2321 K/W**
  - q = 130 / 2.2321 = **58.240 W/m**; outer surface **36.853 degC**
- Critical radius of the insulation, k/h = 0.05/10 = 5 mm (already exceeded, so insulation helps).
- Tolerance: rel 1e-3.
- **Status:** AI-derived; open in the verification backlog until checked.

## Case 27: Pin fin, aluminium
- Source: hand calc (AI-derived; on the verification backlog).
- Inputs: D 5 mm, L 50 mm, k 200 W/mK, h 25 W/m^2K, T_b 100 degC, T_inf 25 degC.
- Hand calc: m = sqrt(4h / (k D)) = sqrt(100) = **10.000 1/m**; mL = 0.5;
  M = sqrt(h pi D k pi D^2/4) x 75 = **2.9452 W**
  - infinite **2.9452 W**; adiabatic 2.9452 tanh(0.5) = **1.3611 W**; convective tip (h/mk = 0.0125) **1.3898 W**
  - corrected length L_c = 51.25 mm: 2.9452 tanh(0.5125) = **1.3898 W**; efficiency tanh(0.5125)/0.5125 = **0.92076**
  - effectiveness 1.3898 / (25 x 1.9635e-5 x 75) = **37.751**
  - tip temperature: convective **91.129 degC**, adiabatic 25 + 75/cosh(0.5) = **91.511 degC**
- Tolerance: rel 1e-3.
- **Status:** AI-derived; open in the verification backlog until checked.

## Case 28: Lumped-capacitance cooling of a steel sphere
- Source: hand calc (AI-derived; on the verification backlog).
- Inputs: D 10 mm, rho 7800 kg/m^3, c 470 J/kgK, k 45 W/mK, h 100 W/m^2K, T_i 300 degC, T_inf 25 degC.
- Hand calc: L_c = D/6 = 1.6667 mm; Bi = 100 x 0.0016667 / 45 = **0.0037037** (< 0.1, valid)
  - tau = 7800 x 470 x 0.0016667 / 100 = **61.100 s**
  - time to 100 degC: 61.1 ln(275/75) = **79.386 s**
  - at 60 s: T = 25 + 275 e^(-60/61.1) = **128.00 degC**; energy out = rho c V (275)(1 - e^(-60/61.1)) = **330.15 J**
- Tolerance: rel 1e-3.
- **Status:** AI-derived; open in the verification backlog until checked.

## Case 29: Convection correlations
- Source: hand calc (AI-derived; correlations AI-recalled from Incropera; on the verification backlog).
- Dittus-Boelter, Re 50,000, Pr 6: heating 0.023 Re^0.8 Pr^0.4 = **270.50**; cooling (n = 0.3) **226.13**
- Gnielinski, same: f = (0.790 ln 50000 - 1.64)^-2 = **0.020958**; Nu = **308.53**
- Flat plate laminar average, Re 1e5, Pr 0.7: **186.44** (local **93.219**)
- Flat plate mixed, Re 1e6, Pr 0.7: (0.037 x 1e6^0.8 - 871) x 0.7^(1/3) = **1299.5**
- Churchill-Bernstein cylinder, Re 10,000, Pr 0.7: **53.328**
- Churchill-Chu vertical plate, Ra 1e9, Pr 0.7: **122.62**
- Tolerance: rel 1e-3.
- **Status:** AI-derived; open in the verification backlog until checked.

## Case 30: Heat exchanger, effectiveness-NTU and LMTD
- Source: hand calc (AI-derived; on the verification backlog).
- Hot oil 0.5 kg/s, cp 2100 J/kgK, in at 150 degC. Cold water 0.4 kg/s, cp 4180 J/kgK, in at 20 degC. UA = 1500 W/K.
- C_h = 1050, C_c = 1672 W/K; Cr = **0.62799**; NTU = 1500/1050 = **1.4286**
- Counterflow: eps = **0.65343**, q = 0.65343 x 1050 x 130 = **89.193 kW**; T_h,out **65.055 degC**, T_c,out **73.345 degC**; LMTD **59.462 K** and UA x LMTD = q
- Parallel: eps **0.55423**, q **75.653 kW**, LMTD **50.435 K**
- Shell-and-tube (1 shell pass) eps **0.59787**; cross-flow both unmixed eps **0.62126**
- Tolerance: rel 1e-3.
- **Status:** AI-derived; open in the verification backlog until checked.


---

# Project 8: applied thermodynamics

## Case 31: Water saturation properties
- Source: Cengel and Boles steam tables (values AI-recalled), confirmed against CoolProp 8.1.0 in the AI sandbox to 4 s.f. On the verification backlog: check against your steam tables.
- At 100 degC: hfg = **2256.4 kJ/kg**, p_sat = 101.42 kPa.
- At 10 kPa: T_sat = **45.81 degC**, hf = **191.81**, hg = **2583.9**, hfg = **2392.1 kJ/kg**; sf = 0.6492, sg = 8.1488 kJ/kgK.
- Tolerance: rel 2e-3.
- **Status:** AI-derived; open in the verification backlog until checked.

## Case 32: Simple ideal Rankine cycle
- Source: Cengel and Boles, Thermodynamics, Example 10-1 (AI-recalled), reproduced with CoolProp 8.1.0. Check against your copy.
- Water, boiler 3 MPa, turbine inlet 350 degC, condenser 75 kPa, ideal pump and turbine.
- h1 = **384.44**, w_pump = **3.03** kJ/kg, h2 = **387.47**, h3 = **3116.1**, s3 = 6.7449 kJ/kgK, h4 = **2403.0** kJ/kg, x4 = **0.8861**
- q_in = **2728.6**, q_out = **2018.6**, w_net = **710.0 kJ/kg**, efficiency = **26.0%** (0.2602)
- Real components (eta_t 0.85, eta_p 0.80): h4 = 2510.0, h2 = 388.23, efficiency **0.2208** (AI hand calc, not from the textbook).
- Tolerance: rel 2e-3.
- **Status:** AI-derived; open in the verification backlog until checked.

## Case 33: Air-standard Brayton cycle
- Source: hand calc (AI-derived, closed form; on the verification backlog).
- rp = 8, T1 = 300 K, T3 = 1300 K, k = 1.4, cp = 1.005 kJ/kgK.
- Ideal: T2 = 300 x 8^0.28571 = **543.43 K**; T4 = 1300 / 1.8114 = **717.66 K**; efficiency 1 - 8^-0.28571 = **0.44796**; bwr = 243.43 / 582.34 = **0.41803**; w_net = **340.60 kJ/kg**
- eta_c 0.80, eta_t 0.85: T2 = **604.29 K**, T4 = **805.01 K**, w_net = **191.65 kJ/kg**, q_in = 699.19 kJ/kg, efficiency = **0.27411**, bwr = **0.61475**
- Real air (CoolProp, p1 = 100 kPa, ideal components): efficiency **0.4256**.
- Tolerance: rel 1e-3 (cold air), rel 2e-3 (CoolProp).
- **Status:** AI-derived; open in the verification backlog until checked.

## Case 34: Ideal vapour-compression refrigeration, R134a
- Source: Cengel and Boles, Example 11-1 (AI-recalled), reproduced with CoolProp 8.1.0.
- Evaporator 0.14 MPa, condenser 0.8 MPa, m_dot = 0.05 kg/s, ideal compressor.
- Q_L = **7.18 kW**, W_in = **1.81 kW**, Q_H = 8.99 kW, COP_R = **3.97**; x4 = 0.3225; compressor exit about 39.0 degC.
- Carnot COP between saturation temperatures (-18.76 and 31.33 degC): 5.08.
- With eta_c = 0.80: COP_R = **3.174** (AI calc).
- Tolerance: rel 2e-3.
- **Status:** AI-derived; open in the verification backlog until checked.

## Case 35: Psychrometrics, ideal-gas moist air
- Source: hand calc (AI-derived, Cengel Ch. 14 formulas; p_sat from CoolProp; on the verification backlog).
- 25 degC, RH 50%, p = 101.325 kPa: p_sat = 3.1699 kPa, p_v = **1.5850 kPa**,
  W = 0.621945 x 1.5850 / (101.325 - 1.5850) = **0.0098833**,
  h = 1.005(25) + 0.0098833(2501 + 1.82 x 25) = **50.293 kJ/kg dry air**,
  v = **0.85808 m^3/kg dry air**, T_dew = **13.864 degC**.
- HAPropsSI (real-gas) gives W = 0.009926, h = 50.42 kJ/kg: within 1%.
- Mixing: 1.0 kg/s dry air at the state above with 0.5 kg/s at 35 degC, 40% (W 0.014135, h 71.426):
  W = **0.011300**, h = **57.337 kJ/kg**, T = **28.350 degC**, RH = **0.4683**.
- Tolerance: rel 1e-3 (ideal-gas model), 1% against HAPropsSI.
- **Status:** AI-derived; open in the verification backlog until checked.


---

# Project 9: fluids

## Case 36: Laminar pipe flow (Hagen-Poiseuille)
- Source: hand calc (AI-derived; checks Darcy-Weisbach against the exact Poiseuille result).
- Oil: rho 880 kg/m^3, mu 0.088 Pa s; D 20 mm, V 0.5 m/s, L 10 m.
- Re = 880 x 0.5 x 0.02 / 0.088 = **100**; f = 64/100 = **0.64**
- dp = 0.64 x (10/0.02) x 880 x 0.25 / 2 = **35,200 Pa**; Poiseuille 32 mu L V / D^2 = **35,200 Pa**; h_f = **4.0789 m**
- Cross-check for project 20 (CFD). Tolerance: rel 1e-3.
- **Status:** AI-derived; open in the verification backlog until checked.

## Case 37: Turbulent pipe flow (Colebrook)
- Source: hand calc (AI-derived; read the Moody chart at Re 1e5, eps/D 0.0009 as a check, f about 0.022). On the verification backlog.
- Water: rho 998, mu 1.002e-3 Pa s; D 50 mm, V 2 m/s, eps 0.045 mm (commercial steel), L 100 m.
- Re = **99,601**; eps/D = 0.0009; Colebrook f = **0.021841**
- Haaland **0.021622**, Swamee-Jain **0.021998**; smooth-pipe Colebrook **0.018005**
- h_f = **8.9086 m**, dp = **87.189 kPa**; with sum K = 5, h_minor = **1.0197 m**
- Tolerance: rel 1e-3.
- **Status:** AI-derived; open in the verification backlog until checked.

## Case 38: Pump operating point and NPSH
- Source: hand calc (AI-derived; exact by construction).
- Pump: H = 30 - 1e5 Q^2 (m, Q in m^3/s), from points (0, 30), (0.005, 27.5), (0.010, 20).
- System: H = 10 + 1.5e5 Q^2.
- Operating point: 30 - 1e5 Q^2 = 10 + 1.5e5 Q^2 -> Q^2 = 8e-5 -> **Q = 8.9443e-3 m^3/s (8.94 L/s)**, **H = 22.0 m**
- Hydraulic power = 998 x 9.80665 x 8.9443e-3 x 22 = **1925.8 W**; shaft at eta 0.7 = **2751.2 W**
- NPSH_a = (101325 - 2339)/(998 x 9.80665) - 2 - 0.5 = **7.6140 m**
- Tolerance: rel 1e-3.
- **Status:** AI-derived; open in the verification backlog until checked.

## Case 39: Isentropic nozzle, choked air flow
- Source: hand calc (AI-derived; standard relations; isentropic tables give A/A* = 1.6875 at M = 2, k = 1.4).
- k 1.4, R 287 J/kgK, p0 500 kPa, T0 400 K, A* = 1e-4 m^2.
- p*/p0 = (2/2.4)^3.5 = **0.52828**; T* = **333.33 K**
- m_dot = 1e-4 x 500e3 / sqrt(400) x sqrt(1.4/287) x (2/2.4)^3 = **0.10105 kg/s**
- M = 2: A/A* = **1.6875**, p/p0 = **0.12780**, T/T0 = **0.55556**; subsonic solution at the same area ratio M = **0.37224**
- Tolerance: rel 1e-3.
- **Status:** AI-derived; open in the verification backlog until checked.


---

# Project 10: control

**Common material and section** (used in cases 1 and 2): steel, E = 200 GPa. Rectangular section b = 20 mm wide, h = 40 mm deep, bending about the strong axis.
I = b h^3 / 12 = 1.0667e-7 m^4 (106,667 mm^4).

## Case 40: Second-order step response
- Source: hand calc (AI-derived). Overshoot and peak time are textbook closed forms (Ogata, Nise); rise and settling times found by root-finding on the analytic response.
- G = wn^2 / (s^2 + 2 zeta wn s + wn^2), zeta 0.5, wn 10 rad/s; wd = 8.6603 rad/s.
- Overshoot = exp(-pi 0.5 / 0.86603) = **16.303%**; tp = pi / 8.6603 = **0.36276 s**
- Rise time 10 to 90%: y = 0.1 at 0.048823 s, y = 0.9 at 0.21258 s, **tr = 0.16376 s**
- 2% settling: last band crossing at **ts = 0.80763 s** (approximation 4/(zeta wn) = 0.8 s)
- python-control `step_info` on its default grid (control 0.10.2) gave tr = 0.1675 s: 2.3% high. On a 30,001-point grid it gave 0.1637 s.
- Tolerance: rel 1e-3 (analytic), rel 2e-3 (numerical on a fine grid).
- **Status:** AI-derived; open in the verification backlog until checked.

## Case 41: Steady-state error and closed-loop poles
- Source: hand calc (AI-derived).
- Plant 2/(s + 1). P control Kp = 4: T = 8/(s + 9); pole -9; step error 1/(1 + 8) = **0.11111**.
- PI, Kp 4, Ki 8: characteristic s^2 + 9 s + 16 = 0, poles (-9 +/- sqrt(17))/2 = **-2.4384, -6.5616**; step error **0**; Kv = 16, ramp error **0.0625**.
- SDOF plant (case 23, 1/(10 s^2 + 100 s + 40000)), Kp 2e5 N/m: step error 1/(1 + 5) = **0.16667**.
- Same plant, PID Kp 2e5, Ki 2e6, Kd 1000, tau_f 1e-3 s: poles **-889.67, -55.837 +/- 151.21j, -8.6522** (computed with python-control 0.10.2; hand-check by expanding the 4th-order characteristic polynomial).
- Tolerance: rel 1e-3.
- **Status:** AI-derived; open in the verification backlog until checked.

## Case 42: Gain and phase margins
- Source: hand calc (classic textbook example; AI-derived numbers).
- L = 1 / (s (s + 1)(s + 2)) = 1 / (s^3 + 3 s^2 + 2 s).
- Phase crossover: phase = -90 - atan(w) - atan(w/2) = -180 deg at w = sqrt(2) = **1.4142 rad/s**; |L| = 1/(sqrt2 sqrt3 sqrt6) = 1/6, so **GM = 6 (15.563 dB)**.
- Gain crossover: w sqrt(w^2 + 1) sqrt(w^2 + 4) = 1 at **w = 0.44575 rad/s**; **PM = 53.411 deg**.
- At gain 6 the closed loop has poles at +/- 1.4142j (marginal).
- At w = 1 rad/s: |L| = 1/sqrt(10) = **-10.000 dB**, phase **-161.57 deg**.
- Tolerance: rel 1e-3.
- **Status:** AI-derived; open in the verification backlog until checked.


---

# Project 11: signal processing

**Common material and section** (used in cases 1 and 2): steel, E = 200 GPa. Rectangular section b = 20 mm wide, h = 40 mm deep, bending about the strong axis.
I = b h^3 / 12 = 1.0667e-7 m^4 (106,667 mm^4).

## Case 43: FFT amplitude spectrum and PSD
- Source: hand calc (AI-derived; bin-centred tones are exact by construction).
- x(t) = 1.0 + 2 sin(2 pi 50 t) + 0.5 cos(2 pi 120 t) V; fs = 1000 Hz, N = 1000, df = 1 Hz.
- Single-sided amplitudes: **DC 1.0 V, 50 Hz 2.0 V, 120 Hz 0.5 V** (rectangular, and Hann with coherent gain 0.5).
- Phases: 50 Hz sine **-pi/2**, 120 Hz cosine **0**.
- RMS = sqrt(1 + 2 + 0.125) = **1.7678 V** (Parseval).
- Leakage, 2 sin(2 pi 50.5 t): rectangular peak bin **1.2794 V (-3.88 dB)**; Hann **1.6977 V (-1.42 dB)**. (The textbook rectangular scallop loss is 2/pi = -3.92 dB for a complex tone; the real sine's negative-frequency image shifts it slightly.)
- PSD: white noise, sigma 2 V, one-sided level sigma^2 / (fs/2) = **0.008 V^2/Hz**.
- Tolerance: rel 1e-9 (bin-centred), rel 1e-3 (leakage), 2% (PSD, random).
- **Status:** AI-derived; open in the verification backlog until checked.

## Case 44: Butterworth low-pass
- Source: hand calc (AI-derived; scipy values checked against the analog formula |H| = 1/sqrt(1 + (f/fc)^(2n))).
- 4th order, fc = 10 Hz, fs = 1000 Hz.
- |H(10 Hz)| = **0.70711 (-3.0103 dB)**; zero-phase (filtfilt) **0.5 (-6.0206 dB)**
- |H(20 Hz)| = **0.062133 (-24.134 dB)** digital; analog 1/sqrt(1 + 2^8) = 0.062378 (-24.099 dB)
- Tolerance: rel 1e-4.
- **Status:** AI-derived; open in the verification backlog until checked.

## Case 45: Linear least-squares fit with uncertainty
- Source: hand calc (AI-derived; closed-form regression).
- x = 0, 1, 2, 3, 4; y = 0.1, 2.1, 3.9, 6.2, 7.9.
- xbar 2, ybar 4.04, Sxx 10, Sxy 19.7: **slope 1.97, intercept 0.100**
- SS_res 0.063, s = sqrt(0.063/3) = **0.14491**; se_m = **0.045826**; se_c = **0.11225**; cov(m, c) = **-0.0042**; R^2 = **0.99838**
- t(0.975, 3) = 3.1824; slope 95% CI **1.8242 to 2.1158**
- Tolerance: rel 1e-3.
- **Status:** AI-derived; open in the verification backlog until checked.

## Case 46: GUM uncertainty propagation
- Source: hand calc (AI-derived; JCGM 100:2008 method; on the verification backlog).
- P = V^2 / R, V = 10.0 V, R = 50.0 ohm.
- Simple: u_V 0.05 V, u_R 0.1 ohm; c_V = 2V/R = **0.4 W/V**, c_R = -V^2/R^2 = **-0.04 W/ohm**;
  u_c = sqrt(0.02^2 + 0.004^2) = **0.020396 W**; U (k = 2) = **0.040792 W**; budget V 0.96154, R 0.038462.
- Type A: 10 readings with mean **10.000 V**, s **0.029439 V**, u **0.0093095 V**, dof 9.
- Type B: resolution 0.01 V, half-width 0.005 V, rectangular u = **0.0028868 V**.
- Combined u_V = **0.0097468 V**; nu_eff = 0.0097468^4 / (0.0093095^4 / 9) = **10.814**.
- Then P: u_c = **0.0055857 W**, nu_eff = **45.562** -> 45, k = t(0.975, 45) = **2.0141**, U = **0.011250 W**.
- Tolerance: rel 1e-3.
- **Status:** AI-derived; open in the verification backlog until checked.


---

## Adding your own cases
For each new oracle case, record: source (textbook and page, or hand calc), inputs with units, expected result, tolerance, and what it exercises. Prefer cases where a unit or sign error would produce an obviously wrong answer. When you can, add cases from Shigley, Roark or your own university coursework so the answers are independent of any AI.

## Edge cases worth testing for every module
- Zero or negative length, thickness or modulus (should raise a clear error)
- Unit mix-ups (mm passed where m expected: Pint should catch or the test should fail)
- Extreme values (very slender, very thin, very large loads)
- Limiting behaviour (deflection scales with L^3; stress scales with 1/t)
