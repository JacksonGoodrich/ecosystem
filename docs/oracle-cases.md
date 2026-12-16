# Oracle Cases (Known-Answer Tests)

Use these to test any generated code. Each case lists inputs, the closed-form result, and the numbers to expect. All values were checked numerically. Typical test tolerance: relative 1e-3.

**Common material and section** (used in cases 1 and 2): steel, E = 200 GPa. Rectangular section b = 20 mm wide, h = 40 mm deep, bending about the strong axis.
I = b h^3 / 12 = 1.0667e-7 m^4 (106,667 mm^4).

---

## Case 1: Cantilever, tip point load
- Formula: delta = P L^3 / (3 E I)
- Inputs: P = 1000 N, L = 0.5 m, common section above
- **Expected: tip deflection = 1.953 mm** (1.9531e-3 m)
- Also: max bending moment at the wall = P L = 500 N m

## Case 2: Simply supported beam, central point load
- Formulas: delta_max = P L^3 / (48 E I); M_max = P L / 4; sigma = M c / I
- Inputs: P = 2000 N, L = 1.0 m, common section above, c = h/2 = 20 mm
- **Expected: delta_max = 1.953 mm; M_max = 500 N m; sigma_max = 93.75 MPa**

## Case 3: Thin-wall cylindrical pressure vessel
- Formulas: hoop = p r / t; axial = p r / (2 t) (thin-wall valid for r/t > 10)
- Inputs: p = 2 MPa, mean radius r = 0.5 m, t = 5 mm (r/t = 100)
- **Expected: hoop stress = 200 MPa; axial stress = 100 MPa**

## Case 4: Bolt preload from tightening torque
- Formula: T = K F d (K is an empirical nut factor, typically 0.15 to 0.25 with large scatter; treat results as approximate)
- Inputs: M12 bolt (d = 12 mm, tensile stress area A_s = 84.3 mm^2), K = 0.2, preload F = 30 kN
- **Expected: torque = 72.0 N m; bolt tensile stress = 355.9 MPa**
- Test point: the code should warn that K carries roughly +/- 25% uncertainty.

## Case 5: Tolerance stack-up (1D, three parts in series)
- Parts: 25.00 +/- 0.10, 40.00 +/- 0.15, 12.00 +/- 0.05 mm, all adding in the same direction
- **Expected: nominal = 77.00 mm; worst case = +/- 0.30 mm; RSS = +/- 0.187 mm** (sqrt(0.10^2 + 0.15^2 + 0.05^2) = 0.18708)
- Monte Carlo check: treat each tolerance as +/- 3 sigma (sigma = tol/3); the stack standard deviation should converge to 0.0624 mm (0.18708 / 3) and the +/- 3 sigma band to about +/- 0.187 mm.

## Case 6: Euler buckling, pinned-pinned column
- Formula: P_cr = pi^2 E I / L^2
- Inputs: solid round steel bar, d = 20 mm, L = 1.0 m, E = 200 GPa, I = pi d^4 / 64 = 7.854e-9 m^4
- **Expected: P_cr = 15.50 kN** (slenderness L/r = 200, so Euler is valid)
- Test point: for a short column (L/r well below about 100) the code should warn that Euler overpredicts.

## Case 7: Torsion of a solid circular shaft
- Formulas: tau = 16 T / (pi d^3); theta = T L / (G J); J = pi d^4 / 32
- Inputs: T = 100 N m, d = 20 mm, L = 0.5 m, G = 80 GPa
- **Expected: tau_max = 63.66 MPa; twist = 0.03979 rad (2.28 degrees)**

## Case 8: Goodman fatigue factor of safety
- Formula: 1/n = sigma_a / S_e + sigma_m / S_ut
- Inputs: sigma_a = 100 MPa, sigma_m = 150 MPa, S_e = 200 MPa, S_ut = 500 MPa
- **Expected: n = 1.25**

## Case 9: 1D steady conduction through a plane wall
- Formula: Q = k A (T_hot - T_cold) / L
- Inputs: k = 16 W/(m K), A = 0.5 m^2, L = 20 mm, delta T = 100 K
- **Expected: Q = 40,000 W (40 kW)**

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

## Case 13: ISO metric thread geometry, M12 coarse
- Formulas (ISO 724, ISO 898-1): d2 = d - 0.649519 P; d3 = d - 1.226869 P; A_s = (pi / 4) ((d2 + d3) / 2)^2
- Inputs: d = 12 mm, P = 1.75 mm
- **Expected: d2 = 10.863 mm; d3 = 9.853 mm; A_s = 84.27 mm^2**
- Source: hand calc; d2 and d3 match published ISO 724 values, A_s matches the ISO 898-1 table value of 84.3 mm^2. Tolerance rel 1e-3.
- Exercises: thread geometry, mm/m conversion.

## Case 14: Preload band from torque with K uncertainty
- Formulas: F = T / (K d); K band K (1 +/- u); alpha_A = F_max / F_min
- Inputs: T = 72 N m, d = 12 mm, K = 0.2, u = 0.25, A_s = 84.3 mm^2, S_p = 580 MPa (8.8)
- **Expected: F = 30.0 kN nominal, 24.0 kN min, 40.0 kN max; alpha_A = 1.667; stress 284.7 / 355.9 / 474.5 MPa; utilisation 0.614 nominal, 0.818 max**
- Test point: the band is asymmetric (+10 kN, -6 kN). A naive +/-25% on F (22.5 to 37.5 kN) is wrong.
- Source: hand calc, case 4 run in reverse. Tolerance rel 1e-3.

## Case 15: Bolted joint stiffness and external load (Shigley method)
- Formulas: k_b = A_d A_s E / (A_d l_t + A_s l_d); k_m = two 30 degree frusta in series; C = k_b / (k_b + k_m); F_b = F_i + C P; F_m = F_i - (1 - C) P; P_0 = F_i / (1 - C)
- Inputs: M12, A_s = 84.3 mm^2, l_d = l_t = 20 mm, grip 40 mm, E = 200 GPa throughout, D = 18 mm, F_i = 30 kN, P = 10 kN, S_p = 580 MPa
- **Expected: k_b = 4.830e8 N/m; k_m = 2.160e9 N/m; C = 0.1828; F_b = 31.83 kN; clamp force = 21.83 kN; P_0 = 36.71 kN; n_p = 1.536; n_L = 10.34; n_0 = 3.671**
- Source: hand calc by the spec author, using Shigley 9th ed. Eqs. 8-17, 8-19 and 8-22 (checked against the book). The same formulas reproduce Shigley Example 8-2 (case 16) to within rounding. Separation and factor formulas not yet checked against the book.
- Tolerance rel 1e-3.

## Case 16: Shigley Example 8-2, bolt and member stiffness (US units)
- Source: Shigley's Mechanical Engineering Design, 9th ed., Example 8-2, pp. 430-432. Independent of AI.
- Joint: 1/2 in-20 UNF x 1 1/2 in SAE grade 5 bolt, washer-faced, 1/2 N plain washer (0.095 in), plates 0.5 in steel over 0.75 in cast iron. Grip l = 1.345 in (each frustum 0.6725 in). Washer face D = 0.75 in.
- (a) Steel top plate (30 Mpsi), gray cast iron bottom (14.5 Mpsi), three frusta: k1 = 30.80e6 (steel, t = 0.595 in, D = 0.75 in), k2 = 285.5e6 (cast iron, t = 0.0775 in, D = 1.437 in), k3 = 14.15e6 lbf/in (cast iron, t = 0.6725 in, D = 0.75 in). **Expected: k_m = 9.378e6 lbf/in**
- (b) All steel, Eq. 8-22: **Expected: k_m = 14.64e6 lbf/in (2.564e9 N/m)**
- (d) Bolt: A_d = 0.1963 in^2, A_t = 0.1599 in^2, l_d = 0.25 in, l_t = 1.095 in. **Expected: k_b = 3.69e6 lbf/in**
- Tolerance: rel 1e-3, except k_b at rel 2e-3 (book rounds to 3 s.f.).
- Exercises: US to SI conversion through Pint, frusta in series, mixed materials.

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

---

## Adding your own cases
For each new oracle case, record: source (textbook and page, or hand calc), inputs with units, expected result, tolerance, and what it exercises. Prefer cases where a unit or sign error would produce an obviously wrong answer. When you can, add cases from Shigley, Roark or your own university coursework so the answers are independent of any AI.

## Edge cases worth testing for every module
- Zero or negative length, thickness or modulus (should raise a clear error)
- Unit mix-ups (mm passed where m expected: Pint should catch or the test should fail)
- Extreme values (very slender, very thin, very large loads)
- Limiting behaviour (deflection scales with L^3; stress scales with 1/t)
