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

---

## Adding your own cases
For each new oracle case, record: source (textbook and page, or hand calc), inputs with units, expected result, tolerance, and what it exercises. Prefer cases where a unit or sign error would produce an obviously wrong answer. When you can, add cases from Shigley, Roark or your own university coursework so the answers are independent of any AI.

## Edge cases worth testing for every module
- Zero or negative length, thickness or modulus (should raise a clear error)
- Unit mix-ups (mm passed where m expected: Pint should catch or the test should fail)
- Extreme values (very slender, very thin, very large loads)
- Limiting behaviour (deflection scales with L^3; stress scales with 1/t)
