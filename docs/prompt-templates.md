# Prompt Templates

Copy, fill in the brackets, and paste. Delete any section that doesn't apply.

---

## 1. Spec for a calculation module
```
Write a Python module for [calculation].

Inputs (with units): [list]
Outputs (with units): [list]
Method / governing equations: [equations or source]
Assumptions and validity limits: [list]
Follow conventions.md (SI, Pint, type hints, raise errors on invalid input).

Before writing code:
1. Restate the problem and list your assumptions.
2. Flag anything ambiguous and ask me, rather than guessing.

Then write the module and pytest tests using oracle case [N] from oracle-cases.md
plus two edge cases. Show the hand calculation the tests are checking.
```

## 2. Review code for silent errors
```
Review the code below as a sceptical mechanical engineer. Check specifically for:
- unit errors and mm/m or MPa/Pa mix-ups
- sign convention errors
- formulas used outside their validity range
- hardcoded values and magic numbers
- anything that could run without error but give a wrong answer
List findings by severity. Do not rewrite the code yet.

[paste code]
```

## 3. Verification plan before building
```
I'm about to build [tool]. Before any code, propose a verification plan:
1. Three independent ways to check the result (hand calc, textbook case, alternative method)
2. Edge cases most likely to break it
3. Inputs where the answer is known in advance
4. What a plausible-but-wrong result would look like
```

## 4. FEA setup review
```
Review this FEA setup before I run it.
Geometry: [description]
Material: [model and properties, with units]
Mesh: [element type, order, size, refinement]
Boundary conditions and loads: [list]
Quantity of interest: [stress / deflection / frequency]

Check: unit consistency, whether the boundary conditions over- or under-constrain
the model, singularities near my quantity of interest, mesh adequacy, and what
closed-form check I can compare against. Propose a mesh convergence study.
```

## 5. Parametric CAD (CadQuery / build123d)
```
Write a [CadQuery/build123d] script for [part].
Dimensions (named parameters at the top, in mm): [list]
Features in order: [base shape, holes, pockets, then fillets and chamfers last]
Export: STEP and STL.
Add comments saying which dimension drives which feature, and flag any feature
combination that might fail (fillet ordering, thin walls, intersecting cuts).
```

## 6. Adversarial design review (second agent)
```
You are a reviewer who did not write this design. Assume it contains at least
one error. Check it against: units, standards or codes cited, failure modes
(yield, buckling, fatigue, creep, thermal), load paths, and boundary conditions.
Rank concerns by consequence. For each, state what test or calculation would
confirm or dismiss it.

[paste design / calc / code]
```

## 7. Explain before I accept
```
Explain how this works at the level of a graduate mechanical engineer: the
physics, the method, and where it breaks down. Then list three ways the result
could be wrong while looking right.

[paste code or result]
```

## 8. Turn a bug into a failure-log entry
```
Here's what went wrong: [description].
Draft a failure-log entry using the template in failure-log.md, pick the closest
root-cause category, and suggest one specific change to my spec, conventions or
tests that would have prevented it.
```

## 9. Requirements extraction
```
From the attached specification, extract every requirement into a table:
ID | Requirement (verbatim) | Source section | Type (functional / performance /
interface / safety) | Verification method (analysis / test / inspection / review).
Flag any requirement that is vague, untestable or conflicts with another.
Do not infer requirements that aren't stated.
```

## 10. Monthly log review
```
Here is my failure log. Identify the top recurring root causes, any pattern in
which tasks go wrong, and propose up to three rules to add to my conventions or
project instructions, each tied to specific entries.
```
