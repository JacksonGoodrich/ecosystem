# CLAUDE.md

Project: engineering calculation, CAD and FEA tools. Owner is a mechanical engineer
learning agentic coding. UK spelling, direct language, no em dashes.

## Run the tests
Windows, from the repo root. Agent command (the agent's shell has no conda
profile, so `conda activate` fails there):
    C:\Users\jacks\anaconda3\envs\ecosystem\python.exe -m pytest
Equivalent in an interactive terminal:
    conda activate ecosystem
    python -m pytest
All tests must pass before you report a task as done. Never edit a test or an
oracle value to make it pass. If a test looks wrong, say so and ask.

## Read first
- docs/conventions.md: units, sign conventions, code style, CAD and FEA rules
- docs/oracle-cases.md: known-answer tests. Use these for every module.
- docs/failure-log.md: record of past wrong outputs

## Hard rules
- SI internally. Pint quantities at every function boundary, using
  `ecosystem.units.require_quantity`. One registry only (`ecosystem.units`).
- Raise clear errors on invalid input. No silent fallbacks.
- Before writing code: restate the problem, list assumptions, and flag
  anything ambiguous. Ask rather than guess.
- Write tests first or alongside code. Show the hand calculation each test checks.
- Allowed dependencies: numpy, scipy, matplotlib, pint, pytest. Ask before adding others.
- Keep calculation code separate from plotting, I/O and UI.
- If unsure about a standard, formula or API, say so. Do not guess.
- Do not delete C:\Autodesk or anaconda3. Disk space on C: is tight.

## Layout
src/ecosystem/  calculation modules (one per calculation)
tests/          pytest, mirrors src
data/           inputs and reference data
docs/           conventions, oracle cases, prompt templates, failure log

## When a bug is reported
Ask which test caught it, then draft a failure-log entry (docs/failure-log.md).
