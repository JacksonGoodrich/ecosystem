# AI Failure Log

One entry per incident, newest at the top. Keep entries short and consistent so patterns show up. Review monthly: look at the "Root cause" column for repeats and turn recurring ones into a rule in `conventions.md` or the project instructions.

## Root cause categories (use these labels)
- `units`: unit or conversion error, mm vs m, MPa vs Pa, degrees vs radians
- `sign`: sign convention or direction error
- `assumption`: unstated or wrong assumption (material, BCs, validity range)
- `formula`: wrong or misremembered equation
- `api`: hallucinated function, wrong argument, outdated library behaviour
- `geometry`: CAD/mesh geometry that is wrong or invalid
- `numerics`: convergence, tolerance, floating point, bad mesh
- `spec`: my prompt was ambiguous or incomplete
- `silent`: code ran without error but the answer was wrong
- `other`

## Entry template
```
## YYYY-MM-DD: short title
- Project / task:
- What the AI produced:
- What was wrong:
- How I caught it (test / hand calc / sanity check):
- Root cause category:
- Spec or process change that fixed it:
- Added to conventions or instructions? (y/n):
```

## Example entry (delete once you have real ones)
## 2026-01-01: EXAMPLE cantilever deflection off by 1000x
- Project / task: beam calc module
- What the AI produced: tip deflection of 1.95 m for the oracle case
- What was wrong: section dimensions in mm were passed into a formula expecting m
- How I caught it: oracle case 1 failed (expected 1.953 mm)
- Root cause category: `units`
- Spec or process change that fixed it: required Pint quantities at function boundaries
- Added to conventions or instructions? y

## Log
## 2026-12-15: agent could not run tests with the CLAUDE.md command
- Project / task: Tier 0 scaffold, first Claude Code session
- What the AI produced: ran `conda activate ecosystem; python -m pytest` as written in CLAUDE.md, then `conda run -n ecosystem python -m pytest`
- What was wrong: the agent's PowerShell does not load the conda profile, so activate failed ("Run 'conda init' before 'conda activate'"). conda run then reportedly used base Python 3.14 (no pint) and failed at collection. Why conda run did that is unverified.
- How I caught it: watching the Tier 0 fresh-session check. The first command exited 1.
- Root cause category: `assumption`
- Spec or process change that fixed it: CLAUDE.md gives the env interpreter's full path as the agent test command
- Added to conventions or instructions? y (CLAUDE.md)
