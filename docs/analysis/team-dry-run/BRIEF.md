# Writing brief: dry-run note (a test of the article team, not part of the manuscript)

Every agent reads this first.

## Goal
A short technical note in English, two sections, about 250 words each, on how LNGWO compared with GWO in the
December 2026 sweep. Audience: the authors.

## Sources of truth
1. Numbers: `docs/analysis/2026-12-07-sweep/results.md` (tables) and `verdict.md` (interpretation and limits).
2. Citations: only entries in `REFERENCES.md`. Cite the original GWO paper once.

## What the data are, and what they are not
Math and engineering problems, 15 runs, 50,000 evaluations, 5 budget profiles. No CEC functions.
The LNGWO that ran differs from the manuscript's GWO_LN at the first iteration (see verdict.md).

## Output
- `docs/analysis/team-dry-run/sections/01_results.md` and `02_limitations.md`. Heading level `##`.
- Include one small Markdown table in 01.

## Do not
- Name the Clypto or Mealpy libraries.
- Invent numbers or citations, commit, write to memory servers, or edit anything outside the two section files.
