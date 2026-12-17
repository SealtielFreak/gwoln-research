# QA pass instructions (shared by every QA agent)

Project root: /home/deal/Documents/Papers/F56-GWOLN. Manuscript: docs/manuscript/. Read docs/manuscript/BRIEF.md first.

Run three passes **one after another, never stacked**, on each of your assigned files in docs/manuscript/sections/:
1. **ia-slop**: read `.agents/skills/ia-slop/SKILL.md` and apply it. This removes AI-style patterns: triads, em-dash chains, inflated verbs, one-line closers and bold-lead bullet lists in prose.
2. **sepia-review**: read `.agents/skills/sepia-review/SKILL.md` and apply it as a technical-article review. Fix structure, flow, paragraph focus and repetition.
3. **humanizer**: read `.agents/skills/humanizer/SKILL.md` and apply it lightly. Its job is to make the prose read naturally without weakening academic precision.

Save the file after each pass.

## Hard guardrails (any violation is a failure)
- NEVER change, remove or reorder: numbers, `$...$`/`$$...$$` math, citations "(Author, Year)" / "Author et al. (Year)", HTML comments `<!-- ... -->` (ledger ids and end blocks), `[[NEEDS-...]]` markers, table cells, table and figure captions' data, equation numbers, or section headings/numbering.
- NEVER strengthen a claim, and never weaken a stated limitation or caveat. That includes post hoc labels, the 10% NFE caveat, the regime-not-population split, origin-or-center bias, Quartic exclusion and "balanced/not robust" wording.
- Keep the hedges that carry evidential meaning, such as "on these data" or "we cannot separate".
- Use American spelling in prose (-ize, behavior, center, optimizer, toward). Don't change ledger ids inside comments or backticks (e.g. `origin-centred`).
- Keep the register: "we", neutral academic. No metaphors about wolves or hunting.
- Edit only your assigned files.
- Generated table files (`08_appendix_results.md`) get no style pass and no hand edits: regenerate them with `make_appendix.py`.

## Length
After the three passes, trim toward the target only by removing redundancy: repeated statements, restated definitions already given in another section, and over-long transitions. Never cut a caveat, limitation, ledger-cited fact, or any item the advisors required. If the target can't be reached without cutting those, stop and report the remaining overage.
Targets (prose words, excluding comments, tables and math):
- 00: ≤250
- 01: ~1300
- 02: ~2500
- 03: ~2800
- 04: ~2500
- 05: ~2700
- 06: ~1500
- 07: ~700

## Report
For each file, give: words before → after; the main change types per pass; anything you didn't change because of a guardrail; and any factual problem you noticed. Don't fix factual problems; report them.
