# Claims register template

The claims register is the single source of truth for what the paper may say. Keep it as a spreadsheet or a CSV file next to the manuscript. The orchestrator owns it; roles propose changes, never edit silently.

## Columns

| Column | Content |
| --- | --- |
| `id` | Stable ID, for example C-01. Never reused. |
| `claim` | The claim as it may appear in the text. |
| `type` | performance, mechanism, cost, generalization, or background (claims about other work). |
| `status` | demonstrated, suggested, pending or retracted. |
| `contribution` | Number of the contribution in Section 1.4 it supports, or none. |
| `weakness` | Weakness ID (W_i) it addresses, or none. |
| `section` | Manuscript sections where it is used. |
| `zone` | Arc zone where it is used (A, B, pivot, C, D). |
| `max_emphasis` | Highest emphasis level allowed by its status (see narrative-arc.md). |
| `evidence_file` | Path to the data file, script output or citation log entry. |
| `evidence_locator` | Row, column, query or page that holds the value. |
| `figure_table` | Figure or table that shows it. |
| `test` | Statistical test used, if any. |
| `p_adjusted` | Adjusted p-value, if any. |
| `effect_size` | A12 or equivalent, if any. |
| `scope` | Suite, dimensions, budget and conditions under which it holds. |
| `notes` | History: who proposed, who approved, why it changed. |

A ready-to-copy header is in `claims-register-template.csv`.

## Status rules

- **demonstrated**: backed by an evidence file and, for comparisons, a corrected test with an effect size. Maximum emphasis 5.
- **suggested**: consistent with the evidence but not proven (for example, an interpretation of why a mechanism works without ablation). Maximum emphasis 4, and the text must say "suggests" or "is consistent with".
- **pending**: evidence missing. Never stated in the text. Appears in the pending list with what is missing and who provides it.
- **retracted**: refuted or withdrawn. Kept in the register for history; removed from the text.

## Type rules

- A **mechanism** claim is demonstrated only with ablation or behavior evidence (diversity, parameter trajectories, success rates). Final quality alone is not enough.
- A **generalization** claim may not exceed its scope column. "Works for high-dimensional problems" needs results at high dimensions.
- A **cost** claim needs measured time under declared conditions, not only complexity.
- A **background** claim needs a citation with an entry in the citation verification log.

## Workflow

1. The scientific advisor seeds the register at Gate 1 with the intended contributions as pending claims.
2. The results analyst proposes status changes at Gate 3, with evidence files.
3. The methodological advisor approves any change to demonstrated.
4. The adversarial reviewer checks the register against the text at Gate 6.
5. The orchestrator applies changes and records them in `notes`.

## Pending list

Kept with the register, one row per missing item:

| Pending ID | Claim ID | Exact missing item | Who provides it | Blocks |
| --- | --- | --- | --- | --- |
| P-01 | C-04 | Ablation without M_2 on CEC 2017 at D = 50 | user | Contribution 2 |
