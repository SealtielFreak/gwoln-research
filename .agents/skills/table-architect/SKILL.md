---
name: table-architect
description: Creates, parses, and validates Markdown and LaTeX scientific tables (Mean/STD, w/t/l, Friedman ranks, MAE, Wilcoxon p-values, A12, and NFE balance) from experimental CSV/JSON data.
---

# Table Architect Skill (`table-architect`)

Use this skill when generating new tables or reading/auditing existing tables in Markdown manuscripts and `tools/table_tools.py`.

## Core Capabilities

1. **Table Creation (Markdown & LaTeX):**
   - Format `Mean` and `STD` in scientific notation (`1.2345E+02`), bolding the best result per row.
   - Compute and append `w/t/l` (wins/ties/losses), `Overall Effectiveness (OE%)`, Friedman average ranks, and `MAE`.
   - Structure parameter settings tables, operator deconstruction tables, and NFE balance tables matching `templates/`.
2. **Table Reading & Forensic Verification:**
   - Parse existing Markdown/LaTeX/CSV tables to verify internal arithmetic consistency (`w + t + l == total_functions`, `OE == ((N - L)/N)*100`, row-wise best bolding, and NFE totals).
   - Flag suspicious repeated p-values or out-of-bounds values (`p < 2^{-(N-1)}`) for `statistical-forensics-advisor`.
