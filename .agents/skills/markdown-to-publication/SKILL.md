---
name: markdown-to-publication
description: Converts approved Markdown manuscripts into publication-ready DOCX and PDF formats after passing QA and Peer Review gates.
---

# Markdown to DOCX & PDF Export Skill (`markdown-to-publication`)

Use this skill **only after** the Markdown manuscript has passed both **QA (`writing-qa-coordinator`)** and **Peer Review (`q1-peer-reviewer`)**.

## Pipeline Rules

1. **Single Source of Truth:** All drafting, editing, QA, and review happen strictly in **Markdown** (`.md`). Never edit `.docx` or `.pdf` manually.
2. **Gate Check:** Confirm approval status from QA and Peer Review before running export.
3. **Dual Format Output:** Generate both:
   - **`.pdf`**: Compiled cleanly via `xelatex` / `pdflatex` (preserving math equations, tables, and IEEE/Q1 typography).
   - **`.docx`**: Generated cleanly (e.g., via `python-docx` script or `pandoc` if available) preserving headings, callouts, equations, and tables.
4. **Verification:** Confirm both output files exist, are non-empty, and render all tables and equations without truncation.
