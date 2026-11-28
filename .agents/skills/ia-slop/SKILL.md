---
name: ia-slop
description: Detects and eliminates AI-slop writing anti-patterns, hollow academic filler, repetitive transitions, inflated claims, and structural incoherence in Markdown manuscripts.
---

# QA & AI-Slop Detection Skill (`ia-slop`)

Use this skill during the **QA** phase on Markdown drafts before they reach Peer Review.

## What to Flag & Reject

1. **Cliché AI Openers & Closers:** "En el vertiginoso mundo de...", "En última instancia, el futuro de...", one-line dramatic mic-drop closers.
2. **Mechanical Rhetorical Crutches:** Excessive "No se trata de X, sino de Y" contrasts, forced triads everywhere, overused em-dashes (`—`), and robotic bold-lead bullet lists (`**Concepto:** ...`).
3. **Hollow Academic Filler:** "Es importante destacar que...", "Cabe mencionar que...", "De manera significativa..." when not backed by a concrete number or p-value.
4. **Inflated / Unverified Claims:** "Revolucionario", "sin precedentes", "supera rotundamente" without exact metrics, confidence intervals, or $A_{12}$ effect sizes.
5. **Cross-Section Inconsistency:** Symbol drift (e.g., $n$ vs $N$, $x^*$ vs $\mathbf{x}^*$, mismatched table numbers or NFE totals between prose and tables).

## QA Feedback Format

Provide line-referenced, actionable feedback to the **Redactores** in Markdown:
- `[SLOP]` — AI-sounding phrase + concrete rewrite suggestion.
- `[INCOHERENCE]` — Cross-section mismatch (symbol, number, or claim).
- `[UNSUPPORTED]` — Claim requiring citation from `sota-researcher` or proof from an Advisor.
