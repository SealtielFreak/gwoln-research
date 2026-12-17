# Translation brief (English → Spanish), LCGWO manuscript

Translate the given English Markdown file into academic Spanish (neutral, Latin American usage). Output a Markdown file with the SAME structure.

Rules:
1. Translate faithfully: no additions, no omissions, no summarising. Every sentence, table row, list item and caption must be present.
2. Numbers, counts (e.g. 431/90/139), profile names (10 × 5000), dimensions, p-values, decimals: copy EXACTLY as in the source (keep the decimal point "."; do not convert to commas).
3. Keep unchanged: algorithm and variant names (LCGWO, GWO, LC-full, LC-noUpd, LC-noMem, LC-lin, LC-lin-noMem), contrast ids in backticks (schedule_only, memory_total, …), function names (Ackley01, CEC2014 F10, …), problem codes (BPSP, SCPP, …), citations "(Author et al., Year)" (translate "and" → "y" only inside citations with two authors, "et al." stays), W/T/L, A12, Holm, Wilcoxon, NEEDS markers like [[NEEDS-REF: …]] (keep in English, unchanged).
4. "GWO (with greedy replacement)" → "GWO (con reemplazo voraz)". "budget profile" → "perfil de presupuesto". "run" (one execution) → "corrida". "wins/ties/losses" → "victorias/empates/derrotas". "shifted functions" → "funciones desplazadas". "success-history memory" → "memoria de historial de éxitos". "schedule" (for a(t)) → "calendario". "feasibility first" → "factibilidad primero". "the invariant move plus the log schedule" → "el movimiento invariante más el calendario logarítmico". "Index Terms" → "Términos índice". "Abstract" → "Resumen". "Appendix" → "Apéndice". "Table" → "Tabla", "Figure" → "Figura", "Equation" → "Ecuación".
5. Math:
   - Inline math `$...$`: rewrite as plain text with Unicode (e.g. `$f^*$` → f^\*, `$M_f$` → M_f, `$\ln(t+1)$` → ln(t+1), `$10 \times 5000$` → 10 × 5000, `$\mathbb{R}^D$` → ℝ^D, `$\le$` → ≤, Greek letters as Unicode α β). Never leave a `$` in the output. Write `^*` as `^\*` (escaped asterisk) so Markdown does not turn it into italics.
   - Display math (`$$ ... $$` blocks or equation lines): put the LaTeX unchanged inside a fenced code block with language `latex`:
     ```latex
     <the LaTeX, unchanged, including \tag{N}>
     ```
6. Figures: replace every image line `![caption](figures/NAME.png){...}` with two lines:
   `*[Figura N — figures/NAME.png, en el repositorio y el PDF]*`
   followed by a paragraph with the translated caption starting `*Figura N.* ` (N = figure number used in the surrounding text; if the text refers to it as "Figure 3", N = 3).
7. Tables: keep Markdown tables; translate header words and text cells; keep numeric cells unchanged; keep bold (**…**) exactly where it is.
8. Headings: keep the same levels and numbering ("## 5. Results: LCGWO vs GWO" → "## 5. Resultados: LCGWO vs GWO").
9. Code blocks other than math: keep unchanged.
10. Output only the translated Markdown, written to the output path you are given. Do not write anything else.
