# Contributing Guide — GWOLN Research

Thank you for contributing to **GWOLN Research**. This guide defines the repository conventions for commits, issues, pull requests, and research collaboration. For the list of project authors, see [AUTHORS.md](AUTHORS.md).

---

## 1. Collaboration Rules

- **Respect & Rigor:** Keep discussions constructive, evidence-based, and focused on mathematical, experimental, and editorial quality.
- **Single Source of Truth (Markdown First):** All manuscript drafts, reviews, and audits are maintained in **Markdown** (`.md`). Generated **DOCX** and **PDF** files are export artifacts only—never edit them directly.
- **Verified Citations:** Any new literature reference must include complete bibliographic metadata in [REFERENCES.md](REFERENCES.md).
- **Reproducibility:** Experimental claims, statistical tests, and NFE budgets must be reproducible and clearly documented.

---

## 2. Commit Message Rules

Use **Conventional Commits** (`<type>(<scope>): <short summary>` in imperative present tense):

| Type | Usage |
| :--- | :--- |
| `feat` | New section, experiment, template, or analysis module |
| `fix` | Corrections to equations, statistical tables, or data |
| `docs` | Updates to `README.md`, `CONTRIBUTING.md`, `REFERENCES.md`, or prose |
| `refactor` | Restructuring sections or scripts without changing meaning/results |
| `test` | Verification scripts, statistical checks, or reproducibility tests |
| `chore` | Repository maintenance, formatting, or build/export configuration |

**Examples:**
- `docs(references): add Tanabe and Fukunaga (2014) L-SHADE citation`
- `fix(stats): correct Holm-Bonferroni adjusted p-values in Table 3`
- `feat(methods): draft mathematical formulation in Markdown`

Keep commits atomic, focused on a single logical change, and free of credentials or temporary files.

---

## 3. Issue Guidelines

Before opening a new issue, check existing issues to avoid duplicates. Use clear, descriptive titles and include:

- **Methodology / Math Issues:** Section or equation reference, formal counterexample or derivation, and expected correction.
- **Benchmark / Statistical Issues:** Affected table/dataset, sample size ($N$), `MaxNFE` budget details, and reproducible calculation.
- **Editorial / Writing Issues:** Target `.md` file, line or section reference, and concrete improvement suggestion.

---

## 4. Pull Request (PR) Process

1. **Branching:** Create a descriptive branch from `main` (e.g., `docs/intro-draft`, `fix/wilcoxon-table`, `feat/cec2022-eval`).
2. **Scope:** Keep each PR focused on one issue or manuscript section.
3. **PR Description:** Summarize what changed, why it was needed, and link any related issue (`Closes #<id>`).
4. **PR Checklist:**
   - [ ] Changes to manuscripts are in `.md` format (no unrequested `.docx`/`.pdf` edits).
   - [ ] All equations, tables, and numerical claims are internally consistent.
   - [ ] New citations are added to [REFERENCES.md](REFERENCES.md).
   - [ ] Commit messages follow Conventional Commits.
5. **Review:** At least one maintainer/co-author review is required before merging.
