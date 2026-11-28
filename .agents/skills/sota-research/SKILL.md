---
name: sota-research
description: Researches concepts, state-of-the-art algorithms, IEEE CEC benchmarks, and peer-reviewed citations to ground manuscripts and prevent hallucinations.
---

# State-of-the-Art & Anti-Hallucination Research Skill (`sota-research`)

Use this skill when gathering literature, verifying algorithmic formulations, or checking canonical citations.

## Anti-Hallucination Rules

1. **Never invent citations, DOIs, or page numbers.** Every reference added to `REFERENCES.md` or a draft must come from verified project sources, web search, or primary papers.
2. **Verify Exact Formulations:** Confirm update equations, parameter defaults, and benchmark definitions (e.g., CEC 2014/2017/2022 shift/rotation $F(\mathbf{x}) = f(M(\mathbf{x} - \mathbf{o})) + f_{\text{bias}}$).
3. **Track Modern SOTA Comparators:** Always benchmark against recognized continuous optimization leaders (L-SHADE, NL-SHADE-RSP, jSO, CMA-ES) rather than outdated or metaphor-only algorithms.
4. **Sync with Memory & `REFERENCES.md`:** Register verified papers, authors, and venues in `REFERENCES.md` and `gwoln-memory-agent` (POLE+O).
