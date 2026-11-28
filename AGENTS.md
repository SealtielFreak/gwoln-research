# AGENTS.md — Orchestration, Persistent Memory & Project Rules (GWOLN Research)

This file defines the global rules, authorship, persistent memory configuration and initialization (`gwoln-memory-agent`), base methodological template, and multi-agent orchestration workflow for **GWOLN Research**.

---

## 1. Project Purpose & Authors

**GWOLN Research** is a research, methodological auditing, and scientific authoring environment in continuous optimization and metaheuristics, targeting Q1 journals (*IEEE Transactions on Evolutionary Computation*, *ACM Transactions on Evolutionary Learning and Optimization*).

### Authors
- **Ing. Diego-Sealtiel Valderrama Garcia** *(Proposal, implementation, testing, and evaluation)*
- **Dr. Erik Cuevas** *(Supervision and methodological direction)*
- **Dra. Alma Nayeli Rodriguez Vazquez** *(Supervision and methodological direction)*
- **Ing. Carlos Donaldo Hernandez** *(Active collaborator: conceptualization, analysis, and testing)*
- **Ariel Alejandro Cazares Ventura** *(Collaborator: testing metrics and benchmarking)*
- **Mtro. Oscar Alan Gonzales** *(Co-author)*
- **Mtro. Fernando Vegas** *(Co-author)*

Every analysis or manuscript produced in this repository must satisfy:
- **Formal mathematical rigor** in $\mathbb{R}^d$ (no singularities, convex-hull contractivity, translation/rotation invariance, and dimensional homogeneity).
- **Structural benchmark fairness** (mandatory evaluation on shifted and rotated IEEE CEC suites, free of initialization bias).
- **Forensic statistical integrity** (exact/asymptotic Wilcoxon bounds, FWER/FDR multiple-testing control, and Vargha-Delaney $A_{12}$ effect sizes).
- **Transparent NFE accounting** and comparison against true state-of-the-art algorithms (L-SHADE, NL-SHADE-RSP, CMA-ES) with factorial ablation studies.

---

## 2. Single-Format Workflow (Markdown → DOCX & PDF) & Figures

1. **Drafting, QA, and Peer Review:** All writing, coordination, and evaluation take place **exclusively in Markdown** (`.md`).
2. **Figures & Tables:** All scientific figures are generated via Python scripts in `tools/` using **`garrettj403/SciencePlots`** (`['science', 'ieee']` default theme) and exported to **`.svg`** (`scientific-plotter`), while tables are generated and verified by `table-architect` (`tools/table_tools.py`).
3. **Final Export:** Only after the Markdown manuscript passes **QA (`writing-qa-coordinator`)** and **Peer Review (`q1-peer-reviewer`)** does **`publication-exporter`** generate the final **DOCX** and **PDF** deliverables.

---

## 3. Persistent Memory Configuration & Initialization (`gwoln-memory-agent`)

This project uses **`gwoln-memory-agent`** (built on `neo4j-agent-memory`), defined in:
- [.agents/skills/gwoln-memory-agent/SKILL.md](.agents/skills/gwoln-memory-agent/SKILL.md)

### 3.1. Environment Configuration

Configure **one** of the following backends via environment variables (never hardcode passwords or `nams_` tokens in tracked files):

- **Option A — Self-Hosted Neo4j (Local / Docker / Aura):**
  ```bash
  export NEO4J_URI="bolt://localhost:7687"
  export NEO4J_USER="neo4j"
  export NEO4J_PASSWORD="<your-neo4j-password>"
  ```
  Local MCP server command:
  ```bash
  uvx "neo4j-agent-memory[mcp]" mcp serve --password "$NEO4J_PASSWORD"
  ```

- **Option B — Hosted NAMS (`memory.neo4jlabs.com`):**
  ```bash
  export NAMS_MCP_URL="https://memory.neo4jlabs.com/mcp"
  export NAMS_API_KEY="nams_<your-api-key>"
  ```

### 3.2. Session Initialization Protocol (Mandatory)

At the start of every session or workflow run, **`gwoln-memory-steward`** must initialize and hydrate the context graph before any drafting or auditing begins:

1. **Verify Connection & Retrieve Context:** Call `memory_get_context` and `memory_search` for `GWOLN Research` to load prior findings, mathematical constraints, and editorial decisions.
2. **Bootstrap Core POLE+O Entities (idempotent on first run):**
   - `OBJECT`: `GWOLN Research` (project), target suites (`IEEE CEC 2014`, `IEEE CEC 2017`, `IEEE CEC 2022`), baseline comparators (`L-SHADE`, `NL-SHADE-RSP`, `CMA-ES`).
   - `ORGANIZATION`: `IEEE TEVC`, `ACM TELO`.
   - `PERSON`: `Ing. Diego-Sealtiel Valderrama Garcia`, `Dr. Erik Cuevas`, `Dra. Alma Nayeli Rodriguez Vazquez`, `Ing. Carlos Donaldo Hernandez`, `Mtro. Oscar Alan Gonzales`, `Mtro. Fernando Vegas`.
3. **Set Session Preferences:** Store project-wide methodological rules (Markdown-first workflow, Holm-Bonferroni/FDR + $A_{12}$, strict `MaxNFE` accounting) via `memory_add_preference`.
4. **Persist Reasoning Traces:** Record formal proofs, forensic p-value bounds, and peer-review gate decisions in **Reasoning Memory** as the pipeline progresses.

---

## 4. Documentation & Base Template

- [README.md](README.md) — Project overview, repository layout, and workflow.
- [AUTHORS.md](AUTHORS.md) — Official project authors.
- [REFERENCES.md](REFERENCES.md) — Verified canonical bibliography (maintained by `sota-researcher`).
- [CONTRIBUTING.md](CONTRIBUTING.md) — Research collaboration workflow, formatting rules, and quality gates.
- [templates/auditoria_metodologica_template.md](templates/auditoria_metodologica_template.md) — Reusable methodological audit template (stripped of case-specific data).

---

## 5. Orchestration Team & Pipeline

Detailed role definitions and skill assignments reside in [.agents/agents/README.md](.agents/agents/README.md) under `.agents/agents/<name>/agent.md`.

### Standard 7-Phase Pipeline
1. **Phase 0 — Memory Initialization (`gwoln-memory-steward`):** Initializes `gwoln-memory-agent` and retrieves POLE+O context and prior reasoning traces from Neo4j.
2. **Phase 1 — Research (`sota-researcher`):** Surveys concepts, SOTA algorithms, and verifies citations in [REFERENCES.md](REFERENCES.md) to prevent hallucinations.
3. **Phase 2 — Parallel Methodological Advisory (`math-kinematic-advisor`, `benchmark-bias-advisor`, `statistical-forensics-advisor`):** Enforce formal constraints, verify operators in $\mathbb{R}^d$, audit CEC/NFE protocols, and validate statistical bounds.
4. **Phase 3 — Markdown Drafting (`narrative-architect-writer` + `technical-academic-writer`):** Draft the complete manuscript in **Markdown** using `sepia`, `sepia-write`, `humanizer`, and `academic-humanizer`.
5. **Phase 4 — Anti-Slop QA (`writing-qa-coordinator`):** Runs `ia-slop` and `sepia-review`, flags AI-slop or inconsistencies, and returns actionable feedback to the writers.
6. **Phase 5 — Q1 Peer Review (`q1-peer-reviewer`):** Challenges scientific soundness and editorial readiness in Markdown until final approval.
7. **Phase 6 — Export & Persistence (`publication-exporter` + `gwoln-memory-steward`):** Generates **DOCX** and **PDF** from the approved Markdown and persists final reasoning traces in Neo4j.
