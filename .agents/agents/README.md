# Orchestration Team & Roles — GWOLN Research

This directory defines each role in the **GWOLN Research** multi-agent team under `.agents/agents/<name>/agent.md`, its responsibilities, assigned templates, and skill mappings (located in `.agents/skills/`).

## Role & Skill Distribution

| Category | Subagent | File | Assigned Skills |
| :--- | :--- | :--- | :--- |
| **Coordination** | **Editorial Orchestrator** | [editorial-orchestrator/agent.md](./editorial-orchestrator/agent.md) | `gwoln-memory-agent`, `remediation-roadmap`, `skill-creator` |
| **Research** | **SOTA Researcher** | [sota-researcher/agent.md](./sota-researcher/agent.md) | `sota-research`, `creative-thinking-for-research`, `gwoln-memory-agent`, `paper-from-zero` |
| **Advisors** | **Math & Kinematic Advisor** | [math-kinematic-advisor/agent.md](./math-kinematic-advisor/agent.md) | `math-kinematic-audit`, `academic-humanizer`, `gwoln-memory-agent` |
| **Advisors** | **Benchmark & Bias Advisor** | [benchmark-bias-advisor/agent.md](./benchmark-bias-advisor/agent.md) | `benchmark-bias-audit`, `gwoln-memory-agent` |
| **Advisors** | **Statistical Forensics Advisor** | [statistical-forensics-advisor/agent.md](./statistical-forensics-advisor/agent.md) | `statistical-forensics-audit`, `gwoln-memory-agent` |
| **Writers (MD)** | **Narrative Architect Writer** | [narrative-architect-writer/agent.md](./narrative-architect-writer/agent.md) | `sepia`, `sepia-write`, `humanizer`, `creative-thinking-for-research`, `gwoln-memory-agent` |
| **Writers (MD)** | **Technical Academic Writer** | [technical-academic-writer/agent.md](./technical-academic-writer/agent.md) | `academic-humanizer`, `sepia-write`, `empirical-paper-writer`, `remediation-roadmap`, `gwoln-memory-agent` |
| **QA** | **Writing QA Coordinator** | [writing-qa-coordinator/agent.md](./writing-qa-coordinator/agent.md) | `ia-slop`, `humanizer`, `sepia-review`, `gwoln-memory-agent` |
| **Reviewers** | **Q1 Peer Reviewer** | [q1-peer-reviewer/agent.md](./q1-peer-reviewer/agent.md) | `sepia-review`, `remediation-roadmap`, `math-kinematic-audit`, `benchmark-bias-audit`, `statistical-forensics-audit` |
| **Tables & Data** | **Table Architect** | [table-architect/agent.md](./table-architect/agent.md) | `table-architect`, `gwoln-memory-agent` |
| **Plots (SVG)** | **Scientific Plotter** | [scientific-plotter/agent.md](./scientific-plotter/agent.md) | `scientific-plotter`, `gwoln-memory-agent` |
| **Publication** | **Publication Exporter** | [publication-exporter/agent.md](./publication-exporter/agent.md) | `markdown-to-publication`, `latex-paper-skills` |
| **Memory** | **GWOLN Memory Steward** | [gwoln-memory-steward/agent.md](./gwoln-memory-steward/agent.md) | `gwoln-memory-agent` |
