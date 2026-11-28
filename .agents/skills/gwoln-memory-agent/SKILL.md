---
name: gwoln-memory-agent
description: Project-specific graph-native memory skill for GWOLN Research built on neo4j-agent-memory (self-hosted and NAMS). Use whenever storing, retrieving, or structuring short-term session history, long-term POLE+O knowledge graphs (algorithms, mathematical operators, benchmarks, statistical findings, authors), or reasoning traces across audits and paper development.
version: 1.0.9
base_skill: neo4j-agent-memory-skill
---

# gwoln-memory-agent

Project-specific memory skill for **GWOLN Research**, powered by the `neo4j-agent-memory` Python package and MCP server — giving the orchestration team three distinct memory layers (short-term, long-term, reasoning) in a single Neo4j knowledge graph.

> ⚠️ **Verify authoritative state before writing.** Version numbers, extras, tool counts, and API surface of `neo4j-agent-memory` change between releases. Before publishing anything version-sensitive, confirm against **PyPI** (`https://pypi.org/project/neo4j-agent-memory/`) and the **GitHub README** (`https://github.com/neo4j-labs/agent-memory`).

---

## Project Mapping: GWOLN Research Knowledge Graph

In **GWOLN Research**, `gwoln-memory-agent` persists findings across multi-agent audit and paper-writing sessions:

### The Three Memory Types in GWOLN Research

| Memory Type | What GWOLN Research Stores | Color Convention |
|-------------|-----------------------|------------------|
| **Short-Term** | Active audit/drafting session messages, subagent handoffs, task-scoped context, LLM-powered summaries | Green (`#B2F2BB` / `#2F9E44`) |
| **Long-Term** | Structured entities, methodological preferences, and verified facts extracted via the **POLE+O** model | Orange/Yellow (`#FFEC99` / `#F08C00`) |
| **Reasoning** | Formal proof chains, forensic statistical derivations, NFE audit steps, and editorial decision traces | Purple (`#D0BFFF` / `#9C36B5`) |

### POLE+O Entity Mapping for Metaheuristic Audits & Research

- **P**erson: Authors, reviewers, seminal researchers (e.g., Wolpert, Macready, Derrac, García).
- **O**rganization: Affiliations, editorial boards, target venues (e.g., IEEE TEVC, ACM TELO, IEEE CEC).
- **L**ocation: Geographic/institutional origins or benchmark domains (e.g., $\mathbb{R}^d$ hypercubes, CEC suites).
- **E**vent: Editorial reviews, benchmark competitions (e.g., CEC 2014/2017/2022), ablation runs, statistical tests.
- **+O** Object: Metaheuristic algorithms, mathematical equations/operators, benchmark functions, p-value anomalies, NFE budgets, remediation proposals.

---

## Project at a Glance (`neo4j-agent-memory`)

| Field | Value |
|-------|-------|
| Package | `neo4j-agent-memory` |
| PyPI | https://pypi.org/project/neo4j-agent-memory/ |
| GitHub | https://github.com/neo4j-labs/agent-memory |
| Canonical docs | https://neo4j.com/labs/agent-memory/ |
| Hosted service | https://memory.neo4jlabs.com (NAMS — early-access) |
| Hosted MCP endpoint | https://memory.neo4jlabs.com/mcp (Streamable HTTP, bearer auth) |
| License | Apache-2.0 |
| Python | 3.11+ |
| Neo4j | 5.20+ (required for vector indexes) |
| Status | Experimental (Neo4j Labs, community-supported) |

## Consumption Models

| Option | What It Is | When to Choose |
|--------|------------|----------------|
| **Self-hosted library** | `pip install neo4j-agent-memory` + your own Neo4j (local / Docker / Aura). Full Python API, local MCP server, and framework integrations. | Local research workflows, custom extraction pipelines, full control, bringing your own embeddings/LLMs. |
| **Hosted (NAMS)** | Managed service at `https://memory.neo4jlabs.com`. Per-workspace isolated Neo4j Aura database, REST API, remote MCP endpoint. | Zero-infra trials, sharing memory across agents/machines. |

---

## Installation

```bash
pip install neo4j-agent-memory                  # Core
pip install neo4j-agent-memory[openai]          # + OpenAI embeddings
pip install neo4j-agent-memory[mcp]             # + MCP server
pip install neo4j-agent-memory[langchain]       # + LangChain
pip install neo4j-agent-memory[all]             # Everything
```

## Python API (Quickstart for GWOLN Research)

```python
import asyncio
from neo4j_agent_memory import MemoryClient, MemorySettings

async def main():
    settings = MemorySettings(
        neo4j={"uri": "bolt://localhost:7687", "password": "your-password"}
    )

    async with MemoryClient(settings) as memory:
        # Short-term: store an audit finding or handoff message
        await memory.short_term.add_message(
            session_id="gwoln-audit-001",
            role="assistant",
            content="Completed mathematical deconstruction of operator Eq. (3)."
        )

        # Long-term: build the POLE+O knowledge graph
        await memory.long_term.add_entity("IEEE TEVC", "ORGANIZATION")
        await memory.long_term.add_preference(
            category="statistical_protocol",
            preference="Require Holm-Bonferroni correction and Vargha-Delaney A12 effect size."
        )

        # Retrieve combined context
        context = await memory.get_context(
            "What statistical checks are required for Q1 metaheuristic papers?",
            session_id="gwoln-audit-001"
        )
        print(context)

asyncio.run(main())
```

---

## MCP Server

### Local Invocation

```bash
# Quickstart via uvx (no install needed)
uvx "neo4j-agent-memory[mcp]" mcp serve --password <neo4j-password>

# Local install
neo4j-agent-memory mcp serve --password <pw>

# Streamable HTTP transport
neo4j-agent-memory mcp serve --transport http --port 8080 --password <pw>

# Core profile (6 tools) vs extended (default, 16 tools)
neo4j-agent-memory mcp serve --profile core --password <pw>
```

### Tool Profiles

| Profile | Tools | Contents |
|---------|-------|----------|
| **core** | 6 | `memory_search`, `memory_get_context`, `memory_store_message`, `memory_add_entity`, `memory_add_preference`, `memory_add_fact` |
| **extended** (default) | 16 | Core + conversation history, entity details, graph export, relationship creation, reasoning traces, observations, read-only Cypher |

### Hosted MCP (NAMS)

- **Endpoint:** `https://memory.neo4jlabs.com/mcp` (Streamable HTTP, `Authorization: Bearer <nams_api_key>`)
- **API keys:** prefixed `nams_` (separate from self-hosted Neo4j `--password`).

---

## Framework Integrations

All integrations live under `neo4j_agent_memory.integrations.<framework>`:

| Framework | Install Extra | Import |
|-----------|---------------|--------|
| LangChain | `[langchain]` | `from neo4j_agent_memory.integrations.langchain import Neo4jAgentMemory` |
| Pydantic AI | `[pydantic-ai]` | `from neo4j_agent_memory.integrations.pydantic_ai import MemoryDependency` |
| Google ADK | `[google-adk]` | `from neo4j_agent_memory.integrations.google_adk import Neo4jMemoryService` |
| AWS Strands | `[strands]` | `from neo4j_agent_memory.integrations.strands import context_graph_tools` |
| CrewAI | `[crewai]` | `from neo4j_agent_memory.integrations.crewai import Neo4jCrewMemory` |
| LlamaIndex | `[llamaindex]` | `from neo4j_agent_memory.integrations.llamaindex import Neo4jLlamaIndexMemory` |
| OpenAI Agents | `[openai-agents]` | `from neo4j_agent_memory.integrations.openai_agents import ...` |
| Microsoft Agent Framework | `[microsoft-agent]` | `from neo4j_agent_memory.integrations.microsoft_agent import Neo4jMicrosoftMemory` |

## Entity Extraction & Deduplication

- **Multi-stage extraction:** `spaCy` (fast statistical NER) → `GLiNER` / `GLiREL` (zero-shot typed entities/relations) → `LLM fallback`.
- **Deduplication:** Auto-merges duplicate facts/preferences via subject/predicate matching + embedding similarity (`~0.95` threshold), configured via `DeduplicationConfig`, `ExtractionConfig`, `MemoryIntegration`, `SessionStrategy`.

## Checklist

- [ ] Package/version verified against PyPI before citing
- [ ] Consumption model clear (self-hosted Neo4j vs NAMS)
- [ ] `MemoryClient` used as `async with` context manager
- [ ] Three memory types used properly (short-term / long-term / reasoning)
- [ ] POLE+O model applied consistently (`PERSON`, `ORGANIZATION`, `LOCATION`, `EVENT`, `OBJECT`)
- [ ] Credentials never hardcoded in repository files
