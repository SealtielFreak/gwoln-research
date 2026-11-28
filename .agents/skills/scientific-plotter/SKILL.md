---
name: scientific-plotter
description: Generates publication-grade scientific plots in SVG format using garrettj403/SciencePlots (science + ieee style) via Python scripts in tools/.
---

# Scientific Plotter Skill (`scientific-plotter`)

Use this skill when designing, generating, or styling figures for **GWOLN Research** using Python scripts in `tools/`.

## Mandatory Defaults

1. **Theme:** Always use `garrettj403/SciencePlots` with `plt.style.use(['science', 'ieee'])` (via `tools/plot_style.py`). Use `['science', 'ieee', 'no-latex']` only as a fallback when TeX rendering is unavailable.
2. **Export Format:** Always export to **`.svg`** (`format='svg'`, `bbox_inches='tight'`) as the primary vector deliverable. Set `matplotlib.rcParams['svg.fonttype'] = 'path'` (or `'none'` if editable text is explicitly requested).
3. **Colorblind-Safe & Print-Safe:** Use distinct line styles (`-`, `--`, `-.`, `:`) and markers alongside `SciencePlots` color cycles so figures remain legible in grayscale print.

## Recommended Plot Types for GWOLN (IEEE CEC / Q1)

1. **Decay Schedule & Exploration/Exploitation Curve (`tools/plot_schedule.py`):** Compare GWOLN's $t = (\text{epoch}/\text{max\_epoch})^{\ln(\max(\text{epoch},2))}$ and $a = 2(1-t)$ against canonical GWO's linear $a(t)$.
2. **Convergence Curves (`tools/plot_convergence.py`):** Log-scale y-axis error $f(\mathbf{x}) - f(\mathbf{x}^*)$ vs. NFE with mean $\pm$ 95% CI / STD shading across 30 runs.
3. **Distribution Boxplots / Violin Plots (`tools/plot_boxplots.py`):** Final error distribution (median, IQR, outliers) over 30 independent runs.
4. **Critical Difference (CD) Diagrams (`tools/plot_cd_diagram.py`):** Friedman + Nemenyi post-hoc average rank comparison across all benchmark functions.
5. **Population Diversity Dynamics:** Euclidean diversity in $\mathbb{R}^d$ over NFE to demonstrate exploration–exploitation balance.
6. **Ablation & Overall Effectiveness (`OE%`) Charts:** Component-wise comparison (`GWO` vs. `GWO_LN` vs. `GWOLN_W`).
