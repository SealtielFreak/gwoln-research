#!/usr/bin/env python3
"""Deterministic Markdown-to-PDF and Markdown-to-DOCX publication exporter.

Reads the approved Spanish manuscript (`manuscript/gwoln_vs_gwo_es.md`) via
`markdown_it`, converts SVG figures via `inkscape`, compiles the publication
PDF via `xelatex` (with intermediates strictly under `output/build/`), and
builds the publication DOCX via `python-docx`.
"""

from __future__ import annotations

import argparse
import re
import shutil
import site
import subprocess
import sys
from pathlib import Path
from typing import Any

try:
    from markdown_it import MarkdownIt
except ImportError:
    # Allow running inside .venv even if markdown-it-py is installed in system/user site
    fallback_paths = [
        site.getusersitepackages(),
        "/home/deal/.local/lib/python3.13/site-packages",
        "/usr/lib/python3/dist-packages",
    ]
    for p in fallback_paths:
        if p and Path(p).exists() and p not in sys.path:
            sys.path.append(p)
    from markdown_it import MarkdownIt

try:
    import docx
    from docx.enum.section import WD_ORIENT, WD_SECTION
    from docx.enum.table import WD_ALIGN_VERTICAL, WD_TABLE_ALIGNMENT
    from docx.enum.text import WD_ALIGN_PARAGRAPH
    from docx.oxml import OxmlElement, parse_xml
    from docx.oxml.ns import nsdecls, qn
    from docx.shared import Inches, Pt, RGBColor
except ImportError:
    docx = None  # Handled gracefully if --pdf-only is requested


ROOT = Path(__file__).resolve().parent.parent
DEFAULT_MD = ROOT / "manuscript" / "gwoln_vs_gwo_es.md"
DEFAULT_OUT_DIR = ROOT / "output"

FIGURE_FILES = [
    "fig01_decay_schedule.svg",
    "fig02_dimensional_5000_10.svg",
    "fig03_cross_regime_dim_heatmap.svg",
    "fig04_5000_10_function_dim_matrix.svg",
    "fig05_success_rate_profiles.svg",
    "fig06_shifted_vs_centered_ackley.svg",
    "fig07_convergence_regimes.svg",
    "fig08_convergence_5000_10_gallery.svg",
    "fig09_diversity_exploration.svg",
    "fig10_exploration_exploitation_dim.svg",
    "fig11_dual_axis_convergence_exploration.svg",
    "fig12_exploration_vs_exploitation_mealpy.svg",
    "fig13_convergence_extended_families.svg",
    "fig14_dolan_more_performance_profiles.svg",
    "fig15_ert_and_auc_scaling.svg",
    "fig16_radar_and_xerr.svg",
    "fig17_runtime_and_iqr_spread.svg",
]

# Per-table LaTeX layout specs keyed by table index (0..4)
# landscape: whether to wrap in \begin{landscape}...\end{landscape}
# longtable: whether table breaks across pages
# font: LaTeX size command
# tabcolsep: in pt
# col_weights: proportional weights for tabularx (X columns)
TABLE_LATEX_SPECS: dict[int, dict[str, Any]] = {
    0: {  # Tabla 1 (4 cols: Comparación estructural GWO vs GWOLN)
        "landscape": False,
        "longtable": False,
        "font": r"\scriptsize",
        "tabcolsep": 3.5,
        "aligns": ["L", "L", "L", "L"],
        "weights": [0.90, 1.05, 1.25, 1.35],
        "bold_col0": True,
    },
    1: {  # Tabla 2 (8 cols: Parámetros cinemáticos del planificador)
        "landscape": False,
        "longtable": False,
        "font": r"\scriptsize",
        "tabcolsep": 2.5,
        "aligns": ["L", "C", "C", "C", "C", "C", "C", "C"],
        "weights": [0.85, 0.78, 0.78, 1.15, 1.00, 1.15, 0.90, 1.15],
        "bold_col0": True,
    },
    2: {  # Tabla 3 (9 cols: Desempeño dimensión por dimensión en 5000x10)
        "landscape": True,
        "longtable": False,
        "font": r"\scriptsize",
        "tabcolsep": 3.0,
        "aligns": ["C", "C", "C", "C", "C", "C", "C", "C", "C"],
        "weights": [0.65, 1.25, 0.75, 1.25, 1.05, 1.15, 0.85, 1.15, 1.15],
        "bold_col0": True,
    },
    3: {  # Tabla 4 (10 cols: Matriz función x dimensión en 5000x10)
        "landscape": False,
        "longtable": False,
        "font": r"\scriptsize",
        "tabcolsep": 2.5,
        "aligns": ["L", "C", "C", "C", "C", "C", "C", "C", "C", "C"],
        "weights": [1.35, 0.95, 0.72, 0.72, 0.72, 0.72, 0.72, 0.72, 0.72, 0.95],
        "bold_col0": True,
    },
    4: {  # Tabla 5 (8 cols: Mapa transversal régimen x dimensión)
        "landscape": False,
        "longtable": False,
        "font": r"\scriptsize",
        "tabcolsep": 2.5,
        "aligns": ["L", "C", "C", "C", "C", "C", "C", "C"],
        "weights": [1.05, 0.98, 0.98, 0.98, 0.98, 0.98, 0.98, 0.98],
        "bold_col0": True,
    },
}

TABLE_LATEX_SPECS_UNUSED_LEGACY: dict[int, dict[str, Any]] = {
    990: {  # Legacy placeholder
        "landscape": False,
        "longtable": False,
        "font": r"\small",
        "tabcolsep": 6,
        "aligns": ["L", "L"],
        "weights": [0.55, 1.45],
        "bold_col0": True,
    },
    991: {  # Legacy placeholder
        "landscape": False,
        "longtable": False,
        "font": r"\scriptsize",
        "tabcolsep": 2.5,
        "aligns": ["L", "C", "C", "C", "C", "C", "C", "C"],
        "weights": [0.75, 0.78, 1.12, 1.05, 1.05, 1.32, 0.88, 1.05],
    },
    992: {  # Legacy placeholder
        "landscape": False,
        "longtable": False,
        "font": r"\footnotesize",
        "tabcolsep": 4,
        "aligns": ["L", "L", "L", "L"],
        "weights": [0.62, 1.02, 0.96, 1.40],
    },
    3: {  # Tabla 4 (11 cols -> landscape)
        "landscape": True,
        "longtable": False,
        "font": r"\scriptsize",
        "tabcolsep": 2.5,
        "aligns": ["L", "C", "C", "C", "C", "C", "C", "C", "C", "C", "C"],
        "weights": [0.82, 0.65, 0.58, 0.80, 1.05, 1.22, 1.25, 1.15, 1.12, 1.08, 1.28],
    },
    4: {  # Tabla 5 (5 cols, dense text)
        "landscape": False,
        "longtable": False,
        "font": r"\footnotesize",
        "tabcolsep": 3.5,
        "aligns": ["L", "L", "C", "L", "L"],
        "weights": [0.95, 0.65, 0.65, 1.35, 1.40],
    },
    5: {  # Tabla 6 (13 cols -> landscape)
        "landscape": True,
        "longtable": False,
        "font": r"\scriptsize",
        "tabcolsep": 2.0,
        "aligns": ["L", "C", "C", "C", "C", "C", "C", "C", "C", "C", "C", "C", "C"],
        "weights": [0.85, 0.52, 0.58, 0.80, 1.18, 1.42, 1.12, 1.12, 1.18, 0.72, 0.72, 0.96, 1.83],
    },
    6: {  # Tabla 7 (12 cols, 15 rows -> landscape)
        "landscape": True,
        "longtable": False,
        "font": r"\scriptsize",
        "tabcolsep": 2.2,
        "aligns": ["L", "C", "C", "C", "C", "C", "C", "C", "C", "C", "C", "C"],
        "weights": [1.10, 1.05, 0.72, 0.72, 0.72, 0.72, 0.72, 0.72, 1.25, 1.45, 1.40, 1.45],
    },
    7: {  # Tabla 8a (7 cols)
        "landscape": False,
        "longtable": False,
        "font": r"\scriptsize",
        "tabcolsep": 3.0,
        "aligns": ["L", "C", "C", "C", "C", "C", "C"],
        "weights": [0.70, 1.12, 1.02, 1.38, 0.92, 0.92, 0.94],
    },
    8: {  # Tabla 8b (8 cols, 43 rows -> longtable portrait)
        "landscape": False,
        "longtable": True,
        "font": r"\scriptsize",
        "tabcolsep": 2.4,
        "aligns": ["L", "C", "C", "C", "C", "C", "C", "C"],
        "widths_cm": [1.30, 0.72, 4.05, 4.05, 1.60, 1.72, 1.60, 0.72],
        "docx_weights": [0.95, 0.55, 2.05, 2.05, 0.95, 1.00, 0.95, 0.50],
    },
    9: {  # Tabla 9 (12 cols -> landscape)
        "landscape": True,
        "longtable": False,
        "font": r"\scriptsize",
        "tabcolsep": 2.0,
        "aligns": ["L", "C", "C", "C", "C", "C", "C", "C", "C", "C", "C", "C"],
        "weights": [0.72, 0.85, 0.85, 0.65, 1.02, 1.02, 0.75, 1.75, 1.75, 0.78, 0.96, 0.90],
    },
    10: {  # Tabla 10 (8 cols)
        "landscape": False,
        "longtable": False,
        "font": r"\scriptsize",
        "tabcolsep": 2.2,
        "aligns": ["L", "L", "C", "C", "C", "C", "C", "L"],
        "weights": [0.64, 1.98, 0.62, 0.74, 0.76, 0.78, 0.60, 1.88],
        "docx_weights": [0.78, 1.80, 0.75, 0.82, 0.82, 0.85, 0.78, 1.40],
    },
    11: {  # Tabla A1 (10 cols -> landscape so file paths fit cleanly on 1 line)
        "landscape": True,
        "longtable": False,
        "font": r"\scriptsize",
        "tabcolsep": 2.2,
        "aligns": ["L", "C", "C", "C", "C", "C", "C", "C", "C", "L"],
        "weights": [0.85, 0.58, 0.58, 0.58, 0.58, 0.58, 0.58, 0.58, 1.09, 3.90],
        "docx_weights": [0.95, 0.74, 0.74, 0.74, 0.74, 0.74, 0.74, 0.74, 1.12, 2.79],
    },
}


# ---------------------------------------------------------------------------
# Math protection before MarkdownIt parsing
# ---------------------------------------------------------------------------

def mask_math(md_text: str) -> tuple[str, list[tuple[str, str]]]:
    """Replace $$...$$ and $...$ outside code fences/spans with MATHTOKENxxxx."""
    tokens: list[tuple[str, str]] = []
    out_lines: list[str] = []
    in_fence = False
    fence_marker = ""

    for line in md_text.splitlines(keepends=True):
        stripped = line.lstrip()
        if stripped.startswith("```") or stripped.startswith("~~~"):
            marker = stripped[:3]
            if not in_fence:
                in_fence = True
                fence_marker = marker
            elif marker == fence_marker:
                in_fence = False
            out_lines.append(line)
            continue

        if in_fence:
            out_lines.append(line)
            continue

        # Scan single line outside code spans
        buf: list[str] = []
        i = 0
        n = len(line)
        while i < n:
            ch = line[i]
            # Inline code span: preserve verbatim
            if ch == "`":
                j = i
                while j < n and line[j] == "`":
                    j += 1
                ticks = line[i:j]
                end = line.find(ticks, j)
                if end != -1:
                    buf.append(line[i : end + len(ticks)])
                    i = end + len(ticks)
                    continue
                buf.append(ticks)
                i = j
                continue

            # Escaped dollar
            if ch == "\\" and i + 1 < n and line[i + 1] == "$":
                buf.append("\\$")
                i += 2
                continue

            # Display math $$...$$
            if ch == "$" and i + 1 < n and line[i + 1] == "$":
                end = line.find("$$", i + 2)
                if end != -1:
                    expr = line[i + 2 : end].strip()
                    idx = len(tokens)
                    tokens.append(("display", expr))
                    buf.append(f"MATHTOKEN{idx:04d}")
                    i = end + 2
                    continue

            # Inline math $...$
            if ch == "$":
                j = i + 1
                found = -1
                while j < n:
                    if line[j] == "\\" and j + 1 < n:
                        j += 2
                        continue
                    if line[j] == "$":
                        found = j
                        break
                    j += 1
                if found != -1:
                    expr = line[i + 1 : found]
                    idx = len(tokens)
                    tokens.append(("inline", expr))
                    buf.append(f"MATHTOKEN{idx:04d}")
                    i = found + 1
                    continue

            buf.append(ch)
            i += 1
        out_lines.append("".join(buf))

    return "".join(out_lines), tokens


MATH_TOKEN_RE = re.compile(r"MATHTOKEN(\d{4})")


def convert_figures(figures_dir: Path, build_fig_dir: Path) -> None:
    """Convert all SVG figures to vector PDF (for XeLaTeX) and 300-DPI PNG (for DOCX)."""
    build_fig_dir.mkdir(parents=True, exist_ok=True)
    for svg_name in FIGURE_FILES:
        svg_path = figures_dir / svg_name
        if not svg_path.exists():
            raise FileNotFoundError(f"Missing SVG figure: {svg_path}")
        stem = svg_path.stem
        pdf_out = build_fig_dir / f"{stem}.pdf"
        png_out = build_fig_dir / f"{stem}.png"
        src_mtime = svg_path.stat().st_mtime
        if not pdf_out.exists() or pdf_out.stat().st_mtime < src_mtime:
            subprocess.run(
                [
                    "inkscape",
                    str(svg_path),
                    "--export-type=pdf",
                    f"--export-filename={pdf_out}",
                ],
                check=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
        if not png_out.exists() or png_out.stat().st_mtime < src_mtime:
            subprocess.run(
                [
                    "inkscape",
                    str(svg_path),
                    "--export-type=png",
                    "--export-dpi=300",
                    f"--export-filename={png_out}",
                ],
                check=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )


# ---------------------------------------------------------------------------
# LaTeX / PDF Renderer
# ---------------------------------------------------------------------------

LATEX_SPECIALS = {
    "\\": r"\textbackslash{}",
    "{": r"\{",
    "}": r"\}",
    "$": r"\$",
    "&": r"\&",
    "%": r"\%",
    "#": r"\#",
    "_": r"\_",
    "^": r"\textasciicircum{}",
    "~": r"\textasciitilde{}",
}


def escape_latex_text(s: str, allow_path_breaks: bool = False) -> str:
    """Escape LaTeX specials and map rare Unicode symbols cleanly."""
    out: list[str] = []
    for ch in s:
        if ch in LATEX_SPECIALS:
            rep = LATEX_SPECIALS[ch]
            if allow_path_breaks and ch == "_":
                rep = r"\_\allowbreak{}"
            out.append(rep)
        elif ch == "∞":
            out.append(r"\ensuremath{\infty}")
        elif ch == "⊙":
            out.append(r"\ensuremath{\odot}")
        elif ch == "\U0001d7cf":  # Mathematical bold digit 1
            out.append(r"\ensuremath{\mathbf{1}}")
        elif ch == "/" and allow_path_breaks:
            out.append(r"/\allowbreak{}")
        else:
            out.append(ch)
    return "".join(out)


def render_inline_latex(
    children: list[Any] | None,
    math_tokens: list[tuple[str, str]],
    in_table: bool = False,
    code_allow_breaks: bool = False,
) -> str:
    """Render MarkdownIt inline children to LaTeX."""
    if not children:
        return ""
    parts: list[str] = []
    i = 0
    while i < len(children):
        tok = children[i]
        t = tok.type
        if t == "text":
            parts.append(restore_math_latex(tok.content, math_tokens, in_table=in_table))
        elif t == "code_inline":
            escaped = escape_latex_text(tok.content, allow_path_breaks=code_allow_breaks or in_table)
            parts.append(r"\texttt{" + escaped + "}")
        elif t == "softbreak":
            parts.append(" ")
        elif t == "hardbreak":
            parts.append(r"\\" + "\n")
        elif t == "html_inline":
            if tok.content.strip().lower() in ("<br>", "<br/>", "<br />"):
                parts.append(r"\newline " if in_table else r"\\" + "\n")
            else:
                parts.append(escape_latex_text(tok.content))
        elif t == "strong_open":
            parts.append(r"\textbf{")
        elif t == "strong_close":
            parts.append("}")
        elif t == "em_open":
            parts.append(r"\emph{")
        elif t == "em_close":
            parts.append("}")
        elif t == "link_open":
            href = tok.attrGet("href") or ""
            parts.append(r"\href{" + escape_latex_text(href) + "}{")
        elif t == "link_close":
            parts.append("}")
        else:
            if tok.content:
                parts.append(restore_math_latex(tok.content, math_tokens, in_table=in_table))
        i += 1
    return "".join(parts)


def restore_math_latex(
    text: str,
    math_tokens: list[tuple[str, str]],
    in_table: bool = False,
) -> str:
    """Escape normal text chunks while restoring MATHTOKENxxxx to LaTeX math."""
    out: list[str] = []
    pos = 0
    for m in MATH_TOKEN_RE.finditer(text):
        if m.start() > pos:
            out.append(escape_latex_text(text[pos : m.start()], allow_path_breaks=in_table))
        idx = int(m.group(1))
        kind, expr = math_tokens[idx]
        if kind == "display":
            out.append("\n\\[\n" + expr + "\n\\]\n")
        else:
            out.append("$" + expr + "$")
        pos = m.end()
    if pos < len(text):
        out.append(escape_latex_text(text[pos:], allow_path_breaks=in_table))
    return "".join(out)


def render_algorithm_latex(code_text: str) -> str:
    """Render Algoritmo 1 fenced block inside a clean breakable tcolorbox."""
    lines = code_text.rstrip("\n").splitlines()
    title = "Algoritmo 1: GWO\\_LN (GWOLN)"
    if lines and lines[0].startswith("Algoritmo 1:"):
        title = escape_latex_text(lines[0].strip())
        lines = lines[1:]
    body_lines: list[str] = []
    for ln in lines:
        buf: list[str] = []
        for ch in ln:
            if ch == "\\":
                buf.append(r"\textbackslash{}")
            elif ch == "{":
                buf.append(r"\{")
            elif ch == "}":
                buf.append(r"\}")
            elif ch == "\U0001d7cf":
                buf.append(r"\(\mathbf{1}\)")
            elif ch == "⊙":
                buf.append(r"\(\odot\)")
            else:
                buf.append(ch)
        body_lines.append("".join(buf))
    joined = "\n".join(body_lines)
    return (
        "\n\\begin{tcolorbox}[breakable, colback=gray!4, colframe=black!70, "
        "boxrule=0.6pt, arc=2pt, left=6pt, right=6pt, top=5pt, bottom=5pt, "
        f"title={{\\small\\bfseries {title}}}]\n"
        "\\begin{alltt}\\footnotesize\n"
        f"{joined}\n"
        "\\end{alltt}\n"
        "\\end{tcolorbox}\n"
    )


def render_table_latex(
    table_idx: int,
    header_cells: list[str],
    body_rows: list[list[str]],
    caption_latex: str | None,
) -> str:
    """Render a Markdown table cleanly to LaTeX with zero right-margin overflow."""
    spec = TABLE_LATEX_SPECS[table_idx]
    is_land = spec["landscape"]
    is_long = spec["longtable"]
    font_cmd = spec["font"]
    tabcolsep = spec["tabcolsep"]
    aligns = spec["aligns"]

    lines: list[str] = ["\n"]
    if is_land:
        lines.append(r"\begin{landscape}")
    elif not is_long:
        lines.append(r"\begin{table}[htbp]")
    else:
        lines.append(r"\Needspace{8\baselineskip}")

    lines.append(r"\begingroup")
    lines.append(font_cmd)
    lines.append(f"\\setlength{{\\tabcolsep}}{{{tabcolsep}pt}}")
    lines.append(r"\renewcommand{\arraystretch}{1.18}")

    if is_long:
        widths_cm = spec["widths_cm"]
        col_defs = []
        for al, w in zip(aligns, widths_cm):
            if al == "C":
                col_defs.append(f">{{\\centering\\arraybackslash}}p{{{w}cm}}")
            elif al == "R":
                col_defs.append(f">{{\\raggedleft\\arraybackslash}}p{{{w}cm}}")
            else:
                col_defs.append(f">{{\\raggedright\\arraybackslash}}p{{{w}cm}}")
        col_spec = "@{} " + " ".join(col_defs) + " @{}"

        if caption_latex:
            lines.append(r"\noindent\parbox{\linewidth}{\small " + caption_latex + r"}\par\smallskip")
        lines.append(r"\begin{longtable}{" + col_spec + "}")
        lines.append(r"\toprule")
        lines.append(" & ".join(r"\textbf{" + h + "}" for h in header_cells) + r" \\")
        lines.append(r"\midrule")
        lines.append(r"\endfirsthead")
        lines.append(r"\multicolumn{" + str(len(header_cells)) + r"}{@{}l@{}}{\scriptsize\itshape (Continuación)}\\[2pt]")
        lines.append(r"\toprule")
        lines.append(" & ".join(r"\textbf{" + h + "}" for h in header_cells) + r" \\")
        lines.append(r"\midrule")
        lines.append(r"\endhead")
        lines.append(r"\midrule")
        lines.append(r"\multicolumn{" + str(len(header_cells)) + r"}{@{}r@{}}{\scriptsize\itshape (Continúa en la página siguiente)}\\")
        lines.append(r"\endfoot")
        lines.append(r"\bottomrule")
        lines.append(r"\endlastfoot")
        for r_idx, row in enumerate(body_rows):
            if table_idx == 8 and r_idx > 0 and r_idx % 7 == 0:
                lines.append(r"\midrule")
            lines.append(" & ".join(row) + r" \\")
        lines.append(r"\end{longtable}")
    else:
        weights = spec["weights"]
        col_defs = []
        for c_i, (al, w) in enumerate(zip(aligns, weights)):
            prefix = r"\bfseries " if (spec.get("bold_col0") and c_i == 0) else ""
            if al == "C":
                col_defs.append(f">{{\\centering\\arraybackslash\\hsize={w:.3f}\\hsize}}X")
            elif al == "R":
                col_defs.append(f">{{\\raggedleft\\arraybackslash\\hsize={w:.3f}\\hsize}}X")
            else:
                col_defs.append(f">{{\\raggedright\\arraybackslash{prefix}\\hsize={w:.3f}\\hsize}}X")
        col_spec = "@{} " + " ".join(col_defs) + " @{}"
        target_w = r"\linewidth"

        lines.append(r"\begin{center}")
        if caption_latex:
            lines.append(r"\parbox{" + target_w + r"}{\raggedright\small " + caption_latex + r"}\par\smallskip")
        lines.append(r"\begin{tabularx}{" + target_w + "}{" + col_spec + "}")
        lines.append(r"\toprule")
        lines.append(" & ".join(r"\textbf{" + h + "}" for h in header_cells) + r" \\")
        lines.append(r"\midrule")
        for r_idx, row in enumerate(body_rows):
            if r_idx > 0 and table_idx in (2, 4):
                lines.append(r"\midrule")
            lines.append(" & ".join(row) + r" \\")
        lines.append(r"\bottomrule")
        lines.append(r"\end{tabularx}")
        lines.append(r"\end{center}")

    lines.append(r"\endgroup")
    if is_land:
        lines.append(r"\end{landscape}")
    elif not is_long:
        lines.append(r"\end{table}")
    lines.append("\n")
    return "\n".join(lines)


def parse_table_block(
    tokens: list[Any],
    start_idx: int,
    math_tokens: list[tuple[str, str]],
) -> tuple[list[str], list[list[str]], int]:
    """Parse MarkdownIt table_open..table_close into headers and rows (LaTeX-rendered)."""
    headers: list[str] = []
    rows: list[list[str]] = []
    i = start_idx + 1
    in_head = False
    current_row: list[str] = []
    while i < len(tokens) and tokens[i].type != "table_close":
        t = tokens[i].type
        if t == "thead_open":
            in_head = True
        elif t == "thead_close":
            in_head = False
        elif t == "tr_open":
            current_row = []
        elif t == "tr_close":
            if in_head:
                headers = current_row
            else:
                rows.append(current_row)
        elif t in ("th_open", "td_open"):
            inline_tok = tokens[i + 1]
            cell_tex = render_inline_latex(inline_tok.children, math_tokens, in_table=True)
            current_row.append(cell_tex)
            i += 2  # skip inline and close
        i += 1
    return headers, rows, i


def extract_plain_inline(children: list[Any] | None) -> str:
    if not children:
        return ""
    return "".join(c.content for c in children if c.content)


def restore_plain_math(text: str, math_tokens: list[tuple[str, str]]) -> str:
    """Replace MATHTOKENxxxx with readable plain Unicode for PDF bookmarks."""
    def _rep(m: re.Match[str]) -> str:
        _, expr = math_tokens[int(m.group(1))]
        return "".join(seg[0] for seg in latex_math_to_segments(expr))
    return MATH_TOKEN_RE.sub(_rep, text)


def build_latex_document(
    md_tokens: list[Any],
    math_tokens: list[tuple[str, str]],
    build_fig_dir: Path,
) -> str:
    """Walk MarkdownIt token stream and assemble complete XeLaTeX document."""
    body: list[str] = []
    title_tex = "Análisis Cinemático de GWO\\_LN frente a GWO Canónico"
    table_counter = 0
    in_references = False
    in_authors_block = False
    blockquote_depth = 0
    list_stack: list[str] = []

    i = 0
    n = len(md_tokens)
    while i < n:
        tok = md_tokens[i]
        t = tok.type

        # 1. Headings
        if t == "heading_open":
            level = tok.tag
            inline_tok = md_tokens[i + 1]
            text_tex = render_inline_latex(inline_tok.children, math_tokens)
            plain_txt = extract_plain_inline(inline_tok.children)
            if level == "h1":
                title_tex = text_tex
                body.append(
                    "\\begin{center}\n"
                    f"{{\\Large\\bfseries {text_tex}\\par}}\n"
                    "\\vspace{6pt}\n"
                    "\\rule{\\textwidth}{0.8pt}\n"
                    "\\end{center}\n"
                )
            elif level == "h2":
                in_references = plain_txt.strip().lower().startswith("referencias")
                bookmark = escape_latex_text(restore_plain_math(plain_txt, math_tokens))
                body.append(
                    "\n\\Needspace{5\\baselineskip}\n"
                    f"\\section*{{{text_tex}}}\n"
                    f"\\addcontentsline{{toc}}{{section}}{{\\texorpdfstring{{{text_tex}}}{{{bookmark}}}}}\n"
                )
            elif level == "h3":
                bookmark = escape_latex_text(restore_plain_math(plain_txt, math_tokens))
                body.append(
                    "\n\\Needspace{4\\baselineskip}\n"
                    f"\\subsection*{{{text_tex}}}\n"
                    f"\\addcontentsline{{toc}}{{subsection}}{{\\texorpdfstring{{{text_tex}}}{{{bookmark}}}}}\n"
                )
            else:
                body.append(
                    "\n\\Needspace{3\\baselineskip}\n"
                    f"\\subsubsection*{{{text_tex}}}\n"
                )
            i += 3  # skip inline & heading_close
            continue

        # 2. Horizontal rules
        if t == "hr":
            body.append("\n\\vspace{4pt}\\noindent\\rule{\\textwidth}{0.4pt}\\vspace{4pt}\n")
            i += 1
            continue

        # 3. Fenced code block (Algoritmo 1)
        if t == "fence":
            body.append(render_algorithm_latex(tok.content))
            i += 1
            continue

        # 4. Blockquotes -> styled breakable tcolorbox
        if t == "blockquote_open":
            blockquote_depth += 1
            # Peek first inline inside blockquote to classify style
            box_title = ""
            col_frame = "NavyBlue"
            col_back = "blue!2!white"
            # Scan forward slightly for first inline
            for j in range(i + 1, min(i + 6, n)):
                if md_tokens[j].type == "inline":
                    first_plain = extract_plain_inline(md_tokens[j].children)
                    if "VULNERABILIDAD" in first_plain:
                        col_frame = "Crimson!85!black"
                        col_back = "red!2!white"
                    elif "FORENSE" in first_plain:
                        col_frame = "Teal!80!black"
                        col_back = "teal!2!white"
                    else:
                        col_frame = "NavyBlue"
                        col_back = "blue!2!white"
                    # If the whole first paragraph is bold title, extract it as tcolorbox title!
                    if (
                        md_tokens[j - 1].type == "paragraph_open"
                        and md_tokens[j + 1].type == "paragraph_close"
                    ):
                        box_title = render_inline_latex(md_tokens[j].children, math_tokens)
                        # Skip that title paragraph inside box body
                        i = j + 1
                    break
            title_opt = f", title={{\\small {box_title}}}" if box_title else ""
            body.append(
                f"\n\\begin{{tcolorbox}}[breakable, colback={col_back}, colframe={col_frame}, "
                f"boxrule=0.8pt, leftrule=2.5pt, arc=2pt, left=7pt, right=7pt, top=5pt, bottom=5pt{title_opt}]\n"
                "\\small\n"
            )
            i += 1
            continue

        if t == "blockquote_close":
            blockquote_depth -= 1
            body.append("\\end{tcolorbox}\n")
            i += 1
            continue

        # 5. Lists
        if t == "bullet_list_open":
            if in_references:
                list_stack.append("refs")
                body.append("\n\\begingroup\\small\n")
            elif in_authors_block:
                list_stack.append("authors")
                body.append("\\begin{itemize}[leftmargin=1.2em, itemsep=1pt, topsep=2pt, parsep=0pt]\n")
                in_authors_block = False
            else:
                list_stack.append("itemize")
                body.append("\\begin{itemize}[leftmargin=1.6em, itemsep=2pt, topsep=3pt]\n")
            i += 1
            continue

        if t == "bullet_list_close":
            kind = list_stack.pop() if list_stack else "itemize"
            if kind == "refs":
                body.append("\\endgroup\n")
            else:
                body.append("\\end{itemize}\n")
            i += 1
            continue

        if t == "ordered_list_open":
            list_stack.append("enumerate")
            start_attr = tok.attrGet("start")
            extra = f", start={start_attr}" if start_attr else ""
            body.append(f"\\begin{{enumerate}}[leftmargin=1.8em, itemsep=2pt, topsep=3pt{extra}]\n")
            i += 1
            continue

        if t == "ordered_list_close":
            if list_stack:
                list_stack.pop()
            body.append("\\end{enumerate}\n")
            i += 1
            continue

        if t == "list_item_open":
            top = list_stack[-1] if list_stack else "itemize"
            if top == "refs":
                body.append("\\noindent\\hangindent=0.6cm\\hangafter=1 ")
            else:
                body.append("\\item ")
            i += 1
            continue

        if t == "list_item_close":
            top = list_stack[-1] if list_stack else "itemize"
            if top == "refs":
                body.append("\\par\\smallskip\n")
            else:
                body.append("\n")
            i += 1
            continue

        # 6. Tables (with optional preceding caption paragraph)
        if t == "table_open":
            hdrs, rows, end_i = parse_table_block(md_tokens, i, math_tokens)
            body.append(render_table_latex(table_counter, hdrs, rows, caption_latex=None))
            table_counter += 1
            i = end_i + 1
            continue

        # 7. Paragraphs (check for image + caption, table caption + table, standalone display math, Authors label)
        if t == "paragraph_open":
            inline_tok = md_tokens[i + 1]
            children = inline_tok.children or []

            # Image paragraph: ![alt](../figures/figXX.svg)
            if len(children) == 1 and children[0].type == "image":
                src = children[0].attrGet("src") or ""
                fig_stem = Path(src).stem
                pdf_fig = build_fig_dir / f"{fig_stem}.pdf"
                caption_tex = ""
                # Check if next block is italic *Figura ...*
                next_i = i + 3
                if (
                    next_i + 2 < n
                    and md_tokens[next_i].type == "paragraph_open"
                    and extract_plain_inline(md_tokens[next_i + 1].children).lstrip("*").startswith("Figura ")
                ):
                    caption_tex = render_inline_latex(md_tokens[next_i + 1].children, math_tokens)
                    i = next_i + 3
                else:
                    i += 3
                body.append(
                    "\n\\begin{figure}[htbp]\n"
                    "\\centering\n"
                    f"\\includegraphics[width=\\textwidth,height=0.76\\textheight,keepaspectratio]{{{pdf_fig.as_posix()}}}\n"
                    "\\\\[4pt]\n"
                    f"\\parbox{{0.96\\textwidth}}{{\\small\\raggedright {caption_tex}}}\n"
                    "\\end{figure}\n"
                )
                continue

            # Table caption paragraph immediately preceding a table
            plain = extract_plain_inline(children).strip()
            if plain.startswith("Tabla ") and i + 3 < n and md_tokens[i + 3].type == "table_open":
                caption_tex = render_inline_latex(children, math_tokens)
                hdrs, rows, end_i = parse_table_block(md_tokens, i + 3, math_tokens)
                body.append(render_table_latex(table_counter, hdrs, rows, caption_latex=caption_tex))
                table_counter += 1
                i = end_i + 1
                continue

            # Authors label
            if plain == "Autores:":
                in_authors_block = True
                body.append("\\par\\smallskip\\noindent\\textbf{Autores:}\\par\n")
                i += 3
                continue

            # Standalone display math paragraph
            if len(children) == 1 and children[0].type == "text":
                m = MATH_TOKEN_RE.fullmatch(children[0].content.strip())
                if m and math_tokens[int(m.group(1))][0] == "display":
                    expr = math_tokens[int(m.group(1))][1]
                    body.append("\n\\[\n" + expr + "\n\\]\n")
                    i += 3
                    continue

            p_tex = render_inline_latex(children, math_tokens)
            # In list items, avoid extra \par if first paragraph inside item
            if list_stack and list_stack[-1] == "refs":
                body.append(p_tex)
            elif list_stack:
                body.append(p_tex + "\n")
            else:
                body.append(p_tex + "\n\\par\n")
            i += 3
            continue

        i += 1

    preamble = r"""\documentclass[11pt,letterpaper]{article}
\tracinglostchars=2
\usepackage{fontspec}
\usepackage[spanish,es-tabla,es-nodecimaldot]{babel}
\usepackage{amsmath,amssymb,mathtools}
\usepackage{booktabs,longtable,tabularx,array,pdflscape}
\usepackage{graphicx}
\usepackage{xcolor}
\definecolor{NavyBlue}{RGB}{20,55,105}
\definecolor{Crimson}{RGB}{160,25,35}
\definecolor{Teal}{RGB}{15,105,110}
\usepackage[most]{tcolorbox}
\usepackage{alltt}
\usepackage{enumitem}
\usepackage{needspace}
\usepackage{fancyhdr}
\usepackage[top=2.0cm,bottom=2.0cm,left=1.8cm,right=1.8cm]{geometry}
\usepackage[colorlinks=true,linkcolor=NavyBlue,citecolor=NavyBlue,urlcolor=NavyBlue]{hyperref}

\setmainfont{Latin Modern Roman}
\setsansfont{Latin Modern Sans}
\setmonofont{Latin Modern Mono}[Scale=0.86]

\setlength{\parskip}{4pt}
\setlength{\parindent}{0pt}
\setlength{\emergencystretch}{2em}

\pagestyle{fancy}
\fancyhf{}
\fancyhead[L]{\footnotesize\itshape Dinámica de Búsqueda y Escalabilidad Dimensional de \texttt{GWOLN} frente a \texttt{GWO}}
\fancyhead[R]{\footnotesize\thepage}
\renewcommand{\headrulewidth}{0.4pt}
\fancypagestyle{plain}{\fancyhf{}\fancyfoot[C]{\footnotesize\thepage}\renewcommand{\headrulewidth}{0pt}}

\begin{document}
"""
    return preamble + "".join(body) + "\n\\end{document}\n"


# ---------------------------------------------------------------------------
# DOCX Renderer (LaTeX math -> Unicode rich Word runs + python-docx)
# ---------------------------------------------------------------------------

LATEX_SYMBOLS = {
    r"\alpha": "α",
    r"\beta": "β",
    r"\gamma": "γ",
    r"\delta": "δ",
    r"\varepsilon": "ε",
    r"\tau": "τ",
    r"\sigma": "σ",
    r"\mu": "μ",
    r"\omega": "ω",
    r"\chi": "χ",
    r"\Delta": "Δ",
    r"\Phi": "Φ",
    r"\infty": "∞",
    r"\odot": "⊙",
    r"\cdot": "·",
    r"\times": "×",
    r"\pm": "±",
    r"\le": "≤",
    r"\ge": "≥",
    r"\neq": "≠",
    r"\approx": "≈",
    r"\equiv": "≡",
    r"\sim": "~",
    r"\in": "∈",
    r"\notin": "∉",
    r"\subset": "⊂",
    r"\subseteq": "⊆",
    r"\supseteq": "⊇",
    r"\to": "→",
    r"\rightarrow": "→",
    r"\Rightarrow": "⇒",
    r"\implies": "⇒",
    r"\iff": "⇔",
    r"\forall": "∀",
    r"\exists": "∃",
    r"\sum": "∑",
    r"\prod": "∏",
    r"\sqrt": "√",
    r"\dots": "…",
    r"\lvert": "|",
    r"\rvert": "|",
    r"\vert": "|",
    r"\|": "‖",
    r"\{": "{",
    r"\}": "}",
    r"\%": "%",
    r"\quad": "  ",
    r"\qquad": "    ",
    r"\,": " ",
    r"\;": " ",
    r"\!": "",
    r"\left": "",
    r"\right": "",
    r"\big": "",
    r"\Big": "",
}

MATHBB_MAP = {"R": "ℝ", "E": "𝔼", "I": "𝕀", "N": "ℕ", "Z": "ℤ"}


def _extract_braced(s: str, pos: int) -> tuple[str, int]:
    """Extract {...} starting at pos, or a single \\macro / single char."""
    if pos >= len(s):
        return "", pos
    if s[pos] == "\\":
        j = pos + 1
        while j < len(s) and s[j].isalpha():
            j += 1
        if j == pos + 1 and j < len(s):
            j += 1
        return s[pos:j], j
    if s[pos] != "{":
        return s[pos], pos + 1
    depth = 0
    i = pos
    while i < len(s):
        if s[i] == "{":
            depth += 1
        elif s[i] == "}":
            depth -= 1
            if depth == 0:
                return s[pos + 1 : i], i + 1
        i += 1
    return s[pos + 1 :], len(s)


def latex_math_to_segments(expr: str) -> list[tuple[str, bool, bool, str | None]]:
    """Convert LaTeX math into list of (text, bold, italic, script: 'sub'|'sup'|None)."""
    segs: list[tuple[str, bool, bool, str | None]] = []

    def emit(txt: str, bold: bool = False, italic: bool = False, script: str | None = None) -> None:
        if not txt:
            return
        # Ensure 𝟏 is plain bold 1 and ⟺ is ⇔
        txt = txt.replace("\U0001d7cf", "1").replace("⟺", "⇔")
        segs.append((txt, bold, italic, script))

    def parse_expr(s: str, bold: bool = False, italic: bool = True, script: str | None = None) -> None:
        i = 0
        n = len(s)
        while i < n:
            ch = s[i]
            if ch in (" ", "\t", "\n"):
                if not segs or not segs[-1][0].endswith(" "):
                    emit(" ", False, False, script)
                i += 1
                continue

            if ch == "\\":
                # Two-char escaped punctuation
                if i + 1 < n and not s[i + 1].isalpha():
                    cmd = s[i : i + 2]
                    i += 2
                    rep = LATEX_SYMBOLS.get(cmd, cmd[1:])
                    emit(rep, bold, False, script)
                    continue
                j = i + 1
                while j < n and s[j].isalpha():
                    j += 1
                cmd = s[i:j]
                i = j
                while i < n and s[i] == " ":
                    # Peek if brace follows
                    if i + 1 < n and s[i + 1] == "{":
                        i += 1
                        break
                    break

                if cmd == r"\frac":
                    num, i = _extract_braced(s, i)
                    while i < n and s[i] == " ":
                        i += 1
                    den, i = _extract_braced(s, i)
                    # Add parens if composite
                    emit("(", False, False, script)
                    parse_expr(num, bold, italic, script)
                    emit(")/(", False, False, script)
                    parse_expr(den, bold, italic, script)
                    emit(")", False, False, script)
                elif cmd == r"\sqrt":
                    arg, i = _extract_braced(s, i)
                    emit("√(", False, False, script)
                    parse_expr(arg, bold, italic, script)
                    emit(")", False, False, script)
                elif cmd in (r"\text", r"\mathrm", r"\operatorname"):
                    arg, i = _extract_braced(s, i)
                    emit(arg, bold, False, script)
                elif cmd == r"\mathbf":
                    arg, i = _extract_braced(s, i)
                    parse_expr(arg, True, False, script)
                elif cmd == r"\mathbb":
                    arg, i = _extract_braced(s, i)
                    emit("".join(MATHBB_MAP.get(c, c) for c in arg), False, False, script)
                elif cmd == r"\mathcal":
                    arg, i = _extract_braced(s, i)
                    emit(arg, False, True, script)
                elif cmd == r"\bar":
                    arg, i = _extract_braced(s, i)
                    parse_expr(arg, bold, italic, script)
                    emit("\u0304", bold, italic, script)
                elif cmd == r"\tilde":
                    arg, i = _extract_braced(s, i)
                    parse_expr(arg, bold, italic, script)
                    emit("\u0303", bold, italic, script)
                elif cmd == r"\xrightarrow":
                    arg, i = _extract_braced(s, i)
                    emit("→[", False, False, script)
                    parse_expr(arg, bold, italic, script)
                    emit("]", False, False, script)
                elif cmd in (r"\ln", r"\log", r"\exp", r"\max", r"\min", r"\arg"):
                    emit(cmd[1:], False, False, script)
                elif cmd in LATEX_SYMBOLS:
                    emit(LATEX_SYMBOLS[cmd], bold, False, script)
                else:
                    emit(cmd[1:], bold, False, script)
                continue

            if ch == "_":
                arg, i = _extract_braced(s, i + 1)
                parse_expr(arg, bold, italic, "sub")
                continue

            if ch == "^":
                arg, i = _extract_braced(s, i + 1)
                parse_expr(arg, bold, italic, "sup")
                continue

            if ch in ("{", "}"):
                i += 1
                continue

            if ch.isdigit() or ch in "=+-*/(),.[]:;<>|!":
                emit(ch, bold, False, script)
            else:
                emit(ch, bold, italic, script)
            i += 1

    parse_expr(expr)
    return segs


def add_run(
    para: Any,
    text: str,
    *,
    bold: bool = False,
    italic: bool = False,
    mono: bool = False,
    font_size: float | None = None,
    color: RGBColor | None = None,
    script: str | None = None,
) -> Any:
    """Append a formatted run to a python-docx paragraph."""
    text = text.replace("\U0001d7cf", "1").replace("⟺", "⇔")
    run = para.add_run(text)
    run.bold = bold
    run.italic = italic
    run.font.name = "DejaVu Sans Mono" if mono else "DejaVu Serif"
    if font_size is not None:
        run.font.size = Pt(font_size)
    if color is not None:
        run.font.color.rgb = color
    if script == "sub":
        run.font.subscript = True
    elif script == "sup":
        run.font.superscript = True
    return run


def add_inline_docx(
    para: Any,
    children: list[Any] | None,
    math_tokens: list[tuple[str, str]],
    *,
    base_size: float | None = None,
    base_bold: bool = False,
    base_italic: bool = False,
    in_table: bool = False,
) -> None:
    """Render MarkdownIt inline tokens into a python-docx paragraph."""
    if not children:
        return
    bold = base_bold
    italic = base_italic

    def emit_text_with_math(txt: str) -> None:
        pos = 0
        for m in MATH_TOKEN_RE.finditer(txt):
            if m.start() > pos:
                add_run(para, txt[pos : m.start()], bold=bold, italic=italic, font_size=base_size)
            idx = int(m.group(1))
            kind, expr = math_tokens[idx]
            if kind == "display":
                add_run(para, "  ", font_size=base_size)
            for seg_txt, s_bold, s_ital, s_script in latex_math_to_segments(expr):
                add_run(
                    para,
                    seg_txt,
                    bold=s_bold or bold,
                    italic=s_ital,
                    font_size=base_size,
                    script=s_script,
                )
            pos = m.end()
        if pos < len(txt):
            add_run(para, txt[pos:], bold=bold, italic=italic, font_size=base_size)

    for tok in children:
        t = tok.type
        if t == "text":
            emit_text_with_math(tok.content)
        elif t == "code_inline":
            add_run(
                para,
                tok.content,
                bold=bold,
                mono=True,
                font_size=(base_size - 0.5) if base_size else 9.0,
            )
        elif t == "softbreak":
            add_run(para, " ", bold=bold, italic=italic, font_size=base_size)
        elif t == "hardbreak":
            para.add_run().add_break()
        elif t == "html_inline":
            if tok.content.strip().lower() in ("<br>", "<br/>", "<br />"):
                para.add_run().add_break()
            else:
                add_run(para, tok.content, bold=bold, italic=italic, font_size=base_size)
        elif t == "strong_open":
            bold = True
        elif t == "strong_close":
            bold = base_bold
        elif t == "em_open":
            italic = True
        elif t == "em_close":
            italic = base_italic
        elif t in ("link_open", "link_close"):
            continue
        elif tok.content:
            emit_text_with_math(tok.content)


def set_cell_shading(cell: Any, fill_hex: str) -> None:
    shading = parse_xml(f'<w:shd {nsdecls("w")} w:fill="{fill_hex}"/>')
    cell._tc.get_or_add_tcPr().append(shading)


def set_cell_margins(cell: Any, top: int = 50, bottom: int = 50, left: int = 70, right: int = 70) -> None:
    tcPr = cell._tc.get_or_add_tcPr()
    tcMar = OxmlElement("w:tcMar")
    for side, val in (("top", top), ("bottom", bottom), ("left", left), ("right", right)):
        node = OxmlElement(f"w:{side}")
        node.set(qn("w:w"), str(val))
        node.set(qn("w:type"), "dxa")
        tcMar.append(node)
    tcPr.append(tcMar)


def set_table_borders(table: Any, border_color: str = "B8C2CC") -> None:
    tblPr = table._tbl.tblPr
    borders = parse_xml(
        f'<w:tblBorders {nsdecls("w")}>'
        f'<w:top w:val="single" w:sz="8" w:space="0" w:color="2C3E50"/>'
        f'<w:bottom w:val="single" w:sz="8" w:space="0" w:color="2C3E50"/>'
        f'<w:insideH w:val="single" w:sz="4" w:space="0" w:color="{border_color}"/>'
        f'<w:left w:val="none"/><w:right w:val="none"/><w:insideV w:val="none"/>'
        f"</w:tblBorders>"
    )
    tblPr.append(borders)


def set_repeat_table_header(row: Any) -> None:
    trPr = row._tr.get_or_add_trPr()
    trPr.append(OxmlElement("w:tblHeader"))


def prevent_row_split(row: Any) -> None:
    trPr = row._tr.get_or_add_trPr()
    trPr.append(OxmlElement("w:cantSplit"))


def configure_section_margins(section: Any, landscape: bool = False) -> None:
    if landscape:
        section.orientation = WD_ORIENT.LANDSCAPE
        section.page_width = Inches(11.0)
        section.page_height = Inches(8.5)
    else:
        section.orientation = WD_ORIENT.PORTRAIT
        section.page_width = Inches(8.5)
        section.page_height = Inches(11.0)
    section.top_margin = Inches(0.70)
    section.bottom_margin = Inches(0.70)
    section.left_margin = Inches(0.65)
    section.right_margin = Inches(0.65)


def parse_table_raw_tokens(tokens: list[Any], start_idx: int) -> tuple[list[Any], list[list[Any]], int]:
    headers: list[Any] = []
    rows: list[list[Any]] = []
    i = start_idx + 1
    in_head = False
    current_row: list[Any] = []
    while i < len(tokens) and tokens[i].type != "table_close":
        t = tokens[i].type
        if t == "thead_open":
            in_head = True
        elif t == "thead_close":
            in_head = False
        elif t == "tr_open":
            current_row = []
        elif t == "tr_close":
            if in_head:
                headers = current_row
            else:
                rows.append(current_row)
        elif t in ("th_open", "td_open"):
            current_row.append(tokens[i + 1].children or [])
            i += 2
        i += 1
    return headers, rows, i


def build_docx_document(
    md_tokens: list[Any],
    math_tokens: list[tuple[str, str]],
    build_fig_dir: Path,
    out_docx: Path,
) -> None:
    """Build publication DOCX with styled tables, callouts, math runs, and 300-DPI PNGs."""
    if docx is None:
        raise RuntimeError("python-docx is required for DOCX export.")

    doc = docx.Document()
    configure_section_margins(doc.sections[0], landscape=False)

    normal_style = doc.styles["Normal"]
    normal_style.font.name = "DejaVu Serif"
    normal_style.font.size = Pt(10.0)

    # Header & Footer on first section
    hdr = doc.sections[0].header.paragraphs[0]
    add_run(hdr, "Dinámica de Búsqueda y Escalabilidad Dimensional de GWOLN frente a GWO", italic=True, font_size=8.0, color=RGBColor(90, 90, 90))

    in_references = False
    in_authors = False
    table_counter = 0
    list_stack: list[tuple[str, int]] = []  # ("ul"|"ol", counter)

    def render_docx_table(
        t_idx: int,
        hdrs: list[Any],
        rows: list[list[Any]],
        caption_children: list[Any] | None,
    ) -> None:
        spec = TABLE_LATEX_SPECS[t_idx]
        is_land = spec["landscape"]
        if is_land:
            sec = doc.add_section(WD_SECTION.NEW_PAGE)
            configure_section_margins(sec, landscape=True)
            avail_in = 11.0 - 1.30
        else:
            avail_in = 8.5 - 1.30

        if caption_children:
            cap_p = doc.add_paragraph()
            cap_p.paragraph_format.space_before = Pt(8)
            cap_p.paragraph_format.space_after = Pt(3)
            cap_p.paragraph_format.keep_with_next = True
            add_inline_docx(cap_p, caption_children, math_tokens, base_size=9.0)

        ncols = len(hdrs)
        tbl = doc.add_table(rows=1 + len(rows), cols=ncols)
        tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
        tbl.autofit = False
        tblPr = tbl._tbl.tblPr
        tblPr.append(parse_xml(f'<w:tblW {nsdecls("w")} w:w="{int(avail_in * 1440)}" w:type="dxa"/>'))
        tblPr.append(parse_xml(f'<w:tblLayout {nsdecls("w")} w:type="fixed"/>'))
        set_table_borders(tbl)

        weights = spec.get("docx_weights") or spec.get("weights") or spec.get("widths_cm")
        w_sum = sum(weights)
        col_widths = [Inches(avail_in * (w / w_sum)) for w in weights]
        for g_i, grid_col in enumerate(tbl._tbl.tblGrid.gridCol_lst):
            grid_col.w = int(col_widths[g_i].twips)
        aligns = spec["aligns"]
        f_size = 7.0 if ncols >= 10 else (7.5 if ncols >= 7 else 8.5)

        # Header row
        hdr_row = tbl.rows[0]
        set_repeat_table_header(hdr_row)
        prevent_row_split(hdr_row)
        for c_i, ch_list in enumerate(hdrs):
            cell = hdr_row.cells[c_i]
            cell.width = col_widths[c_i]
            cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
            set_cell_shading(cell, "1E3A5F")
            set_cell_margins(cell, top=55, bottom=55, left=45, right=45)
            p = cell.paragraphs[0]
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(0)
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER if aligns[c_i] == "C" else WD_ALIGN_PARAGRAPH.LEFT
            # Render white bold header
            add_inline_docx(p, ch_list, math_tokens, base_size=f_size, base_bold=True, in_table=True)
            for r in p.runs:
                r.font.color.rgb = RGBColor(255, 255, 255)

        for r_i, r_cells in enumerate(rows):
            row = tbl.rows[r_i + 1]
            prevent_row_split(row)
            bg = "F5F7FA" if (r_i % 2 == 1) else "FFFFFF"
            for c_i, ch_list in enumerate(r_cells):
                cell = row.cells[c_i]
                cell.width = col_widths[c_i]
                cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
                if bg != "FFFFFF":
                    set_cell_shading(cell, bg)
                set_cell_margins(cell, top=40, bottom=40, left=45, right=45)
                p = cell.paragraphs[0]
                p.paragraph_format.space_before = Pt(0)
                p.paragraph_format.space_after = Pt(0)
                p.alignment = WD_ALIGN_PARAGRAPH.CENTER if aligns[c_i] == "C" else WD_ALIGN_PARAGRAPH.LEFT
                add_inline_docx(
                    p,
                    ch_list,
                    math_tokens,
                    base_size=f_size,
                    base_bold=bool(spec.get("bold_col0") and c_i == 0),
                    in_table=True,
                )

        sp = doc.add_paragraph()
        sp.paragraph_format.space_before = Pt(0)
        sp.paragraph_format.space_after = Pt(4)

        if is_land:
            sec_back = doc.add_section(WD_SECTION.NEW_PAGE)
            configure_section_margins(sec_back, landscape=False)

    i = 0
    n = len(md_tokens)
    while i < n:
        tok = md_tokens[i]
        t = tok.type

        if t == "heading_open":
            level = tok.tag
            children = md_tokens[i + 1].children or []
            plain = extract_plain_inline(children)
            p = doc.add_paragraph()
            if level == "h1":
                p.alignment = WD_ALIGN_PARAGRAPH.CENTER
                p.paragraph_format.space_before = Pt(4)
                p.paragraph_format.space_after = Pt(8)
                add_inline_docx(p, children, math_tokens, base_size=15.0, base_bold=True)
                for r in p.runs:
                    r.font.color.rgb = RGBColor(20, 55, 105)
            elif level == "h2":
                in_references = plain.strip().lower().startswith("referencias")
                p.paragraph_format.space_before = Pt(12)
                p.paragraph_format.space_after = Pt(4)
                p.paragraph_format.keep_with_next = True
                add_inline_docx(p, children, math_tokens, base_size=12.5, base_bold=True)
                for r in p.runs:
                    r.font.color.rgb = RGBColor(20, 55, 105)
            elif level == "h3":
                p.paragraph_format.space_before = Pt(9)
                p.paragraph_format.space_after = Pt(3)
                p.paragraph_format.keep_with_next = True
                add_inline_docx(p, children, math_tokens, base_size=11.0, base_bold=True)
                for r in p.runs:
                    r.font.color.rgb = RGBColor(35, 70, 115)
            else:
                p.paragraph_format.space_before = Pt(6)
                p.paragraph_format.space_after = Pt(2)
                p.paragraph_format.keep_with_next = True
                add_inline_docx(p, children, math_tokens, base_size=10.2, base_bold=True, base_italic=True)
            i += 3
            continue

        if t == "hr":
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(2)
            p.paragraph_format.space_after = Pt(4)
            pBdr = parse_xml(f'<w:pBdr {nsdecls("w")}><w:bottom w:val="single" w:sz="6" w:space="1" w:color="CCCCCC"/></w:pBdr>')
            p._p.get_or_add_pPr().append(pBdr)
            i += 1
            continue

        if t == "fence":
            tbl = doc.add_table(rows=1, cols=1)
            tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
            cell = tbl.cell(0, 0)
            cell.width = Inches(7.2)
            set_cell_shading(cell, "F5F6F8")
            set_cell_margins(cell, top=80, bottom=80, left=110, right=90)
            tcPr = cell._tc.get_or_add_tcPr()
            tcPr.append(
                parse_xml(
                    f'<w:tcBorders {nsdecls("w")}>'
                    f'<w:top w:val="single" w:sz="6" w:color="4A5568"/>'
                    f'<w:bottom w:val="single" w:sz="6" w:color="4A5568"/>'
                    f'<w:left w:val="single" w:sz="14" w:color="2C3E50"/>'
                    f'<w:right w:val="single" w:sz="6" w:color="4A5568"/>'
                    f'</w:tcBorders>'
                )
            )
            lines = tok.content.rstrip("\n").splitlines()
            p0 = cell.paragraphs[0]
            p0.paragraph_format.space_before = Pt(0)
            p0.paragraph_format.space_after = Pt(2)
            for l_idx, ln in enumerate(lines):
                lp = p0 if l_idx == 0 else cell.add_paragraph()
                lp.paragraph_format.space_before = Pt(0)
                lp.paragraph_format.space_after = Pt(1)
                is_hdr = l_idx == 0 and ln.startswith("Algoritmo 1:")
                # Split around U+1D7CF bold 1 so 1 is rendered bold in DejaVu Sans Mono
                parts = ln.split("\U0001d7cf")
                for p_i, part in enumerate(parts):
                    if part:
                        add_run(lp, part, bold=is_hdr, mono=True, font_size=8.2)
                    if p_i < len(parts) - 1:
                        add_run(lp, "1", bold=True, mono=True, font_size=8.2)
            sp = doc.add_paragraph()
            sp.paragraph_format.space_after = Pt(4)
            i += 1
            continue

        if t == "blockquote_open":
            # Collect until matching blockquote_close
            depth = 1
            j = i + 1
            while j < n and depth > 0:
                if md_tokens[j].type == "blockquote_open":
                    depth += 1
                elif md_tokens[j].type == "blockquote_close":
                    depth -= 1
                j += 1
            bq_tokens = md_tokens[i + 1 : j - 1]
            # Classify callout color
            first_txt = ""
            for bt in bq_tokens:
                if bt.type == "inline":
                    first_txt = extract_plain_inline(bt.children)
                    break
            if "VULNERABILIDAD" in first_txt:
                border_hex, bg_hex = "A01923", "FDF4F4"
            elif "FORENSE" in first_txt:
                border_hex, bg_hex = "0F696E", "F2F8F8"
            else:
                border_hex, bg_hex = "143769", "F4F7FB"

            tbl = doc.add_table(rows=1, cols=1)
            tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
            cell = tbl.cell(0, 0)
            cell.width = Inches(7.2)
            set_cell_shading(cell, bg_hex)
            set_cell_margins(cell, top=80, bottom=80, left=130, right=100)
            cell._tc.get_or_add_tcPr().append(
                parse_xml(
                    f'<w:tcBorders {nsdecls("w")}>'
                    f'<w:left w:val="single" w:sz="24" w:color="{border_hex}"/>'
                    f'<w:top w:val="single" w:sz="4" w:color="D0D7DE"/>'
                    f'<w:bottom w:val="single" w:sz="4" w:color="D0D7DE"/>'
                    f'<w:right w:val="single" w:sz="4" w:color="D0D7DE"/>'
                    f'</w:tcBorders>'
                )
            )
            first_p_used = False
            bq_list_stack: list[tuple[str, int]] = []
            k = 0
            while k < len(bq_tokens):
                bt = bq_tokens[k]
                if bt.type == "bullet_list_open":
                    bq_list_stack.append(("ul", 0))
                elif bt.type == "bullet_list_close":
                    bq_list_stack.pop()
                elif bt.type == "ordered_list_open":
                    st = int(bt.attrGet("start") or 1)
                    bq_list_stack.append(("ol", st))
                elif bt.type == "ordered_list_close":
                    bq_list_stack.pop()
                elif bt.type == "paragraph_open":
                    bch = bq_tokens[k + 1].children or []
                    bp = cell.paragraphs[0] if not first_p_used else cell.add_paragraph()
                    first_p_used = True
                    bp.paragraph_format.space_before = Pt(2)
                    bp.paragraph_format.space_after = Pt(3)
                    if bq_list_stack:
                        kind, cnt = bq_list_stack[-1]
                        indent = 0.18 * len(bq_list_stack)
                        bp.paragraph_format.left_indent = Inches(indent)
                        if kind == "ul":
                            add_run(bp, "• ", bold=True, font_size=9.2)
                        else:
                            add_run(bp, f"{cnt}. ", bold=True, font_size=9.2)
                            bq_list_stack[-1] = (kind, cnt + 1)
                    # Check standalone display math inside callout
                    if len(bch) == 1 and bch[0].type == "text":
                        mm = MATH_TOKEN_RE.fullmatch(bch[0].content.strip())
                        if mm and math_tokens[int(mm.group(1))][0] == "display":
                            bp.alignment = WD_ALIGN_PARAGRAPH.CENTER
                    add_inline_docx(bp, bch, math_tokens, base_size=9.2)
                    k += 3
                    continue
                k += 1

            sp = doc.add_paragraph()
            sp.paragraph_format.space_after = Pt(4)
            i = j
            continue

        if t == "bullet_list_open":
            list_stack.append(("ul", 0))
            i += 1
            continue

        if t == "bullet_list_close":
            if list_stack:
                list_stack.pop()
            in_authors = False
            i += 1
            continue

        if t == "ordered_list_open":
            st = int(tok.attrGet("start") or 1)
            list_stack.append(("ol", st))
            i += 1
            continue

        if t == "ordered_list_close":
            if list_stack:
                list_stack.pop()
            i += 1
            continue

        if t == "table_open":
            hdrs, rows, end_i = parse_table_raw_tokens(md_tokens, i)
            render_docx_table(table_counter, hdrs, rows, caption_children=None)
            table_counter += 1
            i = end_i + 1
            continue

        if t == "paragraph_open":
            children = md_tokens[i + 1].children or []
            plain = extract_plain_inline(children).strip()

            # Image + caption
            if len(children) == 1 and children[0].type == "image":
                src = children[0].attrGet("src") or ""
                png_fig = build_fig_dir / f"{Path(src).stem}.png"
                fig_p = doc.add_paragraph()
                fig_p.alignment = WD_ALIGN_PARAGRAPH.CENTER
                fig_p.paragraph_format.space_before = Pt(6)
                fig_p.paragraph_format.space_after = Pt(2)
                fig_p.paragraph_format.keep_with_next = True
                fig_p.add_run().add_picture(str(png_fig), width=Inches(6.9))

                next_i = i + 3
                if (
                    next_i + 2 < n
                    and md_tokens[next_i].type == "paragraph_open"
                    and extract_plain_inline(md_tokens[next_i + 1].children).lstrip("*").startswith("Figura ")
                ):
                    cap_p = doc.add_paragraph()
                    cap_p.paragraph_format.space_before = Pt(0)
                    cap_p.paragraph_format.space_after = Pt(6)
                    add_inline_docx(cap_p, md_tokens[next_i + 1].children, math_tokens, base_size=9.0)
                    i = next_i + 3
                else:
                    i += 3
                continue

            # Table caption + table
            if plain.startswith("Tabla ") and i + 3 < n and md_tokens[i + 3].type == "table_open":
                hdrs, rows, end_i = parse_table_raw_tokens(md_tokens, i + 3)
                render_docx_table(table_counter, hdrs, rows, caption_children=children)
                table_counter += 1
                i = end_i + 1
                continue

            if plain == "Autores:":
                in_authors = True

            p = doc.add_paragraph()
            if in_references and list_stack:
                p.paragraph_format.left_indent = Inches(0.30)
                p.paragraph_format.first_line_indent = Inches(-0.30)
                p.paragraph_format.space_before = Pt(1)
                p.paragraph_format.space_after = Pt(3)
                add_inline_docx(p, children, math_tokens, base_size=9.0)
            elif list_stack:
                kind, cnt = list_stack[-1]
                p.paragraph_format.left_indent = Inches(0.28 * len(list_stack))
                p.paragraph_format.first_line_indent = Inches(-0.18)
                p.paragraph_format.space_before = Pt(1)
                p.paragraph_format.space_after = Pt(3)
                if kind == "ul":
                    add_run(p, "• " if not in_authors else "– ", bold=True, font_size=9.8)
                else:
                    add_run(p, f"{cnt}. ", bold=True, font_size=9.8)
                    list_stack[-1] = (kind, cnt + 1)
                add_inline_docx(p, children, math_tokens, base_size=9.8)
            else:
                p.paragraph_format.space_before = Pt(2)
                p.paragraph_format.space_after = Pt(5)
                is_disp = False
                if len(children) == 1 and children[0].type == "text":
                    mm = MATH_TOKEN_RE.fullmatch(children[0].content.strip())
                    if mm and math_tokens[int(mm.group(1))][0] == "display":
                        is_disp = True
                if is_disp:
                    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
                    p.paragraph_format.space_before = Pt(4)
                    p.paragraph_format.space_after = Pt(4)
                add_inline_docx(p, children, math_tokens, base_size=10.0)
            i += 3
            continue

        i += 1

    doc.save(str(out_docx))


def compile_pdf(tex_path: Path, build_dir: Path, out_pdf: Path) -> None:
    """Compile .tex via XeLaTeX twice and copy resulting PDF to out_pdf."""
    cmd = [
        "xelatex",
        "-interaction=nonstopmode",
        "-halt-on-error",
        tex_path.name,
    ]
    for run_num in (1, 2):
        proc = subprocess.run(
            cmd,
            cwd=build_dir,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
        )
        if proc.returncode != 0:
            tail = "\n".join(proc.stdout.splitlines()[-40:])
            raise RuntimeError(f"XeLaTeX failed on pass {run_num}:\n{tail}")
    compiled = build_dir / f"{tex_path.stem}.pdf"
    if not compiled.exists():
        raise FileNotFoundError(f"Expected compiled PDF missing: {compiled}")
    shutil.copy2(compiled, out_pdf)


def main() -> None:
    parser = argparse.ArgumentParser(description="Export approved GWOLN Markdown manuscript to PDF and DOCX.")
    parser.add_argument("--md", type=Path, default=DEFAULT_MD, help="Input Markdown manuscript path.")
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR, help="Output directory (default: output/).")
    parser.add_argument("--pdf-only", action="store_true", help="Only export PDF.")
    parser.add_argument("--docx-only", action="store_true", help="Only export DOCX.")
    args = parser.parse_args()

    md_path: Path = args.md.resolve()
    out_dir: Path = args.out_dir.resolve()
    build_dir = out_dir / "build"
    build_fig_dir = build_dir / "figures"
    figures_dir = md_path.parent.parent / "figures"

    out_dir.mkdir(parents=True, exist_ok=True)
    build_dir.mkdir(parents=True, exist_ok=True)

    raw_md = md_path.read_text(encoding="utf-8")
    masked_md, math_tokens = mask_math(raw_md)
    md_parser = MarkdownIt("commonmark").enable("table")
    md_tokens = md_parser.parse(masked_md)

    table_count = sum(1 for tok in md_tokens if tok.type == "table_open")
    if table_count != 5:
        raise RuntimeError(f"Expected 5 tables from markdown_it, parsed {table_count}.")

    print(f"Converting {len(FIGURE_FILES)} SVG figures via Inkscape...")
    convert_figures(figures_dir, build_fig_dir)

    if not args.docx_only:
        tex_path = build_dir / f"{md_path.stem}.tex"
        tex_src = build_latex_document(md_tokens, math_tokens, build_fig_dir)
        tex_path.write_text(tex_src, encoding="utf-8")
        out_pdf = out_dir / f"{md_path.stem}.pdf"
        print("Compiling PDF via XeLaTeX (2 passes)...")
        compile_pdf(tex_path, build_dir, out_pdf)
        print(f"PDF generated: {out_pdf} ({out_pdf.stat().st_size:,} bytes)")

    if not args.pdf_only:
        out_docx = out_dir / f"{md_path.stem}.docx"
        print("Building DOCX via python-docx...")
        build_docx_document(md_tokens, math_tokens, build_fig_dir, out_docx)
        print(f"DOCX generated: {out_docx} ({out_docx.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
