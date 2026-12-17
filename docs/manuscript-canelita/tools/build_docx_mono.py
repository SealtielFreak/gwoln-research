"""Monochrome, minimal variant of build_docx.py (black text and rules, no fills).

Markdown -> DOCX in the visual format of output/gwoln_vs_gwo_es.docx (tools/export_publication.py).

Copies build_docx_document from tools/export_publication.py (DOCX path only, no LaTeX/PDF, no fixed figure
list) and parametrizes the running header and the table layout (auto_spec instead of per-index specs).
Figures are PNG files looked up by stem in --fig-dir.

    .venv/bin/python docs/manuscript-canelita/tools/build_docx.py MANUSCRIPT.md OUT.docx --fig-dir DIR --header TEXT
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tools"))
from export_publication import (  # noqa: E402
    MarkdownIt, add_inline_docx, add_run, configure_section_margins, docx, extract_plain_inline, mask_math,
    MATH_TOKEN_RE, nsdecls, parse_table_raw_tokens, parse_xml, prevent_row_split, set_cell_margins,
    set_cell_shading, set_repeat_table_header, set_table_borders,
)
from docx.enum.section import WD_SECTION  # noqa: E402
from docx.enum.table import WD_ALIGN_VERTICAL, WD_TABLE_ALIGNMENT  # noqa: E402
from docx.enum.text import WD_ALIGN_PARAGRAPH  # noqa: E402
from docx.shared import Inches, Pt, RGBColor  # noqa: E402


import re  # noqa: E402

MATH_FIX = [(r"\\tag\{([^}]*)\}", r"\\quad (\1)"), (r"\\(?:bigl|bigr|Bigl|Bigr|biggl|biggr|textstyle|displaystyle)", ""),
            (r"\\tfrac", r"\\frac"), (r"\\leftarrow", "←"), (r"\\kappa", "κ"), (r"\\bmod", " mod ")]


def fix_math(tokens: list[tuple[str, str]]) -> list[tuple[str, str]]:
    out = []
    for kind, expr in tokens:
        for a, b in MATH_FIX:
            expr = re.sub(a, b, expr)
        out.append((kind, expr))
    return out


def _cell_len(children: list[Any]) -> int:
    return max(3, len(extract_plain_inline(children)))


def auto_spec(hdrs: list[Any], rows: list[list[Any]]) -> dict[str, Any]:
    """Column weights from content length (capped), first column left-aligned, wide tables landscape."""
    n = len(hdrs)
    lens = [min(40, max([_cell_len(hdrs[c])] + [_cell_len(r[c]) for r in rows if c < len(r)])) for c in range(n)]
    return {"landscape": n >= 12, "weights": lens, "aligns": ["L"] + ["C"] * (n - 1), "bold_col0": False}


def build_docx_document(
    md_tokens: list[Any],
    math_tokens: list[tuple[str, str]],
    build_fig_dir: Path,
    out_docx: Path,
    header_text: str,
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
    add_run(hdr, header_text, italic=True, font_size=8.0, color=RGBColor(0, 0, 0))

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
        spec = auto_spec(hdrs, rows)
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
        tblPr.append(parse_xml(
            f'<w:tblBorders {nsdecls("w")}>'
            f'<w:top w:val="single" w:sz="8" w:space="0" w:color="000000"/>'
            f'<w:bottom w:val="single" w:sz="8" w:space="0" w:color="000000"/>'
            f'<w:left w:val="none"/><w:right w:val="none"/><w:insideH w:val="none"/><w:insideV w:val="none"/>'
            f'</w:tblBorders>'))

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
            cell._tc.get_or_add_tcPr().append(parse_xml(
                f'<w:tcBorders {nsdecls("w")}><w:bottom w:val="single" w:sz="4" w:color="000000"/></w:tcBorders>'))
            set_cell_margins(cell, top=55, bottom=55, left=45, right=45)
            p = cell.paragraphs[0]
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(0)
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER if aligns[c_i] == "C" else WD_ALIGN_PARAGRAPH.LEFT
            # Render white bold header
            add_inline_docx(p, ch_list, math_tokens, base_size=f_size, base_bold=True, in_table=True)
            for r in p.runs:
                r.font.color.rgb = RGBColor(0, 0, 0)

        for r_i, r_cells in enumerate(rows):
            row = tbl.rows[r_i + 1]
            prevent_row_split(row)
            bg = "FFFFFF"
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
                p.paragraph_format.space_before = Pt(4)
                p.paragraph_format.space_after = Pt(8)
                add_inline_docx(p, children, math_tokens, base_size=15.0, base_bold=True)
                for r in p.runs:
                    r.font.color.rgb = RGBColor(0, 0, 0)
            elif level == "h2":
                in_references = plain.strip().lower().startswith("referencias")
                p.paragraph_format.space_before = Pt(12)
                p.paragraph_format.space_after = Pt(4)
                p.paragraph_format.keep_with_next = True
                add_inline_docx(p, children, math_tokens, base_size=12.5, base_bold=True)
                for r in p.runs:
                    r.font.color.rgb = RGBColor(0, 0, 0)
            elif level == "h3":
                p.paragraph_format.space_before = Pt(9)
                p.paragraph_format.space_after = Pt(3)
                p.paragraph_format.keep_with_next = True
                add_inline_docx(p, children, math_tokens, base_size=11.0, base_bold=True)
                for r in p.runs:
                    r.font.color.rgb = RGBColor(0, 0, 0)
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
            pBdr = parse_xml(f'<w:pBdr {nsdecls("w")}><w:bottom w:val="single" w:sz="6" w:space="1" w:color="000000"/></w:pBdr>')
            p._p.get_or_add_pPr().append(pBdr)
            i += 1
            continue

        if t == "fence":
            tbl = doc.add_table(rows=1, cols=1)
            tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
            cell = tbl.cell(0, 0)
            cell.width = Inches(7.2)
            set_cell_margins(cell, top=80, bottom=80, left=110, right=90)
            tcPr = cell._tc.get_or_add_tcPr()
            tcPr.append(
                parse_xml(
                    f'<w:tcBorders {nsdecls("w")}>'
                    f'<w:top w:val="single" w:sz="4" w:color="000000"/>'
                    f'<w:bottom w:val="single" w:sz="4" w:color="000000"/>'
                    f'<w:left w:val="nil"/>'
                    f'<w:right w:val="nil"/>'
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


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("md", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--fig-dir", type=Path, required=True)
    ap.add_argument("--header", required=True)
    a = ap.parse_args()
    masked, math_tokens = mask_math(a.md.read_text(encoding="utf-8"))
    math_tokens = fix_math(math_tokens)
    tokens = MarkdownIt("commonmark").enable("table").parse(masked)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    build_docx_document(tokens, math_tokens, a.fig_dir, a.out, a.header)
    print(f"DOCX: {a.out} ({a.out.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
