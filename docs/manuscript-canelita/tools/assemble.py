"""Assemble the canelita manuscript: sections + numbering + references + appendices -> build/manuscrito.md

    .venv/bin/python docs/manuscript-canelita/tools/assemble.py

- Order: 00_titulo_resumen, 01..07 sections, Referencias, A_apendices (Apéndice A, generated).
- {TAB:x} / {FIG:x}: numbered by the first caption that defines them ("**Tabla {TAB:x}" / "*Figura {FIG:x}"), in
  reading order. A label defined twice gets "_2" for its second definition within that file.
- Citations [key] / [key, PENDIENTE] -> IEEE-style [n] in order of first appearance; the reference list is built from
  citations/citation-log.csv. A key whose status is not "verified" is listed with "(PENDIENTE de verificación)".
- Writes build/manuscrito_auditoria.md (with HTML comments: ledger, claim ids) and build/manuscrito.md (comments
  stripped) for the DOCX builder.
"""
import csv
import re
from pathlib import Path

import rename_lcgwo

ROOT = Path(__file__).resolve().parents[3]
PKG = ROOT / "docs/manuscript-canelita"
SEC = PKG / "secciones"
GEN = PKG / "results/generated/tablas"
BUILD = PKG / "build"
BUILD.mkdir(exist_ok=True)

AUTHORS = [
    ("Ing. Diego-Sealtiel Valderrama Garcia", "Propuesta, implementación, pruebas y evaluación"),
    ("Dr. Erik Cuevas", "Supervisión y dirección metodológica"),
    ("Dra. Alma Nayeli Rodriguez Vazquez", "Supervisión y dirección metodológica"),
    ("Ing. Carlos Donaldo Hernandez", "Colaborador activo en conceptualización, análisis y pruebas"),
    ("Ariel Alejandro Cazares Ventura", "Métricas de prueba y benchmarking"),
    ("Mtro. Oscar Alan Gonzales", "Coautor"),
    ("Mtro. Fernando Vegas", "Coautor"),
]

parts = []
for f in sorted(SEC.glob("0*.md")):
    text = f.read_text()
    # duplicate label definitions inside a later file -> suffix _2 (whole file)
    parts.append((f.name, text))

# label definitions
defined: dict[str, str] = {}
fixed = []
for name, text in parts:
    for kind in ("TAB", "FIG"):
        for lab in re.findall(r"\{" + kind + r":([^}]+)\}", text):
            pass
    pat = re.compile(r"(\*\*Tabla \{TAB:([^}]+)\}|\*Figura \{FIG:([^}]+)\})")
    local_defs = [m.group(2) or m.group(3) for m in pat.finditer(text)]
    for lab in local_defs:
        if lab in defined and defined[lab] != name:
            text = text.replace("{TAB:" + lab + "}", "{TAB:" + lab + "_2}").replace("{FIG:" + lab + "}", "{FIG:" + lab + "_2}")
            lab = lab + "_2"
        defined.setdefault(lab, name)
    fixed.append((name, text))
parts = fixed

apc = []
apc_text = "\n".join(apc)

body = "\n\n".join(t for _, t in parts)
body = re.sub(r"^(!\[[^\n]*\)\s*)\n(?=\S)", r"\1\n\n", body, flags=re.M)  # image and caption in separate paragraphs
app = (SEC / "A_apendices.md").read_text()

# numbering in reading order of definitions (body, then appendix C)
order = {"TAB": [], "FIG": []}
for m in re.finditer(r"\*\*Tabla \{TAB:([^}]+)\}|\*Figura \{FIG:([^}]+)\}", body + apc_text):
    if m.group(1) and m.group(1) not in order["TAB"]:
        order["TAB"].append(m.group(1))
    if m.group(2) and m.group(2) not in order["FIG"]:
        order["FIG"].append(m.group(2))


def number(text: str) -> str:
    def rep(m):
        kind, lab = m.group(1), m.group(2)
        lst = order[kind]
        if lab not in lst:
            return f"[{kind}:{lab}?]"
        n = lst.index(lab) + 1
        return f"C{n - len([x for x in lst if not x.startswith('apc_')])}" if lab.startswith("apc_") else str(n)
    return re.sub(r"\{(TAB|FIG):([^}]+)\}", rep, text)


body, apc_text = number(body), number(apc_text)
undefined = sorted(set(re.findall(r"\[(TAB|FIG):([^\]]+)\?\]", body + apc_text)))

# citations
log = {r["key"]: r for r in csv.DictReader(open(PKG / "citations/citation-log.csv"))}
KEY = r"[a-z][A-Za-z0-9]+\d{4}[a-zA-Z0-9]*"
cite_re = re.compile(r"\[(" + KEY + r"(?:, PENDIENTE)?(?:\s*[;,]\s*" + KEY + r"(?:, PENDIENTE)?)*)\]")
cited: list[str] = []


def cite(m):
    nums = []
    for key in re.findall(KEY, m.group(1)):
        if key not in log:
            return f"[{key}?]"
        if key not in cited:
            cited.append(key)
        nums.append(str(cited.index(key) + 1))
    return "[" + ", ".join(nums) + "]"


body = cite_re.sub(cite, body)
unknown = sorted(set(re.findall(r"\[([a-z][A-Za-z0-9]+\d{4}[a-zA-Z0-9]*)\?\]", body)))
refs = ["## Referencias", ""]
for i, k in enumerate(cited, 1):
    r = log[k]
    doi = r["doi_or_url"]
    doi = f"https://doi.org/{doi}" if doi.startswith("10.") else doi
    flag = "" if r["status"] == "verified" else " (PENDIENTE de verificación)"
    refs.append(f"{i}. {r['authors']}. {r['title']}. *{r['venue']}*, {r['year']}. {doi}{flag}")
refs_text = "\n".join(refs) + "\n"

authors = ["**Autores:**", ""] + [f"- **{a}** *({role})*" for a, role in AUTHORS] + [""]
title_split = body.split("\n", 1)
full = title_split[0] + "\n\n" + "\n".join(authors) + "\n" + title_split[1] + "\n\n" + refs_text + "\n" + app + "\n\n" + apc_text
# house template (output/gwoln_vs_gwo_es.docx): horizontal rule before each H2, table caption below the table in italics
full = re.sub(r"\n(## )", r"\n---\n\n\1", full)
full = full.replace("\n---\n\n## Resumen", "\n---\n\n## Resumen", 1)


def caption_below(m):
    cap, table = m.group(1).strip(), m.group(2)
    cap = re.sub(r"^\*\*(.*)\*\*$", r"\1", cap, flags=re.S)
    cap = re.sub(r"^\*\*(Tabla [^*]*?)\*\*", r"\1", cap)
    cap = cap.replace("*", "")  # nested emphasis inside an italic caption breaks the parser
    return f"{table.rstrip()}\n\n*{cap.strip()}*\n"


full = re.sub(r"^(\*\*Tabla [^\n]*)\n\n((?:\|[^\n]*\n)+)", caption_below, full, flags=re.M)
full = rename_lcgwo.rename(full)  # display name LCGWO; data and code keep ILSMGWO (decisions/renombre_lcgwo.md)
(BUILD / "manuscrito_auditoria.md").write_text(full)
clean = re.sub(r"<!--.*?-->", "", full, flags=re.S)
clean = re.sub(r"(?<=\S)[ \t]{2,}(?=\S)", " ", clean)
clean = re.sub(r"[ \t]+([.,;:)])", r"\1", clean)
clean = re.sub(r"\n{3,}", "\n\n", clean)
(BUILD / "manuscrito.md").write_text(clean)
print(f"tablas {len(order['TAB'])}, figuras {len(order['FIG'])}, referencias {len(cited)}; "
      f"etiquetas sin definir {undefined}; claves desconocidas {unknown}")
print("PENDIENTE en texto:", clean.count("PENDIENTE"))
