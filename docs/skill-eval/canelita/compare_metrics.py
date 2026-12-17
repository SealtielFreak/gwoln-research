"""Mechanical metrics: previous ILSMGWO manuscript (Spanish artifact, main body) vs canelita manuscript (main body).

    .venv/bin/python docs/skill-eval/canelita/compare_metrics.py

Writes docs/skill-eval/canelita/metricas.csv and prints a table. Appendices are excluded from both.
"""
import re
import statistics
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
OLD = sorted(p for p in (ROOT / "docs/manuscript/es_artifact").glob("*.md") if not p.name.startswith("09"))
# structural counts (figures, display equations, citations) come from the English source of the previous manuscript,
# because the Spanish artifact (a Claude Doc) carries no images and rewrote equations/citations inline
OLD_EN = sorted(p for p in (ROOT / "docs/manuscript/sections").glob("0*.md") if not p.name.startswith("09"))
NEW = sorted((ROOT / "docs/manuscript-canelita/secciones").glob("0*.md"))
SUPER = ["novedoso", "novedosa", "eficiente", "robusto", "robusta", "potente", "superior", "superioridad", "notable"]
CLICHE = ["cabe destacar", "es importante señalar", "vale la pena", "en este sentido", "en este contexto", "crucial",
          "fundamental", "juega un papel", "desempeña un rol", "en el marco de", "en resumen", "en conclusión"]
HEDGE = ["sugiere", "es consistente con", "podría", "puede deberse", "parece"]


def prose(text: str) -> str:
    t = re.sub(r"<!--.*?-->", " ", text, flags=re.S)
    t = re.sub(r"```.*?```", " ", t, flags=re.S)
    t = re.sub(r"\$\$.*?\$\$", " ", t, flags=re.S)
    t = "\n".join(line for line in t.splitlines() if not line.lstrip().startswith("|"))
    return t


def metrics(files, label, struct_files=None):
    raw = "\n".join(f.read_text() for f in files)
    sraw = "\n".join(f.read_text() for f in (struct_files or files))
    p = prose(raw)
    p_lower = p.lower()
    body = "\n".join(line for line in p.splitlines() if line.strip() and not line.lstrip().startswith(("#", "**Tabla", "*Figura", "![", "- ", "1.")))
    sents = [s for s in re.split(r"(?<=[.!?])\s+", re.sub(r"\s+", " ", body)) if len(s.split()) >= 3]
    lens = [len(s.split()) for s in sents]
    runs = sum(1 for i in range(len(lens) - 2) if max(lens[i:i + 3]) - min(lens[i:i + 3]) <= 3)
    return {
        "manuscrito": label,
        "palabras_prosa": len(p.split()),
        "secciones_h2": len(re.findall(r"^## ", raw, flags=re.M)),
        "tablas": len(re.findall(r"^\*\*Tabla|^\*\*Table|^\| ?---|^\|:?-", raw, flags=re.M)) and len(re.findall(r"^\*\*Tabla|^\*\*Table", raw, flags=re.M)),
        "figuras": len(re.findall(r"!\[", sraw)),
        "ecuaciones_display": len(re.findall(r"\$\$", sraw)) // 2,
        "citas_unicas": len(set(re.findall(r"\[([a-z][A-Za-z0-9]+\d{4}[a-zA-Z0-9]*)", sraw)))
        + len(set(re.findall(r"([A-Z][A-Za-z-]+ (?:et al\.|and [A-Z][a-z]+|& [A-Z][a-z]+),? \d{4})", sraw))),
        "citas_sin_referencia (NEEDS-REF)": len(set(re.findall(r"NEEDS-REF:[^\]]+", sraw))),
        "numeros_con_ledger": len(re.findall(r"<!--\s*L:", sraw)),
        "claims_etiquetados": len(re.findall(r"<!--\s*C:", sraw)),
        "marcas_pendiente": len(re.findall(r"PENDIENTE|NEEDS-", raw)),
        "superlativos": sum(len(re.findall(r"\b" + w + r"\b", p_lower)) for w in SUPER),
        "muletillas_es": sum(p_lower.count(w) for w in CLICHE),
        "atenuadores": sum(p_lower.count(w) for w in HEDGE),
        "post_hoc": p_lower.count("post hoc"),
        "nivel_suite": p_lower.count("nivel suite"),
        "ecdf_auc": p_lower.count("ecdf") + p_lower.count("auc"),
        "frases": len(lens),
        "long_media_frase": round(statistics.mean(lens), 1) if lens else 0,
        "desv_long_frase": round(statistics.pstdev(lens), 1) if lens else 0,
        "rachas_3_frases_iguales": runs,
    }


df = pd.DataFrame([metrics(OLD, "anterior (es_artifact)", OLD_EN), metrics(NEW, "canelita")]).set_index("manuscrito").T
df.to_csv(Path(__file__).with_name("metricas.csv"))
print(df.to_string())
