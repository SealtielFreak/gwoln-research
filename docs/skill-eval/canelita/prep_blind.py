"""Blind-review inputs: previous Spanish manuscript (Claude Doc artifact, main body) vs canelita manuscript (main body).

    .venv/bin/python docs/skill-eval/canelita/prep_blind.py

Strips pipeline-revealing markers (HTML comments, [[NEEDS-...]], PENDIENTE marks, claim/ledger ids), drops appendices
and reference lists from both, and writes ciego/manuscrito_A.md and ciego/manuscrito_B.md with a random assignment.
The key is written to ciego/.clave.json (not given to the reviewer).
"""
import json
import random
import re
import secrets
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
OUT = Path(__file__).with_name("ciego")
OUT.mkdir(exist_ok=True)

old = "\n\n".join(p.read_text() for p in sorted((ROOT / "docs/manuscript/es_artifact").glob("*.md"))
                  if not p.name.startswith("09"))
new = (ROOT / "docs/manuscript-canelita/build/manuscrito.md").read_text()
new = new.split("\n## Referencias")[0]
new = re.sub(r"\*\*Autores:\*\*.*?(?=\n## )", "", new, flags=re.S)


def clean(t: str) -> str:
    t = re.sub(r"<!--.*?-->", "", t, flags=re.S)
    t = re.sub(r"\[\[NEEDS-[^\]]*\]\]?", "", t)
    t = re.sub(r"\[NEEDS-[^\]]*\]", "", t)
    t = re.sub(r",? ?PENDIENTE(:[^|\n]*\|[^.\n]*)?", "", t)
    t = re.sub(r"\(?C-\d{2}[a-z]?\)?", "", t)
    t = re.sub(r"[ \t]{2,}", " ", t)
    t = re.sub(r"\n{3,}", "\n\n", t)
    return t.strip() + "\n"


docs = {"anterior": clean(old), "canelita": clean(new)}
labels = ["A", "B"]
random.Random(secrets.randbits(64)).shuffle(labels)
key = dict(zip(["anterior", "canelita"], labels))
for name, lab in key.items():
    (OUT / f"manuscrito_{lab}.md").write_text(docs[name])
(OUT / ".clave.json").write_text(json.dumps(key))
print({lab: len(docs[n].split()) for n, lab in key.items()}, "palabras; clave guardada")
