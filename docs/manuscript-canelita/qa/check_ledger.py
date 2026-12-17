"""Check every <!-- L:id --> in docs/manuscript-canelita/secciones/*.md against claims_ledger_v3.json + claims_ledger_canelita.json.

    python3 docs/manuscript-canelita/qa/check_ledger.py

Spanish text uses the decimal point and the comma as thousands separator (es-MX), which the float comparison accepts.

<!-- S:id --> marks a supporting (paraphrased) citation: only its existence is checked.
Fails if an id is missing from the ledger or if the text right before the comment does not end with the
ledger value. Values are compared as strings and, for numbers, as floats rounded to the printed precision.
"""
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
DOCS = HERE.parent
ledger = {}
for f in (DOCS / "manuscript/ledger/claims_ledger_v3.json", HERE / "ledger/claims_ledger_canelita.json",
          HERE / "ledger/claims_ledger_rs.json"):
    ledger.update({e["id"]: str(e["value"]) for e in json.loads(f.read_text())})
bad, n = [], 0
for f in sorted((HERE / "secciones").glob("*.md")):
    if f.name.startswith("A"):
        continue  # generated appendices
    text = f.read_text()
    for m in re.finditer(r"<!--\s*S:([^\s>]+)\s*-->", text):
        n += 1
        if m.group(1) not in ledger:
            bad.append(f"{f.name}: unknown id {m.group(1)}")
    for m in re.finditer(r"<!--\s*L:([^\s>]+)\s*-->", text):
        n += 1
        id_ = m.group(1)
        if id_ not in ledger:
            bad.append(f"{f.name}: unknown id {id_}")
            continue
        val = ledger[id_]
        before = text[max(0, m.start() - 200) : m.start()].rstrip().rstrip("*").rstrip()
        before = re.sub(r"(\*\*|\$|%|\\%)$", "", before).rstrip()
        if before.endswith(val) or before.endswith(val.replace("_", r"\_")):
            continue
        tok = re.findall(r"[-+]?\d[\d,]*\.?\d*(?:e[-+]?\d+)?", before[-40:])
        try:
            v = float(val)
            if tok:
                printed = tok[-1].replace(",", "")
                dec = len(printed.split(".")[1]) if "." in printed else 0
                if round(v, dec) == round(float(printed), dec):
                    continue
        except ValueError:
            pass
        bad.append(f"{f.name}: {id_} = {val!r}, text ends with {before[-40:]!r}")
# claim tags: <!-- C:C-xx --> must exist and be demonstrated or suggested
import csv  # noqa: E402
reg = {r["id"]: r["status"] for r in csv.DictReader(open(HERE / "claims-register.csv"))}
nc = 0
for f in sorted((HERE / "secciones").glob("*.md")):
    if f.name.startswith("A"):
        continue
    for m in re.finditer(r"<!--\s*C:([^>]+?)\s*-->", f.read_text()):
        for cid in re.split(r"[,\s]+", m.group(1).strip()):
            if not cid:
                continue
            nc += 1
            if cid not in reg:
                bad.append(f"{f.name}: unknown claim {cid}")
            elif reg[cid] not in ("demonstrated", "suggested"):
                bad.append(f"{f.name}: claim {cid} is {reg[cid]}")
# scope guard (2026-12-16, decisions/auditoria_alcance.md): only ILSMGWO vs GWO from v4 with the original rank-sum test
BAD_ID = re.compile(r"^(wtl[-:]|wtl-|a12:|ceiling:|check:|trace:|fr-|ph-|e2:|negl-|unp-|count:tests|count:problems:eng|"
                    r"eng-duplicate|count:commit:v5|design:commit-v5|design:ablation|auc-best|auc-diff-abl|w-count)|ILSM-")
BAD_TXT = re.compile(r"ILSM-|noMem|noUpd|lin-noMem|ablaci|Ablaci|Friedman con seis|schedule_only|memory_total|v5|d69111f|"
                     r"rangos con signo de Wilcoxon pareada|pareada por semilla|corridas pareadas|(?<!Tabla )\bA12\b(?!\d)|Iman-Davenport|post hoc de Holm")
ng = 0
for f in sorted((HERE / "secciones").glob("*.md")):
    text = f.read_text()
    for m in re.finditer(r"<!--\s*[LS]:([^\s>]+)", text):
        if BAD_ID.search(m.group(1)):
            ng += 1
            bad.append(f"{f.name}: out-of-scope id {m.group(1)}")
    for i, line in enumerate(text.splitlines(), 1):
        for m in BAD_TXT.finditer(line):
            ng += 1
            bad.append(f"{f.name}:{i}: out-of-scope text {m.group(0)!r}")
print(f"{ng} scope-guard hits")
print(f"{nc} claim tags checked")
print(f"{n} citations checked")
for b in bad:
    print("FAIL", b)
print("PASS" if not bad else f"{len(bad)} problems")
sys.exit(1 if bad else 0)
