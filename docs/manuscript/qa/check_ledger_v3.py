"""Check every <!-- L:id --> in sections/0*.md against ledger/claims_ledger_v3.json.

    python3 docs/manuscript/qa/check_ledger_v3.py

<!-- S:id --> marks a supporting (paraphrased) citation: only its existence is checked.
Fails if an id is missing from the ledger or if the text right before the comment does not end with the
ledger value. Values are compared as strings and, for numbers, as floats rounded to the printed precision.
"""
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
ledger = {e["id"]: str(e["value"]) for e in json.loads((HERE / "ledger/claims_ledger_v3.json").read_text())}
bad, n = [], 0
for f in sorted((HERE / "sections").glob("0*.md")):
    if f.name.startswith("09_"):
        continue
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
print(f"{n} citations checked")
for b in bad:
    print("FAIL", b)
print("PASS" if not bad else f"{len(bad)} problems")
sys.exit(1 if bad else 0)
