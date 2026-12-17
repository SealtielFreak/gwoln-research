#!/usr/bin/env python3
"""QA check for the GWOLN manuscript sections.

Checks, per section file:
  1. Ledger ids cited in <!-- L:... --> comments exist in claims_ledger.json
     (ids containing <rg>/<D>/<func>/... placeholders must match at least one id).
  2. Citations (Author, Year) / Author et al. (Year) resolve to REFERENCES.md.
  3. Numbers in prose (outside HTML comments) are traceable to a ledger value
     (allowing display rounding, percentages and simple reciprocals) or to a
     small whitelist of structural constants. Untraced numbers are reported for review,
     not treated as errors: some are derived (e.g. schedule algebra in Section 3).
     LIMITATION: the trace is lenient (any ledger value, display rounding, 5%
     tolerance for scientific notation), so small integers and percentages
     almost always "trace". It catches invented decimals and magnitudes, not
     misattributed counts; those need the ledger-id comments read by a reviewer.

Usage: python3 qa/check_numbers.py [sections_dir] [--json out.json]
Exit code 1 if any missing ledger id or unresolved citation is found.
"""
import json
import math
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent                       # docs/manuscript
REPO = ROOT.parent.parent                # F56-GWOLN
LEDGER = ROOT / "ledger" / "claims_ledger.json"
REFS = REPO / "REFERENCES.md"

# Structural constants that need no ledger id.
WHITELIST = {
    # dimensions, regimes, runs, functions, families, budgets per iteration
    10, 30, 50, 80, 120, 300, 500, 5000, 1000, 100, 13, 14, 42, 98, 7, 6, 3, 2, 1, 0,
    0.05, 1e-8, 1e-12, 4, 5, 8, 9, 11, 12, 15, 16, 20, 24, 60, 1.5, 0.5,
}

COMMENT = re.compile(r"<!--.*?-->", re.S)
LID = re.compile(r"L:\s*([A-Za-z0-9<>_.\-+{},|]+)")
NUM = re.compile(r"(?<![\w.])[-−]?\d[\d,]*(?:\.\d+)?(?:\s*[×x]\s*10\^?\{?[-−]?\d+\}?|[eE][-−+]?\d+)?%?")
CITE_PAREN = re.compile(r"\(([^()]*?\b(?:19|20)\d{2}[a-z]?[^()]*)\)")
CITE_NARR = re.compile(r"([A-ZÀ-Ž][\w'’\-]+(?:[ -][A-ZÀ-Ž][\w'’\-]+)?)\s+(?:et al\.|and [A-ZÀ-Ž][\w'’\-]+|& [A-ZÀ-Ž][\w'’\-]+)?\s*\(((?:19|20)\d{2})[a-z]?\)")
AUTHYEAR = re.compile(r"([A-ZÀ-Ž][\w'’\-]+(?:[ -][A-ZÀ-Ž][\w'’\-]+)?)(?:\s+et al\.|\s+(?:and|&)\s+[A-ZÀ-Ž][\w'’\-]+)?,?\s+((?:19|20)\d{2})")


def load_ledger():
    recs = json.loads(LEDGER.read_text())
    ids = {r["id"] for r in recs}
    values = set()

    def add(v):
        if isinstance(v, bool) or v is None:
            return
        if isinstance(v, (int, float)):
            if math.isfinite(v):
                values.add(float(v))
        elif isinstance(v, str):
            for m in re.finditer(r"[-−]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?", v):
                try:
                    values.add(float(m.group().replace("−", "-")))
                except ValueError:
                    pass
        elif isinstance(v, dict):
            for x in v.values():
                add(x)
        elif isinstance(v, (list, tuple)):
            for x in v:
                add(x)

    for r in recs:
        add(r.get("value"))
    return ids, values


def id_ok(pattern, ids):
    if pattern in ids:
        return True
    if "<" not in pattern and "{" not in pattern:
        return False
    parts = re.split(r"(<[^>]*>|\{[^}]*\})", pattern)
    rx = ""
    for p in parts:
        if p.startswith("<"):
            rx += r"[^ ]+"
        elif p.startswith("{"):
            rx += "(" + "|".join(re.escape(x.strip()) for x in p[1:-1].split(",")) + ")"
        else:
            rx += re.escape(p)
    try:
        c = re.compile("^" + rx + "$")
    except re.error:
        return False
    return any(c.match(i) for i in ids)


def parse_num(tok):
    t = tok.replace(",", "").replace("−", "-").replace(" ", "")
    pct = t.endswith("%")
    t = t.rstrip("%")
    m = re.match(r"^(-?\d+(?:\.\d+)?)[×x]10\^?\{?(-?\d+)\}?$", t)
    if m:
        v = float(m.group(1)) * 10 ** int(m.group(2))
    else:
        try:
            v = float(t)
        except ValueError:
            return None, False
    return v, pct


def traced(v, pct, tok, values):
    if v in WHITELIST or abs(v) in WHITELIST:
        return True
    if 1900 <= v <= 2100 and float(v).is_integer():
        return True  # years
    if re.fullmatch(r"1e-?\d+", tok) and v > 0:  # "of order 10^k"
        k = math.log10(v)
        if any(lv > 0 and abs(math.log10(lv) - k) < 0.5 + 1e-9 for lv in values):
            return True
    s = tok.rstrip("%").replace(",", "")
    dec = len(s.split(".")[1]) if "." in s and "e" not in s.lower() and "×" not in s else None
    cands = [v]
    if pct:
        cands.append(v / 100)
    for c in cands:
        for lv in values:
            if lv == 0 and c == 0:
                return True
            if dec is not None:
                if abs(round(lv, dec) - c) < 10 ** (-dec) / 2 + 1e-12:
                    return True
                if lv and abs(round(lv * 100, dec) - c) < 10 ** (-dec) / 2 + 1e-12 and pct:
                    return True
            elif c != 0 and lv != 0 and abs(lv - c) / abs(c) < 0.05:
                return True
    return False


def ref_index():
    text = REFS.read_text()
    entries = [l for l in text.splitlines() if re.search(r"\((?:19|20)\d{2}[a-z]?\)", l)]
    return entries


def cite_ok(name, year, entries):
    first = name.split()[0].split("-")[0]
    for e in entries:
        if year in e and (name in e or first in e):
            return True
    return False


def check_file(path, ids, values, entries):
    raw = path.read_text()
    out = {"missing_ids": [], "bad_cites": [], "untraced_numbers": []}
    for c in COMMENT.findall(raw):
        for m in LID.finditer(c):
            for part in re.split(r";\s*", m.group(1)):
                part = part.strip().rstrip(".,")
                if part and not id_ok(part, ids):
                    out["missing_ids"].append(part)
    prose = COMMENT.sub(" ", raw)
    # normalize LaTeX scientific notation "5.84 \times 10^{8}" -> "5.84e8"
    prose = re.sub(r"(\d+(?:\.\d+)?)\s*\\times\s*10\^\{?([-−]?\d+)\}?", r"\1e\2", prose)
    prose = re.sub(r"(?<![\d.])10\^\{?([-−]?\d+)\}?", r"1e\1", prose)
    # strip [[NEEDS-...]] markers and section headers numbering
    prose_nomark = re.sub(r"\[\[.*?\]\]", " ", prose, flags=re.S)
    for line_no, line in enumerate(prose_nomark.splitlines(), 1):
        for m in CITE_PAREN.finditer(line):
            for chunk in re.split(r";", m.group(1)):
                a = AUTHYEAR.search(chunk)
                if a and not cite_ok(a.group(1), a.group(2), entries):
                    out["bad_cites"].append(f"L{line_no}: {chunk.strip()}")
        for a in CITE_NARR.finditer(line):
            if not cite_ok(a.group(1), a.group(2), entries):
                out["bad_cites"].append(f"L{line_no}: {a.group(0).strip()}")
        if line.lstrip().startswith("#"):
            continue
        for m in NUM.finditer(line):
            tok = m.group().strip()
            v, pct = parse_num(tok)
            if v is None:
                continue
            if not traced(v, pct, tok, values):
                ctx = line[max(0, m.start() - 40): m.end() + 20].replace("\n", " ")
                out["untraced_numbers"].append(f"L{line_no}: {tok}  …{ctx}…")
    out["missing_ids"] = sorted(set(out["missing_ids"]))
    out["bad_cites"] = sorted(set(out["bad_cites"]))
    return out


def main():
    args = sys.argv[1:]
    jpath = None
    if "--json" in args:
        i = args.index("--json")
        jpath = args[i + 1]
        del args[i:i + 2]
    sec = Path(args[0]) if args else ROOT / "sections"
    ids, values = load_ledger()
    entries = ref_index()
    report, fail = {}, False
    for p in sorted(sec.glob("0*.md")):
        r = check_file(p, ids, values, entries)
        report[p.name] = r
        fail |= bool(r["missing_ids"] or r["bad_cites"])
        print(f"== {p.name}: missing ids {len(r['missing_ids'])}, bad citations {len(r['bad_cites'])}, untraced numbers {len(r['untraced_numbers'])}")
        for k in ("missing_ids", "bad_cites"):
            for x in r[k]:
                print(f"   [{k}] {x}")
    if jpath:
        Path(jpath).write_text(json.dumps(report, indent=1, ensure_ascii=False))
    sys.exit(1 if fail else 0)


if __name__ == "__main__":
    main()
