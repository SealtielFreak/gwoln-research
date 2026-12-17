#!/usr/bin/env python3
"""Compare QA-edited sections against the pre-QA snapshot.

For each section, reports anything that disappeared or appeared in:
  - HTML comments (ledger ids, end blocks)        -> must be identical
  - [[NEEDS-...]] markers                          -> must be identical
  - math spans $...$ / $$...$$                     -> multiset must be identical
  - citations (Author, Year)                       -> multiset must be identical
  - numbers in prose (outside comments/math)       -> multiset must be identical
  - headings                                       -> must be identical
plus prose word counts before/after.

Usage: python3 qa/check_preserved.py [snapshot_dir] [sections_dir]
Exit 1 if anything required to be identical changed.
"""
import re
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SNAP = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "snapshots" / "pre-qa"
SECS = Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "sections"

COMMENT = re.compile(r"<!--.*?-->", re.S)
MARK = re.compile(r"\[\[NEEDS-.*?\]\]", re.S)
MATH = re.compile(r"\$\$.*?\$\$|\$[^$\n]+\$", re.S)
CITE = re.compile(r"[A-ZÀ-Ž][\w'’\-]+(?:\s+et al\.)?(?:\s+(?:and|&)\s+[A-ZÀ-Ž][\w'’\-]+)?,?\s+\(?(?:19|20)\d{2}[a-z]?\)?")
NUM = re.compile(r"(?<![\w.])\d[\d,]*(?:\.\d+)?%?")
HEAD = re.compile(r"^#+ .*$", re.M)


def parts(text):
    comments = COMMENT.findall(text)
    t = COMMENT.sub(" ", text)
    marks = MARK.findall(t)
    t = MARK.sub(" ", t)
    maths = [re.sub(r"\s+", " ", m) for m in MATH.findall(t)]
    prose = MATH.sub(" ", t)
    cites = [re.sub(r"\s+", " ", c.strip("() ")) for c in CITE.findall(prose)]
    nums = [n.replace(",", "") for n in NUM.findall(prose)]
    heads = HEAD.findall(text)
    words = len(re.findall(r"[A-Za-z][A-Za-z'\-]*", re.sub(r"^\|.*\|$", " ", prose, flags=re.M)))
    return dict(comments=comments, marks=marks, maths=maths, cites=cites, nums=nums, heads=heads, words=words)


def diff(a, b):
    ca, cb = Counter(a), Counter(b)
    return list((ca - cb).elements()), list((cb - ca).elements())


def main():
    bad = False
    for old in sorted(SNAP.glob("0*.md")):
        new = SECS / old.name
        if not new.exists():
            print(f"!! {old.name}: missing in sections"); bad = True; continue
        a, b = parts(old.read_text()), parts(new.read_text())
        print(f"== {old.name}: prose words {a['words']} -> {b['words']}")
        for key in ("comments", "marks", "maths", "cites", "nums", "heads"):
            lost, gained = diff(a[key], b[key])
            if lost or gained:
                bad = True
                print(f"   [{key}] lost {len(lost)}, gained {len(gained)}")
                for x in lost[:8]:
                    print(f"      - {x[:140]!r}")
                for x in gained[:8]:
                    print(f"      + {x[:140]!r}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
