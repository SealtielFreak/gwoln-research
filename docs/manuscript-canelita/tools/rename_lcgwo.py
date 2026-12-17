"""Display rename ILSMGWO -> LCGWO (Log-Cauchy GWO), decided 2026-12-16 (decisions/renombre_lcgwo.md).

The code (cmenlab class ``ILSMGWO``), the raw and generated data, file names and ledger ids keep the old name.
Only prose and labels shown to a reader change. Text inside HTML comments (ledger and claim ids, notes) and
inside backtick code spans (class names, file names) is left alone.

    python rename_lcgwo.py FILE [FILE ...]          # rewrite in place
    python rename_lcgwo.py --check FILE [FILE ...]  # list remaining visible old names, exit 1 if any
"""

import re
import sys
from pathlib import Path

RULES = [
    (re.compile(r"\b([Ee]) (?=ILSMGWO\b|ILSM-)"), lambda m: "Y " if m.group(1) == "E" else "y "),  # Spanish e -> y
    (re.compile(r"\bILSM-(lin-noMem|full|lin|noMem|noUpd)\b"), r"LC-\1"),  # ablation variant labels
    (re.compile(r"\bILSMGWO\b"), "LCGWO"),
]
PROTECT = re.compile(r"(<!--.*?-->|`[^`\n]*`)", re.S)
LEFT = re.compile(r"\bILSM(GWO|-)")


def rename(text: str) -> str:
    parts = PROTECT.split(text)
    for k in range(0, len(parts), 2):  # even items are outside comments and code spans
        for pat, rep in RULES:
            parts[k] = pat.sub(rep, parts[k])
    return "".join(parts)


def visible_left(text: str) -> list[str]:
    parts = PROTECT.split(text)
    return [m.group(0) for k in range(0, len(parts), 2) for m in LEFT.finditer(parts[k])]


def main() -> None:
    args = sys.argv[1:]
    check = args[:1] == ["--check"]
    bad = 0
    for name in args[1:] if check else args:
        p = Path(name)
        t = p.read_text()
        if check:
            left = visible_left(t)
            if left:
                bad += 1
                print(f"{p}: {len(left)} visible old names")
        else:
            new = rename(t)
            if new != t:
                p.write_text(new)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
