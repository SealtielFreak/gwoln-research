"""Compare multiset of numbers between EN source and ES translation per file."""
import re, sys, pathlib, collections
NUM = re.compile(r"(?<![\w.])\d+(?:\.\d+)?(?:e[-+]?\d+)?")
def nums(t):
    t = re.sub(r"```.*?```", "", t, flags=re.S)
    t = re.sub(r"!\[.*?\]\(.*?\)(\{.*?\})?", "", t)
    return collections.Counter(NUM.findall(t))
ok = True
for es in sorted(pathlib.Path("/tmp/art2/es").glob("0[0-8]*.md")):
    en = pathlib.Path("/tmp/art2/en") / es.name
    a, b = nums(en.read_text()), nums(es.read_text())
    miss, extra = a - b, b - a
    if "$" in es.read_text(): print(es.name, "contains $"); ok = False
    if miss or extra:
        ok = False
        print(es.name, "missing", dict(list(miss.items())[:12]), "extra", dict(list(extra.items())[:12]))
    else:
        print(es.name, "OK", sum(a.values()))
print("PASS" if ok else "CHECK")
