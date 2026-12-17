import re,sys,glob,os
def counts(path):
    t=open(path).read()
    raw=len(t.split())
    t=re.sub(r"<!--.*?-->","",t,flags=re.S)
    nocomm=len(t.split())
    lines=[l for l in t.split("\n") if not l.startswith("|")]
    prose=len(" ".join(lines).split())
    return raw,nocomm,prose
for f in sorted(glob.glob("sections/0[0-8]*.md")):
    b=counts("snapshots/ilsm-pre-gate3/"+os.path.basename(f)); a=counts(f)
    print(os.path.basename(f), "before raw/nocomment/prose",b,"after",a, "prose change %.0f%%"%(100*(a[2]-b[2])/b[2]))
