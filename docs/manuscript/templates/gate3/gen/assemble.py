import json,re,sys,glob,os
T=json.load(open('/tmp/gen/tables.json'))
SPELL=[("initialised","initialized"),("initialisation","initialization"),("Initialisation","Initialization"),("normalised","normalized"),("penalised","penalized"),("penalises","penalizes"),("minimises","minimizes"),("minimised","minimized"),("summarises","summarizes"),("summarised","summarized"),("organised","organized"),("organise","organize"),("analyses","analyses"),("analysed","analyzed"),("analyse","analyze"),("Colour","Color"),("colour","color"),("favours","favors"),("favour","favor"),("behaviours","behaviors"),("behaviour","behavior"),("centred","centered"),("centre","center"),("Centre","Center"),("artefact","artifact"),("neighbouring","neighboring"),("neighbours","neighbors"),("catalogue","catalog"),("generalis","generaliz")]
def spell(t):
    # protect comments and ids
    parts=re.split(r"(<!--.*?-->|`[^`]*`)",t,flags=re.S)
    out=[]
    for p in parts:
        if p.startswith("<!--") or p.startswith("`"):
            out.append(p); continue
        for a,b in SPELL:
            if a=="analyses": continue
            p=p.replace(a,b)
        out.append(p)
    return "".join(out)
for f in sorted(glob.glob('/tmp/src/0*.md')):
    t=open(f).read()
    for k,v in T.items():
        t=t.replace("@@"+k+"@@",v)
    assert "@@" not in t,(f,re.findall(r"@@\w+@@",t))
    t=spell(t)
    open('/home/deal/Documents/Papers/F56-GWOLN/docs/manuscript/sections/'+os.path.basename(f),'w').write(t)
print("ok")
