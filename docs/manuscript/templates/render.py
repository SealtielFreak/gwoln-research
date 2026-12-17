import json, re, sys
d = {e['id']: e['value'] for e in json.load(open('/home/deal/Documents/Papers/F56-GWOLN/docs/manuscript/ledger/claims_ledger_v3.json'))}
EP = [10,25,50,100,200,250,500,1000,2000,5000]
P = [f"{e}x{50000//e}" for e in EP]
used = []
def V(i):
    if i not in d: raise SystemExit(f"MISSING ID {i}")
    used.append(i); return d[i]
def c(i): return f"{V(i)} <!-- L:{i} -->"
def pf(p): return p.replace('x', ' × ')
DS = {'shifted':[10,20,30,50,80,120],'cec':[10,20,30,50,100],'math-all':[10,20,30,50,80,120],
      'origin':[10,20,30,50,80,120],'off-origin':[10,20,30,50,80,120],'unverified':[10,20,30,50,80,120]}
def tbl_pd(con, suite, profs, cap):
    profs = profs.split(',')
    out = [f"**{cap}**", "", "| $D$ | " + " | ".join(pf(p) for p in profs) + " |", "|---|" + "---|"*len(profs)]
    for D in DS[suite]:
        ids = []
        for p in profs:
            i = f"wtl:{con}:{suite}:{D}D:{p}"
            if i not in d:  # group with missing dimension
                ids.append("n/a"); continue
            ids.append(c(i))
        out.append(f"| ${D}$ | " + " | ".join(ids) + " |")
    out.append("| All $D$ (summary) | " + " | ".join(c(f"wtl-sum:{con}:{suite}:{p}") for p in profs) + " |")
    return "\n".join(out)
def tbl_ps(con, cap):
    suites = [('shifted','Shifted'),('cec','CEC2014'),('math-all','Unshifted math'),('eng','Engineering')]
    out = [f"**{cap}**","","| Profile | " + " | ".join(n for _,n in suites)+" |","|---|---|---|---|---|"]
    for p in P:
        out.append(f"| {pf(p)} | " + " | ".join(c(f"wtl-sum:{con}:{s}:{p}") for s,_ in suites)+" |")
    out.append("| All profiles (summary) | " + " | ".join(c(f"wtl-sum:{con}:{s}:all") for s,_ in suites)+" |")
    return "\n".join(out)
def tbl_eng(cap):
    out=[f"**{cap}**","","| Profile | ILSMGWO vs GWO, W/T/L (20 problems) | Mean feasibility, ILSMGWO (%) | Mean feasibility, GWO (%) |","|---|---|---|---|"]
    for p in P:
        out.append(f"| {pf(p)} | {c('wtl-sum:main:eng:'+p)} | {c('feas-mean:ILSMGWO:'+p)} | {c('feas-mean:GWO:'+p)} |")
    return "\n".join(out)
def tbl_hit(cap):
    pr = ['10x5000','100x500','1000x50','5000x10','all']
    out=[f"**{cap}**","","| Group | Algorithm | "+" | ".join(('All profiles' if p=='all' else pf(p)) for p in pr)+" |","|---|---|"+"---|"*len(pr)]
    for g,gn in [('origin','Origin'),('off-origin','Off-origin')]:
        for a in ['GWO','ILSMGWO']:
            out.append(f"| {gn} | {a} | "+" | ".join(c(f"hit:{a}:{g}:{p}") for p in pr)+" |")
    return "\n".join(out)
def tbl_ceil(cap):
    out=[f"**{cap}**","","| Suite or group | Tied cells with both arms at $f^*$ in all 30 runs, over all profiles |","|---|---|"]
    for s,n in [('shifted','Shifted'),('cec','CEC2014'),('origin','Math, origin'),('off-origin','Math, off-origin'),('unverified','Math, unverified')]:
        out.append(f"| {n} | {c('ceiling:main:'+s+':all')} |")
    return "\n".join(out)
def tbl_rt(cap):
    out=[f"**{cap}**","","| Profile | Shifted GWO | Shifted ILSMGWO | CEC2014 GWO | CEC2014 ILSMGWO | Math GWO | Math ILSMGWO | Eng. GWO | Eng. ILSMGWO |","|---|---|---|---|---|---|---|---|---|"]
    for p in P:
        cells=[]
        for s in ['shifted','cec','math','eng']:
            for a in ['GWO','ILSMGWO']: cells.append(c(f"runtime:{a}:{s}:{p}"))
        out.append(f"| {pf(p)} | "+" | ".join(cells)+" |")
    return "\n".join(out)
def tbl_mf(cap):
    out=[f"**{cap}**","","| Profile | 0–20 % | 20–40 % | 40–60 % | 60–80 % | 80–100 % |","|---|---|---|---|---|---|"]
    for p in P:
        out.append(f"| {pf(p)} | "+" | ".join(c(f"trace:ILSM-full:{p}:{k}:Mf_mean") for k in range(5))+" |")
    return "\n".join(out)
def tbl_succ(cap):
    out=[f"**{cap}**","","| Profile | ILSM-full | ILSM-lin | ILSM-noUpd |","|---|---|---|---|"]
    for p in P:
        out.append(f"| {pf(p)} | "+" | ".join(c(f"trace:{v}:{p}:4:success_rate") for v in ['ILSM-full','ILSM-lin','ILSM-noUpd'])+" |")
    return "\n".join(out)
def render(t):
    def macro(m):
        parts = m.group(1).split('|'); k = parts[0]
        if k=='PD': return tbl_pd(*parts[1:])
        if k=='PS': return tbl_ps(*parts[1:])
        if k=='ENG': return tbl_eng(*parts[1:])
        if k=='HIT': return tbl_hit(*parts[1:])
        if k=='CEIL': return tbl_ceil(*parts[1:])
        if k=='RT': return tbl_rt(*parts[1:])
        if k=='MF': return tbl_mf(*parts[1:])
        if k=='SUCC': return tbl_succ(*parts[1:])
        raise SystemExit('bad macro '+k)
    t = re.sub(r"^@@(.*?)@@$", macro, t, flags=re.M)
    t = re.sub(r"\{\{%([^}]+)\}\}", lambda m: f"{V(m.group(1))} % <!-- L:{m.group(1)} -->", t)
    t = re.sub(r"\{\{([^}%][^}]*)\}\}", lambda m: c(m.group(1)), t)
    return t
if __name__=='__main__':
    src,dst=sys.argv[1:3]
    out=render(open(src).read()); open(dst,'w').write(out)
    n=len(re.findall(r"<!-- L:",out)); w=len(re.sub(r"<!--.*?-->","",out,flags=re.S).split())
    print(dst,'words',w,'citations',n)
