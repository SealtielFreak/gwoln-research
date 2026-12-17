import json,sys
L={e["id"]:str(e["value"]) for e in json.load(open("/home/deal/Documents/Papers/F56-GWOLN/docs/manuscript/ledger/claims_ledger_v3.json"))}
PROF=["10x5000","25x2000","50x1000","100x500","200x250","250x200","500x100","1000x50","2000x25","5000x10"]
def pn(p): return p.replace("x"," × ")
def c(i):
    if i not in L: raise SystemExit("missing "+i)
    return f"{L[i]} <!-- L:{i} -->"
def table(header,rows):
    out=["| "+" | ".join(header)+" |","|"+"|".join(["---"]*len(header))+"|"]
    out+=["| "+" | ".join(r)+" |" for r in rows]
    return "\n".join(out)
T={}
def wtl_d(kind,suite,profs,dims,label="All $D$ (summary)"):
    rows=[]
    for d in dims:
        rows.append([f"${d}$"]+[c(f"wtl:{kind}:{suite}:{d}D:{p}") for p in profs])
    rows.append([label]+[c(f"wtl-sum:{kind}:{suite}:{p}") for p in profs])
    return table(["$D$"]+[pn(p) for p in profs],rows)
D6=[10,20,30,50,80,120]; D5=[10,20,30,50,100]
T["shifted_a"]=wtl_d("main","shifted",PROF[:5],D6)
T["shifted_b"]=wtl_d("main","shifted",PROF[5:],D6)
T["cec_a"]=wtl_d("main","cec",PROF[:5],D5)
T["cec_b"]=wtl_d("main","cec",PROF[5:],D5)
P4=["10x5000","100x500","1000x50","5000x10"]
for g,n in [("origin","origin"),("off-origin","off"),("unverified","unver")]:
    T["grp_"+n]=wtl_d("main",g,P4,D6)
def sp(kind):
    rows=[]
    for p in PROF:
        rows.append([pn(p)]+[c(f"wtl-sum:{kind}:{s}:{p}") for s in ["shifted","cec","math-all","eng"]])
    rows.append(["All profiles (summary)"]+[c(f"wtl-sum:{kind}:{s}:all") for s in ["shifted","cec","math-all","eng"]])
    return table(["Profile","Shifted","CEC2014","Unshifted math","Engineering"],rows)
for k in ["schedule_only","memory_total","adaptation","cauchy","schedule_mem","schedule_nomem","invariant"]:
    T["sp_"+k]=sp(k)
T["inv_d"]=wtl_d("invariant","shifted",["10x5000","50x1000","100x500","1000x50","5000x10"],D6)
# merged per-D
rows=[]
cols=["10x5000","50x1000","5000x10"]
for d in D6:
    r=[f"${d}$"]
    for p in cols:
        r+= [c(f"wtl:schedule_only:shifted:{d}D:{p}"),c(f"wtl:memory_total:shifted:{d}D:{p}")]
    rows.append(r)
r=["All $D$ (summary)"]
for p in cols:
    r+=[c(f"wtl-sum:schedule_only:shifted:{p}"),c(f"wtl-sum:memory_total:shifted:{p}")]
rows.append(r)
hdr=["$D$"]
for p in cols: hdr+=[f"{pn(p)}: schedule_only",f"{pn(p)}: memory_total"]
T["perd_sm"]=table(hdr,rows)
# hit
rows=[]
for g,gn in [("origin","Origin"),("off-origin","Off-origin")]:
    for a in ["GWO","ILSMGWO"]:
        rows.append([gn,a]+[c(f"hit:{a}:{g}:{p}") for p in P4+["all"]])
T["hit"]=table(["Group","Algorithm","10 × 5000","100 × 500","1000 × 50","5000 × 10","All profiles"],rows)
# eng
rows=[]
for p in PROF:
    rows.append([pn(p),c(f"wtl-sum:main:eng:{p}"),c(f"wtl-sum:main:eng-feasible:{p}"),c(f"wtl-sum:main:eng-never:{p}"),c(f"feas-mean:ILSMGWO:{p}"),c(f"feas-mean:GWO:{p}")])
rows.append(["All profiles (summary)",c("wtl-sum:main:eng:all"),c("wtl-sum:main:eng-feasible:all"),c("wtl-sum:main:eng-never:all"),"",""])
T["eng"]=table(["Profile","All 20 problems","15 problems with a feasible run","5 never-feasible problems","Mean feasibility, ILSMGWO (%)","Mean feasibility, GWO (%)"],rows)
# Mf
rows=[]
for p in PROF:
    rows.append([pn(p)]+[c(f"trace:ILSM-full:{p}:{ph}:Mf_mean") for ph in range(5)])
T["mf"]=table(["Profile","0–20 %","20–40 %","40–60 %","60–80 %","80–100 %"],rows)
rows=[]
for p in PROF:
    rows.append([pn(p)]+[c(f"trace:{v}:{p}:4:success_rate") for v in ["ILSM-full","ILSM-lin","ILSM-noUpd"]])
T["succ"]=table(["Profile","ILSM-full","ILSM-lin","ILSM-noUpd"],rows)
json.dump(T,open("/tmp/gen/tables.json","w"))
print({k:len(v) for k,v in T.items()})
