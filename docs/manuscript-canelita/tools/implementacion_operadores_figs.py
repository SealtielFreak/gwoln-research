import numpy as np, json
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
OUT="/home/deal/Documents/Papers/F56-GWOLN/docs/manuscript-canelita/build/impl_figs"
def a_log(t,T): return 2*(1-(t/T)**np.log(t+1))
res={}
for E in [10,25,50,100,200,250,500,1000,2000,5000]:
    T=E-1; t=np.arange(1,T+1); a=a_log(t,T); al=2-2*t/T
    n20=max(int(round(0.2*T)),1); 
    gt1=(a>1).mean()*100
    cross=t[np.argmax(a<=1)]/T          # first t/T with a<=1
    a50=a_log(np.ceil(T/2),T)
    res[E]=dict(T=T,a1=round(a[0],3),gt1=round(gt1),cross=round(cross,3),
        last20=round(a[-n20:].mean(),3),last20_lin=round(al[-n20:].mean(),3),amid=round(a50,3),
        k_mid=round(np.log(np.ceil(T/2)+1),2))
for E,r in res.items(): print(E,r)
# figure 1: schedule
plt.rcParams.update({"font.family":"DejaVu Serif","font.size":9})
fig,ax=plt.subplots(figsize=(6.4,3.3),dpi=200)
styles={9:"-",99:"--",999:"-.",4999:":"}
for T,ls in styles.items():
    t=np.arange(1,T+1); ax.plot(t/T,a_log(t,T),color="black",ls=ls,lw=1.4,label=f"LCGWO, T = {T}")
x=np.linspace(0,1,200); ax.plot(x,2-2*x,color="0.6",lw=1.6,label="GWO (lineal)")
ax.axhline(1,color="0.75",lw=0.8)
ax.set_xlabel("t / T"); ax.set_ylabel("a(t)"); ax.set_xlim(0,1); ax.set_ylim(0,2.05)
for s in ["top","right"]: ax.spines[s].set_visible(False)
ax.legend(frameon=False,fontsize=8,loc="lower left"); fig.tight_layout(); fig.savefig(f"{OUT}/fig_op_log.png")
# RandC
rng=np.random.default_rng(12345)
def randc(loc):
    f=loc+0.1*rng.standard_cauchy(len(loc)); neg=f<0
    while neg.any():
        f[neg]=loc[neg]+0.1*rng.standard_cauchy(int(neg.sum())); neg=f<0
    return np.minimum(f,1.0)
N=1_000_000; rc={}
for m in [0.1,0.3,0.5,0.7,0.9]:
    f=randc(np.full(N,m)); rc[m]=dict(mean=round(f.mean(),3),median=round(np.median(f),3),p1=round((f==1).mean()*100,1),
       iqr=(round(np.quantile(f,.25),3),round(np.quantile(f,.75),3)))
    print(m,rc[m])
fig,ax=plt.subplots(figsize=(6.4,3.0),dpi=200)
for m,ls in [(0.2,"-"),(0.5,"--"),(0.8,":")]:
    f=randc(np.full(N,m)); h,b=np.histogram(f[f<1],bins=100,range=(0,1),density=False)
    ax.plot((b[:-1]+b[1:])/2,h/N/0.01,color="black",ls=ls,lw=1.3,label=f"m = {m}  (P[f = 1] = {(f==1).mean()*100:.1f} %)")
ax.set_xlabel("f"); ax.set_ylabel("densidad (sin la masa en f = 1)"); ax.set_xlim(0,1)
for s in ["top","right"]: ax.spines[s].set_visible(False)
ax.set_ylim(0,4.9); ax.legend(frameon=False,fontsize=8,loc="upper center",ncol=1); fig.tight_layout(); fig.savefig(f"{OUT}/fig_op_randc.png")
# worked example
D=np.array([3.0,1.0]); fA=np.array([.8,.3]); fC=np.array([.6,.2])
w=D/D.sum(); f=np.r_[fA,fC]; W=np.r_[w,w]/2
print("example w",w,"lehmer",(W*f**2).sum()/(W*f).sum(),"arith",(W*f).sum())
# kappa scale
for fa in [0.25,0.5,1.0]: print("kappa max/a with fA=fC=",fa, 8*fa*fa)
json.dump({str(k):v for k,v in res.items()},open("/dev/null","w"))
