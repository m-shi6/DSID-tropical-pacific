import numpy as np

def mbb_one(s, L, nOut, rng):
    n=len(s); L=max(1,min(L,n)); nb=int(np.ceil(nOut/L)); nst=n-L+1
    st=rng.integers(0,nst,nb)
    ps=np.concatenate([s[i:i+L] for i in st])
    return ps[:nOut]

def perc_test(x,n1,ci=0.95,B=1000,seed=1,L=None):
    rng=np.random.default_rng(seed)
    xb,xa=x[:n1],x[n1:]
    obsM=xa.mean()-xb.mean(); obsV=xa.var(ddof=1)-xb.var(ddof=1)
    L1=L or 20; L2=L or 20
    dm=np.zeros(B); dv=np.zeros(B)
    for b in range(B):
        pb=mbb_one(xb,L1,n1,rng); pa=mbb_one(xa,L2,len(xa),rng)
        dm[b]=pa.mean()-pb.mean(); dv[b]=pa.var(ddof=1)-pb.var(ddof=1)
    a=1-ci
    mL,mH=np.percentile(dm,[100*a/2,100*(1-a/2)])
    vL,vH=np.percentile(dv,[100*a/2,100*(1-a/2)])
    return dict(obsM=obsM,lo=mL,hi=mH,hM=int(mL>0 or mH<0),vlo=vL,vhi=vH,hV=int(vL>0 or vH<0))

def ar1(n,phi,sd,rng,shift=0.0,scale=1.0):
    e=rng.normal(0,sd,n); y=np.zeros(n)
    for t in range(1,n): y[t]=phi*y[t-1]+e[t]
    return y*scale+shift

rng=np.random.default_rng(42); n,n1=2000,1200
cases={
 "null (no diff)":     ar1(n,.6,1,rng),
 "mean shift only":    np.concatenate([ar1(n1,.6,1,rng), ar1(n-n1,.6,1,rng,shift=1.0)]),
 "variance shift only":np.concatenate([ar1(n1,.6,1,rng), ar1(n-n1,.6,1,rng,scale=1.8)]),
 "both shift":         np.concatenate([ar1(n1,.6,1,rng), ar1(n-n1,.6,1,rng,shift=0.8,scale=1.6)]),
}
for nm,x in cases.items():
    r=perc_test(x,n1,seed=7)
    print(f"{nm:20s} obs={r['obsM']:+.2f} mean[{r['lo']:+.2f},{r['hi']:+.2f}] hM={r['hM']} | obsV={r['vhi']-r['vhi']:+.2f} var[{r['vlo']:+.2f},{r['vhi']:+.2f}] hV={r['hV']}")

print("\n--- null, 20 seeds ---")
hM=hV=0
for sd in range(20):
    r=perc_test(ar1(n,.6,1,np.random.default_rng(500+sd)),n1,seed=sd)
    hM+=r['hM']; hV+=r['hV']
print(f"hMean=1 in {hM}/20, hVar=1 in {hV}/20")
