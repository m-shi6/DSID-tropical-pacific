import numpy as np
from scipy.stats import rankdata

def pettitt(x):
    x=np.asarray(x,float); n=len(x)
    R=rankdata(x, method='average')
    t=np.arange(1,n)
    U=2*np.cumsum(R[:-1]) - t*(n+1)
    # direct double loop
    Ud=np.array([np.sum(np.sign(x[:i,None]-x[None,i:])) for i in t])
    K=np.max(np.abs(U)); tau=int(np.argmax(np.abs(U)))+1
    p=min(2*np.exp(-6*K**2/(n**3+n**2)),1)
    return U, Ud, tau, K, p

# 1) rank formula vs direct loop
rng=np.random.default_rng(7)
x=rng.normal(size=40)
U,Ud,tau,K,p=pettitt(x)
print("rank formula matches direct loop:", np.allclose(U,Ud))

# 2) ties
xt=np.array([1,2,2,2,5,5,8,9],float)
U,Ud,tau,K,p=pettitt(xt)
print("ties: rank matches direct:", np.allclose(U,Ud), "| tau=%d p=%.3f"%(tau,p))

# 3) planted shift, n=2000, break at 1200
n=2000
def ar1(nn,phi,sd,rng,shift=0.0):
    e=rng.normal(0,sd,nn); y=np.zeros(nn)
    for i in range(1,nn): y[i]=phi*y[i-1]+e[i]
    return y+shift
rng=np.random.default_rng(3)
xs=np.concatenate([ar1(1200,.6,1,rng), ar1(800,.6,1,rng,shift=0.8)])
U,Ud,tau,K,p=pettitt(xs)
print("planted shift: detected tau=%d (true 1200), p=%.3e"%(tau,p))

# 4) null p distribution, 2000 independent draws x 2000 replicates
ps=[]
for sd in range(2000):
    _,_,_,_,p=pettitt(np.random.default_rng(1000+sd).normal(size=300))
    ps.append(p)
ps=np.array(ps)
print("null: fraction p<0.05 = %.3f (expect ~0.05)"%np.mean(ps<0.05))
