import numpy as np

def mbb_resample(x, n1, L, B, rng):
    n = len(x)
    nBlocks = int(np.ceil(n / L))
    nStart = n - L + 1
    dm = np.zeros(B)
    dv = np.zeros(B)
    for b in range(B):
        starts = rng.integers(0, nStart, nBlocks)  # 0-based
        blocks = np.concatenate([x[s:s+L] for s in starts])
        pseudo = blocks[:n]
        pb, pa = pseudo[:n1], pseudo[n1:]
        dm[b] = pa.mean() - pb.mean()
        dv[b] = pa.var(ddof=1) - pb.var(ddof=1)
    return dm, dv

def run(x, n1, ci=0.95, B=1000, seed=1, L=20):
    rng = np.random.default_rng(seed)
    n = len(x); n2 = n - n1
    xb, xa = x[:n1], x[n1:]
    mb, ma = xb.mean(), xa.mean()
    vb, va = xb.var(ddof=1), xa.var(ddof=1)
    obsMean = ma - mb
    obsVarDiff = va - vb
    vp = ((n1-1)*vb + (n2-1)*va) / (n1+n2-2)
    obsVarNorm = obsVarDiff / vp
    alpha = 1 - ci

    # mean H0: centre each segment to its own mean
    xH0m = x.copy()
    xH0m[:n1] -= mb
    xH0m[n1:] -= ma
    dmH0, _ = mbb_resample(xH0m, n1, L, B, rng)
    pMean = np.mean(np.abs(dmH0) >= abs(obsMean))
    hMean = int(pMean < alpha)

    # variance H0: standardise each segment to unit variance
    sb, sa = xb.std(ddof=1), xa.std(ddof=1)
    xH0v = np.concatenate([(xb-mb)/sb, (xa-ma)/sa])
    _, dvH0 = mbb_resample(xH0v, n1, L, B, rng)
    pVar = np.mean(np.abs(dvH0) >= abs(obsVarNorm))
    hVar = int(pVar < alpha)

    return dict(obsMean=obsMean, obsVarDiff=obsVarDiff, obsVarNorm=obsVarNorm,
                pMean=pMean, hMean=hMean, pVar=pVar, hVar=hVar)

def ar1(n, phi, sd, rng, shift=0.0, scale=1.0):
    eps = rng.normal(0, sd, n)
    y = np.zeros(n)
    for t in range(1, n):
        y[t] = phi*y[t-1] + eps[t]
    y = y*scale + shift
    return y

rng = np.random.default_rng(42)
n, n1 = 2000, 1200
cases = {
    "null (no diff)":      (ar1(n, 0.6, 1.0, rng)),
    "mean shift only":     (np.concatenate([ar1(n1,0.6,1.0,rng), ar1(n-n1,0.6,1.0,rng,shift=1.0)])),
    "variance shift only": (np.concatenate([ar1(n1,0.6,1.0,rng), ar1(n-n1,0.6,1.0,rng,scale=1.6)])),
    "both shift":          (np.concatenate([ar1(n1,0.6,1.0,rng), ar1(n-n1,0.6,1.0,rng,shift=0.8,scale=1.5)])),
}

for name, x in cases.items():
    r = run(x, n1, seed=7)
    print(f"{name:22s} hMean={r['hMean']} (p={r['pMean']:.3f}, obsMean={r['obsMean']:+.3f}) | "
          f"hVar={r['hVar']} (p={r['pVar']:.3f}, obsVarDiff={r['obsVarDiff']:+.3f}, norm={r['obsVarNorm']:+.3f})")

print("\n--- null case, 12 seeds (expect pMean/pVar roughly uniform, ~5% below 0.05) ---")
for sd in range(12):
    rng2 = np.random.default_rng(100+sd)
    x0 = ar1(n, 0.6, 1.0, rng2)
    r = run(x0, n1, seed=sd)
    print(f"seed {sd:2d}: pMean={r['pMean']:.3f} hMean={r['hMean']} | pVar={r['pVar']:.3f} hVar={r['hVar']}")
