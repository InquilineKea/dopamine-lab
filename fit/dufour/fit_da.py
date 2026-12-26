# Fit the channel densities and a few kinetic settings of dopamine-lab's 150-compartment nigral neuron to Dufour et al. 2014, Table 1 (P21-P23).
import json, subprocess, sys, math, numpy as np, cma
from multiprocessing.pool import ThreadPool
# feature: (mean, SD) from Table 1, P21-P23
T = dict(isi=(.72,.32), tau=(93.1,48.2), rin=(319,115), sag=(27.5,6.6), reb=(388,254), thr=(-43.9,4.0),
         amp=(62.6,8.2), hw=(1.50,.37), rise=(61.5,21.0), decay=(-44.1,11.4), ahp=(29.1,4.3), gs=(6.79,2.1), ge=(7.0,1.8), sfa=(1.01,.32))
D = dict(na=28,k=18,a=1.1,sk=.14,cal=.045,h=.025,leakNa=.021,leak=.034,eLeak=-67,naAx=90,kAx=38,kTau=1,hTau=1,hcnHalf=-82,hcnTau=150,aHalf=-43,caTau=95,skK=.0039,aSlope=24,bHalf=-60,bSlope=5,bTau0=20)
FIX = dict(kin=1, skN=4)   # A-type and SK forms of Meza et al. 2018 (ModelDB 235320: slowhh3.mod, newkca.mod)
LOG = ['na','k','a','sk','cal','h','leakNa','leak','naAx','kAx','kTau','hTau','hcnTau','caTau','skK','aSlope','bSlope','bTau0']   # x = ln(multiplier)
LIN = dict(eLeak=10.0, hcnHalf=10.0, aHalf=10.0, bHalf=10.0)                                                   # x = shift / scale
NAMES = LOG + list(LIN)
def params(x):
    p = dict(FIX)
    for n, xi in zip(NAMES, x):
        p[n] = D[n]*math.exp(xi) if n in LOG else D[n] + LIN[n]*xi
    return p
def feats(p):
    r = subprocess.run(['node','feat.mjs',json.dumps(p),'q'], capture_output=True, text=True, timeout=600)
    try: return json.loads(r.stdout.strip().splitlines()[-1])
    except Exception: return {'err': r.stderr[-200:]}
W = dict(isi=3, reb=3)
def cost(f):
    c = 0.0
    for k,(m,s) in T.items():
        v = f.get(k)
        c += 25.0 if v is None or not math.isfinite(v) else W.get(k,1)*min(25.0, ((v-m)/s)**2)
    ex = f.get('ex'); c += 25.0 if ex is None else min(25.0, 5*ex)   # axon must not fire without the soma
    br = f.get('br'); c += 25.0 if br is None else min(25.0, max(0.0, br-12)**2)   # burst mode stays below 12 Hz mean
    cv = f.get('cv')
    if cv is not None and math.isfinite(cv) and cv > 7.5: c += min(25.0, ((cv-7.5)/4.5)**2)   # regular pacemaking; model has no noise
    return c
def ev(x):
    f = feats(params(x)); return cost(f), f
if __name__ == '__main__':
    gens = int(sys.argv[1]); out = sys.argv[2]; seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    x0 = np.zeros(len(NAMES))
    try:
        prev = json.load(open(out)); x0 = np.array([math.log(prev['params'].get(n,D[n])/D[n]) if n in LOG else (prev['params'].get(n,D[n])-D[n])/LIN[n] for n in NAMES])
    except Exception: prev = None
    es = cma.CMAEvolutionStrategy(x0, 0.4 if prev is None else float(sys.argv[4]) if len(sys.argv)>4 else 0.15, dict(popsize=16, seed=seed, bounds=[-3, 3], verbose=-9))
    best = (prev['cost'], list(map(float,x0)), prev['feat']) if prev else (1e9, None, None)
    pool = ThreadPool(8)
    for g in range(gens):
        X = es.ask(); R = pool.map(ev, X); es.tell(X, [r[0] for r in R])
        i = int(np.argmin([r[0] for r in R]))
        if R[i][0] < best[0]:
            best = (R[i][0], list(map(float, X[i])), R[i][1])
            json.dump(dict(cost=best[0], x=best[1], params=params(best[1]), feat=best[2], target=T, default=D), open(out, 'w'), indent=1)
        print(g, round(R[i][0],2), round(best[0],2), flush=True)
