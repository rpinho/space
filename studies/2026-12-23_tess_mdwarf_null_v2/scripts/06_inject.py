"""Injection-recovery: transits put into raw 2-min PDCSAP flux, then full deflare/detrend/BLS. 30 per star (5 radii x 3 period bins x 2).
Recovery = TCE cut passed (white>=7, red>=6, >=3 transits) by the best peak within +-1% of the true period, period right to 0.1%.
The BLS is run only in that +-1% window for speed, so this is slightly optimistic versus a full-range top-5 search."""
import json, warnings, importlib, numpy as np
from multiprocessing import Pool
from common import *
warnings.filterwarnings('ignore'); red=importlib.import_module('04_search').red
RAW={x['tic']:x for x in json.load(open(R/'results/search_raw.json')) if 'real' in x}
def run(tic):
    s=STAR[tic]; x=RAW[tic]; secs=load(tic); rng=np.random.default_rng(tic); rp=x['rot_period_d'] if x['harmonic_model'] else None; out=[]
    for rad in (0.5,0.75,1.0,1.5,2.0):
        for lo,hi in ((.5,2),(2,6),(6,15)):
            for _ in range(2):
                P=np.exp(rng.uniform(np.log(lo),np.log(hi))); b=rng.uniform(0,.8); t0=secs[0]['t'][0]+rng.uniform(0,P); k=rad*.009158/s['rad']
                dur=tdur(P,s)*np.sqrt((1+k)**2-b*b); t,r,w,sec=prepare(secs,x['window_d'],inj=(P,t0,dur,k*k),rot=rp)
                T=np.ptp(t); p=[P*1.01]
                while p[-1]>P*.99: p.append(1/(1/p[-1]+tdur(P,s)/T))
                p=np.array(p); sn,tt,bd,dp=bls(t-t[0],w*r,w,p,np.full(len(p),tdur(P,s))); i=int(np.argmax(sn)); v=red(t,r,w,p[i],tt[i]+t[0],bd[i],sec)
                out.append(dict(tic=tic,rp=rad,P=P,b=b,depth=k*k,snr_white=float(sn[i]),snr_red=v['snr_red'],n=v['n'],rec=bool(sn[i]>=7 and v['snr_red']>=6 and v['n']>=3 and abs(p[i]/P-1)<1e-3)))
    return out
if __name__=='__main__':
    with Pool(14) as p: O=sum(p.imap_unordered(run,list(RAW)),[])
    import pandas as pd; d=pd.DataFrame(O); d['pbin']=pd.cut(d.P,[0,2,6,15],labels=['0.5-2','2-6','6-15'])
    g=d.pivot_table(index='rp',columns='pbin',values='rec',aggfunc='mean',observed=True).round(2); print(len(d)); print(g)
    json.dump(dict(n=len(d),recovery={str(a):b for a,b in g.to_dict('index').items()},per_star=d.groupby('tic').rec.mean().round(2).to_dict(),injections=O),open(R/'results/injection_recovery.json','w'),default=float)
