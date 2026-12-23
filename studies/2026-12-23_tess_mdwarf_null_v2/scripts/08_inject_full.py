"""End-to-end injections on 28 random stars: full 0.3-15 d blind search, top-5 peaks, TCE cut, then the vetting flags. Rp=1.0 Re, P log-uniform 1-12 d."""
import json, warnings, importlib, numpy as np
from multiprocessing import Pool
from common import *
warnings.filterwarnings('ignore'); A=importlib.import_module('04_search'); V=importlib.import_module('05_vet')
RAW={x['tic']:x for x in json.load(open(R/'results/search_raw.json'))}
def run(tic):
    s=STAR[tic]; x=RAW[tic]; secs=load(tic); rng=np.random.default_rng(tic+7); P=float(np.exp(rng.uniform(0,np.log(12)))); b=rng.uniform(0,.8); k=.009158/s['rad']; t0=secs[0]['t'][0]+rng.uniform(0,P)
    inj=(P,t0,tdur(P,s)*np.sqrt((1+k)**2-b*b),k*k); D=tuple(prepare(secs,x['window_d'],inj=inj,rot=x['rot_period_d'] if x['harmonic_model'] else None))
    pk,_=A.peaks(*D,s,1); o=dict(tic=tic,P=P,b=b,depth_ppm=k*k*1e6,found=False,flags=None)
    for i,c in enumerate(pk):
        if abs(c['P']/P-1)<1e-3 and c['snr_white']>=7 and c['snr_red']>=6 and c['n']>=3: v=V.vet((tic,c,x['rot_period_d'],x['rot_power']),D,inj); o.update(found=True,rank=i+1,snr=c['snr_white'],snr_red=c['snr_red'],flags=v['flags'],chi2=v['sector_chi2_red']); break
    else: o['top']=[(c['P'],c['snr_white']) for c in pk[:2]]
    return o
if __name__=='__main__':
    ids=np.random.default_rng(1).permutation([s['tic'] for s in SAMPLE])[:28]
    with Pool(14) as p: O=p.map(run,[int(i) for i in ids],chunksize=1)
    json.dump(O,open(R/'results/injection_full.json','w'),indent=1,default=float)
    print('recovered',sum(o['found'] for o in O),'/',len(O),'recovered with zero flags',sum(o['flags']==[] for o in O))
    for o in O: print(o['tic'],round(o['P'],3),round(o['depth_ppm']),o['found'],round(o.get('snr',0),1),o['flags'],o.get('top',''))
