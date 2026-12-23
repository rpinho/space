"""Download SPOC 2-min light curves (<=10 most recent sectors per star), keep only needed columns as npz."""
import json, io, sys, time, requests, numpy as np, pandas as pd
from astropy.io import fits
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
R=Path(__file__).resolve().parents[1]
S=json.load(open(R/'results/sample.json')); o=pd.read_csv(R/'data/cat/obs.csv')
jobs=[]
for s in S:
    q=o[o.tic==s['tic']].sort_values('sequence_number').tail(10)
    jobs+=[(s['tic'],int(a),u) for a,u in zip(q.sequence_number,q.dataURL)]
print(len(jobs),'files',jobs[0],flush=True)
def get(j):
    tic,sec,uri=j; p=R/f'data/lc/{tic}_s{sec:04d}.npz'
    if p.exists(): return 1
    for k in range(4):
        try:
            r=requests.get('https://mast.stsci.edu/api/v0.1/Download/file',params={'uri':uri},timeout=60); r.raise_for_status()
            with fits.open(io.BytesIO(r.content)) as h:
                d=h[1].data
                np.savez(p,t=np.array(d['TIME'],float),f=np.array(d['PDCSAP_FLUX'],float),e=np.array(d['PDCSAP_FLUX_ERR'],float),sap=np.array(d['SAP_FLUX'],float),
                  q=np.array(d['QUALITY'],int),cx=np.array(d['MOM_CENTR1'],float),cy=np.array(d['MOM_CENTR2'],float),bkg=np.array(d['SAP_BKG'],float),
                  crowd=h[1].header.get('CROWDSAP',np.nan))
            return 1
        except Exception as e: err=e; time.sleep(1+k)
    print('FAIL',j,err,flush=True); return 0
t=time.time()
with ThreadPoolExecutor(12) as ex: r=list(ex.map(get,jobs))
print('ok',sum(r),'of',len(r),round(time.time()-t),'s')
