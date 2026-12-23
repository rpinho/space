"""Select 45 nearby bright M dwarfs with multi-sector SPOC 2-min data, not in TOI/CTOI. Rule fixed before any light curve was opened."""
import json, requests, numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
R=Path(__file__).resolve().parents[1]; C=R/'data/cat'
def mast(service, params, page=1, size=50000):
    q=dict(service=service,params=params,format='json',page=page,pagesize=size,timeout=60)
    for k in range(3):
        r=requests.post('https://mast.stsci.edu/api/v0/invoke',data={'request':json.dumps(q)},timeout=90)
        j=r.json()
        if j.get('status')=='COMPLETE': return j['data']
    raise RuntimeError(str(j)[:300])
rng=lambda c,a,b:dict(paramName=c,values=[dict(min=a,max=b)])
t=pd.DataFrame(mast('Mast.Catalogs.Filtered.Tic.Rows',dict(columns='*',filters=[rng('d',1.0,25.0),rng('Tmag',0,12.0),rng('Teff',2400,4000)])))
print('TIC d<25 Tmag<12 2400<Teff<4000:',len(t))
t.to_csv(C/'tic_raw.csv',index=False)
t['tic']=t.ID.astype(int)
t=t[(t.rad.between(0.08,0.68))&(t.logg>4.4)&(t.disposition.isna()|(t.disposition==''))]
print('dwarf radius/logg:',len(t))
toi=set(pd.read_csv(C/'toi_exofop.csv')['TIC ID'].astype(int))|set(pd.read_csv(C/'toi_nexsci.csv').tid.astype(int))
ctoi=set(pd.read_csv(C/'ctoi_exofop.csv')['TIC ID'].astype(int))
ps=pd.read_csv(C/'ps_nexsci.csv'); ps['tic']=ps.tic_id.str.extract(r'(\d+)')[0].astype(float)
trans=set(ps[ps.tran_flag==1].tic.dropna().astype(int)); known=ps.groupby('tic').pl_name.apply(list).to_dict()
t=t[~t.tic.isin(toi|ctoi|trans)]
print('not TOI/CTOI/known-transiting:',len(t))
ids=[str(i) for i in t.tic]
def obs(ch):
    f=lambda n,v:dict(paramName=n,values=v)
    return mast('Mast.Caom.Filtered',dict(columns='target_name,sequence_number,obs_id,obsid,t_exptime,dataURL,provenance_name',filters=[f('obs_collection',['TESS']),f('provenance_name',['SPOC']),f('dataproduct_type',['timeseries']),f('target_name',ch)]))
with ThreadPoolExecutor(6) as ex: rows=sum(ex.map(obs,[ids[i:i+60] for i in range(0,len(ids),60)]),[])
o=pd.DataFrame(rows); o=o[(o.t_exptime==120)&o.dataURL.astype(str).str.endswith('_lc.fits')&~o.dataURL.astype(str).str.contains('fast')].copy()
o['tic']=o.target_name.astype(int); o=o.drop_duplicates(['tic','sequence_number'])
o.to_csv(C/'obs.csv',index=False)
t['nsec']=t.tic.map(o.groupby('tic').size()).fillna(0).astype(int)
t=t[t.nsec>=3]; print('>=3 sectors of 2-min SPOC:',len(t))
# Score: expected SNR of a 1.5 Re planet, using at most 10 sectors; noise ~ photon scaling with 60 ppm/hr floor
t['score']=(1.5*0.009158/t.rad)**2*1e6*np.sqrt(t.nsec.clip(upper=10))/np.hypot(60,60*10**(0.2*(t.Tmag-9)))
t=t.sort_values('score',ascending=False).head(45)
t['known_nontransiting_planets']=t.tic.map(lambda i:known.get(float(i),[]))
cols=['tic','GAIA','TWOMASS','ra','dec','Tmag','Teff','rad','mass','logg','d','contratio','nsec','score','known_nontransiting_planets']
t[cols].to_json(R/'results/sample.json',orient='records',indent=1)
print(t[cols].to_string())
