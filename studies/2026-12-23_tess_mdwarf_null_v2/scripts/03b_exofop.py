import json,requests
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
R=Path(__file__).resolve().parents[1]; S=json.load(open(R/'results/sample.json'))
def one(s):
    for _ in range(2):
        try:
            j=requests.get(f"https://exofop.ipac.caltech.edu/tess/target.php?id={s['tic']}&json",timeout=20).json(); b=j['basic_info']
            return dict(tic=s['tic'],names=b['star_names'],confirmed=b['confirmed_planets'],n_toi=len(j['tois']),n_ctoi=len(j['ctois']),planet_params=len(j['planet_parameters']),companions=len(j['stellar_companions']),imaging=len(j['imaging']),spectroscopy=len(j['spectroscopy']),time_series=len(j['time_series']))
        except Exception as e: err=repr(e)[:150]
    return dict(tic=s['tic'],error=err)
with ThreadPoolExecutor(8) as ex: r=list(ex.map(one,S))
json.dump(r,open(R/'results/exofop.json','w'),indent=1); print('exofop ok',sum('error' not in x for x in r),'TOI/CTOI hits',[(x['tic'],x['n_toi'],x['n_ctoi']) for x in r if x.get('n_toi') or x.get('n_ctoi')]); print([(x['tic'],x['names'][:60]) for x in r if x['tic'] in (75160399,247463344,58998044,391039604)])
