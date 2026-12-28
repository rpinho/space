"""Gaia DR3 (RUWE, neighbours), SIMBAD and ExoFOP lookups for each sample star."""
import json, io, requests, numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
R=Path(__file__).resolve().parents[1]; S=json.load(open(R/'results/sample.json'))
def tap(url,q,**k):
    r=requests.post(url,data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q,**k),timeout=100); r.raise_for_status(); return pd.read_csv(io.StringIO(r.text),dtype={'source_id':str})
GA='https://gea.esac.esa.int/tap-server/tap/sync'; SI='https://simbad.cds.unistra.fr/simbad/sim-tap/sync'
def one(s):
    out=dict(tic=s['tic'])
    try:
        g=tap(GA,f"SELECT source_id,ra,dec,pmra,pmdec,parallax,phot_g_mean_mag,phot_rp_mean_mag,bp_rp,ruwe,non_single_star,ipd_frac_multi_peak,DISTANCE(POINT({s['ra']},{s['dec']}),POINT(ra,dec))*3600 AS sep FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({s['ra']},{s['dec']},0.02))")
        g=g.sort_values('phot_g_mean_mag'); m=g[g.parallax>35]
        t=m.iloc[0]; out['gaia']={k:(str(t[k]) if k=='source_id' else float(t[k])) for k in ['source_id','ruwe','non_single_star','ipd_frac_multi_peak','phot_rp_mean_mag','phot_g_mean_mag','bp_rp','parallax','pmra','pmdec']}
        # neighbour separations at J2016 from the target's own J2016 position
        o=g[g.source_id!=t.source_id].copy()
        o['sep']=np.hypot((o.ra-t.ra)*np.cos(np.radians(t.dec)),o.dec-t.dec)*3600; o['dRp']=o.phot_rp_mean_mag-t.phot_rp_mean_mag
        n=o[(o.dRp<7)&(o.sep<63)].sort_values('sep')
        out['neighbours_63as_dRp7']=[dict(source_id=str(a),sep=round(b,1),dRp=round(c,2),parallax=None if np.isnan(d) else round(d,2)) for a,b,c,d in zip(n.source_id,n.sep,n.dRp,n.parallax)]
    except Exception as e: out['gaia_error']=repr(e)[:200]
    try:
        sc="output console=off script=off\nformat object \"%IDLIST(1)|%OTYPE|%SP(S)\"\n"
        for ident in (f"TIC {s['tic']}",f"Gaia DR3 {s['GAIA']}",f"2MASS J{s['TWOMASS']}"):
            r=requests.get('https://simbad.cds.unistra.fr/simbad/sim-script',params=dict(script=sc+"query id "+ident),timeout=40); l=[x for x in r.text.splitlines() if x.count('|')>=2]
            if l: v=l[-1].split('|'); out['simbad']=dict(main_id=v[0].strip(),otype_txt=v[-2].strip(),sp_type=v[-1].strip()); break
        else: out['simbad']=None; out['simbad_error']=r.text[:200]
    except Exception as e: out['simbad_error']=repr(e)[:200]
    try:
        r=requests.get(f"https://exofop.ipac.caltech.edu/tess/target.php?id={s['tic']}&json",timeout=60); j=r.json()
        out['exofop']=dict(keys=list(j)[:40],n_planet_params=len(j.get('planet_parameters') or []),n_toi=len(j.get('tois') or []),n_ctoi=len(j.get('ctois') or []),confirmed=j['basic_info'].get('confirmed_planets'),names=j['basic_info'].get('star_names'),n_imaging=len(j.get('imaging') or []),n_spec=len(j.get('spectroscopy') or []),n_tseries=len(j.get('time_series') or []))
    except Exception as e: out['exofop_error']=repr(e)[:200]
    return out
with ThreadPoolExecutor(8) as ex: r=list(ex.map(one,S))
json.dump(r,open(R/'results/context.json','w'),indent=1)
for k in ['gaia_error','simbad_error','exofop_error']: print(k,sum(k in x for x in r),[x[k] for x in r if k in x][:1])
for x in r: print(x['tic'],(x.get('simbad') or {}).get('main_id'),(x.get('simbad') or {}).get('otype_txt'),'RUWE',round(x.get('gaia',{}).get('ruwe',-1),2),'nb',len(x.get('neighbours_63as_dRp7',[])),x.get('exofop',{}).get('confirmed'))
