import json, re, requests
from common import *
J=lambda n:json.load(open(R/'results'/n))
ctx={x['tic']:x for x in J('context.json')}; exo={x['tic']:x for x in J('exofop.json')}; hp=J('gaia_highpm.json'); V=J('vetting.json'); S=J('search_raw.json'); F=J('injection_full.json')
try: sim=requests.get('https://simbad.cds.unistra.fr/simbad/sim-id',params={'Ident':'TIC 58998044'},timeout=8).status_code
except Exception as e: sim=type(e).__name__
stars=[]
for s in SAMPLE:
    i=s['tic']; g=dict(ctx[i].get('gaia') or {}); nb=ctx[i].get('neighbours_63as_dRp7')
    if str(i) in hp: a=hp[str(i)].splitlines()[1].split(','); g=dict(source_id=a[0],ruwe=float(a[1]),parallax=float(a[2]),phot_rp_mean_mag=float(a[3])); nb=None
    x=next(q for q in S if q['tic']==i); stars.append(dict(tic=i,Tmag=s['Tmag'],d_pc=s['d'],rad=s['rad'],gaia=g,neighbours=nb,exofop=exo[i],known_nontransiting=s['known_nontransiting_planets'],sectors=x['sectors'],rot_period_d=x['rot_period_d'],noise_ppm_6min=x['noise_ppm_6min']))
json.dump(stars,open(R/'results/stars.json','w'),indent=1)
why={75160399:'Not credible: the inverted light curve of this star gives an equally strong peak (SNR 10.9 at 12.58 d), other unrelated periods score the same, and depth varies from 84 to 1512 ppm between sectors.',
247463344:'Not credible: two of 11 events carry most of the signal, fails leave-one-sector-out, inverted light curve gives an SNR 7.1 peak at 12.95 d.',
58998044:'Artifact: one event at BTJD 3236.02 (sector 71) carries the signal. PDCSAP ramps up ~4% there while the background falls, and SAP shows no dip.',
391039604:'Stellar rotation: the fold is a continuous sinusoid at multiples of the 0.258 d rotation signal.',
352617553:'Residual of the 0.114 d periodic variability, equally strong in the inverted light curve.',
419692115:'Residual of stellar rotation, equally strong in the inverted light curve.',370955883:'Residual of the 0.49 d rotation signal, equally strong in the inverted light curve.',190138951:'Residual of the 0.17 d variability, equally strong secondary and equally strong in the inverted light curve.'}
st={x['tic']:x for x in stars}; rk=[]
for n,v in enumerate(V['tces'],1):
    q=st[v['tic']]; rk.append(dict(rank=n,disposition='REJECTED',reason=why[v['tic']],**v,ruwe=q['gaia']['ruwe'],n_gaia_neighbours_63as=None if q['neighbours'] is None else len(q['neighbours']),exofop_toi=q['exofop']['n_toi'],exofop_ctoi=q['exofop']['n_ctoi']))
json.dump(dict(date='2026-12-23',n_stars=len(stars),n_planet_candidates=0,note='Ranked threshold crossings, least-bad first. None is a planet candidate.',simbad_check=f'NOT DONE: service returned {sim}',ranked=rk),open(R/'results/candidates.json','w'),indent=1)
print('SIMBAD',sim,'sector-LCs used',sum(len(x['sectors']) for x in stars),'stars w/ RUWE>1.4',[(x['tic'],round(x['gaia']['ruwe'],2)) for x in stars if x['gaia']['ruwe']>1.4],'Tmag',max(x['Tmag'] for x in stars),'d',max(x['d_pc'] for x in stars),'min sectors',min(len(x['sectors']) for x in stars),'exofop err',[x['tic'] for x in stars if 'error' in x['exofop']])
print('fast rotators <2d w/ harmonic model',sum(x['harmonic_model'] for x in S),'injected false-reject',sum(bool(o['flags']) for o in F if o['found']))
print({v['tic']:[(round(c['P'],2),round(c['snr_white'],1)) for c in next(q for q in S if q['tic']==v['tic'])['inverted'][:3]] for v in V['tces']})
