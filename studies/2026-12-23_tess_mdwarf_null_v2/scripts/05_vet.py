"""Vetting of every threshold-crossing peak. Thresholds were set after a 3-star smoke test and the first 3 log lines of the full run, before the rest was seen:
 TCE: white SNR>=7, red SNR>=6, >=3 observed transits. Same cut applied to the inverted light curves gives the false-alarm count."""
import json, warnings, numpy as np, pandas as pd
from multiprocessing import Pool
from common import *
warnings.filterwarnings('ignore')
SW,SR,NT=7.0,6.0,3
def boxd(t,r,P,t0,dur):
    x=np.abs((t-t0+.5*P)%P-.5*P); i=x<dur/2; o=(x>dur*.75)&(x<dur*3)
    if i.sum()<4 or o.sum()<4: return np.nan,np.nan
    return r[o].mean()-r[i].mean(), np.hypot(r[i].std()/np.sqrt(i.sum()),r[o].std()/np.sqrt(o.sum()))
def refine(t,r,w,c,s):
    T=np.ptp(t); P=c['P']+np.linspace(-1,1,401)*1.2*c['dur']*c['P']/T; sn,t0,bd,dp=bls(t-t[0],w*r,w,P,np.full(401,c['dur'])); i=np.argmax(sn); return float(P[i]),float(t0[i]+t[0]),float(bd[i])
def vet(a,data=None,inj=None):
    tic,c,rot,power=a; s=STAR[tic]; z=np.load(R/f'data/lc/flat_{tic}.npz') if data is None else dict(zip('t r w sec'.split(),data)); t,r,w,sec=z['t'],z['r'],z['w'],z['sec']; P,t0,dur=refine(t,r,w,c,s); v=dict(P=P,t0_btjd=t0,dur_h=dur*24)
    d,e=boxd(t,r,P,t0,dur); do,eo=boxd(t,r,2*P,t0,dur); de,ee=boxd(t,r,2*P,t0+P,dur)
    v.update(depth_ppm=d*1e6,depth_err_ppm=e*1e6,odd_ppm=do*1e6,even_ppm=de*1e6,odd_even_sigma=abs(do-de)/np.hypot(eo,ee))
    # secondary: deepest box at any phase away from the primary, and at 0.5
    ph=[boxd(t,r,P,t0+f*P,dur) for f in np.arange(max(1.5*dur/P,.05),1-max(1.5*dur/P,.05),max(dur/P/2,.004))]; ph=[a/b for a,b in ph if np.isfinite(a)]; ds,es=boxd(t,r,P,t0+P/2,dur)
    v.update(sec05_sigma=ds/es,max_other_phase_sigma=float(max(ph)),min_other_phase_sigma=float(min(ph)))
    # per-sector consistency
    E=events(t,r,P,t0,dur); v['n_transits']=len(E); k=E[:,1]; v['single_event_max_frac']=float(np.clip(k,0,None).max()/np.clip(k,0,None).sum()); v['frac_events_positive']=float((k>0).mean())
    ps=[]
    for q in np.unique(sec):
        dd,ee_=boxd(t[sec==q],r[sec==q],P,t0,dur)
        if np.isfinite(dd): ps.append((int(q),round(dd*1e6),round(ee_*1e6)))
    v['per_sector_ppm']=ps; x=np.array(ps,float); v['sector_chi2_red']=float((((x[:,1]-d*1e6)/x[:,2])**2).sum()/max(len(x)-1,1))
    lo=[]  # leave-one-sector-out minimum significance
    for q in np.unique(sec):
        dd,ee_=boxd(t[sec!=q],r[sec!=q],P,t0,dur); lo.append(dd/ee_)
    v['loso_min_sigma']=float(np.nanmin(lo))
    # detrending sensitivity: other windows, raw SAP; in-transit centroid shift
    secs=load(tic); v['depth_by_window_ppm']={}
    for win in (0.3,0.8,1.2):
        T,F,_,_=prepare(secs,win,inj=inj,rot=rot if rot and power>0.2 and rot<2 else None); v['depth_by_window_ppm'][str(win)]=round(boxd(T,F,P,t0,dur)[0]*1e6)
    sh=[]
    for q in secs:
        xx=np.abs((q['t']-t0+.5*P)%P-.5*P); 
        for ax in ('cx','cy'):
            m=np.isfinite(q[ax]); I=m&(xx<dur/2); O=m&(xx>dur*.75)&(xx<dur*2)
            if I.sum()>20 and O.sum()>20: sh.append(((q[ax][I].mean()-q[ax][O].mean()),q[ax][O].std()/np.sqrt(I.sum())*3))
    v['centroid_shift_max_sigma']=float(max(abs(a/b) for a,b in sh)) if sh else None
    ex=tdur(P,s); v['dur_over_max_central']=dur/ex; v['rp_re']=float(np.sqrt(max(d,0))*s['rad']/0.009158)
    hr=[rot*a/b/P for a in (1,2,3,4) for b in (1,2,3,4,5,6)] if rot and power>0.05 else []; v['rotation_alias']=bool(any(abs(h-1)<0.01 for h in hr))
    flags=[]
    if v['odd_even_sigma']>3: flags.append('odd-even')
    if v['sec05_sigma']>4: flags.append('secondary')
    if v['max_other_phase_sigma']>0.7*d/e: flags.append('comparable dip at another phase')
    if -v['min_other_phase_sigma']>0.8*d/e: flags.append('comparable bump at another phase')
    if v['single_event_max_frac']>max(.5,2.5/len(E)): flags.append('one event dominates')
    if v['sector_chi2_red']>3: flags.append('sector-inconsistent depth')
    if v['loso_min_sigma']<5: flags.append('fails leave-one-sector-out')
    if v['rotation_alias']: flags.append('rotation alias')
    if v['dur_over_max_central']>1.6: flags.append('too long for orbit')
    if min(v['depth_by_window_ppm'].values())<0.5*d*1e6: flags.append('detrending-dependent')
    if v['frac_events_positive']<0.6: flags.append('events not consistently dimming')
    return dict(tic=tic,**{k:c[k] for k in('snr_white','snr_red','sde')},**v,flags=flags)
if __name__=='__main__':
    X=json.load(open(R/'results/search_raw.json')); ok=lambda c:c['snr_white']>=SW and c['snr_red']>=SR and c['n']>=NT
    J=[(x['tic'],c,x['rot_period_d'],x['rot_power']) for x in X if 'real' in x for c in x['real'] if ok(c)]
    I=[(x['tic'],round(c['P'],4),round(c['snr_white'],1),round(c['snr_red'],1)) for x in X if 'real' in x for c in x['inverted'] if ok(c)]
    print('stars searched',sum('real' in x for x in X),'errors',[x for x in X if 'error' in x]); print('real TCEs',len(J),'on',len({j[0] for j in J}),'stars; inverted TCEs',len(I),'on',len({i[0] for i in I}),'stars',I)
    with Pool(14) as p: V=p.map(vet,J,chunksize=1)
    V.sort(key=lambda v:(len(v['flags']),-v['snr_red'])); json.dump(dict(inverted_tces=I,tces=V),open(R/'results/vetting.json','w'),indent=1,default=float)
    for v in V: print(v['tic'],f"P={v['P']:.5f} d={v['depth_ppm']:.0f}ppm Rp={v['rp_re']:.2f} dur={v['dur_h']:.2f}h({v['dur_over_max_central']:.1f}) w/r={v['snr_white']:.1f}/{v['snr_red']:.1f} n={v['n_transits']} oe={v['odd_even_sigma']:.1f} sec={v['sec05_sigma']:.1f} other={v['max_other_phase_sigma']:.1f} loso={v['loso_min_sigma']:.1f} win={v['depth_by_window_ppm']}",v['flags'])
