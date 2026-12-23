"""Blind BLS (0.3-15 d) on real and sign-inverted flux for every star. Inverted flux = empirical false-alarm distribution."""
import json, sys, time, warnings, numpy as np
from multiprocessing import Pool
from common import *
warnings.filterwarnings('ignore')
def red(t,r,w,P,t0,dur,sec):
    """red-noise-aware SNR: scatter of random same-duration box means, per sector, combined over the observed transits"""
    E=events(t,r,P,t0,dur)
    if len(E)<3: return dict(n=len(E),snr_red=0.,depth=0.,maxfrac=1.)
    k=np.floor(t/dur).astype(int); u,inv=np.unique(k,return_inverse=True); c=np.bincount(inv); m=np.bincount(inv,weights=r)/c; g=c>=max(2,0.5*dur/BIN)
    s=1.4826*np.median(np.abs(m[g]-np.median(m[g]))); d=np.median(E[:,1]); mean=np.mean(E[:,1])
    con=np.clip(E[:,1],0,None); return dict(n=len(E),depth=float(mean),depth_med=float(d),snr_red=float(mean/s*np.sqrt(len(E))/1.05),maxfrac=float(con.max()/con.sum()) if con.sum()>0 else 1.)
def peaks(t,r,w,sec,s,sign,ntop=5):
    y=sign*r; T=t.max()-t.min(); P=grid(T,s); d=np.array([tdur(p,s) for p in P])
    snr,t0,bd,dep=bls(t-t[0],w*y,w,P,d)
    # SDE against a running median in log period
    med=np.median(snr); mad=1.4826*np.median(np.abs(snr-med)); out=[]; use=snr.copy()
    for _ in range(ntop):
        i=int(np.argmax(use)); 
        if use[i]<=0: break
        c=dict(P=float(P[i]),t0=float(t0[i]+t[0]),dur=float(bd[i]),snr_white=float(snr[i]),sde=float((snr[i]-med)/mad)); c.update(red(t,y,w,c['P'],c['t0'],c['dur'],sec)); out.append(c)
        for h in (1,2,.5,3,1/3.,1.5,2/3.): use[np.abs(P/(c['P']*h)-1)<0.003]=0
    return out,len(P)
def run(tic):
    a=time.time(); s=STAR[tic]; secs=load(tic)
    if len(secs)<2: return dict(tic=tic,error=f'{len(secs)} usable sectors')
    rot=[rotation(*binlc(x['t'],x['f'])) for x in secs]; best=max(rot,key=lambda z:z[1]); amp=float(np.median([np.percentile(x['f'],95)-np.percentile(x['f'],5) for x in secs]))
    win=float(np.clip(best[0]/3,0.25,0.6)) if best[1]>0.2 else 0.6
    rp=best[0] if best[1]>0.2 and best[0]<2 else None
    if rp: win=0.5
    t,r,w,sec=prepare(secs,win,rot=rp); real,n=peaks(t,r,w,sec,s,1); inv,_=peaks(t,r,w,sec,s,-1)
    np.savez(R/f'data/lc/flat_{tic}.npz',t=t,r=r,w=w,sec=sec)
    return dict(tic=tic,sectors=sorted(set(int(i) for i in sec)),rot_period_d=best[0],rot_power=best[1],amp_5_95=amp,window_d=win,harmonic_model=bool(rp),noise_ppm_6min=float(1e6/np.sqrt(np.median(w))),n_periods=n,npts=len(t),real=real,inverted=inv,sec=round(time.time()-a,1))
if __name__=='__main__':
    ids=[int(x) for x in sys.argv[1:]] or [s['tic'] for s in SAMPLE]
    bls(np.arange(10.),np.ones(10),np.ones(10),np.array([1.]),np.array([.1]))
    out=[]
    with Pool(14) as p:
        for x in p.imap_unordered(run,ids):
            out.append(x); print(x['tic'],x.get('error') or f"{x['sec']}s nP={x['n_periods']} npt={x['npts']} noise={x['noise_ppm_6min']:.0f} rot={x['rot_period_d']:.2f} | "+' '.join(f"{c['P']:.4f}:{c['snr_white']:.1f}/{c['snr_red']:.1f}/{c['n']}" for c in x['real'][:3])+' | inv '+' '.join(f"{c['P']:.3f}:{c['snr_white']:.1f}/{c['snr_red']:.1f}" for c in x['inverted'][:2]),flush=True)
    if len(sys.argv)==1: json.dump(out,open(R/'results/search_raw.json','w'),indent=1)
