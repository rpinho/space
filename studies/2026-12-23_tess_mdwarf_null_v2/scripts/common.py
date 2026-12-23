import json, numpy as np
from pathlib import Path
from numba import njit
R=Path(__file__).resolve().parents[1]
SAMPLE=json.load(open(R/'results/sample.json')); STAR={s['tic']:s for s in SAMPLE}
BIN=6/1440.
def load(tic):
    """per-sector raw arrays: list of dicts (t,f normalised,sap,cx,cy)"""
    out=[]
    for p in sorted((R/'data/lc').glob(f'{tic}_s*.npz')):
        d=np.load(p); ok=(d['q']==0)&np.isfinite(d['t'])&np.isfinite(d['f'])
        if ok.sum()<3000: continue
        m=np.median(d['f'][ok])
        if not m>0: continue
        out.append(dict(sec=int(p.stem.split('_s')[1]),t=d['t'][ok],f=d['f'][ok]/m,sap=d['sap'][ok]/np.nanmedian(d['sap'][ok]),cx=d['cx'][ok],cy=d['cy'][ok],crowd=float(d['crowd'])))
    return out
def transit(t,P,t0,dur,depth):
    """trapezoid with 15% ingress/egress; negative depth allowed"""
    x=np.abs((t-t0+0.5*P)%P-0.5*P); h=dur/2; g=0.15*dur
    return 1-depth*np.clip((h-x)/g,0,1)
def binlc(t,f):
    k=np.floor(t/BIN).astype(int); k0=k.min(); n=k.max()-k0+1
    c=np.bincount(k-k0,minlength=n); s=np.bincount(k-k0,weights=f,minlength=n); st=np.bincount(k-k0,weights=t,minlength=n); g=c>=2
    return st[g]/c[g],s[g]/c[g]
def deflare(t,f):
    """drop flare points (>3.5 sigma above a 1.5 h running median) at 2-min, before binning"""
    from scipy.ndimage import median_filter
    r=f-median_filter(f,45,mode='nearest'); s=1.4826*np.median(np.abs(r-np.median(r))); up=r>3.5*s
    up=up|np.roll(up,1)|np.roll(up,-1); return t[~up],f[~up]
def rotation(t,f):
    from astropy.timeseries import LombScargle
    ff=np.linspace(1/12.,1/0.1,6000); p=LombScargle(t,f).power(ff); i=np.argmax(p); return 1/ff[i],float(p[i])
def flatten_sector(t,f,win):
    from wotan import flatten
    fl=flatten(t,f,method='biweight',window_length=win,edge_cutoff=0.1,break_tolerance=0.3,cval=5.0)
    return fl
def harmonic(t,f,P,nh=6,chunk=5.0):
    """robust per-5-d-chunk Fourier model of a fast rotator (P<2 d), returned as f/model"""
    out=f.copy(); n=max(1,int(round((t[-1]-t[0])/chunk))); k=np.minimum(((t-t[0])/(t[-1]-t[0])*n).astype(int),n-1)
    for q in range(n):
        m=k==q
        if m.sum()<200: continue
        x=t[m]-t[m].mean(); A=np.column_stack([x**j for j in range(3)]+[g(2*np.pi*h*x/P) for h in range(1,nh+1) for g in (np.sin,np.cos)]); w=np.ones(len(x),bool)
        for _ in range(4):
            c=np.linalg.lstsq(A[w],f[m][w],rcond=None)[0]; r=f[m]-A@c; sg=1.4826*np.median(np.abs(r[w])); w=np.abs(r)<3*sg
        out[m]=f[m]/(A@c)
    return out
def prepare(secs,win,inj=None,rot=None):
    T=[];F=[];W=[];S=[]
    for s in secs:
        f=s['f'] if inj is None else s['f']*transit(s['t'],*inj)
        t,f=deflare(s['t'],f); t,f=binlc(t,f)
        if rot: f=harmonic(t,f,rot)
        fl=flatten_sector(t,f,win); g=np.isfinite(fl); t=t[g]; fl=fl[g]
        if len(t)<500: continue
        r=fl-np.median(fl); sig=1.4826*np.median(np.abs(r)); g=r<4*sig; t=t[g]; r=r[g]
        # mask 0.5 d blocks with > 2x sector scatter (scattered light, momentum dumps)
        b=np.floor(t/0.5).astype(int); bad=np.zeros(len(t),bool)
        for q in np.unique(b):
            m=b==q
            if 1.4826*np.median(np.abs(r[m]-np.median(r[m])))>2*sig: bad|=m
        T.append(t[~bad]);F.append(r[~bad]);W.append(np.full((~bad).sum(),1/sig**2));S.append(np.full((~bad).sum(),s['sec']))
    return map(np.concatenate,(T,F,W,S))
def tdur(P,s):  # central circular transit duration [d]
    a=(s['mass']*(P/365.25)**2)**(1/3)*215.03/s['rad']; return P/np.pi/a
@njit(fastmath=True,cache=True)
def bls(t,wy,w,periods,durs):
    n=len(t); snr=np.zeros(len(periods)); t0=np.zeros(len(periods)); bd=np.zeros(len(periods)); dep=np.zeros(len(periods)); W=w.sum()
    a=np.zeros(20000); b=np.zeros(20000)
    for i in range(len(periods)):
        P=periods[i]; nb=int(P/(durs[i]/4)); nb=min(max(nb,8),19990); a[:nb+8]=0; b[:nb+8]=0; fr=1/P
        for j in range(n):
            x=t[j]*fr; k=int((x-np.floor(x))*nb); a[k]+=wy[j]; b[k]+=w[j]
        for k in range(8): a[nb+k]=a[k]; b[nb+k]=b[k]
        for L in (2,3,4,6):
            sa=0.;sb=0.
            for k in range(L): sa+=a[k]; sb+=b[k]
            for k in range(nb):
                if sb>0:
                    d=-sa/sb; q=d*np.sqrt(sb/(1-min(sb/W,0.9)))
                    if q>snr[i]: snr[i]=q;t0[i]=(k+L/2)/nb*P;bd[i]=L*P/nb;dep[i]=d
                sa+=a[k+L]-a[k]; sb+=b[k+L]-b[k]
    return snr,t0,bd,dep
def grid(T,s,lo=0.3,hi=15.0,os=1.0):
    f=[1/lo]
    while f[-1]>1/hi: f.append(f[-1]-tdur(1/f[-1],s)/(T*os))
    return 1/np.array(f)
def events(t,r,P,t0,dur):
    """per-transit depth and point counts"""
    n=np.round((t-t0)/P).astype(int); x=np.abs(t-t0-n*P); m=x<dur/2; o=(x>dur*0.75)&(x<dur*2.5); E=[]
    for k in np.unique(n[m]):
        i=m&(n==k); j=o&(n==k)
        if i.sum()>=max(2,0.5*dur/BIN) and j.sum()>=3: E.append((k,np.mean(r[j])-np.mean(r[i]),i.sum()))
    return np.array(E) if E else np.zeros((0,3))
