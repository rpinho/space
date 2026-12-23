import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from common import *
V=json.load(open(R/'results/vetting.json'))['tces']
pick=[]; seen=set()
for v in V:
    if v['tic'] in (75160399,247463344,58998044,391039604) and v['tic'] not in seen: seen.add(v['tic']); pick.append(v)
fig,ax=plt.subplots(len(pick),2,figsize=(14,3.2*len(pick)))
for a,v in zip(ax,pick):
    z=np.load(R/f"data/lc/flat_{v['tic']}.npz"); t,r=z['t'],z['r']; P=v['P']; t0=v['t0_btjd']; dur=v['dur_h']/24
    x=(t-t0+.5*P)%P-.5*P; m=np.abs(x)<8*dur; a[0].plot(x[m]*24,r[m]*1e6,'.',ms=2,c='0.7'); b=np.arange(-8*dur,8*dur,dur/4); k=np.digitize(x[m],b)
    c=[(b[i-1]+dur/8,r[m][k==i].mean()) for i in range(1,len(b)) if (k==i).sum()>3]; c=np.array(c); a[0].plot(c[:,0]*24,c[:,1]*1e6,'o-',c='C3',ms=4); s=np.std(r[m])*1e6; a[0].set_ylim(-3*s,3*s); a[0].axvspan(-dur*12,dur*12,alpha=.15); a[0].set_title(f"TIC {v['tic']} P={P:.4f} d, folded"); a[0].set_xlabel('h'); a[0].set_ylabel('ppm')
    E=events(t,r,P,t0,dur); a[1].plot(E[:,0],E[:,1]*1e6,'o'); a[1].axhline(v['depth_ppm'],c='C3'); a[1].axhline(0,c='k',lw=.5); a[1].set_title('depth of each event (ppm)')
    print(v['tic'],round(P,5),'ppm by sector',v['per_sector_ppm'],'chi2r',round(v['sector_chi2_red'],1),'events',(E[:,1]*1e6).round().astype(int).tolist()[:20])
plt.tight_layout(); plt.savefig(R/'plots/top_tces.png',dpi=70)
d=np.load(R/'data/lc/flat_58998044.npz'); i=np.argsort(d['r'])[:12]; print('58998044 deepest pts',[(round(float(d['t'][k]),3),int(d['r'][k]*1e6),int(d['sec'][k])) for k in sorted(i)])
