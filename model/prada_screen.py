"""Sang loc 240 bo tham so moi voi dai mo rong: j0 1..22 lan Chen 2020 (0,34..7,5 A/m2 o 50%), D anode 3e-15..5e-14 (3e-15 la gia tri Prada 2013).
Loc nhu nhom_moi.py. Moi bo qua: bien o 29 C (tat 180 s, lien tuc), loi ich o cung lao hoa D=1 (tun), dien tro chuyen dien tich anode cua cell 2,3 Ah o 20 C.
Dau ra cache/prada_screen.pkl"""
import sys;sys.path.insert(0,'.')
import warnings;warnings.filterwarnings('ignore')
import nhom_moi as NM
from nhom_moi import *
from toi_uu import tun
import pybamm
RM=dict(NM.RM,j0=(1,22,1),D=(3e-15,5e-14,1))
def rct(z,T=293.15):
    """RT/(F i0 S) cua anode, cell 2,3 Ah: S=3 eps delta A/R; i0 dang Chen o 50% SOC cua cell"""
    p=dict(zip(RM,z));x=xs(.5);i0=p['j0']*6.48e-7*1200**.5*30555*(x*(1-x))**.5*np.exp(p['Ea']/8.314462*(1/298.15-1/T));S=3*.58*34e-6*.18/5e-6
    return 1e3*8.314462*T/96485.33/(i0*S),i0
def job(a):
    r=loc(a);r['rct'],r['i0_20C']=rct(a[1])
    if 'ra' in r:
        try:
            r['q']=thu((0,r,'chuan'))[2];M=may(r);r['cung']=[tun(M,lich(M,t)) for t in(180.,840.)]
        except Exception as e:r['err2']=repr(e)[:150]
    return r
if __name__=='__main__':
    t=time.time();n=240;U=qmc.LatinHypercube(len(RM),seed=2031).random(n);Z=[[lo*(hi/lo)**u if lg else lo+(hi-lo)*u for u,(lo,hi,lg) in zip(r,RM.values())] for r in U];R=[]
    with mp.Pool(4) as p:
        for r in p.imap_unordered(job,list(enumerate(Z)),chunksize=1):
            R.append(r)
            if len(R)%40==0:pickle.dump(R,open('cache/prada_screen.pkl','wb'));print(len(R),sum('ra' in x for x in R),round(time.time()-t),flush=True)
    pickle.dump(R,open('cache/prada_screen.pkl','wb'))
