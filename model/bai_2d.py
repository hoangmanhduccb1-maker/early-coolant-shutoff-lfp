"""Moi so 2D cua bai voi bo chinh moi va cac bo khop (bo_moi.py). python3 bai_2d.py <viec>; luu cache/bai_<viec>.pkl"""
import sys;sys.path.insert(0,'.')
import warnings;warnings.filterwarnings('ignore')
from bo_moi import *
import itertools
V_=sys.argv[1] if __name__=='__main__' else ''
r0=chinh();G=nap8();ALL=[r0]+G
TI=(5.,10.,15.,20.,25.,29.,33.);TO=(0.,60.,120.,180.,240.,336.,504.,672.,840.)
lv=lambda M,t:np.clip((t-np.arange(M.nst)*M.dt)/M.dt,0,1)
def quet(a):
    """M,D,Tmax,vi tri min cho moi thoi diem tat; roi nuoc vao va M khi D bang bom lien tuc"""
    k,T=a;M=may(ALL[k]);X=np.array([simv(M,T+273.15,lv(M,t)) for t in TO]);e=[]
    for t in(0.,180.):
        try:x=brentq(lambda x:np.log(simv(M,x+273.15,lv(M,t))[1]/X[-1,1]),T-22,T+3,xtol=.02);e.append((x,simv(M,x+273.15,lv(M,t))[0]))
        except ValueError:e.append((np.nan,)*2)
    return k,T,X,e
def huong(a):
    k,n,T=a;kw,dT,ds,T0,ro=TH[n];M=may(ALL[k],**kw);return k,n,T,np.array([simv(M,T+dT+273.15,np.maximum(lv(M,t if t in(0.,840.) else t+ds),ro),None if T0 is None else T0+273.15) for t in(180.,840.)])
def lich128(a):
    """bat/tat theo 7 doan 10% SOC, D bang bom lien tuc o nuoc T"""
    T,i=a;b=np.array([i>>k&1 for k in range(7)]);M=may(r0);g=np.repeat(b,-(-M.nst//7))[:M.nst].astype(float);D0=simv(M,T+273.15,np.ones(M.nst))[1]
    x=brentq(lambda x:np.log(simv(M,x+273.15,g)[1]/D0),T-22,T+8,xtol=.01);return T,i,b,x,simv(M,x+273.15,g)[0]
def nguong(a):
    """nuoc vao de M=0 (bom lien tuc), theo C; ngoai bang <5 C la ngoai suy"""
    C,=a;M=may(r0,C=C);n=M.nst;return C,[brentq(lambda T:simv(M,T+273.15,np.ones(n)*u)[0],-35,40,xtol=.05) for u in(1.,0.)]
def luoi(a):
    T,nx,ny,dt,ts=a;z=dict(zip(RG,r0['z']));M=model(z,r0['ra'],r0['rc'],nx=nx,ny=ny,dt=dt);return a,simv(M,T+273.15,lv(M,ts))[:3]
if __name__=='__main__':
    t=time.time()
    J=dict(quet=(quet,[(k,T) for k in range(len(ALL)) for T in TI]),huong=(huong,[(k,n,T) for k in range(len(ALL)) for n in TH for T in(10.,29.)]),lich=(lich128,[(T,i) for T in(10.,29.) for i in range(128)]),nguong=(nguong,[(c,) for c in(1.,2.,3.,4.)]),
      luoi=(luoi,[(T,)+g+(ts,) for T in(10.,29.) for g in((10,6,30.),(20,30,15.),(20,12,7.5),(40,30,7.5)) for ts in(180.,840.)]))[V_]
    with mp.Pool(4) as p:o=p.map(J[0],J[1],chunksize=1)
    pickle.dump(o,open('cache/bai_%s.pkl'%V_,'wb'));print(V_,round(time.time()-t))
