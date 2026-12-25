"""Hieu chuan: 160 bo tham so (Latin hypercube) -> thu lai phep xa 4C da do (Lin 2022) va DCR nha san xuat; luu bang dien tro de toi uu"""
import sys;sys.path.insert(0,'.')
import pickle,time,numpy as np,multiprocessing as mp
from scipy.stats import qmc
from amp20 import *
import dfn
RG=dict(j0=(1,4,1),Ea=(30e3,75e3,0),D=(1e-14,5e-14,1),Rext=(.2e-3,.8e-3,0),kpad=(2,4,0),kz=(.45,.60,0),rcp=(2.2e6,2.45e6,0),h=(550,850,0),cu=(8e-6,14e-6,0),al=(12e-6,20e-6,0),Q=(.4,.6,0),ent=(.7,1.3,0),hair=(10,14,0))
T5=np.arange(5,56,10.);C3=np.array([1.,2.,3.,4.])
def tab(j0,Ea,D):
    a=np.zeros((71,len(T5),len(C3)));b=a.copy()
    for i,T in enumerate(T5):
        for l,c in enumerate(C3):
            s,ph,v=dfn.charge(c,T,j0_an=j0,Ea_an=Ea,D=D);j=c*20/A;a[:,i,l]=np.interp(SG,s,(Un(xs(s))-ph)/j);b[:,i,l]=np.interp(SG,s,(v-Ucell(s))/j)
    return a,b
def model(p,ra,rc,nx=10,ny=6,dt=30.,C=3.):
    kw=dict(ONE,C=C,Rext=p['Rext'],kpad=p['kpad'],kz=p['kz'],rcp=p['rcp'],h=p['h'],SCu=5.84e7*p['cu']/2,SAl=3.69e7*p['al']/2,Q=p['Q']/6e4,ent=p.get('ent',1.))
    M=Cell((np.zeros((71,len(TG),len(CG))),)*2,nx=nx,ny=ny,dt=dt,**kw);fa,fc=(RGI((SG,T5,C3),np.log(np.maximum(q,1e-6)),bounds_error=False,fill_value=None) for q in(ra,rc))
    def res(s,T,j):
        X=np.c_[np.clip(s,.1,.8),T-273.15,np.abs(j)/M.p['qA']];return np.exp(fa(X)),np.exp(fc(X))+M.p['Rext']*A
    M.res=res;M.p['rscale']=1.;r0=M.rtim(1.);M.p['rscale']=1+(1e-3/p['kpad']-1e-3/3)/float(np.mean(r0));return M
def one(a):
    i,z=a;p=dict(zip(RG,z))
    try:
        ra,rc=tab(p['j0'],p['Ea'],p['D']);d=dtable(None,Cs=(3.,4.,5.),Ts=(25.,35.,45.),j0_an=p['j0'],Ea_an=p['Ea'],D=p['D'])
        x=dis(d,4.,h=p['hair'],nx=10,ny=8,dt=15.,ent=p['ent'],Rext=p['Rext'],rcp=p['rcp'],SCu=5.84e7*p['cu']/2,SAl=3.69e7*p['al']/2);H=x[2];k=np.argmax(H[:,3]<2.5) if (H[:,3]<2.5).any() else len(H)-1
        M=model(p,ra,rc);th=[brentq(lambda T:sim(M,T+273.15,ts,rest=0)['marg'],-15,60,xtol=.1) for ts in(1.,.4,0.)]
        dcr=1e3*(np.interp(.5,SD,d[0][:,0,1])/A+p['Rext'])
        return dict(i=i,z=z,rise=H[k,1],spread=H[k,2],socend=H[k,0],dcr=dcr,th=th,ra=ra,rc=rc)
    except Exception as e:return dict(i=i,z=z,err=repr(e)[:150])
if __name__=='__main__':
    t=time.time();n=int(sys.argv[1]);U=qmc.LatinHypercube(len(RG),seed=2).random(n);Z=np.array([[lo*(hi/lo)**u if lg else lo+(hi-lo)*u for u,(lo,hi,lg) in zip(r,RG.values())] for r in U]);R=[]
    with mp.Pool(4) as P_:
        for r in P_.imap_unordered(one,list(enumerate(Z)),chunksize=1):
            R.append(r)
            if len(R)%20==0:pickle.dump(R,open('cache/hc.pkl','wb'));print(len(R),round(time.time()-t),flush=True)
    pickle.dump(R,open('cache/hc.pkl','wb'));print('loi',[r['err'] for r in R if 'err' in r][:3])
