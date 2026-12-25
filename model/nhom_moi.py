"""Lap lai nghien cuu voi nhom bo tham so MOI, doc lap voi nhom da dung de chon phuong an (hat giong khac, khoang Rext rong hon).
Loc: xa 4C tang 17 +- 1,5 C (Lin 2022), DCR 1,5-3 mOhm, khong ma o phep sac nhanh A123 ca 27 va 30 C (Ansean). Sau do thu lich bom o nuoc 29 C voi moi tinh huong trong vung.py"""
import doi_chieu_a123 as da
from vung import *
RM=dict(RG,Rext=(.2e-3,1.2e-3,0))
def loc(a):
    i,z=a;p=dict(zip(RG,z))
    try:
        d=dtable(None,Cs=(3.,4.,5.),Ts=(25.,35.,45.),j0_an=p['j0'],Ea_an=p['Ea'],D=p['D']);H=dis(d,4.,h=p['hair'],nx=10,ny=8,dt=15.,ent=p['ent'],Rext=p['Rext'],rcp=p['rcp'],SCu=5.84e7*p['cu']/2,SAl=3.69e7*p['al']/2)[2];k=np.argmax(H[:,3]<2.5) if (H[:,3]<2.5).any() else len(H)-1
        r=dict(z=z,rise=H[k,1],dcr=1e3*(np.interp(.5,SD,d[0][:,0,1])/A+p['Rext']))
        if abs(r['rise']-17)>1.5 or not 1.5<=r['dcr']<=3:return r
        r['m']=da.f(z)
        if min(r['m'][:2])<0:return r
        r['ra'],r['rc']=tab(p['j0'],p['Ea'],p['D']);return r
    except Exception as e:return dict(z=z,err=repr(e)[:150])
TS=(0.,180.,336.,840.)
def thu(a):
    k,r,t=a;kw,dT,ds,T0,ro=TH[t];M=may(r,**kw);o=[]
    for t1 in TS:o.append(simv(M,302.15+dT,np.maximum(lich(M,t1 if t1 in(0.,840.) else t1+ds),ro),T0+273.15 if T0 else None))
    return k,t,np.array(o)
if __name__=='__main__':
    t=time.time();n=int(sys.argv[1]);U=qmc.LatinHypercube(len(RM),seed=2027).random(n);Z=np.array([[lo*(hi/lo)**u if lg else lo+(hi-lo)*u for u,(lo,hi,lg) in zip(r,RM.values())] for r in U])
    with mp.Pool(int(sys.argv[2])) as p:
        R=p.map(loc,list(enumerate(Z)),chunksize=2);G=[r for r in R if 'ra' in r];print('%d bo, loi %d, qua nhiet va DCR %d, qua ca A123 %d; %.0f s'%(n,sum('err' in r for r in R),sum('m' in r for r in R),len(G),time.time()-t),flush=True)
        o={(k,s):v for k,s,v in p.imap_unordered(thu,[(k,r,s) for k,r in enumerate(G) for s in TH],chunksize=2)}
    pickle.dump((R,G,o,TS,list(TH)),open('cache/nhom_moi.pkl','wb'))
    for s in TH:
        X=np.array([o[k,s] for k in range(len(G))]);print('%-18s'%s,'bien nho nhat',np.round(X[:,:,0].min(0),1),'| so bo bi ma',(X[:,:,0]<0).sum(0),'| lieu max',np.round(X[:,:,1].max(0),2),'| tat 180 s hon lien tuc: nho nhat %.1f mV'%(X[:,1,0]-X[:,3,0]).min(),flush=True)
    print(round(time.time()-t))
