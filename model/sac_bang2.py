"""Sac theo dong toi da cua bang A123 (noi suy theo nhiet do thap nhat cua cell): bom lien tuc, tat sau 180 s, khong bom; bo chinh va 68 bo; bo chinh them cac sai lech va duong bac thang co tre"""
import sys;sys.path.insert(0,'.')
from sac_bang import *
import time
P180=lambda t,*a:float(np.clip((180-t)/15.,0,1))
def f(a):
    k,T,kw,T0=a;M=may(ALL[k],**kw);return k,T,str(kw)+str(T0),[tuple(chay(M,T,g,T0=T0)[x] for x in('t','M','D','Tmax')) for g in((CONT,P180,OFF) if k==0 else (CONT,P180))]
if __name__=='__main__':
    t=time.time();J=[(k,T,{},None) for k in range(len(ALL)) for T in(5.,10.,15.,20.)]+[(0,10.,kw,T0) for kw,T0 in((dict(Q=.5),None),(dict(Q=2.),None),(dict(mep=0.),None),(dict(mep=25.),None),({},5.),({},20.),(dict(Ra=1.3,R=1.3),None))]
    with mp.Pool(2) as p:o=p.map(f,J,chunksize=4)
    pickle.dump(o,open('cache/sac_bang2.pkl','wb'));print(time.time()-t)
    for k,T,n,v in o:
        if k==0:print(T,n,[(round(x[0]/60,1),round(x[1],1),round(x[2]),round(x[3],1)) for x in v],'nhanh %.1f %%'%(100*(1-v[1][0]/v[0][0])))
    for T in(5.,10.,15.,20.):
        G=np.array([1-v[1][0]/v[0][0] for k,t_,n,v in o if t_==T and k>0])*100;Z=np.array([[v[0][0],v[1][0]] for k,t_,n,v in o if t_==T and k>0])/60;R=np.array([v[1][2]/v[0][2] for k,t_,n,v in o if t_==T and k>0]);print(T,'nhanh hon %% min/trung vi/max',np.percentile(G,[0,50,100]).round(1),'phut',np.median(Z,0).round(1),Z.min(0).round(1),Z.max(0).round(1),'lao hoa',np.percentile(R,[0,50,100]).round(2))
