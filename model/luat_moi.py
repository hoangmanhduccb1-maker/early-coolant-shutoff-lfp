"""Kiem lai quy tac t_tat=min(tau, t_sac/2) voi bo chinh moi (bo_moi.py), mo hinh 12 lop. Hai moc lao hoa: D=1, va D cua bom lien tuc o nuoc 10 C.
Moi ca: chinh nuoc vao tung lich de D bang moc. Luu cache/luat_moi.pkl"""
import sys;sys.path.insert(0,'.')
import warnings;warnings.filterwarnings('ignore')
import bo_moi as BM,day_1d as D1,ban_do as BD,pickle,time,os,dfn,numpy as np,multiprocessing as mp
from scipy.optimize import brentq
r=BM.chinh();z=dict(zip(BM.RG,r['z']))
def cot(a):
    T,c=a;s,ph,v=dfn.charge(c,T,j0_an=z['j0'],Ea_an=z['Ea'],D=z['D']);j=c*20/BD.A;return np.interp(BD.SG,s,(BD.Un(BD.xs(s))-ph)/j),np.interp(BD.SG,s,(v-BD.Ucell(s))/j)
def ca(a):
    TB,C,f,moc=a;BD.tabm=lambda j0:TB;M=BD.mm(0,C,f,nst=30,nx=8,ny=5,Rext=z['Rext']);S=D1.he(M,f);K,c,m,n,N=S;B=K.copy();B[-1,-1]+=m;ev=np.sort(1/np.linalg.eigvals(B/c[:,None]).real);tau=ev[-1];tc=.7*3600/C;rest=max(600.,6*tau);x=np.arange(0,31,2)/30;Y=[]
    D0=1. if moc is None else D1.chay(M,S,moc+273.15,np.ones(30),rest)[1]
    for u in x:
        g=np.clip(u*30-np.arange(30),0,1)
        h=lambda T:np.log(D1.chay(M,S,T,g,rest)[1]/D0);T=np.nan
        for lo in(272.,266.,260.,250.,235.):   # can duoi nang dan xuong lanh: duoi 5 C dien tro la ngoai suy
            if h(lo)<0:T=brentq(h,lo,318.,xtol=.03);break
        Y.append((T-273.15,)+D1.chay(M,S,T,g,rest) if T==T else (np.nan,)*7)
    return dict(a=(C,f,moc),x=x,Y=np.array(Y),tau=tau,th=tc/tau,D0=D0)
if __name__=='__main__':
    t=time.time()
    with mp.Pool(4) as p:
        o=p.map(cot,[(T,c) for T in BD.TM for c in BD.CM],chunksize=1);sh=(len(BD.TM),len(BD.CM),71);TB=tuple(np.moveaxis(np.array([q[i] for q in o]).reshape(sh),2,0) for i in(0,1))+(None,None)
        O=p.map(ca,[(TB,C,f,m) for m in(None,10.) for C in(2.,3.,4.,5.) for f in(.5,1.,1.5,2.,3.,4.)],chunksize=1)
    pickle.dump(O,open('cache/luat_moi.pkl','wb'));print(round(time.time()-t))
