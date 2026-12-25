"""(A) 58 bo khong loc tro khang tai 6 moc AMP20; (B) bo chinh va 68 bo tai 6 moc cua cell 26650; (C) luoi 26650, bo chinh; (D) dong gioi han mo hinh du doan voi mot nguong duy nhat"""
import sys;sys.path.insert(0,'.')
import warnings;warnings.filterwarnings('ignore')
from bo_moi import *
import dfn,pybamm,doi_chieu_a123 as DA
from scipy.optimize import brentq
G8=[chinh()]+nap8();OLD=[r for r in pickle.load(open('cache/prada_screen.pkl','rb')) if 'q' in r and r['m'][2]<0]
PA=((.1,-20.),(.3,-10.),(.5,0.),(1.,10.),(2.,15.),(3.,25.));PB=((1.2,-20.),(2.,-10.),(3.2,0.),(5.2,10.),(7.6,15.),(10.,25.))
TS=(-20.,-10.,0.,10.,15.,25.)
def an(z,C,T,cell):
    p=dict(zip(RG,z));kw=dict(j0_an=p['j0'],Ea_an=p['Ea'],D=p['D'])
    try:
        if cell=='A':
            s,ph,v=dfn.charge(C,T,**kw)
        else:
            q=dfn.params(h_scale=1.,**kw);x=lambda s:.81-.79*(1-s);y=lambda s:.0038+(1-s)*(.79*30555*.58*34)/(22806*.374*80);T=T+273.15
            q.update({"Electrode height [m]":DA.S26,"Ambient temperature [K]":T,"Initial temperature [K]":T,"Current function [A]":-C*20,"Initial concentration in negative electrode [mol.m-3]":x(.1)*30555,"Initial concentration in positive electrode [mol.m-3]":y(.1)*22806})
            o=pybamm.Simulation(pybamm.lithium_ion.DFN(),parameter_values=q,solver=pybamm.IDAKLUSolver()).solve(np.linspace(0,2520/C,71));ph=o[DA.V_].entries;s=.1+C*o.t/3600;ph=ph if ph.ndim==1 else ph[-1]
        return (1e3*ph.min(),float(s[-1]))
    except Exception as e:return (np.nan,0.)
def f(a):
    n,z,C,T,c=a;return n,C,T,c,an(z,C,T,c)
def root(a):
    z,T,c,m=a
    h=lambda lc:(lambda r:(r[0] if r[0]==r[0] and r[1]>.795 else -300.))(an(z,float(np.exp(lc)),T,c))-m
    return T,c,float(np.exp(brentq(h,np.log(.02),np.log(12.),xtol=.02)))
if __name__=='__main__':
    t=time.time();J=[('old%d'%i,r['z'],C,T,'A') for i,r in enumerate(OLD) for C,T in PA]+[('n%d'%i,r['z'],C,T,'B') for i,r in enumerate(G8) for C,T in PB]+[('luoi',G8[0]['z'],C,T,'B') for C in(1.2,2.,3.2,5.2,7.6,10.) for T in TS]
    with mp.Pool(2) as p:
        o=p.map(f,J,chunksize=2);pickle.dump(o,open('cache/neo4.pkl','wb'));d={}
        for n,C,T,c,v in o:d.setdefault(n,[]).append(v[0])
        X=np.array([v for k,v in d.items() if k[:3]=='old']);r=np.ptp(X,1);print('khong loc tro khang:',len(X),'trung vi',np.nanmedian(X,0).round(1),'khoang',np.nanpercentile(r,[0,25,50,75,100]).round(1))
        X=np.array([v for k,v in d.items() if k[0]=='n']);print('26650 chinh',X[0].round(1),'trung vi 68',np.nanmedian(X[1:],0).round(1));print(np.array(d['luoi']).reshape(6,6).round(0),flush=True)
        ma=np.mean([an(G8[0]['z'],C,T,'A')[0] for C,T in PA]);mb=np.median(X[0]);print('nguong',ma,mb)
        R=p.map(root,[(G8[0]['z'],T,'A',ma) for T in TS]+[(G8[0]['z'],T,'B',mb) for T in TS],chunksize=1)
    pickle.dump((o,ma,mb,R),open('cache/neo4.pkl','wb'))
    for (T,c,C),(ct,_) in zip(R,PA+PB):print(c,T,'du doan %.2fC bang %.2fC ti so %.2f'%(C,ct,C/ct))
    print(time.time()-t)
