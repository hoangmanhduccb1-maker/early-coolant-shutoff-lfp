"""Voi moi duong cong graphite: 6 moc AMP20 va so do nuoc lanh hon duoc phep (tat 180 s so voi lien tuc o 25 C), bo chinh va 23 bo. python3 neo5.py <duong cong>"""
import warnings;warnings.filterwarnings('ignore')
from curve_patch import *
import bo_moi as BM,multiprocessing as mp,pickle,time
from scipy.optimize import brentq
n=sys.argv[1];va(n);ALL=[BM.chinh()]+BM.nap8()[::3];PA=((.1,-20.),(.3,-10.),(.5,0.),(1.,10.),(2.,15.),(3.,25.))
lv=lambda M,t:np.clip((t-np.arange(M.nst)*M.dt)/M.dt,0,1)
def f(k):
    z=ALL[k]['z'];p=dict(zip(H.RG,z));kw=dict(j0_an=p['j0'],Ea_an=p['Ea'],D=p['D'])
    try:six=[1e3*dfn.charge(C,T,**kw)[1].min() for C,T in PA]
    except Exception:six=[np.nan]*6
    ra,rc=H.tab(p['j0'],p['Ea'],p['D']);M=V.may(dict(z=z,ra=ra,rc=rc));o=[]
    for T in(20.,25.,29.):
        a=V.simv(M,T+273.15,lv(M,840.));g=lambda x:V.simv(M,x+273.15,lv(M,180.))
        x=brentq(lambda x:g(x)[0]-a[0],T-15,T,xtol=.03);b=g(x);o.append((T-x,b[1]/a[1],a[0]))
    return k,six,o
if __name__=='__main__':
    t=time.time()
    with mp.Pool(2) as p:o=p.map(f,range(len(ALL)),chunksize=1)
    pickle.dump(o,open('cache/neo5_%s.pkl'%n,'wb'));S=np.array([q[1] for q in o]);E=np.array([q[2] for q in o]);print(n,'6 moc',S[0].round(1),'khoang',np.ptp(S[0]).round(1),'trung vi khoang',np.nanmedian(np.ptp(S,1)).round(1),'| dT 25C',E[0,1].round(2),E[1:,1,0].min().round(2),E[1:,1,0].max().round(2),'D',E[:,1,1].min().round(2),E[:,1,1].max().round(2),round(time.time()-t))
