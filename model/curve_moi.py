"""Duong cong graphite: bo chinh va moi bo dat, tinh lai bang dien tro voi tung duong cong; thu lai sac nhanh A123 (27, 30 C) va ma o 1C -20 C; M o nuoc 10 va 29 C (tat 180 s, lien tuc). python3 curve_moi.py <duong cong>"""
import warnings;warnings.filterwarnings('ignore')
from curve_patch import *
import bo_moi as BM,multiprocessing as mp,pickle,time
n=sys.argv[1];va(n);ALL=[BM.chinh()]+BM.nap8()[::3]   # cu 3 bo lay 1, xep theo dien tro anode
lv=lambda M,t:np.clip((t-np.arange(M.nst)*M.dt)/M.dt,0,1)
def f(k):
    z=ALL[k]['z'];p=dict(zip(H.RG,z));ra,rc=H.tab(p['j0'],p['Ea'],p['D']);M=V.may(dict(z=z,ra=ra,rc=rc));return k,DA.f(z),[[float(V.simv(M,T+273.15,lv(M,t))[0]) for t in(180.,840.)] for T in(10.,29.)]
if __name__=='__main__':
    t=time.time();o=[]
    with mp.Pool(4) as p:
        for q in p.imap(f,range(len(ALL)),chunksize=1):o.append(q);print(q[0],round(time.time()-t),flush=True)
    pickle.dump(o,open('cache/cm_%s.pkl'%n,'wb'));print(n,len(o),round(time.time()-t))
