"""So do nuoc duoc phep lanh hon khi tat bom som, o cung bien M voi bom lien tuc (nuoc 25 C): thay lan luot tung dieu kien, bo chinh.
Cot: dT_eq; ti le lao hoa D_tat/D_lt; chenh nhiet TB cell cung nuoc tai luc M nho nhat; M"""
import sys;sys.path.insert(0,'.')
import warnings;warnings.filterwarnings('ignore')
import bo_moi as BM,vung as V,hieu_chuan as H,dyn,numpy as np,pickle,multiprocessing as mp,time
from scipy.optimize import brentq
R0=BM.chinh();RG=BM.RG
def lv(M,t):return np.clip((t-np.arange(M.nst)*M.dt)/M.dt,0,1)
def ca(a):
    n,kw,zz,T0,ts,ro,T=a;r=dict(R0);z=dict(zip(RG,r['z']));z.update({k:z[k]*v for k,v in zz.items()});r['z']=[z[k] for k in RG];M=V.may(r,**kw);tc=M.nst*M.dt;X0=T0+273.15 if T0 is not None else None
    a=V.simv(M,T+273.15,np.ones(M.nst),X0);h=lambda x:V.simv(M,x+273.15,np.maximum(lv(M,ts*tc),ro),X0)
    b0=h(T);x=brentq(lambda x:h(x)[0]-a[0],T-22,T+3,xtol=.03);b=h(x);return n,T-x,b[1]/a[1],b0[0]-a[0],a[0],b0[2]-a[2],a[1],b[1]
E=3/14
J=[('chuan',{},{},None,E,0,25.)]+[('tat %d s'%s,{},{},None,s/840,0,25.) for s in(0,60,120,240,336,504)]+[('ro 5%%',{},{},None,E,.05,25.),('luu luong x0,5',dict(Q=.5),{},None,E,0,25.),('luu luong x2',dict(Q=2.),{},None,E,0,25.),
 ('dem x0,33',{},dict(kpad=1/3),None,E,0,25.),('dem x3',{},dict(kpad=3.),None,E,0,25.),('kz x0,7',{},dict(kz=.7),None,E,0,25.),('kz x1,5',{},dict(kz=1.5),None,E,0,25.),('rcp x1,1',{},dict(rcp=1.1),None,E,0,25.),
 ('R x1,3',dict(Ra=1.3,R=1.3),{},None,E,0,25.),('R x1,6',dict(Ra=1.6,R=1.6),{},None,E,0,25.),('chi R cell x1,3',dict(R=1.3),{},None,E,0,25.),('2C',dict(C=2.),{},None,E,0,25.),('2,5C',dict(C=2.5),{},None,E,0,25.),('3,5C',dict(C=3.5),{},None,E,0,25.),('4C',dict(C=4.),{},None,E,0,25.),
 ('cell dau 15',{},{},15.,E,0,25.),('cell dau 25 co dinh',{},{},25.,E,0,25.),('cell dau 35',{},{},35.,E,0,25.),('mep 0 C',dict(mep=0.),{},None,E,0,25.),('mep 40 C',dict(mep=40.),{},None,E,0,25.)]
if __name__=='__main__':
    t=time.time()
    with mp.Pool(4) as p:o=p.map(ca,J,chunksize=1)
    pickle.dump(o,open('cache/neo6.pkl','wb'));print(time.time()-t)
    for q in o:print('%-22s dTeq %.2f  D ti le %.3f  loi mV %.1f  M %.1f  dTmax %.2f  D %.3f -> %.3f'%q)
