"""Duong dong dien o muc the anode khong doi (0, 50, 77 mV), va gia tri khac tai 6 moc A123: dien ap cell lon nhat, qua the, tang nhiet uoc tinh; 23 bo: dong gioi han doan voi MOT nguong rieng cua tung bo"""
import sys;sys.path.insert(0,'.')
import warnings;warnings.filterwarnings('ignore')
from bo_moi import *
import dfn
from amp20 import Ucell
from scipy.optimize import brentq
G=[chinh()]+nap8()[::3];PA=((.1,-20.),(.3,-10.),(.5,0.),(1.,10.),(2.,15.),(3.,25.))
def ev(z,C,T):
    p=dict(zip(RG,z))
    try:
        s,ph,v=dfn.charge(C,T,j0_an=p['j0'],Ea_an=p['Ea'],D=p['D']);i=int(np.argmin(ph));return (1e3*ph.min() if s[-1]>.795 else -300.,float(v.max()),float(1e3*(v-Ucell(s)).max()),float(s[i]))
    except Exception:return (-300.,np.nan,np.nan,np.nan)
def root(a):
    k,T,m=a
    try:return k,T,m,float(np.exp(brentq(lambda l:ev(G[k]['z'],float(np.exp(l)),T)[0]-m,np.log(.02),np.log(9.),xtol=.03)))
    except ValueError:return k,T,m,np.nan
def six(k):return [ev(G[k]['z'],C,T) for C,T in PA]
if __name__=='__main__':
    t=time.time()
    with mp.Pool(2) as p:
        S=np.array(p.map(six,range(len(G)),chunksize=1));mm=S[:,:,0].mean(1)
        R=p.map(root,[(0,T,m) for m in(0.,50.,float(mm[0])) for T in(-20.,-15.,-10.,-5.,0.,5.,10.,15.,20.,25.,30.)]+[(k,T,float(mm[k])) for k in range(1,len(G)) for C,T in PA],chunksize=2)
    pickle.dump((S,R),open('cache/neo7.pkl','wb'));print('bo chinh: the anode, dien ap max, qua the cell, SOC\n',S[0].round(3).T)
    print('khoang (max/min) qua cac moc: the anode',np.ptp(S[0,:,0]),'dien ap',np.ptp(S[0,:,1]),'qua the',np.ptp(S[0,:,2]))
    for m in sorted(set(r[2] for r in R[:33])):print('%.1f mV'%m,[(r[1],round(r[3],3)) for r in R[:33] if r[2]==m])
    c=np.array([q[0] for q in PA]);X=np.array([[r[3] for r in R[33+6*i:39+6*i]] for i in range(len(G)-1)])/c;print('ti so dong doan/bang, 23 bo: trung vi',np.nanmedian(X,0).round(2),'min',np.nanmin(X,0).round(2),'max',np.nanmax(X,0).round(2));print('sai so nhan trung vi',np.exp(np.nanmedian(np.abs(np.log(X)))).round(2),time.time()-t)
