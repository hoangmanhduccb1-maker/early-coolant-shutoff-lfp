"""Bang 16 so tay A123 (AMP20M1HD-A, dong sac lien tuc toi da, SOC 0-90%): 0,1C/-20, 0,3C/-10, 0,5C/0, 1C/10, 2C/15, 3C/25 C. The anode nho nhat cua DFN dang nhiet tai cac diem do, cho bo chinh va 68 bo; SOC 10->80 va 10->90%"""
import sys;sys.path.insert(0,'.')
import warnings;warnings.filterwarnings('ignore')
from bo_moi import *
import dfn
ALL=[chinh()]+nap8();PT=((.1,-20.),(.3,-10.),(.5,0.),(1.,10.),(2.,15.),(3.,25.))
GR=[(c,T) for c in(.1,.3,.5,1.,2.,3.) for T in(-20.,-10.,0.,10.,15.,25.)]
def f(a):
    k,(C,T)=a;p=dict(zip(RG,ALL[k]['z']))
    try:s,ph,v=dfn.charge(C,T,s1=.9,j0_an=p['j0'],Ea_an=p['Ea'],D=p['D'])
    except Exception as e:return k,C,T,np.nan,np.nan
    return k,C,T,1e3*ph[s<=.8001].min(),(1e3*ph.min() if s[-1]>.895 else np.nan)
if __name__=='__main__':
    t=time.time();J=[(k,q) for k in range(len(ALL)) for q in PT]+[(0,q) for q in GR if q not in PT]
    with mp.Pool(4) as p:o=p.map(f,J,chunksize=2)
    pickle.dump(o,open('cache/neo2.pkl','wb'));d={q[:3]:q[3:] for q in o}
    for i in(0,1):
        A_=np.array([[d[k,c,T][i] for c,T in PT] for k in range(len(ALL))]);print('SOC',(80,90)[i],'chinh',A_[0].round(1));print('trung vi',np.nanmedian(A_[1:],0).round(1),'min',np.nanmin(A_[1:],0).round(1),'max',np.nanmax(A_[1:],0).round(1));r=np.nanmax(A_,1)-np.nanmin(A_,1);print('khoang',np.nanpercentile(r,[0,50,100]).round(1))
        print(np.array([[d[0,c,T][i] for T in(-20.,-10.,0.,10.,15.,25.)] for c in(.1,.3,.5,1.,2.,3.)]).round(0))
    print(time.time()-t)
