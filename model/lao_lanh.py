"""Lao hoa khi cell lanh hon 15 C (ngoai vung 15-60 C cua Wang 2011): giu toc do khong doi duoi 15 C, so voi Arrhenius keo dai.
Tim nuoc vao cao nhat ma D khong vuot bom lien tuc qua 0,1 %."""
import sys;sys.path.insert(0,'.')
import vung
from bai_2d import *
a0=vung.arr;T15=288.15
LUAT=dict(goc=a0,chan=lambda E,T,Tr:np.maximum(a0(E,T,Tr),a0(E,T15,Tr)))
def viec(a):
    k,n=a;vung.arr=LUAT[n];M=may(ALL[k]);S=lambda T,t:simv(M,T+273.15,lv(M,t));o={}
    for T in(10.,20.):
        c=S(T,840.);x=brentq(lambda x:np.log(S(x,180.)[1]/c[1])-1e-3,T-15,T+3,xtol=.02);s=S(x,180.);o[T]=(x,s[0]-c[0],s[1]/c[1]-1)
    c=S(25.,840.);x=brentq(lambda x:S(x,180.)[0]-c[0],10,25,xtol=.02);o[25.]=(25-x,S(x,180.)[1]/c[1])
    return k,n,o
if __name__=='__main__':
    with mp.Pool(4) as p:R=p.map(viec,[(k,n) for k in range(len(ALL)) for n in LUAT],chunksize=1)
    pickle.dump(R,open('cache/lao_lanh.pkl','wb'))
    for n in LUAT:
        r=[o for k,m,o in R if m==n]
        for T in(10.,20.):
            g=np.array([o[T][:2] for o in r]);print(n,T,'chinh x %.2f loi %.2f | loi %.2f-%.2f trung vi %.2f | x min %.1f sai D %.1e'%(*g[0],g[1:,1].min(),g[1:,1].max(),np.median(g[1:,1]),g[:,0].min(),max(abs(o[T][2]) for o in r)))
        g=np.array([o[25.] for o in r]);print(n,'25: chinh dT %.2f D %.4f | D %.4f-%.4f'%(*g[0],g[1:,1].min(),g[1:,1].max()))
