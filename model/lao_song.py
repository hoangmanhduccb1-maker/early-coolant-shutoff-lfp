"""Mo hinh lao hoa thu hai cho LFP (Song, trich o Eq. 12 cua Energies 2017, 10, 243): lao hoa tang ca khi cell lanh hon 285,75 K.
So D o cung bien va o cung nuoc vao giua tat som 180 s va bom lien tuc, voi hai mo hinh."""
import sys;sys.path.insert(0,'.')
import vung
from bai_2d import *
a0=vung.arr;f=lambda T,C=3.:np.exp(-(15162-1516*C)/8.314/(np.abs(285.75-T)+265))
LUAT=dict(wang=a0,song=lambda E,T,Tr:f(T)/f(Tr))
TC=(10.,15.,20.,25.,29.)
def viec(k):
    M=may(ALL[k]);o={};S=lambda T,t:simv(M,T+273.15,lv(M,t))
    for T in TC:
        vung.arr=a0;c=S(T,840.);x=brentq(lambda x:S(x,180.)[0]-c[0],T-15,T,xtol=.02);o[T,'x']=x
        for n in LUAT:vung.arr=LUAT[n];d=S(T,840.)[1];o[T,n]=(S(x,180.)[1]/d,S(T,180.)[1]/d,d,S(T,180.)[1])
    return o
if __name__=='__main__':
    with mp.Pool(4) as p:R=p.map(viec,range(len(ALL)),chunksize=1)
    pickle.dump(R,open('cache/lao_song.pkl','wb'))
    for T in TC:
        x=np.array([T-o[T,'x'] for o in R]);print('lien tuc %g: dT %.2f (%.2f-%.2f)'%(T,x[0],x[1:].min(),x[1:].max()))
        for n in LUAT:
            g=np.array([o[T,n] for o in R]);print('  %s cung bien %.3f (%.3f-%.3f) | cung nuoc %.3f (%.3f-%.3f) | D lt %.3f tat %.3f'%(n,g[0,0],g[1:,0].min(),g[1:,0].max(),g[0,1],g[1:,1].min(),g[1:,1].max(),g[0,2],g[0,3]))
