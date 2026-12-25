"""Nhiet thoat o mep va tab. Khop do dan nhiet tab Gt va he so doi luu mat h theo phep xa 4C (do: tang 17 C, chenh mat 1,5 C, Lin 2022), he mep = h; roi xem anh huong len bien ma khi sac 3C"""
import sys;sys.path.insert(0,'.')
from amp20 import *
from scipy.optimize import fsolve
d=dtable('xa_j2')
def ra(h,Gt,mep=True,full=False):
    H=dis(d,4.,h=h,nx=20,ny=20,he=h if mep else 0.,Gt=Gt)[2];k=int(np.argmax(H[:,3]<2.5)) if (H[:,3]<2.5).any() else len(H)-1
    u=(H[k-1,3]-2.5)/(H[k-1,3]-H[k,3]) if H[k,3]<2.5 else 1.;r=H[k-1]+u*(H[k]-H[k-1]);return r[1],r[2],H[:k+1,2].max(),H[:k]
if __name__=='__main__':
    print('goc',np.round(ra(12.,0.,False)[:3],2),'chi mep',np.round(ra(12.,0.)[:3],2),flush=True)
    s=fsolve(lambda z:np.array(ra(z[0]*10,z[1]*.03)[:2])-[17.,1.5],[1.,1.],xtol=2e-3,epsfcn=1e-3);h,G=s[0]*10,s[1]*.03;r=ra(h,G);print('khop h %.2f W/m2K Gt %.4f W/K: tang %.2f chenh %.2f lon nhat %.2f'%((h,G)+r[:3]),flush=True)
    o={}
    for nm,Gt in(('khong',0.),('khop',G),('gap 5',5*G)):
        for ts in(1.,0.):
            M=Cell(table('nom'),nx=20,ny=20,dt=15.,he=h if Gt else 0.,Gt=Gt,Ta=302.15,**ONE);q=tuned(M,ts);n=brentq(lambda T:sim(M,T+273.15,ts,rest=0)['marg'],0,40,xtol=.05);o[nm,ts]=(n,q['Tin'],q['marg'],q['Tmax'],q['dT']);print(nm,'bom' if ts else 'tat','nguong %.2f | cho phep %.2f bien %.2f Tmax %.2f chenh %.2f'%o[nm,ts],flush=True)
    pickle.dump(dict(h=h,G=G,r=r,o=o,r0=ra(12.,0.,False)),open('cache/mep.pkl','wb'))
