"""Bo chinh moi: trong cac bo qua phep do nhiet, DCR, sac nhanh A123 co Rct anode (20 C) <= 3,3 mOhm va ma lithium o 1C, -20 C (Petzl 2014), lay bo gan trung vi nhat;
hinh hoc va nhiet theo so lieu cong bo (vung.P0), Rext hieu chuan lai de xa 4C tang 17,0 C (Lin 2022). Luu cache/bo_moi.pkl"""
import sys;sys.path.insert(0,'.')
import warnings;warnings.filterwarnings('ignore')
import prada_screen as S
from prada_screen import *
def nap8():return sorted([r for f in('prada_eis',) for r in pickle.load(open('cache/%s.pkl'%f,'rb')) if 'q' in r and r['rct']<=3.3 and r['m'][2]<0],key=lambda r:r['rct'])
def chinh():return pickle.load(open('cache/bo_moi.pkl','rb'))
def rise(a):
    z,d,Rx=a;p=dict(zip(RG,z));H=dis(d,4.,h=p['hair'],nx=10,ny=8,dt=15.,ent=p['ent'],Rext=Rx,rcp=p['rcp'],SCu=5.84e7*p['cu']/2,SAl=3.69e7*p['al']/2)[2];k=np.argmax(H[:,3]<2.5) if (H[:,3]<2.5).any() else len(H)-1;return H[k,1]
if __name__=='__main__':
    G=nap8()
    F=np.array([[np.log(r['z'][0]),r['z'][1],np.log(r['z'][2]),r['q'][1,0],r['q'][3,0],r['cung'][0][1]-r['cung'][1][1]] for r in G]);d=np.abs((F-np.median(F,0))/F.std(0));print('lech',np.round(d.max(1),2),'tong',np.round(d.sum(1),2))
    print(len(G),'bo');
    for r in ():print('Rct %.2f rise %.1f dcr %.2f A123 %s'%(r['rct'],r['rise'],r['dcr'],np.round(r['m'],1)),{a:float('%.3g'%b) for a,b in zip(RG,r['z'])})
    r=dict(G[int(np.argmin(d.sum(1)))]);z=dict(zip(RG,r['z']));z.update(P0);p=z
    D=dtable(None,Cs=(3.,4.,5.),Ts=(25.,35.,45.),j0_an=p['j0'],Ea_an=p['Ea'],D=p['D']);zl=[z[k] for k in RG]
    X=np.linspace(.2e-3,2e-3,8)
    with mp.Pool(4) as P_:Y=P_.map(rise,[(zl,D,x) for x in X]);print(np.round(Y,2));z['Rext']=float(np.interp(17.,Y,X))
    zl=[z[k] for k in RG];dcr=1e3*(np.interp(.5,SD,D[0][:,0,1])/A+z['Rext']);r=dict(z=zl,rise=rise((zl,D,z['Rext'])),dcr=dcr,rct=rct(zl)[0],ra=r['ra'],rc=r['rc']);r['m']=da.f(zl)
    pickle.dump(r,open('cache/bo_moi.pkl','wb'));print({k:v for k,v in r.items() if k not in('ra','rc')})
