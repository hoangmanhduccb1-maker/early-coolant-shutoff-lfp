"""Toi uu lich bom. simg: luu luong theo doan g[k] (0..1). Buoc 1: xet het 2^7 lich bat/tat theo doan 10% SOC. Buoc 2: toi uu ben vung tren cac bo tham so da hieu chuan"""
import sys;sys.path.insert(0,'.')
from hieu_chuan import *
def simg(M,Tin,g,rest=600.,cap=False):
    """g: ty le luu luong moi buoc thoi gian (mang M.nst). Tra ve bien mV, lieu, Tmax C"""
    p=M.p;n=M.n;ph=np.ones(n);L=M.__dict__.setdefault('_L',{})
    X=np.full(3*n,float(Tin));soc=np.full(n,p['s0']);j=np.full(n,M.Iden);m0=9.;D=0;Tm=0;r0=arr(-p['EaS'],Tin,p['Tref']);H=[]
    def st(X,gg,q):
        gg=round(float(gg),3)
        if gg not in L:L[gg]=dyn.lus(M,ph,1,gg,M.dt)
        l,c,inl=L[gg];b=c*X;b[:n]+=q;b[2*n:]+=inl*Tin;return l.solve(b)
    for k in range(M.nst+int(rest/M.dt)):
        if k<M.nst:
            j,q,V,m=M.elec(soc,X[:n],j);soc=soc+j*M.dt/3600/p['qA'];m0=min(m0,m.min());X=st(X,g[k],q)
            r=arr(-p['EaS'],X[:n],p['Tref']);D+=r.mean()/M.nst;Tm=max(Tm,X[:n].max());H.append((X[:n].mean(),m.min(),q.mean()))
        else:X=st(X,1.,0.);D+=np.maximum(arr(-p['EaS'],X[:n],p['Tref'])-r0,0).mean()/M.nst
    return m0*1e3,D,Tm-273.15,np.array(H)
def tun(M,g,cap=50.):
    f=lambda T:(lambda o:max(np.log(o[1]),(o[2]-cap)/20))(simg(M,T,g));T=brentq(f,255.,318.,xtol=.05);return (T-273.15,)+simg(M,T,g)[:3]
def prof(M,b):return np.repeat(b,-(-M.nst//len(b)))[:M.nst].astype(float)
def load():
    R=[r for r in pickle.load(open('cache/hc.pkl','rb')) if 'err' not in r];x=np.array([r['rise'] for r in R]);d=np.array([r['dcr'] for r in R])
    return R,np.exp(-.5*((x-17)/1.5)**2)*(d<=3.)*(d>=1.5)
G_=None
def _init(k):
    global G_
    G_=Cell(table('nom'),nx=10,ny=6,dt=30.,**ONE)   # bo tham so chinh
def _pat(i):b=np.array([i>>k&1 for k in range(7)]);return i,b,tun(G_,prof(G_,b))
if __name__=='__main__':
    t=time.time();k=0
    with mp.Pool(4,_init,(k,)) as p:o=p.map(_pat,range(128),chunksize=4)
    pickle.dump((k,o),open('cache/pat.pkl','wb'));o.sort(key=lambda r:-r[2][1])
    for i,b,q in o[:14]+[r for r in o if r[0] in(127,)]:print(''.join(map(str,b)),'Tin %.1f bien %.1f mV lieu %.2f Tmax %.1f'%q)
    print(round(time.time()-t),'s')
