"""Kiem quy luat khi khong coi cell la mot nut: 1D xuyen be day, n lop cap dien cuc mac song song (cung dien ap, dong tu phan bo), tam va nuoc.
Bien = lop toi te nhat; lieu = trung binh cac lop, tinh ca khi nguoi. tau = hang so thoi gian cham nhat cua he khi bom chay"""
import sys;sys.path.insert(0,'.')
from ban_do import *
def he(M,f,n=12,kz=None):
    p=M.p;L=.0072*f;d=L/n;k=kz or p['kz'];c=np.r_[np.full(n,p['rcp']*d),2.43e6*1.2e-3+2.5e6*.5e-3,p['rcpf']*.8e-3];c[n-1]+=2.5e6*.5e-3
    N=n+2;K=np.zeros((N,N))
    def noi(i,j,g):K[i,i]+=g;K[j,j]+=g;K[i,j]-=g;K[j,i]-=g
    for i in range(n-1):noi(i,i+1,k/d)
    Rt=float(np.mean(M.rtim(1.)));noi(n-1,n,1/(d/2/k+Rt+p['tw']/(2*p['kal'])));noi(n,n+1,p['h']);m=p['rcpf']*p['Q']/2/(p['W']*p['L'])*2   # nuoc trung binh: T_tb - T_vao = Q/(2 m c), moi mat nua luu luong
    return K,c,m,n,N
def chay(M,S,Tin,g,rest):
    K,c,m,n,N=S;p=M.p;T=np.full(N,Tin);so=np.full(n,p['s0']);j=np.full(n,M.Iden);m0=9.;D=0;k0=0;lay=0;r0=arr(-p['EaS'],Tin,p['Tref']);dt=M.dt
    L={}
    def st(T,u,q):
        u=round(float(u),3)
        if u not in L:B=K+np.diag(c/dt);B[-1,-1]+=u*m;L[u]=np.linalg.inv(B)
        b=c/dt*T;b[:n]+=q;b[-1]+=u*m*Tin;return L[u]@b
    qv=p['Npair']/2/n
    for k in range(M.nst):
        Ra,R=M.res(so,T[:n],j);U=Ucell(so);V=(M.Iden+(U/R).mean())/(1/R).mean();j=(V-U)/R;ma=Un(xs(so))-j*Ra
        if ma.min()<m0:m0,k0,lay=ma.min(),k,int(ma.argmin())
        q=(j*j*R+p['ent']*j*T[:n]*dUdT(so))*qv;so=so+j*dt/3600/p['qA'];T=st(T,g[k],q);D+=arr(-p['EaS'],T[:n],p['Tref']).mean()/M.nst
    e=T[:n].copy()
    for k in range(int(rest/dt)):T=st(T,1.,0.);D+=np.maximum(arr(-p['EaS'],T[:n],p['Tref'])-r0,0).mean()/M.nst
    return m0*1e3,D,e.max()-273.15,k0,lay,np.ptp(e)
def ca(a):
    j0,C,f=a;M=mm(j0,C,f,nst=30,nx=8,ny=5);S=he(M,f);K,c,m,n,N=S;B=K.copy();B[-1,-1]+=m;tau=1/np.linalg.eigvals(B/c[:,None]).real.min();tc=.7*3600/C;rest=max(600.,6*tau);x=np.arange(0,31,2)/30;Y=[]
    for u in x:
        g=np.clip(u*30-np.arange(30),0,1)
        try:T=brentq(lambda T:np.log(chay(M,S,T,g,rest)[1]),235.,318.,xtol=.05);Y.append((T-273.15,)+chay(M,S,T,g,rest))
        except ValueError:Y.append((np.nan,)*7)
    return dict(a=a,x=x,Y=np.array(Y),tau=tau,th=tc/tau)
if __name__=='__main__':
    t=time.time()
    with mp.Pool(4) as p:o=p.map(ca,[(j,C,f) for j in(2.,4.) for C in(2.,3.,4.,5.) for f in(.5,1.,1.5,2.,3.,4.)],chunksize=1)
    pickle.dump(o,open('cache/day1d.pkl','wb'));print(round(time.time()-t),'xong')
