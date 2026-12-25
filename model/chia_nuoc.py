"""Bien chong ma khi nuoc chia khong deu giua 15 kenh. f: ti le luu luong tung kenh so voi trung binh (mang 15)"""
from vung import *
from bo_chinh import *
import dyn,bo_chinh as B
def lus_y(M,f,g,dt):
    p=M.p;n=M.n;I=sp.eye(n);Rct=(p['t']/2)/(3*p['kz'])+M.rtim(np.ones(n))+p['tw']/(2*p['kal']);Gc=sp.diags(1/Rct)
    fy=np.tile(np.repeat(f,M.ny//15),M.nx);m=g*p['rcpf']*p['Q']/2/p['W']/M.dx*fy;h=p['h']
    sh=sp.kron(sp.diags([np.ones(M.nx-1)],[-1]),sp.eye(M.ny));inl=np.zeros((M.nx,M.ny));inl[0]=m[:M.ny]
    K=sp.bmat([[Gc-p['kin']*p['t']/2*M.Lp,-Gc,None],[-Gc,Gc+h*I-p['kal']*p['tw']*M.Lp,-h*I],[None,-h*I,sp.diags(m+h)-sp.diags(m)@sh]]).tocsc()
    pad=2.5e6*p['ttim'];c=np.r_[np.full(n,p['rcp']*p['t']/2+pad/2),np.full(n,2.43e6*1.2e-3+pad/2),np.full(n,p['rcpf']*.8e-3)]/dt
    return spl.splu((K+sp.diags(c)).tocsc()),c,inl.ravel()
def chay(M,Tin,g,f,rest=600.,full=False):
    p=M.p;n=M.n;L={};X=np.full(3*n,float(Tin));soc=np.full(n,p['s0']);j=np.full(n,M.Iden);m0=9.;D=0;Tm=0;r0=arr(-p['EaS'],Tin,p['Tref']);H=[]
    for k in range(M.nst+int(rest/M.dt)):
        a=k<M.nst;gg=float(g[k]) if a else 1.
        if gg not in L:L[gg]=lus_y(M,np.asarray(f,float),gg,M.dt)
        q=0.
        if a:
            j,q,V,m=M.elec(soc,X[:n],j);soc=soc+j*M.dt/3600/p['qA'];m0=min(m0,m.min());H.append((X[:n].copy(),np.array(q),m.copy()))
        l,c,inl=L[gg];b=c*X;b[:n]+=q;b[2*n:]+=inl*Tin;X=l.solve(b);r=arr(-p['EaS'],X[:n],p['Tref'])
        if a:D+=r.mean()/M.nst;Tm=max(Tm,X[:n].max())
        else:D+=np.maximum(r-r0,0).mean()/M.nst
    H.append((X[:n],));return (m0*1e3,D,Tm-273.15)+((H,) if full else ())
