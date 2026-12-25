
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np, rom, scipy.sparse as sp, scipy.sparse.linalg as spl
from rom import *
from scipy.optimize import minimize
CO=dict(nx=30,ny=8,dt=30.)
def mk(chem,kw={},**o): return rom.Model(**dict(dict(CO,**o),**dict(rom.LFP if chem=='LFP' else {},**kw)))
sm=lambda m:-np.log(np.mean(np.exp(-m/1e-3)))*1e-3
# ---------- ideal limit: temperature field freely prescribed on knots ----------
def basis(M,kx,ky,kt):
    def hat(u,k):
        if k==1: return np.ones((len(u),1))
        g=np.linspace(0,1,k);return np.array([np.interp(u,g,np.eye(k)[i]) for i in range(k)]).T
    S=np.einsum('ai,bj->abij',hat(M.x/M.p['L'],kx),hat(M.y/M.p['W'],ky)).reshape(M.n,-1)
    return S,hat((np.arange(M.nst)+.5)/M.nst,kt)
def presc(M,S,B,z,full=False):
    p=M.p;soc=np.full(M.n,p['s0']);ms=[];dose=0;K=z.reshape(B.shape[1],-1);TT=[]
    for k in range(M.nst):
        T=273.15+S@(B[k]@K);j,q,V=M.elec(soc,T);soc=soc+j*M.dt/3600/p['qA']
        ms.append(Un(xn(soc))-j*p['Ran']*arr(p['EaA'],T));dose+=arr(-p['EaS'],T,p['Tref']).mean()/M.nst;TT.append(T)
    ms=np.array(ms)
    return (sm(ms.min(0))*1e3,np.log(dose)*10)+((ms.min()*1e3,dose,np.array(TT),ms) if full else ())
def ideal(a):
    chem,kn,Tlo,Thi,kw=a;M=mk(chem,kw);S,B=basis(M,*kn);n=S.shape[1]*B.shape[1]
    f=lambda z:np.array(presc(M,S,B,z))
    J={}
    def jac(z):
        k=z.tobytes()
        if k not in J:
            f0=f(z);A=np.zeros((2,n))
            for i in range(n):
                e=.02 if z[i]<Thi-.05 else -.02;y=z.copy();y[i]+=e;A[:,i]=(f(y)-f0)/e
            J.clear();J[k]=(f0,A)
        return J[k]
    z0=np.repeat(np.interp(np.linspace(0,1,B.shape[1]),[0,.4,1],[30,30,42]) if B.shape[1]>1 else [34.9],S.shape[1])
    if n==1: z=z0
    else: z=minimize(lambda z:-jac(z)[0][0]/5,z0,jac=lambda z:-jac(z)[1][0]/5,bounds=[(Tlo,Thi)]*n,method='SLSQP',
        constraints=[dict(type='ineq',fun=lambda z:-jac(z)[0][1],jac=lambda z:-jac(z)[1][1])],options=dict(maxiter=40,ftol=1e-4)).x
    r=presc(M,S,B,z,True);return a,z,r[2],r[3],r[4],r[5]
def wsei(p,soc):
    """optional SOC weight of the SEI rate, exp(kS*soc), normalised to a charge-averaged value of 1"""
    k=p.get('kS',0.)
    if not k: return 1.
    a,b=p['s0'],p['s1'];return np.exp(k*soc)*k*(b-a)/(np.exp(k*b)-np.exp(k*a))
# ---------- realisable: flow schedule g(t) in [0,1], constant or scheduled inlet, coolant and wall heat stored ----------
def lus(M,phi,d,g,dt):
    p=M.p;n=M.n;I=sp.eye(n);Rct=(p['t']/2)/(3*p['kz'])+M.rtim(phi)+p['tw']/(2*p['kal']);Gc=sp.diags(1/Rct)
    m=g*p['rcpf']*p['Q']/2/p['W']/M.dx;sh=sp.kron(sp.diags([np.ones(M.nx-1)],[-1 if d>0 else 1]),sp.eye(M.ny));h=p['h']
    inl=np.zeros((M.nx,M.ny));inl[0 if d>0 else -1]=m
    K=sp.bmat([[Gc-p['kin']*p['t']/2*M.Lp,-Gc,None],[-Gc,Gc+h*I-p['kal']*p['tw']*M.Lp,-h*I],[None,-h*I,(m+h)*I-m*sh]]).tocsc()
    pad=(phi*2.5e6+(1-phi)*.15e6)*p['ttim']   # pad/foam heat capacity, half to each neighbour
    c=np.r_[p['rcp']*p['t']/2+pad/2,2.43e6*1.2e-3+pad/2,np.full(n,p['rcpf']*.8e-3)]/dt   # wall and water volumes per plan area as in the 3D strip
    return spl.splu((K+sp.diags(c)).tocsc()),c,inl.ravel()
def sim(M,phi,Tin,ts=1.,d=1,goff=0.,trev=None,rest=600.,full=False):
    """ts: fraction of the charge at which the pump is cut (1 = never); after charge the pump runs again. trev: fraction at which flow reverses"""
    p=M.p;n=M.n;phi=np.asarray(phi).ravel()*np.ones(n);cache={}
    def L(g,dd):
        if (g,dd) not in cache: cache[g,dd]=lus(M,phi,dd,g,M.dt)
        return cache[g,dd]
    X=np.full(3*n,float(Tin));soc=np.full(n,p['s0']);mm=np.full(n,9.);D=0;Tm=0;H=[];r0=arr(-p['EaS'],Tin,p['Tref'])*wsei(p,p['s1']);qc=p['Npair']/2;sl=np.zeros(n);dTm=0
    for k in range(M.nst+int(rest/M.dt)):
        on=k<M.nst;q=0.
        if on:
            j,qq,V=M.elec(soc,X[:n]);soc=soc+j*M.dt/3600/p['qA'];q=qq*qc
        # fractional weight in the step where the valve closes keeps the objective smooth
        w=np.clip(ts*M.nst-k,0,1) if on else 1.
        dd=d if (trev is None or not on or k<trev*M.nst) else -d
        def step(g):
            lu,c,inl=L(g,dd);b=c*X;b[:n]+=q;b[2*n:]+=inl*Tin;return lu.solve(b)
        X=step(1.) if w>=1 else step(goff) if w<=0 else w*step(1.)+(1-w)*step(goff)
        T=X[:n];r=arr(-p['EaS'],T,p['Tref'])*wsei(p,soc)
        if on:
            m=Un(xn(soc))-j*p['Ran']*arr(p['EaA'],T);mm=np.minimum(mm,m);D+=r.mean()/M.nst;sl+=r/M.nst;Tm=max(Tm,T.max());dTm=max(dTm,np.ptp(T))
            if full:H.append((T.copy(),j,m,soc,X[2*n:].copy(),q))
        else: D+=np.maximum(r-r0,0).mean()/M.nst;sl+=np.maximum(r-r0,0)/M.nst
    o=dict(marg=mm.min()*1e3,ks=sm(mm)*1e3,D=D,Tmax=Tm-273.15,dT=dTm,seimax=sl.max(),Tend=T.max()-273.15)
    if full:o['H']=H
    return o
def tuned(M,phi,ts=1.,full=False,**k):
    a=300.;fa=np.log(sim(M,phi,a,ts,**k)['D']);b=a-fa/.065
    for _ in range(6):
        fb=np.log(sim(M,phi,b,ts,**k)['D'])
        if abs(fb)<1e-4:break
        a,fa,b=b,fb,b-fb*(b-a)/(fb-fa)
    o=sim(M,phi,b,ts,full=full,**k);o['Tin']=b-273.15;return o
def cut(a):
    chem,d,ts,rel,kw=a;M=mk(chem,kw);o=tuned(M,1.,ts,d=d,goff=rel);return a,o
