"""Cell A123 AMP20M1HD-A (20 Ah LFP/graphite) giua hai tam lam mat: mo hinh rut gon 2D qua do, dien tro lay tu DFN (dfn.py)."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import numpy as np,pickle,rom,dyn,scipy.sparse as sp,scipy.sparse.linalg as spl
from rom import arr,Un
from scipy.interpolate import RegularGridInterpolator as RGI
from scipy.optimize import brentq,minimize_scalar
import CoolProp.CoolProp as CP
SG=np.linspace(.1,.8,71);TG=np.arange(5,66,5.);CG=np.array([1.5,2.25,3.,3.75,4.5])
A=1.2;xs=lambda s:.81-.79*(1-s);YR=(.79*30555*.58*34)/(22806*.374*80)
def Ucell(s):
    y=.0038+(1-s)*YR;return 3.4077-.020269*y+.5*np.exp(-150*y)-.9*np.exp(-30*(1-y))-Un(xs(s))
def table(name,**k):
    """R_a va R_cell [ohm m2] tren luoi (soc,T,C) tu DFN dang nhiet"""
    f='cache/tab_%s.pkl'%name
    if os.path.exists(f):return pickle.load(open(f,'rb'))
    import dfn;Ra=np.zeros((71,len(TG),len(CG)));Rc=Ra.copy()
    for i,T in enumerate(TG):
        for l,C in enumerate(CG):
            s,a,v=dfn.charge(C,T,**k);j=C*20/A;ra=(Un(xs(s))-a)/j;rc=(v-Ucell(s))/j
            Ra[:,i,l]=np.interp(SG,s,ra);Rc[:,i,l]=np.interp(SG,s,rc)
    pickle.dump((Ra,Rc),open(f,'wb'));return Ra,Rc
rf=lambda T:(CP.PropsSI('D','T',T,'P',2e5,'INCOMP::MEG-50%'),CP.PropsSI('C','T',T,'P',2e5,'INCOMP::MEG-50%'))
_r,_c=rf(298.15)
P=dict(L=.20,W=.15,t=.0072,kin=26.6,kz=.51,rcp=2.34e6,qA=20/A,Npair=40,SCu=5.84e7*5e-6,SAl=3.69e7*7.5e-6,C=3.,s0=.1,s1=.8,
  ttim=1e-3,kpad=3.,tw=1e-3,kal=200.,h=680.,Q=.5/6e4,rcpf=_r*_c,EaS=31.7e3,Tref=308.15,Rext=.5e-3,ent=1.,he=0.,Gt=0.,Ta=298.15)   # he: he so toa nhiet o mep [W/m2K]; Gt: do dan nhiet moi tab ra day [W/K], ve nhiet do Ta
# dU/dT toan cell [mV/K]: 30/50/70% cua chinh AMP20 (Lin 2022, Chu 2020); 5/10% tu cell LFP 14 Ah (Bazinski 2014); >=90% gan 0 (LFP VL30PFe)
ES=np.array([0,.05,.10,.30,.50,.70,.90,1.]);EV=np.array([-.42,-.42,-.31,-.14,.08,.10,0,0])*1e-3
dUdT=lambda soc:np.interp(soc,ES,EV)
class Cell(rom.Model):
    def __init__(s,tab,nx=20,ny=20,dt=15.,**kw):
        super().__init__(nx=nx,ny=ny,dt=dt,**dict(P,**kw));p=s.p;y=s.y;s.tp=np.where((y>.0135)&(y<.0615))[0];s.tn=np.where((y>.0885)&(y<.1365))[0]
        g=2/s.dx**2;s.dp=np.zeros(s.n);s.dn=np.zeros(s.n);s.dp[s.tp]=g*p['SAl'];s.dn[s.tn]=g*p['SCu']
        s.fa,s.fc=(RGI((SG,TG,CG),z,bounds_error=False,fill_value=None) for z in tab)
    def res(s,soc,T,j):
        X=np.c_[np.clip(soc,.1,.8),T-273.15,np.abs(j)/s.p['qA']];return s.fa(X),s.fc(X)+s.p['Rext']*A
    def elec(s,soc,T,j0):
        p=s.p;Ra,R=s.res(soc,T,j0);G=sp.diags(1/R);Z=np.zeros(s.n);U=Ucell(soc)
        lu=spl.splu(sp.bmat([[p['SAl']*s.Lp-G-sp.diags(s.dp),G],[G,p['SCu']*s.Lp-G-sp.diags(s.dn)]]).tocsc())
        a=lu.solve(np.r_[-U/R,U/R]);b=lu.solve(np.r_[-s.dp,Z]);j0=(a[:s.n]-a[s.n:]-U)/R;j1=(b[:s.n]-b[s.n:])/R
        V=(s.Iden-j0.mean())/j1.mean();j=j0+V*j1;ph=a+V*b;f,g=ph[:s.n],ph[s.n:]
        q=j*j*R+p['SAl']*s.grad2(f)+p['SCu']*s.grad2(g)+.5*s.dp*(V-f)**2+.5*s.dn*g**2
        q=q+p['ent']*j*T*dUdT(soc)   # nhiet thuan nghich (sac: j>0)
        q=q*p['Npair']/2
        if p['he'] or p['Gt']:
            d=s.dx;dy=p['W']/s.ny;ix=np.repeat(np.arange(s.nx),s.ny);iy=np.tile(np.arange(s.ny),s.nx)
            g=p['he']*p['t']/2*(((ix==0)|(ix==s.nx-1))/d+((iy==0)|(iy==s.ny-1))/dy)
            for t in(s.tp,s.tn):g[t]+=p['Gt']/2*(p['t']/.0072)/(len(t)*d*dy)
            q=q-g*(T-p['Ta'])
        return j,q,V,Un(xs(soc))-j*Ra
def sim(M,Tin,ts=1.,goff=0.,T0=None,rest=600.,full=False,phi=1.,hold=0.):
    """bom chay den ts*thoi gian sac roi dung (goff = ti le luu luong con lai); nghi: bom chay lai. T0: nhiet do dau cua cell"""
    p=M.p;n=M.n;ph=np.full(n,phi);L={}
    def lu(g):
        if g not in L:L[g]=dyn.lus(M,ph,1,g,M.dt)
        return L[g]
    X=np.full(3*n,float(Tin))
    if T0 is not None:X[:]=T0
    soc=np.full(n,p['s0']);j=np.full(n,M.Iden);mm=np.full(n,9.);D=0;Tm=0;H=[];r0=arr(-p['EaS'],Tin,p['Tref']);Vm=0;dT=0
    for k in range(M.nst+int(rest/M.dt)):
        on=k<M.nst;q=0.
        if on:j,q,V,m=M.elec(soc,X[:n],j);soc=soc+j*M.dt/3600/p['qA'];Vm=max(Vm,V);mm=np.minimum(mm,m)
        w=np.clip(ts*M.nst-k,0,1) if on else 1.
        def step(g):
            l,c,inl=lu(g);b=c*X;b[:n]+=q;b[2*n:]+=inl*Tin;return l.solve(b)
        X=step(1.) if w>=1 else step(goff) if w<=0 else w*step(1.)+(1-w)*step(goff);T=X[:n];r=arr(-p['EaS'],T,p['Tref'])
        if on:
            D+=r.mean()/M.nst;Tm=max(Tm,T.max());dT=max(dT,np.ptp(T))
            if full:H.append((T.copy(),j,m,soc,q,V,X[2*n:].copy()))
        else:D+=np.maximum(r-r0,0).mean()/M.nst
    o=dict(marg=mm.min()*1e3,D=D,Tmax=Tm-273.15,dT=dT,V=Vm,Tin=Tin-273.15,ts=ts)
    if full:o['H']=H
    return o
def tuned(M,ts=1.,cap=50.,full=False,**k):
    """Tin lon nhat thoa lieu SEI<=1 va Tmax<=cap"""
    f=lambda T:max(np.log(sim(M,T,ts,**k)['D']),(sim(M,T,ts,**k)['Tmax']-cap)/20)
    T=brentq(f,263.,318.,xtol=.02);o=sim(M,T,ts,full=full,**k);o['cap']=o['Tmax']>cap-.1;return o
def best(M,cap=50.,**k):
    G=np.arange(.2,1.01,.1);r=[tuned(M,t,cap,**k)['marg'] for t in G];i=int(np.argmax(r));lo,hi=G[max(i-1,0)],G[min(i+1,len(G)-1)]
    o=minimize_scalar(lambda t:-tuned(M,t,cap,**k)['marg'],bounds=(lo,hi),method='bounded',options=dict(xatol=.02));return tuned(M,o.x,cap,**k),dict(zip(G.round(1),r))

# Gia thi nghiem: hai cell kep mot tam lam mat, mat ngoai cach nhiet (doi xung qua tam) = mot nua chieu day 7,2 mm moi ben
ONE=dict(t=.0144,Npair=80)
def dis4c(tab,h=11.9,C=4.,**kw):
    """kiem chung: xa 4C trong khong khi tu nhien, 25 C; tra ve do tang nhiet trung binh va chenh lech tren mat cell"""
    M=Cell(tab,dt=15.,**dict(dict(C=C),**kw));p=M.p;I=sp.eye(M.n);c=p['rcp']*p['t']/2
    lu=spl.splu((I*c/M.dt+I*h-p['kin']*p['t']/2*M.Lp).tocsc());T=np.full(M.n,298.15);j=np.full(M.n,M.Iden);o=np.full(M.n,.1)
    for k in range(int(3600/C/M.dt)):
        j,q,V,m=M.elec(np.clip(o,.1,.8),T,j);o=o+j*M.dt/3600/p['qA'];T=lu.solve(c/M.dt*T+q+h*298.15)
    return T.mean()-298.15,np.ptp(T)

SD=np.linspace(.03,.97,48)
def dtable(name=None,Cs=(1.,2.,3.,4.,5.),Ts=(15.,25.,35.,45.,55.),**k):
    """R_cell khi XA tren luoi (soc,T,C)"""
    f='cache/dtab_%s.pkl'%name
    if name and os.path.exists(f):return pickle.load(open(f,'rb'))
    import dfn;R=np.zeros((48,len(Ts),len(Cs)))
    for i,T in enumerate(Ts):
        for l,C in enumerate(Cs):
            s,a,v=dfn.charge(-C,T,s0=.98,s1=.02,**k);R[:,i,l]=np.interp(SD,s[::-1],((Ucell(s)-v)/(C*20/A))[::-1])
    o=(R,np.array(Ts),np.array(Cs))
    if name:pickle.dump(o,open(f,'wb'))
    return o
def dis(dt_,C=4.,h=12.,Tinf=298.15,sc=1.,send=.03,**kw):
    """kiem chung: xa hang so tu SOC 97% trong khong khi; tra ve (tang nhiet TB cuoi, chenh lech mat, DCR 50% [mohm], lich su)"""
    R,Ts,Cs=dt_;M=Cell((np.zeros((71,len(TG),len(CG))),)*2,**dict(dict(C=C,dt=15.),**kw));p=M.p;I=sp.eye(M.n);c=p['rcp']*p['t']/2
    f=RGI((SD,Ts,Cs),R,bounds_error=False,fill_value=None)
    M.res=lambda o,T,j:(np.zeros(M.n),np.maximum(f(np.c_[np.clip(o,.03,.97),np.clip(T-273.15,5,65),np.clip(np.abs(j)/p['qA'],.5,6)]),1e-5)*sc+p['Rext']*A)
    M.Iden=-C*p['qA'];lu=spl.splu((I*c/M.dt+I*h-p['kin']*p['t']/2*M.Lp).tocsc());T=np.full(M.n,Tinf);j=np.full(M.n,M.Iden);o=np.full(M.n,.97);H=[]
    for k in range(int((.97-send)*3600/C/M.dt)):
        j,q,V,m=M.elec(np.clip(o,.005,.995),T,j);o=o+j*M.dt/3600/p['qA'];T=lu.solve(c/M.dt*T+q+h*Tinf);H.append((o.mean(),T.mean()-Tinf,np.ptp(T),V))
    return T.mean()-Tinf,np.ptp(T),np.array(H)
