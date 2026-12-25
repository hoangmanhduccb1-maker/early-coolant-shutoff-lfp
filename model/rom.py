
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl
Rg=8.314; F=96485.; T0=298.15
P0=dict(L=0.30,W=0.10,t=0.012,           # cell [m]
 kin=25.,kz=1.0,rcp=2.2e6,               # cell conductivity, vol. heat capacity
 qA=35.,Npair=77,                        # areal capacity Ah/m2 per electrode pair, number of pairs
 SCu=5.8e7*4e-6,SAl=3.5e7*7e-6,          # half-foil sheet conductances [S]
 R0=1.2e-3,EaR=30e3,                     # total area-specific resistance @25C, activation energy
 Ran=0.6e-3,EaA=50e3,                    # anode-side polarisation resistance @25C
 EaS=50e3,Tref=308.15,                   # SEI budget reference
 C=4.0,s0=0.10,s1=0.80,
 ttim=1e-3,kpad=3.0,kfoam=0.05,          # gap filler / low-k spacer
 tw=1e-3,kal=200.,Hhalf=1e-3,h=680.,     # wall, half-channel height, coolant HTC on wetted-plan basis
 Q=0.25/6e4,rcpf=1065*3400.)             # coolant flow per plate [m3/s] (heated from two sides)
def Un(x): return 1.9793*np.exp(-39.3631*x)+0.2482-0.0909*np.tanh(29.8538*(x-0.1234))-0.04478*np.tanh(14.9159*(x-0.2769))-0.0205*np.tanh(30.4444*(x-0.6103))
def Up(x): return -0.8090*x+4.4875-0.0428*np.tanh(18.5138*(x-0.5542))-17.7326*np.tanh(15.7890*(x-0.3117))+17.5842*np.tanh(15.9308*(x-0.3120))
xn=lambda s:0.0279+s*(0.9014-0.0279); xp=lambda s:0.9084+s*(0.27-0.9084)
def Ulfp(x): return 3.4323-0.8428*np.exp(-80.2493*(1-x)**1.3198)-3.2474e-6*np.exp(20.2645*(1-x)**3.8003)+3.2482e-6*np.exp(20.2646*(1-x)**3.7995)
xl=lambda s:0.97-0.94*s
Uoc=lambda s:Up(xp(s))-Un(xn(s))
Uol=lambda s:Ulfp(xl(s))-Un(xn(s))
LFP=dict(chem='LFP',qA=25.,R0=1.5e-3,Ran=0.8e-3)
def arr(Ea,T,Tr=T0): return np.exp(Ea/Rg*(1/T-1/Tr))
def lap(nx,ny,dx,dy):
    ex=np.ones(nx);Dx=sp.diags([ex[:-1],-2*ex,ex[:-1]],[-1,0,1]).tolil();Dx[0,0]=-1;Dx[-1,-1]=-1
    ey=np.ones(ny);Dy=sp.diags([ey[:-1],-2*ey,ey[:-1]],[-1,0,1]).tolil();Dy[0,0]=-1;Dy[-1,-1]=-1
    return (sp.kron(Dx,sp.eye(ny))/dx**2+sp.kron(sp.eye(nx),Dy)/dy**2).tocsc()
from scipy.interpolate import PchipInterpolator
# effective pad-layer resistance [m2K/W] incl. constriction, extracted from the 3D CHT strip runs (OpenFOAM)
PHI=np.array([.05,.1,.2,.4,.7,1.]);DTm=np.array([10.312,7.670,5.609,4.224,3.499,3.198])   # Tcell-Tb at mid length, q''=840 W/m2
RT=DTm/840-3.198/840+1e-3/3.0
PH=PchipInterpolator(np.log(PHI),np.log(RT))
class Model:
    def __init__(s,nx=60,ny=20,dt=15.,**kw):
        s.p=dict(P0,**kw);p=s.p;s.nx,s.ny,s.dt=nx,ny,dt;s.dx=p['L']/nx;s.dy=p['W']/ny;s.n=nx*ny
        s.x=(np.arange(nx)+.5)*s.dx;s.y=(np.arange(ny)+.5)*s.dy
        s.Lp=lap(nx,ny,s.dx,s.dy)
        yy=s.y; s.tp=np.where((yy>0.010)&(yy<0.045))[0]; s.tn=np.where((yy>0.055)&(yy<0.090))[0]   # tabs on x=0 edge
        g=2*1/s.dx**2
        dp=np.zeros(s.n);dp[s.tp]=g*p['SAl'];dn=np.zeros(s.n);dn[s.tn]=g*p['SCu'];s.dp,s.dn=dp,dn
        s.Iden=p['C']*p['qA']; s.nst=int(round((p['s1']-p['s0'])*3600/p['C']/dt))
    def rtim(s,phi):
        return s.p.get('rscale',1.)*np.exp(PH(np.log(phi)))
    def elec(s,soc,T):
        p=s.p;R=p['R0']*arr(p['EaR'],T);G=sp.diags(1/R)
        A=sp.bmat([[p['SAl']*s.Lp-G-sp.diags(s.dp),G],[G,p['SCu']*s.Lp-G-sp.diags(s.dn)]]).tocsc()
        U=(Uol if p.get('chem')=='LFP' else Uoc)(soc);b0=np.r_[-U/R,U/R];b1=np.r_[-s.dp,np.zeros(s.n)]
        lu=spl.splu(A);a=lu.solve(b0);b=lu.solve(b1)
        j0=(a[:s.n]-a[s.n:]-U)/R;j1=(b[:s.n]-b[s.n:])/R
        V=(s.Iden-j0.mean())/j1.mean();j=j0+V*j1;ph=a+V*b
        # heat per pair: ohmic+reaction (j^2 R) + foil Joule heating (energy balance form)
        f=ph[:s.n];g=ph[s.n:]
        qf=p['SAl']*(s.grad2(f)+0)+p['SCu']*s.grad2(g)
        # tab half-cell losses
        qf=qf+0.5*s.dp*(V-f)**2+0.5*s.dn*(g)**2
        return j,j*j*R+qf,V
    def grad2(s,f):
        f=f.reshape(s.nx,s.ny);gx=np.diff(f,axis=0)**2/s.dx**2;gy=np.diff(f,axis=1)**2/s.dy**2
        q=np.zeros_like(f);q[1:]+=gx/2;q[:-1]+=gx/2;q[:,1:]+=gy/2;q[:,:-1]+=gy/2;return q.ravel()
    def thermal(s,phi,d):
        p=s.p;n=s.n;I=sp.eye(n)
        s.Rct=(p['t']/2)/(3*p['kz'])+s.rtim(phi)+p['tw']/(2*p['kal']);Gc=sp.diags(1/s.Rct)
        m=p['rcpf']*p['Q']/2/p['W']/s.dx   # per unit plan area of one face, upwind
        sh=sp.kron(sp.diags([np.ones(s.nx-1)],[-1 if d>0 else 1]),sp.eye(s.ny))
        inl=np.zeros((s.nx,s.ny));inl[0 if d>0 else -1]=m;s.inl=inl.ravel()
        h=p['h'];s.Cth=p['rcp']*p['t']/2
        K=sp.bmat([[Gc-p['kin']*p['t']/2*s.Lp,-Gc,None],[-Gc,Gc+h*I-p['kal']*p['tw']*s.Lp,-h*I],[None,-h*I,(m+h)*I-m*sh]]).tocsc()
        s.K=K
        s.luT=spl.splu((K+sp.block_diag([I*s.Cth/s.dt,0*I,0*I])).tocsc());s.luS=spl.splu(K)
    def run(s,phi,Tin,d=1,full=False):
        s.thermal(np.asarray(phi).ravel(),d);p=s.p;n=s.n
        soc=np.full(n,p['s0']);T=np.full(n,float(Tin));sei=np.zeros(n);mmin=np.full(n,9.);Tav=np.zeros(n);H=[];Tmax=0;E=0
        qcell=p['Npair']/2
        for k in range(s.nst):
            j,q,V=s.elec(soc,T);soc=soc+j*s.dt/3600/p['qA']
            sol=s.luT.solve(np.r_[s.Cth/s.dt*T+q*qcell,np.zeros(n),s.inl*Tin]);T=sol[:n]
            m=Un(xn(soc))-j*p['Ran']*arr(p['EaA'],T);mmin=np.minimum(mmin,m)
            sei+=arr(-p['EaS'],T,p['Tref'])/s.nst;Tav+=T/s.nst;Tmax=max(Tmax,T.max());E+=q.mean()*s.dt
            if full:H.append((soc,T,j,m,q*qcell,sol[2*n:],V))
        r=dict(marg=mmin.min(),ks=-np.log(np.mean(np.exp(-mmin/1e-3)))*1e-3,sei=sei.mean(),seimax=sei.max(),Tmax=Tmax,sT=Tav.std(),dT=Tav.max()-Tav.min(),dTend=np.ptp(T),Tmean=Tav.mean(),mmin=mmin,Tav=Tav,T=T,socsp=np.ptp(soc),j=j)
        if full:r['H']=H
        return r
    def tune(s,phi,d=1,full=False,lo=278.,hi=318.):
        """inlet temperature such that mean SEI rate equals the budget (=1: uniform 35C)"""
        a=298.;fa=np.log(s.run(phi,a,d)['sei']);b=a-fa/0.065
        for _ in range(5):
            fb=np.log(s.run(phi,b,d)['sei'])
            if abs(fb)<2e-5:break
            a,fa,b=b,fb,b-fb*(b-a)/(fb-fa)
        r=s.run(phi,b,d,full);r['Tin']=b;return r
