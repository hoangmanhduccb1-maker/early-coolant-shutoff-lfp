"""Sac voi dong toi da theo bang 16 cua so tay A123 (theo nhiet do thap nhat cua cell, tuc thoi). So thoi gian SOC 10->80% giua cac lich bom. Khong can gia thiet nguong ma."""
import sys;sys.path.insert(0,'.')
import warnings;warnings.filterwarnings('ignore')
from bo_moi import *
import dyn
ALL=[chinh()]+nap8();TT=np.array([-20,-10,0,10,15,25.]);CC=np.array([.1,.3,.5,1,2,3.])
def Cmax(T,bac=False):
    if bac:return CC[max(np.searchsorted(TT,T+1e-9,side='right')-1,0)]
    return float(np.interp(T,TT,CC))
def chay(M,Tin,pump,T0=None,bac=False,cap=3.,tmax=4*3600,rest=600.):
    """pump(t,Tmin,Tmax,soc)->0..1; tra ve t [s], bien [mV], tuoi tuong duong o 35C [s], Tmax, Tcuoi, lich su"""
    p=M.p;n=M.n;ph=np.ones(n);L=M.__dict__.setdefault('_L',{});X=np.full(3*n,float(Tin)+273.15)
    if T0 is not None:X[:]=T0+273.15
    soc=np.full(n,p['s0']);j=np.full(n,M.Iden);t=0;D=0;m0=9;Tm=0;H=[];w=0;r0=arr(-p['EaS'],Tin+273.15,p['Tref']);C=1.
    while soc.mean()<.8 and t<tmax:
        T=X[:n];C=min(cap,Cmax(T.min()-273.15,bac));M.Iden=C*p['qA'];g=round(float(pump(t,T.min()-273.15,T.max()-273.15,soc.mean())),3);w+=g*M.dt
        j=np.full(n,M.Iden) if t==0 else j*(M.Iden/j.mean());j,q,V,m=M.elec(soc,T,j);f=min(1.,(.8-soc.mean())/(j.mean()*M.dt/3600/p['qA']))
        soc=soc+f*j*M.dt/3600/p['qA'];m0=min(m0,m.min())
        if g not in L:L[g]=dyn.lus(M,ph,1,g,M.dt)
        l,c,inl=L[g];b=c*X;b[:n]+=q;b[2*n:]+=inl*(Tin+273.15);X=l.solve(b);D+=arr(-p['EaS'],X[:n],p['Tref']).mean()*M.dt*f;Tm=max(Tm,X[:n].max());t+=f*M.dt;H.append((t,C,X[:n].min()-273.15,X[:n].max()-273.15,soc.mean(),m.min()*1e3,g,q.mean()))
    return dict(t=t,M=m0*1e3,D=D,Tmax=Tm-273.15,H=np.array(H),bom=w)
CONT=lambda *a:1.;OFF=lambda *a:0.
def lay(k,**kw):
    M=may(ALL[k],**kw);r=M.res
    return M
if __name__=='__main__':
    M=lay(0)
    for bac in(False,True):
        print('bac thang' if bac else 'noi suy');
        for T in(5.,10.,15.,20.,25.,29.):
            a,b=(chay(M,T,g,bac=bac) for g in(CONT,OFF));print('%4.0f  lien tuc %5.1f ph M %5.1f D %5.0f Tmax %4.1f | tat %5.1f ph M %5.1f D %5.0f Tmax %4.1f | nhanh %4.1f%%'%(T,a['t']/60,a['M'],a['D'],a['Tmax'],b['t']/60,b['M'],b['D'],b['Tmax'],100*(1-b['t']/a['t'])))
