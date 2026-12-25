"""Thermal model against the measurements of Kleiner et al., Energies 13 (2020) 62 (25 Ah prismatic cell on a thermal pad).
Quarter of the assembly, block finite volumes, harmonic face conductance, implicit Euler: the scheme of the 3-D cold plate model.
The measured heat release is the only source. One contact resistance (Rc) is fitted to the 75 A test; 50 A and 25 A are predictions.
Assumed, not published: pad 1 mm, casing wall 0.5 mm, plastic plates k 0.31 W/mK.   Run: python3 validate_kleiner.py"""
import csv,os,numpy as np,scipy.sparse as sp,scipy.sparse.linalg as sl
from scipy.optimize import least_squares
HERE=os.path.dirname(os.path.abspath(__file__));Qm={75:[],50:[],25:[]};T={75:[],50:[],25:[]}
for r in csv.DictReader(open(HERE+'/measured_kleiner2020.csv')):(Qm if r['quantity']=='heat_W' else T)[int(r['current_A'])].append((float(r['time_s']),float(r['value'])))
Qm={k:np.array(v) for k,v in Qm.items()};T={k:np.array(v) for k,v in T.items()};END={75:1080,50:1620,25:3180}
def seg(L,n): return [L/n]*n
def model(I,tend,dt=5.,pad=1e-3,cas=.5e-3,kj=(33,.7,33),end=(.03,1.2e3),hgap=.4e-3,kpom=.31,G=.083,Rc=0.,Rp=0.,fine=1,plates=True,T0=30.,q=None):
    f=fine;ins=(26.5e-3-25.2e-3)/2-cas
    X=seg(.059,12*f)+seg(.015-cas-1e-9,3*f)+[cas]
    Y=seg(.0126,8*f)+([ins] if ins>1e-5 else [])+[cas]+(seg(.010,6*f)+seg(.010,3*f) if plates else [])
    Z=seg(pad,2*f)+[cas]+[hgap]+seg(.0811,18*f)+seg(.091-.0811-hgap-2*cas,2*f)+[cas]
    X,Y,Z=map(np.array,(X,Y,Z));cx,cy,cz=[np.cumsum(a)-a/2 for a in(X,Y,Z)];CX,CY,CZ=np.meshgrid(cx,cy,cz,indexing='ij');z=CZ-pad;yc=.0126+(ins if ins>1e-5 else 0)
    k=np.full(CX.shape+(3,),.03);rc=np.full(CX.shape,1.2e3)
    cell=(CY<yc+cas)&(z>0);inn=(CX<.074-cas)&(CY<yc)&(z>cas)&(z<.091-cas)
    def put(m,kk,r): k[m]=kk;rc[m]=r
    put(cell,238.,2700*900.);put(inn,end[0],end[1]);put(inn&(CY>.0126),.18,1470*1190.)
    put(inn&(z<cas+hgap)&(CY<.0126),.6,1130*2055.)
    jr=(CX<.059)&(CY<.0126)&(z>cas+hgap)&(z<cas+hgap+.0811);put(jr,np.array(kj),2043*1371.)
    if plates:
        pom=(CY>yc+cas)&(CY<yc+cas+.010)&(z>0);al=(CY>yc+cas+.010)&(z>0);put(pom,kpom,1410*1470.);put(al,238.,2700*900.)
    act=~((CY>yc+cas)&(z<0));put((z<0)&act,2.22,2740*903.)
    n=act.sum();G_=np.full(act.shape,-1);G_[act]=np.arange(n);S=[X,Y,Z];HX=np.meshgrid(X,Y,Z,indexing='ij');V=HX[0]*HX[1]*HX[2];I_,J_,g=[],[],[]
    for a in range(3):
        s0=[slice(None)]*3;s1=list(s0);s0[a]=slice(0,-1);s1[a]=slice(1,None);s0,s1=tuple(s0),tuple(s1);m=act[s0]&act[s1];h=HX[a];r=h/2/k[...,a]
        gg=(V/h)[s0]/(r[s0]+r[s1]+(Rc if a==2 else 0)*((z[s0]<0)&(z[s1]>0))+(Rp if a==1 else 0)*(cell[s0]&~cell[s1]&(z[s0]>0)));I_.append(G_[s0][m]);J_.append(G_[s1][m]);g.append(gg[m])
    I_,J_,g=map(np.concatenate,(I_,J_,g));L=sp.coo_matrix((np.r_[g,g,-g,-g],(np.r_[I_,J_,I_,J_],np.r_[I_,J_,J_,I_])),(n,n)).tocsr()
    v=V[act];C=(V*rc)[act];bot=(cz[0]==CZ)[act];gb=np.where(bot,v/Z[0]/(Z[0]/2/2.22),0.)
    top=((z>.091-cas)&(CX>.045)&(CX<.074)&cell)[act];gt=np.where(top,v/v[top].sum()*G/4,0.);w=jr[act]*v;w=w/w.sum()/4
    B=sl.splu((L+sp.diags(C/dt+gb+gt)).tocsc());th=np.zeros(n)
    # thermocouples: three rows of five on the large face, between casing and POM plate
    sens=[];iy=np.argmin(abs(cy-(yc+cas/2)))
    for zz in(.091*.82,.091*.48,.091*.10):
        for xx in(0,.034,.066,.034,.066):sens.append(G_[np.argmin(abs(cx-xx)),iy,np.argmin(abs(cz-pad-zz))])
    tt=[0.];out=[T0];jm=[T0];Ein=Eo=0
    qf=(lambda t:np.interp(t,Qm[I][:,0],Qm[I][:,1])) if q is None else q
    for i in range(int(round(tend/dt))):
        t=(i+1)*dt;P=qf(t-dt/2);th=B.solve(C/dt*th+P*w);tt.append(t);out.append(T0+th[sens].mean());jm.append(T0+4*(w*th).sum());Ein+=P*dt/4;Eo+=((gb+gt)*th).sum()*dt
    return np.array(tt),np.array(out),np.array(jm),abs((C*th).sum()+Eo-Ein)/Ein,n,th[sens].reshape(3,5).mean(1)

def err(n,**kw):
    t,y=model(n,END[n],**kw)[:2];m=T[n][:,0]>30;return np.interp(T[n][m,0],t,y)-T[n][m,1]
if __name__=='__main__':
    f=lambda n,e:'%d A: largest error %+.2f K, RMS %.2f K'%(n,e[abs(e).argmax()],np.sqrt((e**2).mean()))
    print('no contact resistance');[print(' ',f(n,err(n))) for n in T]
    r=least_squares(lambda p:err(75,Rc=p[0]*1e-3),[1.],bounds=(0,30),diff_step=.05).x[0]*1e-3;print('contact resistance fitted at 75 A: %.2e m2K/W'%r)
    [print(' ',f(n,err(n,Rc=r))) for n in T]
