"""Loi giai doc lap cho nhiet ca tam: ghep 4 vung vao mot he an duy nhat (khong lap giua cac vung), dung luoi va luu luong qua mat (phi) cua OpenFOAM.
python3 giai_lien.py <case_dong_chay> <lich.json> <ra.json> [dt]"""
import sys,os,re,json,time,numpy as np,scipy.sparse as sp,scipy.sparse.linalg as sl
from post import fld
src,sj,ra=sys.argv[1:4];S=json.load(open(sj));Tin=S['Tin'];dt=float(sys.argv[4]) if len(sys.argv)>4 else S['dt'];t0=time.time()
RG=('cell','pad','wall','water');from nuoc import mu,Pr,cp,rho as rh
K=np.array([(26.6,26.6,.51),(3,3,3),(200,200,200),(mu*cp/Pr,)*3]);RC=np.array([2180*1073.,2.5e6,2.43e6,rh*cp])
def doc(r):
    d='%s/constant/%s/polyMesh/'%(src,r)
    def b(f):s=open(d+f).read();return s[re.search(r'\n(\d+)\s*\n\(',s).end():s.rindex(')')]
    P=np.array(re.sub('[()]',' ',b('points')).split(),float).reshape(-1,3);F=np.array(re.sub(r'\d+\(|\)',' ',b('faces')).split(),int).reshape(-1,4)
    o=np.array(b('owner').split(),int);n=np.array(b('neighbour').split(),int);n=n[n>=0];lo=np.full((o.max()+1,3),9.);hi=-lo;A,B=P[F].min(1),P[F].max(1)
    np.minimum.at(lo,o,A);np.maximum.at(hi,o,B);np.minimum.at(lo,n,A[:len(n)]);np.maximum.at(hi,n,B[:len(n)]);return (lo+hi)/2,hi-lo,o,n
M=[doc(r) for r in RG];nr=[len(m[0]) for m in M];C=np.vstack([m[0] for m in M]);H=np.vstack([m[1] for m in M]);R=np.repeat(range(4),nr);N=len(R);V=H.prod(1);k=K[R];ro=RC[R]
c6=np.round(C*1e6).astype(int);ux=[np.unique(c6[:,a]) for a in range(3)];ix=np.stack([np.searchsorted(ux[a],c6[:,a]) for a in range(3)]);G=np.full([len(u)+1 for u in ux],-1);G[tuple(ix)]=np.arange(N)
I=[];J=[];g=[];nz=[]
for a in range(3):
    j=ix.copy();j[a]+=1;q=G[tuple(j)];m=np.where(q>=0)[0];q=q[m];I.append(m);J.append(q);nz.append(np.full(len(m),a==2));g.append(V[m]/H[m,a]/(H[m,a]/2/k[m,a]+H[q,a]/2/k[q,a]))
I,J,g,nz=map(np.concatenate,(I,J,g,nz));L=sp.coo_matrix((np.r_[g,g,-g,-g],(np.r_[I,J,I,J],np.r_[I,J,J,I])),(N,N)).tocsr()
dL=np.asarray(L.diagonal());gz=g*nz;Lz=sp.coo_matrix((np.r_[-gz,-gz],(np.r_[I,J],np.r_[J,I])),(N,N)).tocsr()+sp.diags(dL)   # tien xu ly: giu lien ket theo chieu day va dong chay
if len(sys.argv)>5:td=sys.argv[5];t=str(max(int(d) for d in os.listdir(td) if d.isdigit()));phi=fld('%s/%s/phi'%(td,t))*rh*cp
else:t=str(max(int(d) for d in os.listdir(src) if d.isdigit()));phi=fld('%s/%s/water/phi'%(src,t))*cp
w0=sum(nr[:3]);n=M[3][3];o=M[3][2][:len(n)]+w0;n=n+w0;fp,fm=np.maximum(phi,0),np.minimum(phi,0)
A=sp.coo_matrix((np.r_[fp,fm,-fp,-fm],(np.r_[o,o,n,n],np.r_[o,n,o,n])),(N,N)).tocsr();net=np.asarray(A.sum(1)).ravel();vao=np.maximum(net,0)*(net>1e-9*cp)
print('so o',N,'nuoc vao %.5e, ra %.5e kg/s; dung %.5e'%(net[net>0].sum()/cp,-net[net<0].sum()/cp,.5/6e4/2*rh),flush=True)
gl=np.zeros(N);c_=slice(0,nr[0]);X_,Y_=C[c_][:,0],C[c_][:,1];hx,hy=H[c_][:,0],H[c_][:,1]
if S.get('he'):
    x0=X_<hx*.75;x1=X_>.2-hx*.75;y0=Y_<hy*.75;y1=Y_>.15-hy*.75;gl[c_]=S['he']*V[c_]*((x0|x1)/hx+(y0|y1)/hy)
    for lo_,hi_ in((.0135,.0615),(.0885,.1365)):
        m=(X_<.01)&(Y_>lo_)&(Y_<hi_);gl[c_]+=S['Gt']*m*V[c_]/V[c_][m].sum()
    print('dan nhiet thoat mep %.4f W/K, tab %.4f W/K'%((S['he']*V[c_]*((x0|x1)/hx+(y0|y1)/hy)).sum(),2*S['Gt']))
L=L+sp.diags(gl);Lz=Lz+sp.diags(gl);nhan=gl*(S.get('Ta',Tin)-Tin)
B={1:(L+A+sp.diags(np.maximum(-net,0)+V*ro/dt)).tocsc(),0:(L+sp.diags(V*ro/dt)).tocsc()};P={}
Bz={1:(Lz+A+sp.diags(np.maximum(-net,0)+V*ro/dt)).tocsc(),0:(Lz+sp.diags(V*ro/dt)).tocsc()};B={i:b.tocsr() for i,b in B.items()}
cell=slice(0,nr[0]);iz=np.minimum((C[cell][:,0]*1e2+1e-9).astype(int),19)*15+np.minimum((C[cell][:,1]*1e2+1e-9).astype(int),14);vz=np.bincount(iz,V[cell],300)
import pyamg
def amg(Bm):
    m=pyamg.ruge_stuben_solver(Bm.tocsr(),strength=('classical',{'theta':.25}),presmoother=('gauss_seidel',{'sweep':'forward'}),postsmoother=('gauss_seidel',{'sweep':'backward'}),max_coarse=300);return m.aspreconditioner(cycle='V')
T=np.zeros(N);now=0.;out=[];E0=0
for sg in S['segs']:
    on=int(sg['on'])
    if on not in P:P[on]=amg(B[on]);print('tien xu ly',round(time.time()-t0),'s',flush=True)
    pre=P[on];Q=np.zeros(N);Q[cell]=np.array(sg['q']).ravel()[iz]*V[cell];ns=round((sg['t']-now)/dt)
    for _ in range(ns):
        b=V*ro/dt*T+Q+nhan;T,info=sl.bicgstab(B[on],b,x0=T,M=pre,rtol=1e-8,maxiter=200);assert info==0;print('.',round(time.time()-t0),end=' ',flush=True)
    now=sg['t'];Tc=np.bincount(iz,(V*T)[cell],300)/vz;E=(V*ro*T).sum();bal=(E-E0)/(Q.sum()*ns*dt);E0=E;out.append(dict(t=now,Tcell=(Tc+Tin).reshape(20,15).tolist(),Tmax=float(T[cell].max()+Tin),bal=float(bal)))
    print('%g s nong nhat %.3f trung binh %.3f C, tich/sinh %.4f (%d s)'%(now,T[cell].max()+Tin-273.15,(T*V)[cell].sum()/V[cell].sum()+Tin-273.15,bal,time.time()-t0),flush=True)
json.dump(out,open(ra,'w'));np.savez_compressed(ra.replace('.json','.npz'),T=T+Tin,C=C,H=H,R=R)
