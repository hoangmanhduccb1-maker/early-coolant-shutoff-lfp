"""Thu lich bom voi sai lech van hanh. 21 bo tham so qua phep do A123 + bo chinh; moi bo x thoi diem tat x nuoc vao x tinh huong.
Bo chinh: dien hoa cua bo 6 (khong ma o ca 27 va 30 C trong phep do A123), nhiet va hinh hoc theo so lieu cong bo (P trong amp20.py);
Rext = 0,78 mOhm hieu chuan de xa 4C tang 17,0 C dung nhu so do (Lin 2022)"""
from bo_chinh import *
from toi_uu import simg as _s
P0=dict(Rext=.78e-3,kpad=3.,kz=.51,rcp=2.34e6,h=680.,cu=1e-5,al=1.5e-5,Q=.5,ent=1.,hair=12.)
def bo_chinh():
    r=dict(nap()[0][6]);z=dict(zip(RG,r['z']));z.update(P0);r['z']=[z[k] for k in RG];return r
def simv(M,Tin,g,T0=None,rest=600.):
    """nhu simg, them nhiet do dau cua cell T0 [K] khac nuoc vao; tra them nhiet do nuoc vao"""
    p=M.p;n=M.n;ph=np.ones(n);L=M.__dict__.setdefault('_L',{});X=np.full(3*n,float(Tin))
    if T0:X[:]=T0
    soc=np.full(n,p['s0']);j=np.full(n,M.Iden);m0=9.;D=0;Tm=0;r0=arr(-p['EaS'],Tin,p['Tref']);km=0
    for k in range(M.nst+int(rest/M.dt)):
        a=k<M.nst;gg=round(float(g[k]),3) if a else 1.
        if gg not in L:L[gg]=dyn.lus(M,ph,1,gg,M.dt)
        q=0.
        if a:
            j,q,V,m=M.elec(soc,X[:n],j);soc=soc+j*M.dt/3600/p['qA']
            if m.min()<m0:m0=m.min();km=k
        l,c,inl=L[gg];b=c*X;b[:n]+=q;b[2*n:]+=inl*Tin;X=l.solve(b);r=arr(-p['EaS'],X[:n],p['Tref'])
        if a:D+=r.mean()/M.nst;Tm=max(Tm,X[:n].max())
        else:D+=np.maximum(r-r0,0).mean()/M.nst
    return m0*1e3,D,Tm-273.15,km/M.nst
def may(r,Ra=1.,R=1.,Q=1.,C=3.,mep=None):
    z=dict(zip(RG,r['z']));z['Q']*=Q;M=model(z,r['ra']*Ra,r['rc']*R,C=C)
    if mep is not None:e=pickle.load(open('cache/mep.pkl','rb'));M.p.update(he=e['h'],Gt=e['G'],Ta=mep+273.15)
    return M
# tinh huong: (tham so may, lech nuoc vao, lech thoi diem tat s, nhiet do dau cell C, ti le luu luong ro khi tat)
TH={'chuan':({},0,0,None,0),'nuoc -2':({},-2,0,None,0),'nuoc +2':({},2,0,None,0),'tat som 60 s':({},0,-60,None,0),'tat muon 60 s':({},0,60,None,0),'luu luong -30%':(dict(Q=.7),0,0,None,0),'luu luong +30%':(dict(Q=1.3),0,0,None,0),
 'ro 5% khi tat':({},0,0,None,.05),'cell dau 20 C':({},0,0,20.,0),'cell dau 10 C':({},0,0,10.,0),'cell dau 40 C':({},0,0,40.,0),'dong +5%':(dict(C=3.15),0,0,None,0),'dien tro +30%':(dict(Ra=1.3,R=1.3),0,0,None,0),'dien tro +60%':(dict(Ra=1.6,R=1.6),0,0,None,0),
 'mep va tab o 0 C':(dict(mep=0.),0,0,None,0),'goc lanh':(dict(Ra=1.3,R=1.,Q=1.3,mep=0.),-2,60,20.,.05),'goc nong':(dict(Ra=1.3,R=1.3,Q=.7,mep=40.),2,-60,40.,0)}
T1=(0.,120.,180.,240.,336.,840.);TV=(25.,27.,29.)
def job(a):
    k,t=a;R,ok,_=nap();r=bo_chinh() if k<0 else R[k];kw,dT,ds,T0,ro=TH[t];M=may(r,**kw);o=np.zeros((len(T1),len(TV),4))
    for i,t1 in enumerate(T1):
        g=lich(M,t1 if t1 in(0.,840.) else t1+ds);g=np.maximum(g,ro)
        for l,T in enumerate(TV):o[i,l]=simv(M,T+dT+273.15,g,T0+273.15 if T0 else None)
    return k,t,o
if __name__=='__main__':
    t=time.time();R,ok,_=nap();r=bo_chinh();d=dtable(None,Cs=(3.,4.,5.),Ts=(25.,35.,45.),**{b:dict(zip(RG,r['z']))[a] for a,b in(('j0','j0_an'),('Ea','Ea_an'),('D','D'))});z=dict(zip(RG,r['z']))
    H=dis(d,4.,h=12.,nx=10,ny=8,dt=15.,Rext=z['Rext'])[2];k=np.argmax(H[:,3]<2.5) if (H[:,3]<2.5).any() else len(H)-1;print('bo chinh: tang nhiet xa 4C %.1f (do 17) DCR %.2f'%(H[k,1],1e3*(np.interp(.5,SD,d[0][:,0,1])/A+z['Rext'])),flush=True)
    with mp.Pool(3) as p:o={(k,n):v for k,n,v in p.imap_unordered(job,[(int(k),n) for n in TH for k in[-1]+list(ok)],chunksize=2)}
    pickle.dump((o,T1,TV,list(TH)),open('cache/vung.pkl','wb'))
    for l,T in enumerate(TV):
        print('--- nuoc %g C: bien nho nhat 21 bo (bo chinh) | lieu lon nhat | Tmax ; theo T1='%T,T1)
        for n in TH:
            X=np.array([o[int(k),n][:,l] for k in ok]);print('%-18s'%n,' '.join('%5.1f(%4.1f)'%(a,b) for a,b in zip(X[:,:,0].min(0),o[-1,n][:,l,0])),'|',np.round(X[:,:,1].max(0),2),'|',np.round(X[:,:,2].max(0),1))
    print(round(time.time()-t))
