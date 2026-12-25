"""Ban do thoi diem tat bom toi uu theo toc do sac C va be day duong dan nhiet (f x 7,2 mm, lam mat mot mat). Moi diem: chinh nuoc vao de lieu lao hoa = 35 C deu va Tmax <= cap"""
import sys;sys.path.insert(0,'.')
from toi_uu import *
CM=np.array([1.5,2.,3.,4.,5.,6.,6.6]);TM=np.arange(5,66,10.)
def tabm(j0):
    f='cache/tabm_%g.pkl'%j0
    if os.path.exists(f):return pickle.load(open(f,'rb'))
    a=np.zeros((71,len(TM),len(CM)));b=a.copy();V=np.zeros((len(TM),len(CM)));se=V.copy()
    for i,T in enumerate(TM):
        for l,c in enumerate(CM):
            s,ph,v=dfn.charge(c,T,j0_an=j0,D=3e-14);j=c*20/A;a[:,i,l]=np.interp(SG,s,(Un(xs(s))-ph)/j);b[:,i,l]=np.interp(SG,s,(v-Ucell(s))/j);V[i,l]=v.max();se[i,l]=s[-1]
    pickle.dump((a,b,V,se),open(f,'wb'));return a,b,V,se
def mm(j0,C,f,nst=28,nx=8,ny=5,**kw):
    a,b,_,_=tabm(j0);M=Cell((np.zeros((71,len(TG),len(CG))),)*2,nx=nx,ny=ny,dt=.7*3600/C/nst,**dict(dict(C=C,t=.0144*f,Npair=80*f),**kw))
    fa,fc=(RGI((SG,TM,CM),np.log(np.maximum(q,1e-6)),bounds_error=False,fill_value=None) for q in(a,b))
    def res(s,T,j):
        X=np.c_[np.clip(s,.1,.8),T-273.15,np.abs(j)/M.p['qA']];return np.exp(fa(X)),np.exp(fc(X))+M.p['Rext']*A
    M.res=res;return M
def gts(M,ts):
    k=np.arange(M.nst);return np.clip(ts*M.nst-k,0,1).round()
def diem(a):
    j0,C,f,cap=a;M=mm(j0,C,f);R=[]
    for n in range(0,M.nst+1,2):
        try:R.append((n/M.nst,)+tun(M,(np.arange(M.nst)<n).astype(float),cap))
        except Exception as e:R.append((n/M.nst,)+(np.nan,)*4)
    # do tang nhiet doan nhiet: tat bom suot, chi tinh nhiet sinh / nhiet dung cell
    R=np.array(R);k=int(np.nanargmax(R[:,2]));o=simg(M,R[k,1]+273.15,(np.arange(M.nst)<2*k).astype(float));q=o[3][:,2];tc=q.sum()*M.dt/(M.p['rcp']*M.p['t']/2)
    return dict(j0=j0,C=C,f=f,cap=cap,R=R,ts=R[k,0],dTad=tc,q=q,H=o[3])
if __name__=='__main__':
    t=time.time()
    with mp.Pool(4) as p:
        for j0,x in zip((1.,2.,4.),p.map(tabm,(1.,2.,4.))):print(j0,'V max theo C o 25-35C',x[2][2:4].round(2).tolist(),'SOC cuoi min',x[3].min().round(3),flush=True)
        o=p.map(diem,[(2.,C,f,50.) for C in(2.,3.,4.,5.,6.) for f in(.5,1.,2.,3.,4.)],chunksize=1)
    pickle.dump(o,open('cache/bando.pkl','wb'));print(round(time.time()-t))
    for r in o:
        R=r['R'];k=int(np.nanargmax(R[:,2]));print('C%g f%g ts* %.2f bien %.1f (tat %.1f, lien tuc %.1f) Tin %.1f Tmax %.1f lieu %.2f dTad %.1f'%(r['C'],r['f'],r['ts'],R[k,2],R[0,2],R[-1,2],R[k,1],R[k,4],R[k,3],r['dTad']))
