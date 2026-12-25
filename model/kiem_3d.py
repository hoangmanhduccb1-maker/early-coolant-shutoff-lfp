"""Margin from stored 3-D cell temperatures for the numerical checks: base, 5 s step, finer mesh, edge and tab heat loss. python3 kiem_3d.py"""
import sys;sys.path.insert(0,'.')
import warnings;warnings.filterwarnings('ignore')
import bo_moi as BM,json,os,hieu_chuan as H,numpy as np,pickle
r=BM.chinh();z=dict(zip(BM.RG,r['z']));M=H.model(z,r['ra'],r['rc'],nx=20,ny=30,dt=15.);K={}
F={('goc',10,k):'../results_3d/r_sau_Z_10_%s.json'%k for k in('tat','lt')}
F.update({('goc',29,k):'../results_3d/r_sau_Z_29_%s.json'%k for k in('tat','lt')})
F.update({('dt5',10,k):'../results_3d/dt5_%s.json'%k for k in('tat','lt')});F.update({('min',10,k):'../results_3d/min_%s.json'%k for k in('tat','lt')})
F.update({('mep',T,k):'../results_3d/r_mep_sau_Z_%d_%s.json'%(T,k) for T in(10,29) for k in('tat','lt')})
for q,f in F.items():
    if not os.path.exists(f):continue
    R=json.load(open(f));T0=q[1]+273.15;t=np.r_[0,[x['t'] for x in R]];Tc=np.concatenate([np.full((1,20,15),T0),np.array([x['Tcell'] for x in R])]);Tc=np.repeat(Tc,2,2).reshape(len(t),-1);soc=np.full(M.n,.1);j=np.full(M.n,M.Iden);an=[]
    for i_ in range(M.nst):
        u=i_*M.dt;i=min(np.searchsorted(t,u,'right')-1,len(t)-2);w=(u-t[i])/(t[i+1]-t[i]);j,_,V,m=M.elec(soc,Tc[i]*(1-w)+Tc[i+1]*w,j);soc=soc+j*M.dt/3600/M.p['qA'];an.append(m.min()*1e3)
    K[q]=(min(an),max(x['Tmax'] for x in R)-273.15,Tc[-1].mean()-273.15);print(q,'M %.2f Tmax %.3f mean %.3f'%K[q])
for a in('goc','dt5','min','mep'):
    for T in(10,29):
        if (a,T,'lt') in K and (a,T,'tat') in K:print(a,T,'gain %.2f'%(K[a,T,'tat'][0]-K[a,T,'lt'][0]))
pickle.dump(K,open('cache/kiem_3d.pkl','wb'))
