"""CHT 3D tam 15 kenh voi bo chinh moi. python3 ba_chieu.py nguon|bien ; ca = (ong gop, nuoc vao, lich). Dong chay: openfoam (10 C) (10 C), openfoam (29 C) (29 C)"""
import sys;sys.path.insert(0,'.')
import warnings;warnings.filterwarnings('ignore')
import bo_moi as BM,json,hieu_chuan as H,chia_nuoc as CN,numpy as np,pickle
r=BM.chinh();z=dict(zip(BM.RG,r['z']));O='../results_3d/';MT=[90,180,285,405,510,615,735,840]
CA=[('sau_Z',T,k) for T in(10,29) for k in('lt','tat')];TT={10:10.,29:29.};TA=273.15  # mep va tab o 0 C; he so khop phep xa 4C (mep.pkl)
M=H.model(z,r['ra'],r['rc'],nx=20,ny=30,dt=15.);e_=pickle.load(open('cache/mep.pkl','rb'));M.p.update(he=e_['h'],Gt=e_['G'],Ta=TA);p=M.p;dy=p['W']/M.ny;ix=np.repeat(np.arange(M.nx),M.ny);iy=np.tile(np.arange(M.ny),M.nx);gg=p['he']*p['t']/2*(((ix==0)|(ix==M.nx-1))/M.dx+((iy==0)|(iy==M.ny-1))/dy)
for t_ in(M.tp,M.tn):gg[t_]+=p['Gt']/2*(p['t']/.0072)/(len(t_)*M.dx*dy)
lv=lambda t:np.clip((t-np.arange(M.nst)*M.dt)/M.dt,0,1)
if sys.argv[1]=='nguon':
    for g,T,k in CA:
        ts=180. if k=='tat' else 840.;f=json.load(open('../results_3d/flow_%dC_%s_kenh.json'%(T,g)))['f'];o=CN.chay(M,TT[T]+273.15,lv(ts),f,full=True);Q=np.array([h[1]+gg*(h[0]-TA) for h in o[3][:M.nst]])/(M.p['t']/2);a=0;S=[]
        for t in MT:b=round(t/M.dt);S.append(dict(t=float(t),on=int(t<=ts),q=Q[a:b].mean(0).reshape(20,15,2).mean(2).round(1).tolist()));a=b
        W_=[sum(map(sum,s['q']))*1e-4*M.p['t'] for s in S];json.dump(dict(Tin=TT[T]+273.15,dt=15.,nOuter=120,he=float(p['he']),Gt=float(p['Gt']),Ta=TA,segs=S,bien2d=o[0],Tm2d=o[2]),open(O+'mep_%s_%d_%s.json'%(g,T,k),'w'));print(g,T,k,'bien 2D %.2f'%o[0],'D2 %.4f nguon W %.2f..%.2f'%(o[1],min(W_),max(W_)))
else:
    KQ={}
    import os
    for g,T,k in CA:
        if not os.path.exists(O+'r_mep_%s_%d_%s.json'%(g,T,k)):continue
        R=json.load(open(O+'r_mep_%s_%d_%s.json'%(g,T,k)));t=np.r_[0,[x['t'] for x in R]];Tc=np.concatenate([np.full((1,20,15),TT[T]+273.15),np.array([x['Tcell'] for x in R])]);Tc=np.repeat(Tc,2,2).reshape(len(t),-1);soc=np.full(M.n,.1);j=np.full(M.n,M.Iden);an=[]
        for q_ in range(M.nst):
            u=q_*M.dt;i=min(np.searchsorted(t,u,'right')-1,len(t)-2);w=(u-t[i])/(t[i+1]-t[i]);j,q,Vv,m=M.elec(soc,Tc[i]*(1-w)+Tc[i+1]*w,j);soc=soc+j*M.dt/3600/M.p['qA'];an.append(m.min()*1e3)
        J=json.load(open(O+'mep_%s_%d_%s.json'%(g,T,k)));KQ[g,T,k]=dict(M=min(an),an=an,t=t,Tmax=np.r_[TT[T],[x['Tmax']-273.15 for x in R]],Tm=Tc.mean(1)-273.15,M2=J['bien2d']);print(g,T,k,'M 3D %.2f (2D %.2f) Tmax %.3f Ttb cuoi %.3f'%(min(an),J['bien2d'],KQ[g,T,k]['Tmax'].max(),KQ[g,T,k]['Tm'][-1]))
    pickle.dump(KQ,open('cache/ba_chieu_mep.pkl','wb'))
