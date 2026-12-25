"""Extra 3-D runs on the 15-channel plate. python3 lib3d.py <name> <inlet C> <stop s> <dt s> <flow case dir> <channel json> <iterations>
One pass: heat source from the 2-D model, transient 3-D thermal solution, margin from the 3-D cell temperature.
More passes: heat source recomputed by the electrochemical model from the 3-D temperature until the margin settles."""
import sys,os,json,subprocess
os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('OMP_NUM_THREADS','1')
HERE=os.path.dirname(os.path.abspath(__file__));MD=os.path.dirname(HERE);W=os.environ.get('WORK3D',HERE);sys.path.insert(0,MD);os.chdir(MD)
nm,T,ts,dt,flow,kj,nit=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]),sys.argv[5],sys.argv[6],int(sys.argv[7]);sys.argv=['x']
import warnings;warnings.filterwarnings('ignore')
import bo_moi as BM,hieu_chuan as H,chia_nuoc as CN,numpy as np,CoolProp.CoolProp as CP
r=BM.chinh();z=dict(zip(BM.RG,r['z']));M=H.model(z,r['ra'],r['rc'],nx=20,ny=30,dt=dt)
MT={15.:[90,180,285,405,510,615,735,840],10.:[70,140,250,380,490,610,730,840]}[dt]
lv=np.clip((ts-np.arange(M.nst)*dt)/dt,0,1);f=json.load(open(kj))['f']
def seg(Q):
    a=0;S=[]
    for t in MT:b=round(t/dt);S.append(dict(t=float(t),on=int(t<=ts),q=Q[a:b].mean(0).reshape(20,15,2).mean(2).tolist()));a=b
    return S
o=CN.chay(M,T+273.15,lv,f,full=True);Q=np.array([h[1] for h in o[3][:M.nst]])/(M.p['t']/2)
env=dict(os.environ,PYTHONPATH=W,NUOCV=','.join(repr(float(CP.PropsSI(k,'T',T+273.15,'P',2e5,'INCOMP::MEG-50%'))) for k in('D','C','V','L')))
out=[]
for it in range(nit):
    sj='%s/s_%s_%d.json'%(W,nm,it);rj='%s/r_%s_%d.json'%(W,nm,it);json.dump(dict(Tin=T+273.15,dt=dt,segs=seg(Q)),open(sj,'w'))
    p=subprocess.run([sys.executable,W+'/giai_amg.py',flow,sj,rj],env=env,cwd=W,capture_output=True,text=True)
    if p.returncode:print(p.stderr[-1500:]);sys.exit(1)
    R=json.load(open(rj));t=np.r_[0,[x['t'] for x in R]];Tc=np.concatenate([np.full((1,20,15),T+273.15),np.array([x['Tcell'] for x in R])]);Tm=Tc.mean((1,2));Tc=np.repeat(Tc,2,2).reshape(len(t),-1)
    soc=np.full(M.n,.1);j=np.full(M.n,M.Iden);an=[];Qn=[]
    for i_ in range(M.nst):
        u=i_*dt;i=min(np.searchsorted(t,u,'right')-1,len(t)-2);w=(u-t[i])/(t[i+1]-t[i]);j,q,V,m=M.elec(soc,Tc[i]*(1-w)+Tc[i+1]*w,j);soc=soc+j*dt/3600/M.p['qA'];an.append(m.min()*1e3);Qn.append(q/(M.p['t']/2))
    Qn=np.array(Qn);out.append(dict(name=nm,it=it,Tin=T,ts=ts,dt=dt,M=float(min(an)),Tmax=max(x['Tmax'] for x in R)-273.15,Tmean=float(Tm[-1]-273.15),M2D=float(o[0]),Q3D_kJ=float(sum(np.sum(s['q'])*1e-4*.0036*0+np.mean(s['q'])*(s['t']-a) for s,a in zip(seg(Q),[0]+MT[:-1]))*.2*.15*.0072/1e3),bal=[x['bal'] for x in R]))
    print(out[-1],flush=True);json.dump(out,open('%s/k_%s.json'%(W,nm),'w'));Q=Qn
