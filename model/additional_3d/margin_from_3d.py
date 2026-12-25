"""Extra 3-D runs on the 15-channel plate. python3 lib3d.py <name> <inlet C> <stop s> <dt s> <flow case dir> <channel json> <iterations>
One pass: heat source from the 2-D model, transient 3-D thermal solution, margin from the 3-D cell temperature.
More passes: heat source recomputed by the electrochemical model from the 3-D temperature until the margin settles."""
import sys,os,json,subprocess
os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('OMP_NUM_THREADS','1')
HERE=os.path.dirname(os.path.abspath(__file__));MD=os.path.dirname(HERE);W=os.environ.get('WORK3D',HERE);sys.path.insert(0,MD);os.chdir(MD)
T,dt=10.,15.;fs=sys.argv[1:];sys.argv=['x']
import warnings;warnings.filterwarnings('ignore')
import bo_moi as BM,hieu_chuan as H,chia_nuoc as CN,numpy as np,CoolProp.CoolProp as CP
r=BM.chinh();z=dict(zip(BM.RG,r['z']));M=H.model(z,r['ra'],r['rc'],nx=20,ny=30,dt=dt)
MT={15.:[90,180,285,405,510,615,735,840],10.:[70,140,250,380,490,610,730,840]}[dt]

for fT in fs:
    f,T=fT.rsplit(':',1);T=float(T)
    R=json.load(open(f));t=np.r_[0,[x['t'] for x in R]];Tc=np.concatenate([np.full((1,20,15),T+273.15),np.array([x['Tcell'] for x in R])]);Tc=np.repeat(Tc,2,2).reshape(len(t),-1);soc=np.full(M.n,.1);j=np.full(M.n,M.Iden);an=[]
    for i_ in range(M.nst):
        u=i_*dt;i=min(np.searchsorted(t,u,'right')-1,len(t)-2);w=(u-t[i])/(t[i+1]-t[i]);j,q,V,m=M.elec(soc,Tc[i]*(1-w)+Tc[i+1]*w,j);soc=soc+j*dt/3600/M.p['qA'];an.append(m.min()*1e3)
    print(f,'M %.4f Tmax %.4f'%(min(an),max(x['Tmax'] for x in R)-273.15))
