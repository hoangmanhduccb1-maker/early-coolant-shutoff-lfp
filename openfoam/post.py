"""Hau xu ly: T_cell(x), T_water(x), can bang nang luong, dp. python3 post.py <caseDir> <design.json> [dx] [refz]"""
import re,sys,json,os,numpy as np
def luoi(case,r):
    """tam va the tich tung o (luoi hop chu nhat) doc thang tu polyMesh, khong can postProcess. Tra ve C [m], V [m3]"""
    d='%s/constant/%s/polyMesh/'%(case,r)
    def body(f):
        s=open(d+f).read();m=re.search(r'\n(\d+)\s*\n\(',s);return s[m.end():s.rindex(')')]
    P=np.array(re.sub('[()]',' ',body('points')).split(),float).reshape(-1,3);F=np.array(re.sub(r'\d+\(|\)',' ',body('faces')).split(),int).reshape(-1,4)
    o=np.array(body('owner').split(),int);n=np.array(body('neighbour').split(),int);n=n[n>=0];N=o.max()+1
    lo=np.full((N,3),9.);hi=-lo;a=P[F].min(1);b=P[F].max(1)
    np.minimum.at(lo,o,a);np.maximum.at(hi,o,b);np.minimum.at(lo,n,a[:len(n)]);np.maximum.at(hi,n,b[:len(n)]);return (lo+hi)/2,(hi-lo).prod(1)
def fld(f):
    s=open(f).read();m=re.search(r'internalField\s+nonuniform List<\w+>\s*(\d+)\s*\(',s)
    n=int(m[1]);b=s[m.end():s.index('\n)',m.end())]
    return np.fromstring(b.replace('(',' ').replace(')',' '),sep=' ').reshape(n,-1).squeeze()
def post(case,D,dx=.5,rz=1):
    L=10*len(D['q']);H=dict(dict(H=3.6),**D.get('geo',{}))['H'];ro,cp=D.get('props',{}).get('water',[1065,3400])[:2]
    t=str(max(int(d) for d in os.listdir(case) if d.isdigit()));nx,ny=round(L/dx),round(5/dx);nyw=round(4/dx)
    T=fld(f'{case}/{t}/cell/T').reshape(6*rz,ny,nx);Tw=fld(f'{case}/{t}/water/T').reshape(5*rz,nyw,nx);U=fld(f'{case}/{t}/water/U')[:,0].reshape(5*rz,nyw,nx);p=fld(f'{case}/{t}/water/p_rgh').reshape(5*rz,nyw,nx)
    m=np.abs(U).sum((0,1));Tb=(np.abs(U)*Tw).sum((0,1))/m
    A=4e-3*1e-3/(nyw*5*rz);md=ro*m.mean()*A;out=-1 if D['dir']>0 else 0
    Qin=sum(D['q'])*1e-2*5e-3*H*1e-3;Qout=md*cp*(Tb[out]-D['Tin'])
    n=round(10/dx)
    return dict(Tcell=T.mean((0,1)).reshape(-1,n).mean(1).tolist(),Tb=Tb.reshape(-1,n).mean(1).tolist(),Tmax=T.max(),Tmin=T.min(),Qin=Qin,Qout=Qout,err_pct=100*(Qout/Qin-1),dp=float(p.mean((0,1)).max()-p.mean((0,1)).min()))
if __name__=='__main__':
    r=post(sys.argv[1],json.load(open(sys.argv[2])),*(float(sys.argv[3]),int(sys.argv[4])) if len(sys.argv)>4 else ());print({k:(np.round(v,3).tolist() if isinstance(v,list) else round(float(v),5)) for k,v in r.items()})
