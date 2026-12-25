"""Bo tham so chinh thay cho 'nom': nom (j0=2, Ea=53,4 kJ/mol, D=3e-14) ma lithium o phep do A123 (4C, 27-30 C) trong khi cell that khong ma -> loai.
Chon trong cac bo qua phep do ay bo gan trung vi nhat ve nguong va bien cua bon lich bom"""
import sys;sys.path.insert(0,'.')
from hieu_chuan import *
from toi_uu import simg
def nap():
    R=[r for r in pickle.load(open('cache/hc.pkl','rb')) if 'err' not in r];b=pickle.load(open('cache/bv.pkl','rb'));m=pickle.load(open('cache/a123.pkl','rb'))
    return [R[k] for k in b['ix']],np.where(m[:,1]>=0)[0],m
def lich(M,t1,t2=840.,g1=1.):
    """bom chay den t1, tat den t2, chay lai"""
    e=np.arange(M.nst)*M.dt;f=lambda t:np.clip((t-e)/M.dt,0,1);return g1*(f(t1)+1-f(t2)) if t2<840 else g1*f(t1)
def ga(k):
    R,ok,m=nap();r=R[k];M=model(dict(zip(RG,r['z'])),r['ra'],r['rc'])
    return k,[simg(M,302.15,lich(M,t))[:3] for t in(0.,180.,336.,840.)]
if __name__=='__main__':
    R,ok,m=nap()
    with mp.Pool(4) as p:o=dict(p.map(ga,ok,chunksize=1))
    F=np.array([list(R[k]['th'])+[o[k][i][0] for i in range(4)] for k in ok]);d=np.abs((F-np.median(F,0))/F.std(0)).max(1)
    for q in np.argsort(d)[:6]:
        k=ok[q];print('bo %d lech %.2f | 27C %.1f 30C %.1f -20C %.1f mV | nguong %s | bien 29C (0,180,336,840 s) %s | tang nhiet xa %.1f DCR %.2f |'%(k,d[q],*m[k],np.round(R[k]['th'],1),np.round(F[q,3:],1),R[k]['rise'],R[k]['dcr']),{a:float('%.3g'%b) for a,b in zip(RG,R[k]['z'])})
    print('trung vi',np.round(np.median(F,0),1));pickle.dump((int(ok[np.argmin(d)]),o),open('cache/bo_chinh.pkl','wb'))
