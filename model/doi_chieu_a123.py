"""Hai rang buoc do tren cell A123 26650 (cung cap dien cuc LFP/graphite) de thu hep nguong ma lithium:
(a) sac 4C den 3,6 V, roi 1C, roi giu 3,6 V 5 phut; phong 23 C, cell trung binh 27 C, khong qua 30 C; hon 4500 chu ky, lao hoa tuong tu sac chuan (Ansean 2013/2016) -> khong ma dang ke
(b) sac 1C o -20 den -26 C: do duoc ma lithium (Petzl & Danzer 2014)
Bien = the anot nho nhat phia mang ngan [mV] cho 48 bo tham so da hieu chuan; Rext dua vao gioi han dien ap cua tung doan"""
import sys;sys.path.insert(0,'.')
from hieu_chuan import *
import pybamm
V_="Negative electrode surface potential difference at separator interface [V]";S26=20*.18/2.3
def chay(p,T,steps,s0):
    q=dfn.params(Ea_an=p['Ea'],j0_an=p['j0'],D=p['D'],h_scale=1.);T+=273.15
    q.update({"Electrode height [m]":S26,"Ambient temperature [K]":T,"Initial temperature [K]":T,"Initial concentration in negative electrode [mol.m-3]":(.81-.79*(1-s0))*30555,
      "Initial concentration in positive electrode [mol.m-3]":(.0038+(1-s0)*(.79*30555*.58*34)/(22806*.374*80))*22806})
    o=pybamm.Simulation(pybamm.lithium_ion.DFN(),parameter_values=q,experiment=pybamm.Experiment([tuple(steps)],period="10 seconds"),solver=pybamm.IDAKLUSolver()).solve()
    v=o[V_].entries;v=v if v.ndim==1 else v[-1];I=o["Current [A]"].entries;t=np.cumsum(np.r_[0,-I[:-1]*np.diff(o.t)])/3600/20+s0
    m=[1e3*c[V_].entries.min() for c in o.cycles[0].steps];return m,float(t[-1])
def f(z):
    p=dict(zip(RG,z));r=lambda C:3.6-C*20*p['Rext'];o=[]
    for T in(27.,30.):
        try:o+=[min(chay(p,T,["Charge at 4C until %.4f V"%r(4),"Charge at 1C until %.4f V"%r(1),"Hold at %.4f V for 5 minutes"%r(.5)],.05)[0])]
        except Exception as e:o+=[np.nan];print(repr(e)[:200],flush=True)
    try:o+=[min(chay(p,-20.,["Charge at 1C until %.4f V"%r(1)],.05)[0])]
    except Exception as e:o+=[np.nan];print(repr(e)[:200],flush=True)
    return o
if __name__=='__main__':
    t=time.time();R=[r for r in pickle.load(open('cache/hc.pkl','rb')) if 'err' not in r];b=pickle.load(open('cache/bv.pkl','rb'))
    if len(sys.argv)>1:print(f(R[b['ix'][0]]['z']),time.time()-t);sys.exit()
    with mp.Pool(3) as p:m=np.array(p.map(f,[R[k]['z'] for k in b['ix']],chunksize=1))
    pickle.dump(m,open('cache/a123.pkl','wb'));print(round(time.time()-t),'xong')
