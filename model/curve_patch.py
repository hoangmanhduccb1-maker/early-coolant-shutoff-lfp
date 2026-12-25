"""Thay duong cong dien the graphite (mac dinh Chen 2020) bang duong cong cua bo tham so khac trong PyBaMM, tren moi module cua mo hinh rut gon"""
import sys;sys.path.insert(0,'.')
import numpy as np,pybamm
import vung as V,doi_chieu_a123 as DA,bo_chinh as B,hieu_chuan as H,amp20,rom,dfn,toi_uu,nhom_moi as NM,chia_nuoc as CN
def va(n):
    if n=='Chen2020':return
    f=pybamm.ParameterValues(n)['Negative electrode OCP [V]'];g=np.linspace(.002,.998,500)
    tb=np.array([float(np.asarray((f(pybamm.Scalar(v))*pybamm.Scalar(1)).evaluate()).ravel()[0]) for v in g]);U=lambda x:np.interp(np.asarray(x,float),g,tb)
    for m in(rom,amp20,H,B,V,DA,toi_uu,NM,CN):m.Un=U
    p0=dfn.params
    def P(**k):
        p=p0(**k);p.update({'Negative electrode OCP [V]':f});return p
    dfn.params=P
def bo():
    """bo tham so chinh, bang dien tro tinh lai voi duong cong da thay"""
    r=V.bo_chinh();z=dict(zip(H.RG,r['z']));r['ra'],r['rc']=H.tab(z['j0'],z['Ea'],z['D']);return r,z
