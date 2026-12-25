"""Why the constant of the 26650 cell is negative: fill level of the graphite surface, solid diffusivity, warming during the charge."""
import sys,os
os.chdir(os.path.dirname(os.path.abspath(__file__)));sys.path.insert(0,'.');sys.argv=['x']
import warnings;warnings.filterwarnings('ignore')
import pybamm,numpy as np,dfn,doi_chieu_a123 as DA,bo_moi as BM,hieu_chuan as H,multiprocessing as mp
G=[BM.chinh()]+BM.nap8()
PA=((.1,-20.),(.3,-10.),(.5,0.),(1.,10.),(2.,15.),(3.,25.));PB=((1.2,-20.),(2.,-10.),(3.2,0.),(5.2,10.),(7.6,15.),(10.,25.))
def f(a):
    """lowest anode potential [mV], surface stoichiometry there; k set, c cell, fd factor on the diffusivity, dT linear rise during the charge"""
    k,c,C,T,fd,dT=a;z=dict(zip(H.RG,G[k]['z']));q=dfn.params(h_scale=1. if c=='B' else None,j0_an=z['j0'],Ea_an=z['Ea'],D=z['D']*fd);T+=273.15;te=2520/C
    if c=='B':q.update({"Electrode height [m]":DA.S26})
    q.update({"Ambient temperature [K]":(lambda y,z,t:T+dT*t/te) if dT else T,"Initial temperature [K]":T,"Current function [A]":-C*20,
      "Initial concentration in negative electrode [mol.m-3]":(.81-.79*.9)*30555,"Initial concentration in positive electrode [mol.m-3]":(.0038+.9*(.79*30555*.58*34)/(22806*.374*80))*22806})
    s=pybamm.Simulation(pybamm.lithium_ion.DFN(),parameter_values=q,solver=pybamm.IDAKLUSolver()).solve(np.linspace(0,te,71))
    v=s[DA.V_].entries;v=v if v.ndim==1 else v[-1];i=v.argmin();return 1e3*float(v[i]),float(s["Negative particle surface stoichiometry"].entries[:,i].max())
if __name__=='__main__':
    K=[('AMP20','A',1.,0),('26650','B',1.,0),('26650, D x1.5','B',1.5,0),('26650, D x2','B',2.,0),('26650, 5 K warmer at the end','B',1.,5)]
    with mp.Pool() as p:
        o=p.map(f,[(0,c,C,T,fd,dT) for n,c,fd,dT in K for C,T in(PA if c=='A' else PB)]);S=np.array(p.map(f,[(k,'B',C,T,1.,0) for k in range(1,69) for C,T in PB]))[:,0].reshape(68,6)
    for i,(n,*_) in enumerate(K):v=np.array(o[6*i:6*i+6]);print('%s: median %.1f mV; potentials %s mV; surface fill %s'%(n,np.median(v[:,0]),v[:,0].round(1),v[:,1].round(3)))
    ok=(S>-300).all(1);m=np.median(S[ok],1);print('%d of 68 sets never have a full surface: constants %.0f to %.0f mV, median %.0f, positive %d'%(ok.sum(),m.min(),m.max(),np.median(m),(m>0).sum()))
