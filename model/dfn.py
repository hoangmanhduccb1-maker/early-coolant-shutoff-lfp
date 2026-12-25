"""Mo hinh dien hoa DFN (PyBaMM) cho cap dien cuc LFP/graphite cua A123, quy doi sang AMP20.
Bo tham so goc: Prada2013 trong PyBaMM (A123 26650); nang luong hoat hoa graphite va chat dien ly: Ecker 2015."""
import numpy as np, pybamm
from pybamm.input.parameters.lithium_ion import Prada2013
A_PAIR=1.2; Q=20.                              # m2 (40 cap x 0,20 x 0,15 m), Ah
R=pybamm.constants.R
def arr(E,T): return pybamm.exp(E/R*(1/298.15-1/T))
def params(Ea_an=53.4e3,j0_an=1.,h_scale=None,D=3e-15):
    p=pybamm.ParameterValues("Prada2013");k=(Q/A_PAIR)/(2.3/0.18) if h_scale is None else h_scale
    j=Prada2013.graphite_LGM50_electrolyte_exchange_current_density_Chen2020;ce=Prada2013.electrolyte_conductivity_Prada2013
    p.update({"Negative electrode thickness [m]":34e-6*k,"Positive electrode thickness [m]":80e-6*k,"Electrode height [m]":A_PAIR,"Electrode width [m]":1.,
      "Nominal cell capacity [A.h]":Q,"Current function [A]":Q,"Reference temperature [K]":298.15,"Ambient temperature [K]":298.15,"Initial temperature [K]":298.15,
      "Negative electrode exchange-current density [A.m-2]":lambda c_e,c_s,cm,T: j0_an*j(c_e,c_s,cm,298.15)*arr(Ea_an,T),
      "Negative particle diffusivity [m2.s-1]":lambda sto,T:D*arr(30.3e3,T),
      "Electrolyte conductivity [S.m-1]":lambda c_e,T:ce(c_e,T)*arr(17.1e3,T),
      "Electrolyte diffusivity [m2.s-1]":lambda c_e,T:2e-10*arr(17.1e3,T),
      "Upper voltage cut-off [V]":4.2},check_already_exists=False)
    return p
def charge(C,Tc,s0=.1,s1=.8,**k):
    """sac dang nhiet; tra ve soc, dien the anode phia mang ngan (V), dien ap (V), OCV dau cuoi"""
    p=params(**k);T=Tc+273.15;p.update({"Ambient temperature [K]":T,"Initial temperature [K]":T,"Current function [A]":-C*Q})
    x=lambda s:.81-.79*(1-s); y=lambda s:.0038+ (1-s)*(.79*30555*.58*34)/(22806*.374*80)
    p.update({"Initial concentration in negative electrode [mol.m-3]":x(s0)*30555,"Initial concentration in positive electrode [mol.m-3]":y(s0)*22806})
    m=pybamm.lithium_ion.DFN();s=pybamm.Simulation(m,parameter_values=p,solver=pybamm.IDAKLUSolver());te=np.linspace(0,(s1-s0)*3600/C,71);o=s.solve(te)
    n=len(o.t);v="Negative electrode surface potential difference at separator interface [V]"
    return s0+C*o.t/3600,o[v].entries,o["Voltage [V]"].entries
