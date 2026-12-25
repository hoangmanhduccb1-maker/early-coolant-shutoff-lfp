import os,sys
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)));os.chdir(sys.path[0]);sys.argv=['x']
from bai_2d import ALL,brentq,lv,may,simv
def f(a):
    k,T=a;M=may(ALL[k]);r=lambda x,t:simv(M,x+273.15,lv(M,t))[0]
    m=r(T,840.);return k,T,T-brentq(lambda x:r(x,180.)-m,T-15,T,xtol=.005)
