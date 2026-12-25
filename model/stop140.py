"""Margin of the reference set (0) and the 68 sets with no pumping, shut-off after 140 s and after 180 s (2-D model, 3C)."""
import os,sys;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from eqsolve import *
import csv,multiprocessing as mp
def g(a):
    k,T=a;M=may(ALL[k]);return k,T,[simv(M,T+273.15,lv(M,t))[0] for t in(0.,140.,180.)]
if __name__=='__main__':
    with mp.Pool() as p:R=p.map(g,[(k,T) for T in(5.,10.,15.,20.,25.,29.) for k in range(len(ALL))],chunksize=4)
    with open('../data/shutoff_140_vs_180.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(['set','T_in_C','margin_no_pump_mV','margin_140_mV','margin_180_mV'])
        for k,T,m in R:w.writerow([k,T]+['%.3f'%x for x in m])
    for T in(5.,10.,15.,20.,25.,29.):
        d=[m[1]-m[2] for k,t,m in R if t==T];print('%g C: loss from 140 to 180 s, reference %.2f mV, 68 sets %.2f to %.2f mV, above 1 mV: %d'%(T,d[0],min(d[1:]),max(d[1:]),sum(x>1 for x in d[1:])))
