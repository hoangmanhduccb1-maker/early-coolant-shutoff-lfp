"""Equivalent coolant temperature of early shut-off, solved directly (Brent, 0.005 C) for the reference and the 68 sets."""
import os,sys;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from eqsolve import *
import pickle,sys,multiprocessing as mp
if __name__=='__main__':
    J=[(k,float(T)) for T in(33,29,25,20,15) for k in range(len(ALL))];o=[]
    with mp.Pool(2) as p:
        for i,x in enumerate(p.imap_unordered(f,J,chunksize=1)):
            o.append(x)
            if i%20==0:pickle.dump(o,open('cache/eq5.pkl','wb'));print(i,len(J),flush=True)
    pickle.dump(o,open('cache/eq5.pkl','wb'));print('done',flush=True)
