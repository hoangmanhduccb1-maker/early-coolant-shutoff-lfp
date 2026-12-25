"""Dot hai: chi cac bo co dien tro chuyen dien tich anode <= 3,3 mOhm o 20 C, tuc khong vuot ca ban nguyet do duoc tren cell A123 2,3 Ah (Prada 2013, hinh 6d).
j0 8..45 lan Chen 2020 (2,7..15 A/m2), cac dai khac nhu prada_screen.py; lay 240 bo dau tien qua dieu kien nay"""
import sys;sys.path.insert(0,'.')
import warnings;warnings.filterwarnings('ignore')
import prada_screen as S
from prada_screen import *
RE=dict(S.RM,j0=(8,45,1))
if __name__=='__main__':
    t=time.time();U=qmc.LatinHypercube(len(RE),seed=2032).random(1200);Z=[[lo*(hi/lo)**u if lg else lo+(hi-lo)*u for u,(lo,hi,lg) in zip(r,RE.values())] for r in U];Z=[z for z in Z if rct(z)[0]<=3.3][:240];R=[];print('so bo',len(Z),flush=True)
    with mp.Pool(3) as p:
        for r in p.imap_unordered(job,list(enumerate(Z)),chunksize=1):
            R.append(r)
            if len(R)%20==0:pickle.dump(R,open('cache/prada_eis.pkl','wb'));print(len(R),sum('ra' in x for x in R),round(time.time()-t),flush=True)
    pickle.dump(R,open('cache/prada_eis.pkl','wb'));print('xong',flush=True)
