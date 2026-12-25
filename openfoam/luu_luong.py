"""Luu luong tung kenh va giam ap tu dong chay da hoi tu. python3 luu_luong.py <caseDir> ... ; ghi <caseDir>_kenh.json"""
import sys,os,json,numpy as np
from post import fld,luoi
for c in sys.argv[1:]:
    t=str(max(int(d) for d in os.listdir(c) if d.isdigit()))
    d='%s/%s/water/'%(c,t);C=luoi(c,'water')[0]*1e3;U=fld(d+'U');p=fld(d+'p_rgh')
    m=(C[:,0]>100)&(C[:,0]<102);f=np.array([U[m&(C[:,1]>10*j)&(C[:,1]<10*j+10),0].sum() for j in range(15)]);s=f.mean();f=f/s
    A=lambda x0,x1:p[(C[:,0]>x0)&(C[:,0]<x1)].mean()
    dp=p[(C[:,0]<-1)&(C[:,1]<2)].mean()-1e5
    n=(m&(C[:,1]<10)).sum();r=dict(f=f.tolist(),dp=float(dp),dpkenh=float(A(0,2)-A(198,200)),Utb=float(s/n))
    json.dump(r,open(c.rstrip('/')+'_kenh.json','w'));print(c,'t',t,'ti le tung kenh',f.round(2).tolist(),'lech max/min %.2f %.2f'%(f.max(),f.min()),'dp tong %.0f Pa, doc kenh %.0f Pa'%(dp,r['dpkenh']),'U kenh %.4f m/s'%r['Utb'],flush=True)
