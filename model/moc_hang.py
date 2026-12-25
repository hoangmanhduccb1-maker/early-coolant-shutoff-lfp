"""Margin relative to the manufacturer's limit: M_rel = M - phi_lim, phi_lim = lowest anode potential of the same parameter set in the
constant-temperature DFN model at 60 A and 25 C (last AMP20 point). Prints M_rel and the lowest inlet temperature with M_rel = 0."""
import pickle,numpy as np
Q=pickle.load(open('cache/bai_quet.pkl','rb'));N=pickle.load(open('cache/neo2.pkl','rb'))
TI=[5,10,15,20,25,29,33];TO=[0,60,120,180,240,336,504,672,840]
P={}
for r in N:
    if r[1]==3.:P.setdefault(r[0],{})[r[2]]=r[3]
lim=np.array([P[k][25.] for k in range(69)])
M=np.full((69,7,9),np.nan)
for k,T,X,e in Q:M[k,TI.index(round(T if T<200 else T-273.15))]=np.array(X)[:,0]
if np.nanmax(np.abs(lim))<5:lim=lim*1e3
if np.nanmax(np.abs(M))<5:M=M*1e3
R=M-lim[:,None,None];st=lambda v:'%.1f/%.1f/%.1f'%(v.min(),np.median(v),v.max())
print('phi_lim ref %.1f sets %s'%(lim[0],st(lim[1:])))
def tv(k,o):
    y=R[k,:,TO.index(o)];return np.interp(0,y,TI) if y[0]<0<y[-1] else np.nan
c=np.array([tv(k,840) for k in range(69)]);s=np.array([tv(k,180) for k in range(69)])
for a,t in enumerate(TI):print(t,'ref cont %.1f off %.1f | sets cont %s off %s | reach cont %d off %d'%(R[0,a,8],R[0,a,3],st(R[1:,a,8]),st(R[1:,a,3]),(R[1:,a,8]>=0).sum(),(R[1:,a,3]>=0).sum()))
print('inlet ref cont %.1f off %.1f | sets cont %s off %s diff %s nan %d'%(c[0],s[0],st(c[1:]),st(s[1:]),st((c-s)[1:]),np.isnan(c+s).sum()))
print('spread SD at 25 C cont: abs %.1f rel %.1f'%(M[1:,4,8].std(ddof=1),R[1:,4,8].std(ddof=1)))
print('--- other graphite curves: phi_lim, M_rel 10 C off/cont, 29 C off/cont (ref) | lowest inlet cont, off: ref; range of the accepted ones of the 23 sets')
import glob
for f in sorted(glob.glob('cache/neo5_*.pkl')):
    n=f.split('neo5_')[1][:-4];o=dict((q[0],q[1:]) for q in pickle.load(open(f,'rb')));cm=pickle.load(open('cache/cm_%s.pkl'%n,'rb'));A={}
    for k,(six,v) in o.items():
        Tc=np.interp(0,[a[2]-six[5] for a in v],[20,25,29]);A[k]=(Tc,Tc-np.interp(Tc,[20,25,29],[a[0] for a in v]))
    w=np.array([A[k] for k in A if k]);m0=[np.array(q[2]) for q in cm if q[0]==0][0]-o[0][0][5]
    print(n,'%.1f'%o[0][0][5],m0.round(1).tolist(),'| ref %.1f %.1f | cont %.1f-%.1f off %.1f-%.1f n %d'%(*A[0],w[:,0].min(),w[:,0].max(),w[:,1].min(),w[:,1].max(),len(w)))
