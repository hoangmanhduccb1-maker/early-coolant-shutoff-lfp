"""CHT 3D qua do cho ca tam lanh, dung truong dong chay da hoi tu (giu nguyen khi bom chay, bang 0 khi bom tat).
python3 chay_tam.py <case_dong_chay> <case_moi> <lich.json> [so nhan CPU=4]
lich.json: {"Tin":K,"dt":s,"nOuter":n,"segs":[{"t":s,"on":1|0,"q":[[15 gia tri W/m3] x 20 doan doc kenh]}, ...]}"""
import sys,os,re,json,shutil,subprocess,glob,numpy as np
from post import fld,luoi
import nuoc
src,dst,sj=sys.argv[1:4];NP=int(sys.argv[4]) if len(sys.argv)>4 else 4;S=json.load(open(sj));Tin=S['Tin'];dt=S['dt'];env=dict(os.environ);env.setdefault('WM_PROJECT_DIR','/usr/share/openfoam')
def run(c,log=None):
    r=subprocess.run(c,cwd=dst,env=env,capture_output=True,text=True)
    if r.returncode:print(c[0],r.stdout[-900:],r.stderr[-2500:]);sys.exit(1)
    return r.stdout
def run_log(c):
    with open(dst+'/log.nhiet','a') as f:
        if subprocess.run(c,cwd=dst,env=env,stdout=f,stderr=f).returncode:print('loi, xem',dst+'/log.nhiet');sys.exit(1)
HD='FoamFile { version 2.0; format ascii; class dictionary; object %s; }\n'
def wr(f,s):open(f'{dst}/{f}','w').write(s)
rd=lambda f:open(f'{dst}/{f}').read()
shutil.rmtree(dst,ignore_errors=True);os.makedirs(dst)
for d in('constant','system'):shutil.copytree(f'{src}/{d}',f'{dst}/{d}')
t=str(max(int(d) for d in os.listdir(src) if d.isdigit()));shutil.copytree(f'{src}/{t}',f'{dst}/0');shutil.rmtree(f'{dst}/0/uniform',ignore_errors=True)
RG=('cell','pad','wall','water')
for r in RG:
    os.makedirs(f'{dst}/0/{r}',exist_ok=True)
    for x in(('T','p') if r!='water' else ()):shutil.copy(f'{src}/0/{r}/{x}',f'{dst}/0/{r}/{x}')
    s=rd(f'system/{r}/fvSchemes').replace('steadyState','Euler').replace('bounded ','');wr(f'system/{r}/fvSchemes',s)
    wr(f'system/{r}/fvSolution',HD%'fvSolution'+('solvers {"p_rgh(Final)?" {solver GAMG; smoother GaussSeidel; tolerance 1e-8; relTol 0.01;} "(U|h|rho)(Final)?" {solver PBiCGStab; preconditioner DILU; tolerance 1e-10; relTol 0.01;}}\nPIMPLE {frozenFlow true; momentumPredictor no; nCorrectors 1; nNonOrthogonalCorrectors 0; rhoMin 1000; rhoMax 1100;}' if r=='water' else 'solvers {"h(Final)?" {solver PCG; preconditioner DIC; tolerance 1e-10; relTol 0.01;}}\nPIMPLE {nNonOrthogonalCorrectors 0;}')+'\nrelaxationFactors {equations {".*" 1;}}')
shutil.copy(f'{dst}/constant/water/T_ghep',f'{dst}/0/water/T')
wr('constant/regionProperties',HD%'regionProperties'+'regions ( fluid (water) solid (cell pad wall) );')
wr('system/fvSolution',HD%'fvSolution'+'PIMPLE {nOuterCorrectors %d; frozenFlow true;}\n'%S['nOuter'])
CD=lambda a,b,o:wr('system/controlDict',HD%'controlDict'+'application chtMultiRegionFoam; startFrom startTime; startTime %g; stopAt endTime; endTime %g; deltaT %g; adjustTimeStep no; writeControl runTime; writeInterval %g; purgeWrite 0; writeFormat ascii; writePrecision 9; timeFormat general; runTimeModifiable no;\n'%(a,b,dt,o))
CD(0,S['segs'][0]['t'],S['segs'][0]['t'])
for r in ['']+list(RG):wr(os.path.join('system',r,'decomposeParDict'),HD%'decomposeParDict'+'numberOfSubdomains %d; method simple; coeffs {n (1 %d 1); delta 0.001;} simpleCoeffs {n (1 %d 1); delta 0.001;}\n'%(NP,NP,NP))
Vo={};Ce={}
for r in RG:Ce[r],Vo[r]=luoi(dst,r)
C=Ce['cell']*1e3
run(['decomposePar','-allRegions']);ro={'cell':2180*1073.,'pad':2.5e6,'wall':2.43e6,'water':nuoc.rho*nuoc.cp}
ix=np.minimum((C[:,0]//10).astype(int),19)*15+np.minimum((C[:,1]//10).astype(int),14);n0=np.bincount(ix,Vo['cell'],300);t0=0.;E0=0.;stop=False;out=[]
for sg in S['segs']:
    q=np.array(sg['q']);wr('constant/cell/fvOptions',HD%'fvOptions'+'\n'.join('q%d_%d {type scalarSemiImplicitSource; active true; selectionMode cellZone; cellZone z%d_%d; volumeMode specific; injectionRateSuSp {h (%g 0);}}'%(i,j,i,j,q[i,j]) for i in range(20) for j in range(15)))
    if not sg['on'] and not stop:
        stop=True
        for d in glob.glob(f'{dst}/processor*/{t0:g}/water'):
            s=open(d+'/U').read();s=re.sub(r'value\s+nonuniform List<vector>[^;]*;','value uniform (0 0 0);',s);s=re.sub(r'internalField.*?(?=boundaryField)','internalField uniform (0 0 0);\n',s,flags=re.S);s=re.sub(r'\b(vao|ra)\s*\{[^}]*\}',r'\1 {type fixedValue; value uniform (0 0 0);}',s);open(d+'/U','w').write(s)
            if os.path.exists(d+'/phi'):os.remove(d+'/phi')
            s=open(d+'/T').read();s=re.sub(r'\b(vao|ra)\s*\{[^}]*\}',r'\1 {type zeroGradient;}',s);open(d+'/T','w').write(s)
    CD(t0,sg['t'],sg['t']-t0);run_log(['mpirun','--allow-run-as-root','--oversubscribe','-np',str(NP),'chtMultiRegionFoam','-parallel']);run(['reconstructPar','-allRegions','-newTimes'])
    t1=sg['t'];T={r:fld(f'{dst}/{t1:g}/{r}/T') for r in RG};E=sum(ro[r]*(Vo[r]*(T[r]-Tin)).sum() for r in RG);Qg=(q.ravel()*n0).sum()*(t1-t0);bal=(E-E0)/Qg if stop else None
    Tc=(np.bincount(ix,Vo['cell']*T['cell'],300)/n0).reshape(20,15);out.append(dict(t=t1,Tcell=Tc.tolist(),Tmax=float(T['cell'].max()),Twmax=float(T['water'].max()),bal=bal))
    print('%g s'%t1,'nong nhat %.3f, trung binh %.3f C'%(T['cell'].max()-273.15,Tc.mean()-273.15),'' if bal is None else 'nhiet tich / nhiet sinh khi tat bom %.4f'%bal,flush=True);t0=t1;E0=E
    json.dump(out,open(dst.rstrip('/')+'_res.json','w'))
