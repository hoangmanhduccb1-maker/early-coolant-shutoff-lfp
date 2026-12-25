"""Sinh case CHT 3D cho CA TAM LANH: 15 kenh 8x2 mm, ong gop hai dau, mot cell AMP20 (nua tam, doi xung qua giua kenh).
python3 make_tam.py <caseDir> <hw mm: be rong ong gop> <hd mm: nua chieu cao ong gop> <Z|U> [Q L/min] [Tin K] [dy mm]
Z: vao va ra o hai goc cheo nhau; U: vao va ra cung mot ben. Chay: sh Allrun_tam <caseDir>"""
import sys,os
case,hw,hd,kieu=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]),sys.argv[4]
Q=float(sys.argv[5]) if len(sys.argv)>5 else .5;Tin=float(sys.argv[6]) if len(sys.argv)>6 else 302.15;dy=float(sys.argv[7]) if len(sys.argv)>7 else 1.
L,NK=200.,15;W=10.*NK;H=7.2;z1,z2,z3,z4=7.2,8.2,9.2,10.2;zh=round(z4-hd,3)
from nuoc import rho,cp,mu,Pr
def w(p,cls,body):
    f=os.path.join(case,p);os.makedirs(os.path.dirname(f),exist_ok=True);open(f,'w').write('FoamFile\n{ version 2.0; format ascii; class %s; object %s; }\n'%(cls,os.path.basename(p).replace('T_ghep','T'))+body+'\n')
X=[(-1-hw,None),(-1,max(4,round(hw/1.25))),(0,2),(L,160),(L+1,2),(L+1+hw,max(4,round(hw/1.25)))]
Z=[(0,None)]
if zh<z1:Z+=[(zh,max(3,round(zh/.8))),(z1,max(2,round((z1-zh)/.4)))]
else:Z+=[(z1,9)]
Z+=[(z2,3),(z3,3),(z4,8)]
nx,nz,ny=len(X)-1,len(Z)-1,round(W/dy);vid=lambda i,j,k:i+(nx+1)*(j+2*k)
v=''.join('(%g %g %g)'%(X[i][0],W*j,Z[k][0]) for k in range(nz+1) for j in(0,1) for i in range(nx+1));b='';top='';bot=''
for k in range(nz):
    for i in range(nx):b+='hex (%s) (%d %d %d) simpleGrading (1 1 1)\n'%(' '.join(str(vid(*t)) for t in((i,0,k),(i+1,0,k),(i+1,1,k),(i,1,k),(i,0,k+1),(i+1,0,k+1),(i+1,1,k+1),(i,1,k+1))),X[i+1][1],ny,Z[k+1][1])
for i in range(nx):top+='(%d %d %d %d)'%tuple(vid(*t) for t in((i,0,nz),(i+1,0,nz),(i+1,1,nz),(i,1,nz)))
w('system/blockMeshDict','dictionary','scale 0.001;\nfastMerge yes;\nvertices (%s);\nblocks (%s);\nedges ();\nboundary (top {type symmetryPlane; faces (%s);});\ndefaultPatch {name outer; type wall;}'%(v,b,top))
e=.01
box=lambda a,b,c,d,f,g:'(%g %g %g)(%g %g %g)'%tuple(t*1e-3 for t in(a,c,f,b,d,g))
A=[];act=lambda n,t,a,s,i:A.append('{name %s; type %s; action %s; source %s; %s}'%(n,t,a,s,i));add=lambda n,a,bx:act(n,'cellSet',a,'boxToCell','box %s;'%bx)
zone=lambda n:act(n,'cellZoneSet','new','setToCellZone','set %sSet;'%n)
add('cellSet','new',box(-e,L+e,-e,W+e,-e,z1+e));add('padSet','new',box(-e,L+e,-e,W+e,z1-e,z2+e))
add('waterSet','new',box(-1-hw-e,-1+e,-e,W+e,zh-e,z4+e));add('waterSet','add',box(L+1-e,L+1+hw+e,-e,W+e,zh-e,z4+e))
for i in range(NK):add('waterSet','add',box(-1-e,L+1+e,10*i+1-e,10*i+9+e,z3-e,z4+e))
add('wallSet','new',box(-1-e,L+1+e,-e,W+e,z2-e,z4+e));act('wallSet','cellSet','subtract','cellToCell','set waterSet;')
for n in('cell','pad','wall','water'):zone(n);act('giu','cellSet','new' if n=='cell' else 'add','cellToCell','set %sSet;'%n)
w('system/topoSetDict','dictionary','actions (\n%s\n);'%'\n'.join(A))
yo=(W-e,W+e) if kieu=='Z' else (-e,e)
A=[]
act('fvao','faceSet','new','boxToFace','box %s;'%box(-1-hw-e,-1+e,-e,e,zh-e,z4+e));act('fra','faceSet','new','boxToFace','box %s;'%box(L+1-e,L+1+hw+e,*yo,zh-e,z4+e))
w('system/water/topoSetDict','dictionary','actions (\n%s\n);'%'\n'.join(A))
w('system/water/createPatchDict','dictionary','pointSync false;\npatches ('+' '.join('{name %s; patchInfo {type patch;} constructFrom set; set %s;}'%a for a in(('vao','fvao'),('ra','fra')))+');')
# vung nho sinh nhiet: 20 doan doc kenh x 15 kenh
A=[]
for i in range(20):
    for j in range(NK):
        n='z%d_%d'%(i,j);act('s'+n[1:],'cellSet','new','boxToCell','box %s;'%box(10*i,10*i+10,10*j,10*j+10,-1,z1+.1));act(n,'cellZoneSet','new','setToCellZone','set s%s;'%n[1:])
w('system/cell/topoSetDict','dictionary','actions (\n%s\n);'%'\n'.join(A))
w('constant/regionProperties','dictionary','regions ( fluid (water) solid () );')
w('constant/g','uniformDimensionedVectorField','dimensions [0 1 -2 0 0 0 0]; value (0 0 0);')
M=dict(cell=(2180,1073,'(26.6 26.6 0.51)'),pad=(2500,1000,'3'),wall=(2700,900,'200'))
for s,(r,c,k) in M.items():
    ani=k[0]=='('
    w('constant/%s/thermophysicalProperties'%s,'dictionary','thermoType {type heSolidThermo; mixture pureMixture; transport %s; thermo hConst; equationOfState rhoConst; specie specie; energy sensibleEnthalpy;}\nmixture {specie {molWeight 12;} transport {kappa %s;} thermodynamics {Hf 0; Cp %g;} equationOfState {rho %g;}}\n'%('constAnIso' if ani else 'constIso',k,c,r)+('coordinateSystem {type cartesian; origin (0 0 0); coordinateRotation {type axesRotation; e1 (1 0 0); e2 (0 1 0);}}' if ani else ''))
    w('constant/%s/radiationProperties'%s,'dictionary','radiation off; radiationModel none;')
w('constant/water/thermophysicalProperties','dictionary','thermoType {type heRhoThermo; mixture pureMixture; transport const; thermo hConst; equationOfState rhoConst; specie specie; energy sensibleEnthalpy;}\nmixture {specie {molWeight 28;} equationOfState {rho %g;} thermodynamics {Cp %g; Hf 0;} transport {mu %g; Pr %g;}}'%(rho,cp,mu,Pr))
w('constant/water/turbulenceProperties','dictionary','simulationType laminar;');w('constant/water/radiationProperties','dictionary','radiation off; radiationModel none;')
sym='top {type symmetryPlane;}'
def cpl(m,ani=''):return '".*_to_.*" {type compressible::turbulentTemperatureCoupledBaffleMixed; Tnbr T; kappaMethod %s; %svalue uniform %g;}'%(m,ani,Tin)
for s in M:
    t=sym if s=='wall' else ''
    w('0/%s/T'%s,'volScalarField','dimensions [0 0 0 1 0 0 0]; internalField uniform %g;\nboundaryField {%s\nouter {type zeroGradient;}\n%s}'%(Tin,t,cpl('directionalSolidThermo','alphaAni Anialpha; ') if s=='cell' else cpl('solidThermo')))
    w('0/%s/p'%s,'volScalarField','dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1e5;\nboundaryField {%s\n"(outer|.*_to_.*)" {type calculated; value uniform 1e5;}}'%t)
V=Q/6e4/2/(hw*hd*1e-6)
w('0/water/T','volScalarField','dimensions [0 0 0 1 0 0 0]; internalField uniform %g;\nboundaryField {%s\nvao {type fixedValue; value uniform %g;}\n"(ra|outer)" {type zeroGradient;}\n%s}'%(Tin,sym,Tin,'".*_to_.*" {type zeroGradient;}'))
w('constant/water/T_ghep','volScalarField','dimensions [0 0 0 1 0 0 0]; internalField uniform %g;\nboundaryField {%s\nvao {type fixedValue; value uniform %g;}\n"(ra|outer)" {type zeroGradient;}\n%s}'%(Tin,sym,Tin,cpl('fluidThermo')))   # dieu kien bien ghep nhiet, dung khi chay qua do
w('0/water/U','volVectorField','dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0);\nboundaryField {%s\nvao {type fixedValue; value uniform (0 %.8g 0);}\nra {type zeroGradient;}\n"(outer|.*_to_.*)" {type noSlip;}}'%(sym,V))
w('0/water/p_rgh','volScalarField','dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1e5;\nboundaryField {%s\nra {type fixedValue; value uniform 1e5;}\n"(vao|outer|.*_to_.*)" {type fixedFluxPressure; value uniform 1e5;}}'%sym)
w('0/water/p','volScalarField','dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1e5;\nboundaryField {%s\n"(vao|ra|outer|.*_to_.*)" {type calculated; value uniform 1e5;}}'%sym)
sch='ddtSchemes {default steadyState;}\ngradSchemes {default Gauss linear;}\ndivSchemes {default none; div(phi,U) bounded Gauss linearUpwind grad(U); div(phi,h) bounded Gauss upwind; div(phi,K) bounded Gauss linear; div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;}\nlaplacianSchemes {default Gauss linear corrected;}\ninterpolationSchemes {default linear;}\nsnGradSchemes {default corrected;}'
w('system/fvSchemes','dictionary',sch);w('system/fvSolution','dictionary','')
w('system/controlDict','dictionary','application chtMultiRegionSimpleFoam; startFrom latestTime; startTime 0; stopAt endTime; endTime 400; deltaT 1; writeControl timeStep; writeInterval 400; purgeWrite 1; writeFormat ascii; writePrecision 9; timeFormat general; runTimeModifiable true;')
w('system/decomposeParDict','dictionary','numberOfSubdomains 3; method simple; simpleCoeffs {n (1 3 1); delta 0.001;}')
for s in list(M)+['water']:
    w('system/%s/fvSchemes'%s,'dictionary',sch);w('system/%s/decomposeParDict'%s,'dictionary','numberOfSubdomains 3; method simple; simpleCoeffs {n (1 3 1); delta 0.001;}')
    w('system/%s/fvSolution'%s,'dictionary','solvers {p_rgh {solver GAMG; smoother GaussSeidel; tolerance 1e-9; relTol 0.01; maxIter 50;} "(U|h)" {solver PBiCGStab; preconditioner DILU; tolerance 1e-10; relTol 0.01;}}\nSIMPLE {momentumPredictor yes; nNonOrthogonalCorrectors 0; frozenFlow false; rhoMin 1000; rhoMax 1100;}\nrelaxationFactors {fields {rho 1; p_rgh 0.3;} equations {U 0.7; h 1;}}' if s=='water' else 'solvers {h {solver PCG; preconditioner DIC; tolerance 1e-11; relTol 0.01;}}\nSIMPLE {nNonOrthogonalCorrectors 0;}\nrelaxationFactors {equations {h 1;}}')
