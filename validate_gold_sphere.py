"""Check mom3d-dielectric against the exact Mie solution for a 50 nm gold sphere at 700 nm.

In mom3d-dielectric.f90 set type_surf='esf', nelemx = 40, nelemy = 20, run the solver, then:
    pip install numpy scattnlay
    python validate_gold_sphere.py nearfield_dec.dat
Expected: |E| error about 1%, peak enhancement 3.70 (solver) vs 3.67 (Mie).
"""
import numpy as np, sys
from scattnlay import fieldnlay
lam=700e-9; k=2*np.pi/lam; a=50e-9; eps=-16.8+1.07j
D=np.loadtxt(sys.argv[1]); x,y=D[:,0],D[:,1]
E=np.stack([D[:,2]+1j*D[:,3],D[:,4]+1j*D[:,5],D[:,6]+1j*D[:,7]],1)
sel=np.hypot(x,y)>=1.045*a
_,Et,_=fieldnlay(np.array([k*a]),np.array([np.sqrt(eps)]),k*x[sel],k*y[sel],0*x[sel])
Es=Et.copy(); Es[:,0]-=1.0                       # incident at z=0 is x-hat
Es=np.conj(Es); Es[:,2]*=-1
S=E[sel]
print('relative error complex: %.3f   |E| error: %.3f'%(np.linalg.norm(S-Es)/np.linalg.norm(Es),np.linalg.norm(np.linalg.norm(S,axis=1)-np.linalg.norm(Es,axis=1))/np.linalg.norm(np.linalg.norm(Es,axis=1))))
tot=lambda F: np.linalg.norm(F+np.array([1,0,0]),axis=1)
print('max |E_total| solver %.2f  Mie %.2f'%(tot(S).max(),tot(Es).max()))
